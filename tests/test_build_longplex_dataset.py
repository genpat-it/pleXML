"""Regression tests for the standalone LongPlex dataset bundle builder.

Run with: python3 -m unittest discover -s tests -v

Fixtures contain synthetic read counts and paths.  The source-collection values
and UUID relationships are reduced from the supplied native PacBio parent and
bc2010 child XMLs; no BAM parser or external installation is required.
"""

from __future__ import annotations

import copy
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from urllib.parse import unquote, urlparse
import uuid
import xml.etree.ElementTree as ET


ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "build_longplex_dataset.py"
NS = {
    "d": "http://pacificbiosciences.com/PacBioDatasets.xsd",
    "b": "http://pacificbiosciences.com/PacBioBaseDataModel.xsd",
    "m": "http://pacificbiosciences.com/PacBioCollectionMetadata.xsd",
    "s": "http://pacificbiosciences.com/PacBioSampleInfo.xsd",
}
SOURCE_ID = "44d45cdc-ee11-4060-8f01-a7c1556f3ab4"
COLLECTION_DATASET_ID = "33f92ee4-98ba-4f7e-aa51-8bffb2666760"
COLLECTION_ID = "665d870a-4b7f-4d37-aeff-a04cf6481302"

SOURCE_XML = f"""<?xml version="1.0" encoding="UTF-8"?>
<d:ConsensusReadSet xmlns:d="{NS['d']}" xmlns:b="{NS['b']}"
 xmlns:m="{NS['m']}" xmlns:s="{NS['s']}"
 UniqueId="{SOURCE_ID}" MetaType="PacBio.DataSet.ConsensusReadSet"
 Name="Training_pool-Cell1 (seqwell)" Version="3.0.1" Tags="ccs,barcoded"
 TimeStampedName="source-260521_075336579" CreatedAt="2026-05-21T07:53:36.579Z">
  <b:ExternalResources>
    <b:ExternalResource UniqueId="10b6310d-8f27-4f11-880d-9d9f53e380f5"
      MetaType="PacBio.ConsensusReadFile.ConsensusReadBamFile"
      ResourceId="../hifi_reads/source.bc2010.bam"/>
  </b:ExternalResources>
  <d:DataSetMetadata>
    <d:TotalLength>6212517350</d:TotalLength>
    <d:NumRecords>587319</d:NumRecords>
    <Collections xmlns="{NS['m']}">
      <CollectionMetadata Context="m21235_260519_163855"
        InstrumentId="21235" InstrumentName="Ramon"
        UniqueId="{COLLECTION_ID}" MetaType="CollectionMetadata"
        TimeStampedName="collection-260519_163302">
        <m:ConsensusReadSetRef UniqueId="{COLLECTION_DATASET_ID}"/>
        <m:RunDetails><m:Name>2026_05_19_Training_run1</m:Name></m:RunDetails>
        <m:WellSample Name="Training_pool">
          <m:WellName>A01</m:WellName>
          <s:BioSamples><s:BioSample Name="seqwell">
            <s:DNABarcodes><s:DNABarcode Name="bc2010--bc2010"
              UniqueId="{SOURCE_ID}"/></s:DNABarcodes>
          </s:BioSample></s:BioSamples>
        </m:WellSample>
        <m:Automation Name="Workflow_Kestrel.py"><b:AutomationParameters>
          <b:AutomationParameter Name="TotalSamples" SimpleValue="10" ValueDataType="Int32"/>
        </b:AutomationParameters></m:Automation>
        <m:CellIndex>0</m:CellIndex>
        <m:Secondary><m:BarcodesFasta>PmJjMjAxMApBQ0dUCg==</m:BarcodesFasta></m:Secondary>
      </CollectionMetadata>
    </Collections>
    <d:Provenance CreatedBy="AnalysisJob">
      <d:ParentDataSet MetaType="PacBio.DataSet.ConsensusReadSet"
        UniqueId="{COLLECTION_DATASET_ID}" TimeStampedName="original-parent"/>
    </d:Provenance>
  </d:DataSetMetadata>
</d:ConsensusReadSet>
"""


def q(prefix: str, name: str) -> str:
    return f"{{{NS[prefix]}}}{name}"


def local_resource(xml_path: Path, resource_id: str) -> Path:
    parsed = urlparse(resource_id)
    if parsed.scheme == "file":
        return Path(unquote(parsed.path)).resolve()
    if parsed.scheme:
        raise AssertionError(f"Unexpected resource scheme in test: {resource_id}")
    path = Path(resource_id)
    return (path if path.is_absolute() else xml_path.parent / path).resolve()


def stripped_tree(element: ET.Element):
    """Namespace-aware structural comparison without indentation whitespace."""
    return (
        element.tag,
        tuple(sorted(element.attrib.items())),
        (element.text or "").strip(),
        tuple(stripped_tree(child) for child in element),
    )


class BundleBuilderTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.base = Path(self.tmp.name)
        self.source = self.base / "source.consensusreadset.xml"
        self.source.write_text(SOURCE_XML, encoding="utf-8")
        self.output = self.base / "linked"
        self.a = self.sample("bc2010.A01", 150000, 1_600_000_000)
        self.b = self.sample("bc2010.A02", 160000, 1_700_000_000)

    def tearDown(self):
        self.tmp.cleanup()

    def sample(self, name, records, bases, *, directory="inputs", basename=None,
               bam=None, root_name=True):
        folder = self.base / directory
        folder.mkdir(parents=True, exist_ok=True)
        basename = basename or name
        path = folder / f"{basename}.consensusreadset.xml"
        bam = bam or f"../data/{basename}.bam"
        actual_bam = local_resource(path, bam)
        actual_bam.parent.mkdir(parents=True, exist_ok=True)
        actual_bam.touch()
        Path(str(actual_bam) + ".pbi").touch()
        attrs = {
            "UniqueId": str(uuid.uuid4()),
            "MetaType": "PacBio.DataSet.ConsensusReadSet",
            "TimeStampedName": f"input-{basename}",
            "Version": "3.0.1",
        }
        if root_name:
            attrs["Name"] = name
        root = ET.Element(q("d", "ConsensusReadSet"), attrs)
        resources = ET.SubElement(root, q("b", "ExternalResources"))
        resource = ET.SubElement(resources, q("b", "ExternalResource"), {
            "UniqueId": str(uuid.uuid4()),
            "TimeStampedName": f"bam-{basename}",
            "MetaType": "PacBio.ConsensusReadFile.ConsensusReadBamFile",
            "ResourceId": bam,
        })
        indexes = ET.SubElement(resource, q("b", "FileIndices"))
        ET.SubElement(indexes, q("b", "FileIndex"), {
            "UniqueId": str(uuid.uuid4()), "TimeStampedName": f"pbi-{basename}",
            "MetaType": "PacBio.Index.PacBioIndex", "ResourceId": bam + ".pbi",
        })
        metadata = ET.SubElement(root, q("d", "DataSetMetadata"))
        if bases is not None:
            ET.SubElement(metadata, q("d", "TotalLength")).text = str(bases)
        if records is not None:
            ET.SubElement(metadata, q("d", "NumRecords")).text = str(records)
        ET.ElementTree(root).write(path, encoding="utf-8", xml_declaration=True)
        return path

    def run_builder(self, inputs=None, *, extra=(), use_json=None, output=None):
        args = [sys.executable, str(SCRIPT), "--source-xml", str(self.source),
                "--pool-id", "bc2010", "--output-dir", str(output or self.output)]
        if use_json is not None:
            args += ["--samples-json", str(use_json)]
        else:
            args += ["--sample-xmls"] + [str(p) for p in (inputs or [self.a, self.b])]
        return subprocess.run(args + list(extra), text=True, capture_output=True)

    def success(self, *args, **kwargs):
        result = self.run_builder(*args, **kwargs)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        return ET.parse(self.output / "bc2010.combined.consensusreadset.xml").getroot()

    def failure(self, *args, **kwargs):
        result = self.run_builder(*args, **kwargs)
        self.assertNotEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertFalse((self.output / "bc2010.combined.consensusreadset.xml").exists())
        return result

    def biosamples(self, root, collection=False):
        path = "d:DataSetMetadata/"
        if collection:
            path += "m:Collections/m:CollectionMetadata/m:WellSample/"
        return root.findall(path + "s:BioSamples/s:BioSample", NS)

    def test_graph_counts_and_both_sample_metadata_scopes(self):
        before = {p: p.read_bytes() for p in [self.source, self.a, self.b]}
        parent = self.success(extra=["--name", "Pool & samples <test>"])
        self.assertEqual(parent.get("Name"), "Pool & samples <test>")
        self.assertEqual(parent.findtext("d:DataSetMetadata/d:TotalLength", namespaces=NS), "3300000000")
        self.assertEqual(parent.findtext("d:DataSetMetadata/d:NumRecords", namespaces=NS), "310000")
        parent_id = parent.get("UniqueId")
        self.assertNotEqual(parent_id, SOURCE_ID)
        self.assertEqual(parent.find("d:DataSetMetadata/d:Provenance/d:ParentDataSet", NS).get("UniqueId"), SOURCE_ID)
        for collection in (False, True):
            self.assertEqual({e.get("Name") for e in self.biosamples(parent, collection)},
                             {"bc2010.A01", "bc2010.A02"})
        self.assertEqual(parent.findall(".//s:DNABarcode", NS), [])
        refs = parent.findall("b:ExternalResources/b:ExternalResource/b:ExternalResources/b:ExternalResource", NS)
        self.assertEqual(len(refs), 2)
        child_ids = set()
        for ref in refs:
            child_path = local_resource(self.output / "bc2010.combined.consensusreadset.xml", ref.get("ResourceId"))
            self.assertEqual(child_path.parent, self.output / "per_sample")
            child = ET.parse(child_path).getroot()
            child_id = child.get("UniqueId")
            child_ids.add(child_id)
            self.assertEqual(child_id, ref.get("UniqueId"))
            self.assertEqual(child.find("d:DataSetMetadata/d:Provenance/d:ParentDataSet", NS).get("UniqueId"), parent_id)
            self.assertEqual(len(child.findall("b:ExternalResources/b:ExternalResource", NS)), 1)
            for collection in (False, True):
                self.assertEqual([e.get("Name") for e in self.biosamples(child, collection)], [child.get("Name")])
            self.assertEqual(child.findall(".//s:DNABarcode", NS), [])
            original = self.a if child.get("Name") == "bc2010.A01" else self.b
            self.assertNotEqual(child_id, ET.parse(original).getroot().get("UniqueId"))
        self.assertEqual(len(child_ids), 2)
        self.assertNotIn(parent_id, child_ids)
        for path, content in before.items():
            self.assertEqual(path.read_bytes(), content)
        manifest = json.loads((self.output / "manifest.json").read_text())
        self.assertIn("parent", manifest)
        self.assertEqual(len(manifest["samples"]), 2)

    def test_preserves_native_collection_except_scoped_biosamples(self):
        parent = self.success()
        source_collection = ET.parse(self.source).getroot().find("d:DataSetMetadata/m:Collections/m:CollectionMetadata", NS)
        for root in [parent, ET.parse(self.output / "per_sample" / self.a.name).getroot()]:
            actual = copy.deepcopy(root.find("d:DataSetMetadata/m:Collections/m:CollectionMetadata", NS))
            expected = copy.deepcopy(source_collection)
            for collection in (actual, expected):
                well = collection.find("m:WellSample", NS)
                well.remove(well.find("s:BioSamples", NS))
            self.assertEqual(stripped_tree(actual), stripped_tree(expected))

    def test_relative_bam_and_index_paths_keep_original_targets(self):
        self.success()
        for original in (self.a, self.b):
            child_path = self.output / "per_sample" / original.name
            before = ET.parse(original).getroot()
            after = ET.parse(child_path).getroot()
            for xpath in ("b:ExternalResources/b:ExternalResource",
                          "b:ExternalResources/b:ExternalResource/b:FileIndices/b:FileIndex"):
                old_resource = before.find(xpath, NS).get("ResourceId")
                new_resource = after.find(xpath, NS).get("ResourceId")
                self.assertEqual(local_resource(original, old_resource), local_resource(child_path, new_resource))

    def test_json_explicit_sample_names_and_relative_xml_paths(self):
        json_path = self.base / "samples.json"
        json_path.write_text(json.dumps({"samples": [
            {"sample_id": "Isolate_1", "xml": str(self.a.relative_to(self.base))},
            {"sample_id": "Isolate_2", "xml": str(self.b.relative_to(self.base))},
        ]}))
        parent = self.success(use_json=json_path)
        self.assertEqual({e.get("Name") for e in self.biosamples(parent)}, {"Isolate_1", "Isolate_2"})
        self.assertEqual(ET.parse(self.output / "per_sample" / self.a.name).getroot().get("Name"), "Isolate_1")

    def test_missing_root_name_uses_filename_stem(self):
        sample = self.sample("unused", 10, 100000, basename="bc2010.B01", root_name=False)
        parent = self.success(inputs=[sample])
        self.assertEqual([e.get("Name") for e in self.biosamples(parent)], ["bc2010.B01"])

    def test_explicit_barcode_map_supports_multiple_pairs_per_sample(self):
        mapping = self.base / "barcodes.csv"
        mapping.write_text("sample_id,barcode_name\n"
                           "bc2010.A01,LPX_P5_A01--LPX_P7_A01\n"
                           "bc2010.A01,LPX_P5_A01--LPX_P5_A01\n"
                           "bc2010.A02,LPX_P5_A02--LPX_P7_A02\n")
        parent = self.success(extra=["--barcode-map", str(mapping)])
        expected = {"bc2010.A01": {"LPX_P5_A01--LPX_P7_A01", "LPX_P5_A01--LPX_P5_A01"},
                    "bc2010.A02": {"LPX_P5_A02--LPX_P7_A02"}}
        for original in (self.a, self.b):
            child = ET.parse(self.output / "per_sample" / original.name).getroot()
            name, child_id = child.get("Name"), child.get("UniqueId")
            for root in (parent, child):
                for collection in (False, True):
                    sample = next(e for e in self.biosamples(root, collection) if e.get("Name") == name)
                    barcodes = sample.findall("s:DNABarcodes/s:DNABarcode", NS)
                    self.assertEqual({e.get("Name") for e in barcodes}, expected[name])
                    self.assertEqual({e.get("UniqueId") for e in barcodes}, {child_id})

    def test_unknown_barcode_map_sample_is_rejected(self):
        mapping = self.base / "bad.csv"
        mapping.write_text("sample_id,barcode_name\nwrong_sample,p5--p7\n")
        self.failure(extra=["--barcode-map", str(mapping)])

    def test_negative_counts_are_rejected(self):
        sample = self.sample("negative", 10, -1501171375)
        self.failure(inputs=[sample])

    def test_missing_counts_are_rejected(self):
        sample = self.sample("missing", None, 10000)
        self.failure(inputs=[sample])

    def test_pbi_reference_without_resource_path_is_rejected(self):
        tree = ET.parse(self.a)
        index = tree.getroot().find("b:ExternalResources/b:ExternalResource/b:FileIndices/b:FileIndex", NS)
        del index.attrib["ResourceId"]
        tree.write(self.a, encoding="utf-8", xml_declaration=True)
        self.failure()

    def test_filtered_input_is_rejected(self):
        tree = ET.parse(self.a)
        filters = ET.SubElement(tree.getroot(), q("d", "Filters"))
        filter_ = ET.SubElement(filters, q("d", "Filter"))
        properties = ET.SubElement(filter_, q("b", "Properties"))
        ET.SubElement(properties, q("b", "Property"), {"Name": "rq", "Operator": ">=", "Value": "0.99"})
        tree.write(self.a, encoding="utf-8", xml_declaration=True)
        self.failure()

    def test_duplicate_sample_names_are_rejected(self):
        other = self.sample("bc2010.A01", 1, 10000, basename="different_file")
        self.failure(inputs=[self.a, other])

    def test_duplicate_bam_membership_is_rejected(self):
        other = self.sample("different", 1, 10000, bam="../data/bc2010.A01.bam")
        self.failure(inputs=[self.a, other])

    def test_duplicate_output_basenames_are_rejected(self):
        other = self.sample("different", 1, 10000, directory="other", basename="bc2010.A01",
                            bam="../different_data/other.bam")
        self.failure(inputs=[self.a, other])

    def test_empty_json_sample_list_is_rejected(self):
        samples = self.base / "empty.json"
        samples.write_text('{"samples": []}')
        self.failure(use_json=samples)

    def test_multiple_source_collections_are_rejected(self):
        tree = ET.parse(self.source)
        collections = tree.getroot().find("d:DataSetMetadata/m:Collections", NS)
        collections.append(copy.deepcopy(collections[0]))
        tree.write(self.source, encoding="utf-8", xml_declaration=True)
        self.failure()

    def test_existing_empty_output_directory_is_allowed(self):
        self.output.mkdir()
        self.success()

    def test_existing_nonempty_output_directory_is_preserved(self):
        self.output.mkdir()
        sentinel = self.output / "keep.txt"
        sentinel.write_text("existing user file")
        self.failure()
        self.assertEqual(sentinel.read_text(), "existing user file")
        self.assertEqual(list(self.output.iterdir()), [sentinel])

    def test_validate_accepts_untampered_bundle_and_checks_real_file_paths(self):
        self.success()
        result = subprocess.run([sys.executable, str(SCRIPT), "--validate", str(self.output), "--check-files"],
                                text=True, capture_output=True)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)

    def test_validate_rejects_tampered_parent_total(self):
        self.success()
        path = self.output / "bc2010.combined.consensusreadset.xml"
        tree = ET.parse(path)
        tree.getroot().find("d:DataSetMetadata/d:TotalLength", NS).text = "1"
        tree.write(path, encoding="utf-8", xml_declaration=True)
        result = subprocess.run([sys.executable, str(SCRIPT), "--validate", str(self.output)],
                                text=True, capture_output=True)
        self.assertNotEqual(result.returncode, 0, result.stdout + result.stderr)

    def test_validate_rejects_tampered_child_parent_link(self):
        self.success()
        path = self.output / "per_sample" / self.a.name
        tree = ET.parse(path)
        tree.getroot().find("d:DataSetMetadata/d:Provenance/d:ParentDataSet", NS).set("UniqueId", str(uuid.uuid4()))
        tree.write(path, encoding="utf-8", xml_declaration=True)
        result = subprocess.run([sys.executable, str(SCRIPT), "--validate", str(self.output)],
                                text=True, capture_output=True)
        self.assertNotEqual(result.returncode, 0, result.stdout + result.stderr)

    def test_validate_rejects_tampered_parent_source_link(self):
        self.success()
        path = self.output / "bc2010.combined.consensusreadset.xml"
        tree = ET.parse(path)
        tree.getroot().find("d:DataSetMetadata/d:Provenance/d:ParentDataSet", NS).set("UniqueId", str(uuid.uuid4()))
        tree.write(path, encoding="utf-8", xml_declaration=True)
        result = subprocess.run([sys.executable, str(SCRIPT), "--validate", str(self.output)],
                                text=True, capture_output=True)
        self.assertNotEqual(result.returncode, 0, result.stdout + result.stderr)

    def test_validate_rejects_tampered_parent_barcode_uuid(self):
        mapping = self.base / "barcodes.csv"
        mapping.write_text("sample_id,barcode_name\nbc2010.A01,p5_A01--p7_A01\nbc2010.A02,p5_A02--p7_A02\n")
        self.success(extra=["--barcode-map", str(mapping)])
        path = self.output / "bc2010.combined.consensusreadset.xml"
        tree = ET.parse(path)
        tree.getroot().find("d:DataSetMetadata/s:BioSamples/s:BioSample/s:DNABarcodes/s:DNABarcode", NS).set("UniqueId", str(uuid.uuid4()))
        tree.write(path, encoding="utf-8", xml_declaration=True)
        result = subprocess.run([sys.executable, str(SCRIPT), "--validate", str(self.output)],
                                text=True, capture_output=True)
        self.assertNotEqual(result.returncode, 0, result.stdout + result.stderr)

    def test_validate_rejects_conflicting_child_barcode_names(self):
        mapping = self.base / "barcodes.csv"
        mapping.write_text("sample_id,barcode_name\nbc2010.A01,p5_A01--p7_A01\nbc2010.A02,p5_A02--p7_A02\n")
        self.success(extra=["--barcode-map", str(mapping)])
        path = self.output / "per_sample" / self.a.name
        tree = ET.parse(path)
        tree.getroot().find("d:DataSetMetadata/m:Collections/m:CollectionMetadata/m:WellSample/s:BioSamples/s:BioSample/s:DNABarcodes/s:DNABarcode", NS).set("Name", "wrong_pair")
        tree.write(path, encoding="utf-8", xml_declaration=True)
        result = subprocess.run([sys.executable, str(SCRIPT), "--validate", str(self.output)],
                                text=True, capture_output=True)
        self.assertNotEqual(result.returncode, 0, result.stdout + result.stderr)


if __name__ == "__main__":
    unittest.main()
