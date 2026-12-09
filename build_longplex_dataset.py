#!/usr/bin/env python3
"""Build linked PacBio datasets from LongPlex per-sample XMLs (Python 3.9+).

Creates a new combined parent and enriched child copies. Counts and BAM/index
membership come from the sample XMLs; collection metadata comes from a native
source XML. Does not read, copy, demultiplex, or alter the BAMs. Uses only the
Python standard library. See README.md for standalone and Nextflow examples.
"""

from __future__ import annotations

import argparse
import copy
import csv
import hashlib
import json
import os
import re
import shutil
import sys
import tempfile
import uuid
import xml.etree.ElementTree as ET
from dataclasses import dataclass, field
from datetime import datetime, timezone
from pathlib import Path
from urllib.parse import unquote, urlsplit

VERSION = "1.0.0"
NS = {
    "pbds": "http://pacificbiosciences.com/PacBioDatasets.xsd",
    "pbbase": "http://pacificbiosciences.com/PacBioBaseDataModel.xsd",
    "pbmeta": "http://pacificbiosciences.com/PacBioCollectionMetadata.xsd",
    "pbsample": "http://pacificbiosciences.com/PacBioSampleInfo.xsd",
    "xsi": "http://www.w3.org/2001/XMLSchema-instance",
}
for _prefix, _uri in NS.items():
    ET.register_namespace(_prefix, _uri)

DATASET_TYPE = "PacBio.DataSet.ConsensusReadSet"
BAM_TYPE = "PacBio.ConsensusReadFile.ConsensusReadBamFile"
PBI_TYPE = "PacBio.Index.PacBioIndex"
SUFFIX = ".consensusreadset.xml"


class DatasetError(ValueError):
    """An input or generated dataset violates the builder's requirements."""


def q(prefix, name):
    return "{" + NS[prefix] + "}" + name


def read_xml(path):
    try:
        root = ET.parse(path).getroot()
    except (OSError, ET.ParseError) as exc:
        raise DatasetError(f"Cannot read XML {path}: {exc}") from exc
    if root.tag != q("pbds", "ConsensusReadSet") or root.get("MetaType") != DATASET_TYPE:
        raise DatasetError(f"{path}: expected a PacBio ConsensusReadSet")
    return root


def valid_uuid(value, label):
    try:
        parsed = uuid.UUID(value or "")
    except (ValueError, AttributeError) as exc:
        raise DatasetError(f"{label}: missing or invalid UUID") from exc
    if str(parsed) != value.lower():
        raise DatasetError(f"{label}: UUID must use the standard hyphenated form")
    return value


def counts(root, label):
    metadata = root.find(q("pbds", "DataSetMetadata"))
    if metadata is None:
        raise DatasetError(f"{label}: missing DataSetMetadata")
    values = {}
    for name in ("NumRecords", "TotalLength"):
        nodes = [node for node in metadata if node.tag in (q("pbds", name), q("pbbase", name))]
        if len(nodes) != 1 or not re.fullmatch(r"\d+", (nodes[0].text or "").strip()):
            raise DatasetError(
                f"{label}: {name} must be a non-negative integer. Regenerate the per-sample "
                "XML with the corrected LongPlex generator; counts are never guessed."
            )
        values[name] = int(nodes[0].text.strip())
    if (values["NumRecords"] == 0) != (values["TotalLength"] == 0):
        raise DatasetError(f"{label}: zero reads and zero bases must agree")
    return values["NumRecords"], values["TotalLength"]


def absolute_resource(value, base_dir):
    if not value:
        raise DatasetError("A resource is missing ResourceId")
    uri = urlsplit(value)
    if uri.scheme and uri.scheme != "file":
        return value  # Preserve S3 and other URIs without claiming local accessibility.
    if uri.scheme == "file":
        if uri.netloc not in ("", "localhost"):
            return value
        value = unquote(uri.path)
    path = Path(value)
    return str((path if path.is_absolute() else base_dir / path).resolve())


def normalize_resources(element, base_dir):
    result = copy.deepcopy(element)
    for node in result.iter():
        if "ResourceId" in node.attrib:
            node.set("ResourceId", absolute_resource(node.get("ResourceId"), base_dir))
    return result


def remove_child_dataset_refs(resource):
    for container in list(resource.iter(q("pbbase", "ExternalResources"))):
        for node in list(container):
            if node.get("MetaType") == DATASET_TYPE:
                container.remove(node)


def main_bams(root, label):
    container = root.find(q("pbbase", "ExternalResources"))
    resources = list(container) if container is not None else []
    if not resources:
        raise DatasetError(f"{label}: no main BAM resources")
    for resource in resources:
        if resource.tag != q("pbbase", "ExternalResource") or resource.get("MetaType") != BAM_TYPE:
            raise DatasetError(f"{label}: main resources must be consensus-read BAMs")
        if not resource.get("ResourceId"):
            raise DatasetError(f"{label}: a main BAM lacks ResourceId")
        indexes = resource.find(q("pbbase", "FileIndices"))
        if indexes is None or not any(index.get("MetaType") == PBI_TYPE for index in indexes):
            raise DatasetError(f"{label}: BAM {resource.get('ResourceId')} has no PBI reference")
        if any(not index.get("ResourceId") for index in indexes):
            raise DatasetError(f"{label}: a BAM index is missing its ResourceId")
    return resources


@dataclass
class Sample:
    sample_id: str
    xml_path: Path
    input_uuid: str
    num_records: int
    total_length: int
    bams: list
    supplemental: ET.Element | None
    output_filename: str
    dataset_uuid: str = field(default_factory=lambda: str(uuid.uuid4()))
    barcodes: list = field(default_factory=list)


def read_samples(sample_xmls=None, samples_json=None):
    if samples_json:
        manifest_path = Path(samples_json).resolve()
        try:
            manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError) as exc:
            raise DatasetError(f"Cannot read sample manifest {manifest_path}: {exc}") from exc
        rows = manifest.get("samples") if isinstance(manifest, dict) else None
        if not isinstance(rows, list):
            raise DatasetError("The sample JSON must contain a 'samples' list")
        base_dir = manifest_path.parent
    else:
        rows = [{"xml": str(path)} for path in (sample_xmls or [])]
        base_dir = Path.cwd()
    if not rows:
        raise DatasetError("No sample XMLs supplied")

    samples, ids, filenames, bam_owners = [], set(), set(), {}
    for row in rows:
        if not isinstance(row, dict) or not isinstance(row.get("xml"), str):
            raise DatasetError("Every sample entry must contain an 'xml' filename")
        xml_path = (base_dir / row["xml"]).resolve()
        root = read_xml(xml_path)
        for filters in root.iter(q("pbds", "Filters")):
            if len(filters):
                raise DatasetError(f"{xml_path}: filtered inputs are not supported; use unfiltered LongPlex sample XMLs")
        input_uuid = valid_uuid(root.get("UniqueId"), str(xml_path))
        sample_id = row.get("sample_id") or root.get("Name") or xml_path.name.removesuffix(SUFFIX)
        if not isinstance(sample_id, str) or not sample_id.strip() or any(ord(char) < 32 for char in sample_id):
            raise DatasetError(f"{xml_path}: sample_id must be a nonempty name without control characters")
        if sample_id in ids:
            raise DatasetError(f"Duplicate sample_id: {sample_id}")
        output_filename = xml_path.name
        if not output_filename.endswith(SUFFIX):
            output_filename = xml_path.stem + SUFFIX
        if output_filename in filenames:
            raise DatasetError(f"Duplicate child output filename: {output_filename}")
        num_records, total_length = counts(root, str(xml_path))
        bams = []
        for raw in main_bams(root, str(xml_path)):
            resource = normalize_resources(raw, xml_path.parent)
            remove_child_dataset_refs(resource)
            bam = resource.get("ResourceId")
            if bam in bam_owners:
                raise DatasetError(f"Duplicate BAM membership: {bam} in {bam_owners[bam]} and {sample_id}")
            bam_owners[bam] = sample_id
            bams.append(resource)
        supplemental = root.find(q("pbbase", "SupplementalResources"))
        if supplemental is not None:
            supplemental = normalize_resources(supplemental, xml_path.parent)
        samples.append(Sample(sample_id, xml_path, input_uuid, num_records, total_length,
                              bams, supplemental, output_filename))
        ids.add(sample_id)
        filenames.add(output_filename)
    return sorted(samples, key=lambda sample: sample.sample_id)


def assign_barcodes(samples, barcode_map):
    if not barcode_map:
        return
    by_id = {sample.sample_id: sample for sample in samples}
    owners = {}
    try:
        with Path(barcode_map).open(newline="", encoding="utf-8-sig") as handle:
            reader = csv.DictReader(handle)
            if not {"sample_id", "barcode_name"}.issubset(reader.fieldnames or []):
                raise DatasetError("Barcode CSV requires columns sample_id,barcode_name")
            for number, row in enumerate(reader, 2):
                sample_id, name = (row.get("sample_id") or "").strip(), (row.get("barcode_name") or "").strip()
                if sample_id not in by_id or not name:
                    raise DatasetError(f"Barcode CSV line {number}: unknown sample or empty barcode_name")
                if name in owners:
                    raise DatasetError(f"Barcode {name!r} is assigned more than once ({owners[name]}, {sample_id})")
                owners[name] = sample_id
                by_id[sample_id].barcodes.append(name)
    except OSError as exc:
        raise DatasetError(f"Cannot read barcode map: {exc}") from exc
    missing = [sample.sample_id for sample in samples if not sample.barcodes]
    if missing:
        raise DatasetError("Barcode map must cover all samples when supplied; missing: " + ", ".join(missing))


def biosamples(samples):
    result = ET.Element(q("pbsample", "BioSamples"))
    for sample in samples:
        bio = ET.SubElement(result, q("pbsample", "BioSample"), Name=sample.sample_id)
        if sample.barcodes:
            barcodes = ET.SubElement(bio, q("pbsample", "DNABarcodes"))
            for name in sorted(sample.barcodes):
                ET.SubElement(barcodes, q("pbsample", "DNABarcode"),
                              Name=name, UniqueId=sample.dataset_uuid)
    return result


def scoped_collections(source_collections, samples):
    collections = copy.deepcopy(source_collections)
    collection = collections.find(q("pbmeta", "CollectionMetadata"))
    well = collection.find(q("pbmeta", "WellSample"))
    old = well.find(q("pbsample", "BioSamples"))
    if old is not None:
        position = list(well).index(old)
        well.remove(old)
        well.insert(position, biosamples(samples))
    else:
        well.append(biosamples(samples))
    return collections


def metadata(samples, source_collections, parent_uuid, parent_name, stamp):
    result = ET.Element(q("pbds", "DataSetMetadata"))
    ET.SubElement(result, q("pbds", "TotalLength")).text = str(sum(s.total_length for s in samples))
    ET.SubElement(result, q("pbds", "NumRecords")).text = str(sum(s.num_records for s in samples))
    provenance = ET.SubElement(result, q("pbds", "Provenance"), CreatedBy="User")
    ET.SubElement(provenance, q("pbds", "ParentTool"), Name="build_longplex_dataset.py", Version=VERSION)
    ET.SubElement(provenance, q("pbds", "ParentDataSet"),
                  MetaType=DATASET_TYPE, UniqueId=parent_uuid, Name=parent_name,
                  TimeStampedName="pacbio_dataset_consensusreadset-" + stamp)
    result.append(biosamples(samples))
    result.append(scoped_collections(source_collections, samples))
    return result


def dataset_root(name, dataset_uuid, created, stamp, version):
    return ET.Element(q("pbds", "ConsensusReadSet"), {
        "UniqueId": dataset_uuid, "MetaType": DATASET_TYPE, "Name": name,
        "Tags": "ccs,barcoded", "CreatedAt": created, "Version": version,
        "TimeStampedName": "pacbio_dataset_consensusreadset-" + stamp,
        q("xsi", "schemaLocation"): NS["pbds"],
    })


def write_xml(root, path):
    ET.indent(root, space="  ")
    ET.ElementTree(root).write(path, encoding="UTF-8", xml_declaration=True)


def require_local_resources(root, label):
    for node in root.iter():
        value = node.get("ResourceId")
        if not value or node.get("MetaType") == DATASET_TYPE:
            continue
        if urlsplit(value).scheme:
            raise DatasetError(f"{label}: --check-files cannot verify a remote resource: {value}")
        if not Path(value).is_file():
            raise DatasetError(f"{label}: missing resource file: {value}")


def validate_bundle(directory, check_files=False):
    """Check written XML membership, counts, sample scopes and UUID links."""
    directory = Path(directory).resolve()
    try:
        manifest = json.loads((directory / "manifest.json").read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise DatasetError(f"Cannot read bundle manifest: {exc}") from exc

    def bundle_path(value):
        path = (directory / value).resolve()
        if not path.is_relative_to(directory):
            raise DatasetError(f"Bundle reference escapes its directory: {value}")
        return path

    parent = read_xml(bundle_path(manifest["parent"]["xml"]))
    parent_uuid = valid_uuid(parent.get("UniqueId"), "Combined dataset")
    if parent_uuid != manifest["parent"]["uuid"]:
        raise DatasetError("Combined UUID differs from manifest")
    source_ref = parent.find("pbds:DataSetMetadata/pbds:Provenance/pbds:ParentDataSet", NS)
    if source_ref is None or source_ref.get("UniqueId") != manifest["source_uuid"]:
        raise DatasetError("Combined source provenance differs from manifest")

    def check_sample_scopes(root, expected_entries):
        expected = [(entry["sample_id"], sorted((name, entry["uuid"]) for name in entry["barcode_names"]))
                    for entry in expected_entries]
        for xpath in ("pbds:DataSetMetadata/pbsample:BioSamples",
                      "pbds:DataSetMetadata/pbmeta:Collections/pbmeta:CollectionMetadata/pbmeta:WellSample/pbsample:BioSamples"):
            actual = []
            for bio in root.findall(xpath + "/pbsample:BioSample", NS):
                barcodes = bio.findall("pbsample:DNABarcodes/pbsample:DNABarcode", NS)
                actual.append((bio.get("Name"), sorted((b.get("Name", ""), b.get("UniqueId", "")) for b in barcodes)))
            if actual != expected:
                raise DatasetError("Biological sample/barcode scope differs from manifest or child identities")

    parent_bams = main_bams(parent, "Combined dataset")
    seen_bams, links, totals = set(), {}, [0, 0]
    for entry in manifest["samples"]:
        child = read_xml(bundle_path(entry["xml"]))
        child_uuid = valid_uuid(child.get("UniqueId"), entry["sample_id"])
        if child_uuid != entry["uuid"] or child_uuid == parent_uuid:
            raise DatasetError("Incorrect child UUID")
        parent_ref = child.find("pbds:DataSetMetadata/pbds:Provenance/pbds:ParentDataSet", NS)
        if parent_ref is None or parent_ref.get("UniqueId") != parent_uuid:
            raise DatasetError(f"{entry['sample_id']}: incorrect parent reference")
        child_counts = counts(child, entry["sample_id"])
        if child_counts != (entry["num_records"], entry["total_length"]):
            raise DatasetError(f"{entry['sample_id']}: counts differ from manifest")
        for i, count in enumerate(child_counts):
            totals[i] += count
        check_sample_scopes(child, [entry])
        for bam in main_bams(child, entry["sample_id"]):
            resource_id = bam.get("ResourceId")
            if resource_id in seen_bams:
                raise DatasetError(f"Duplicate BAM membership: {resource_id}")
            seen_bams.add(resource_id)
            links[resource_id] = (child_uuid, entry["xml"])
            if any(node.get("MetaType") == DATASET_TYPE for node in bam.iter(q("pbbase", "ExternalResource"))):
                raise DatasetError(f"{entry['sample_id']}: child BAM contains a nested dataset reference")
        if check_files:
            require_local_resources(child, entry["sample_id"])
    if len({s["uuid"] for s in manifest["samples"]}) != len(manifest["samples"]):
        raise DatasetError("Duplicate child UUIDs")
    if counts(parent, "Combined dataset") != tuple(totals):
        raise DatasetError("Combined counts do not equal the sum of child counts")
    if tuple(totals) != (manifest["parent"]["num_records"], manifest["parent"]["total_length"]):
        raise DatasetError("Combined counts differ from manifest")
    if len(parent_bams) != len(seen_bams) or {b.get("ResourceId") for b in parent_bams} != seen_bams:
        raise DatasetError("Combined BAM membership differs from child membership")
    for bam in parent_bams:
        children = [node for node in bam.findall("pbbase:ExternalResources/pbbase:ExternalResource", NS)
                    if node.get("MetaType") == DATASET_TYPE]
        expected_uuid, expected_path = links[bam.get("ResourceId")]
        if len(children) != 1 or children[0].get("UniqueId") != expected_uuid or children[0].get("ResourceId") != expected_path:
            raise DatasetError("Combined BAM-to-child reference is inconsistent")
        bundle_path(children[0].get("ResourceId"))
    check_sample_scopes(parent, manifest["samples"])
    return manifest


def build_dataset(source_xml, pool_id, output_dir, sample_xmls=None, samples_json=None,
                  name=None, barcode_map=None, check_files=False):
    """Build a complete bundle atomically and return its machine-readable manifest."""
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", pool_id):
        raise DatasetError("pool_id must be a safe filename component starting with a letter or digit")
    destination = Path(output_dir).resolve()
    if destination.exists() and (not destination.is_dir() or any(destination.iterdir())):
        raise DatasetError(f"Output directory is not empty: {destination}. Choose a new directory.")
    if bool(sample_xmls) == bool(samples_json):
        raise DatasetError("Supply exactly one of sample_xmls or samples_json")
    source_path = Path(source_xml).resolve()
    source = read_xml(source_path)
    source_uuid = valid_uuid(source.get("UniqueId"), "Source dataset")
    collections = source.find("pbds:DataSetMetadata/pbmeta:Collections", NS)
    if collections is None or len(collections.findall(q("pbmeta", "CollectionMetadata"))) != 1:
        raise DatasetError("The source XML must describe exactly one collection; supply the native XML for this pool")
    if collections.find("pbmeta:CollectionMetadata/pbmeta:WellSample", NS) is None:
        raise DatasetError("The source collection has no WellSample metadata")
    samples = read_samples(sample_xmls, samples_json)
    assign_barcodes(samples, barcode_map)
    parent_uuid = str(uuid.uuid4())
    parent_name = name if name is not None else f"{pool_id} (combined)"
    if not parent_name.strip():
        raise DatasetError("The combined dataset name cannot be empty")
    now = datetime.now(timezone.utc)
    created, stamp = now.isoformat(timespec="milliseconds").replace("+00:00", "Z"), now.strftime("%y%m%d_%H%M%S%f")[:-3]
    version = source.get("Version", "3.0.1")
    parent_filename = pool_id + ".combined" + SUFFIX
    parent = dataset_root(parent_name, parent_uuid, created, stamp, version)
    parent_resources = ET.SubElement(parent, q("pbbase", "ExternalResources"))
    children = []
    manifest = {
        "format_version": 1, "generator": "build_longplex_dataset.py", "generator_version": VERSION,
        "pool_id": pool_id, "created_at": created,
        "source_xml": str(source_path), "source_uuid": source_uuid,
        "source_sha256": hashlib.sha256(source_path.read_bytes()).hexdigest(),
        "parent": {"xml": parent_filename, "uuid": parent_uuid, "name": parent_name,
                   "num_records": sum(s.num_records for s in samples),
                   "total_length": sum(s.total_length for s in samples)},
        "samples": [],
    }
    for sample in samples:
        child_path = "per_sample/" + sample.output_filename
        child = dataset_root(sample.sample_id, sample.dataset_uuid, created, stamp, version)
        child_resources = ET.SubElement(child, q("pbbase", "ExternalResources"))
        for resource in sample.bams:
            child_resources.append(copy.deepcopy(resource))
            parent_resource = copy.deepcopy(resource)
            nested = parent_resource.find(q("pbbase", "ExternalResources"))
            if nested is None:
                nested = ET.SubElement(parent_resource, q("pbbase", "ExternalResources"))
            reference = ET.SubElement(nested, q("pbbase", "ExternalResource"), {
                "MetaType": DATASET_TYPE, "UniqueId": sample.dataset_uuid,
                "ResourceId": child_path, "Version": version, "CreatedAt": created,
                "TimeStampedName": child.get("TimeStampedName"),
            })
            ET.SubElement(reference, q("pbbase", "FileIndices"))
            parent_resources.append(parent_resource)
        if sample.supplemental is not None:
            child.append(copy.deepcopy(sample.supplemental))
        child.append(metadata([sample], collections, parent_uuid, parent_name, stamp))
        children.append((child_path, child))
        manifest["samples"].append({
            "sample_id": sample.sample_id, "xml": child_path, "uuid": sample.dataset_uuid,
            "input_xml": str(sample.xml_path), "input_uuid": sample.input_uuid,
            "num_records": sample.num_records, "total_length": sample.total_length,
            "bams": [resource.get("ResourceId") for resource in sample.bams],
            "barcode_names": sample.barcodes,
        })
    parent.append(metadata(samples, collections, source_uuid, source.get("Name", pool_id), stamp))

    destination.parent.mkdir(parents=True, exist_ok=True)
    staging = Path(tempfile.mkdtemp(prefix="." + destination.name + ".tmp-", dir=destination.parent))
    try:
        (staging / "per_sample").mkdir()
        for relative_path, child in children:
            write_xml(child, staging / relative_path)
        write_xml(parent, staging / parent_filename)
        (staging / "manifest.json").write_text(json.dumps(manifest, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
        validate_bundle(staging, check_files)
        if destination.exists():
            destination.rmdir()  # Only an empty directory may be replaced.
        os.replace(staging, destination)
    finally:
        if staging.exists():
            shutil.rmtree(staging)
    return manifest


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--version", action="version", version=VERSION)
    parser.add_argument("--source-xml", type=Path, help="Native per-pool XML supplying original collection metadata")
    parser.add_argument("--pool-id", help="Pool identifier, e.g. bc2010")
    inputs = parser.add_mutually_exclusive_group()
    inputs.add_argument("--sample-xmls", type=Path, nargs="+", help="LongPlex per-sample XML files")
    inputs.add_argument("--samples-json", type=Path, help='JSON containing {"samples": [{"sample_id": "...", "xml": "..."}]}')
    parser.add_argument("--output-dir", type=Path, help="New or empty destination directory")
    parser.add_argument("--name", help="Combined dataset display name (default: <pool-id> (combined))")
    parser.add_argument("--barcode-map", type=Path, help="Optional complete CSV sample_id,barcode_name; only genuine secondary barcodes")
    parser.add_argument("--check-files", action="store_true", help="Also require local BAM/index/supplemental files to exist")
    parser.add_argument("--validate", type=Path, metavar="BUNDLE", help="Validate an existing output bundle without changing it")
    args = parser.parse_args(argv)
    try:
        if args.validate:
            if args.source_xml or args.pool_id or args.sample_xmls or args.samples_json or args.output_dir or args.name or args.barcode_map:
                parser.error("--validate is used alone, optionally with --check-files")
            result = validate_bundle(args.validate, args.check_files)
            print(f"Validated {len(result['samples'])} samples and parent/child links: {args.validate}")
        else:
            if not args.source_xml or not args.pool_id or not args.output_dir or not (args.sample_xmls or args.samples_json):
                parser.error("Building requires --source-xml, --pool-id, --output-dir and a sample input option")
            result = build_dataset(args.source_xml, args.pool_id, args.output_dir,
                                   args.sample_xmls, args.samples_json, args.name, args.barcode_map, args.check_files)
            print(f"Built {len(result['samples'])} samples; {result['parent']['num_records']:,} reads; "
                  f"{result['parent']['total_length']:,} bases")
            print(f"Parent XML: {args.output_dir.resolve() / result['parent']['xml']}")
            if not args.barcode_map:
                print("Biological sample names included; no secondary barcode assignments were invented.")
    except (DatasetError, OSError, KeyError, TypeError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
