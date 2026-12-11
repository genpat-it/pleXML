import json
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

from plexml.module_builder import read_samples
from plexml.module_classes import DatasetError
from plexml.module_validate import validate_bundle


class ManifestValidationTests(unittest.TestCase):
    def test_build_checks_all_rows_before_reading_sample_xml(self) -> None:
        for row, field in [
            (None, "samples[1] must be an object"),
            ({}, "samples[1].xml is required"),
            ({"xml": False}, "samples[1].xml must be a nonempty string"),
            ({"xml": "b.xml", "sample_id": None}, "samples[1].sample_id"),
            ({"xml": "b.xml", "sample_id": ""}, "samples[1].sample_id"),
        ]:
            with self.subTest(row=row), TemporaryDirectory() as directory:
                path = Path(directory) / "samples.json"
                path.write_text(json.dumps({"samples": [{"xml": "missing.xml"}, row]}))
                with self.assertRaises(DatasetError) as raised:
                    read_samples(samples_json=path)
                self.assertIn(f"{path}: $.{field}", str(raised.exception))

    def test_validate_checks_manifest_before_reading_parent_xml(self) -> None:
        parent = dict(xml="missing.xml", uuid="00000000-0000-4000-8000-000000000001",
                      num_records=1, total_length=10)
        child = dict(parent, uuid="00000000-0000-4000-8000-000000000002",
                     sample_id="A", barcode_names=[])
        manifest = dict(parent=parent, samples=[child], source_uuid=parent["uuid"])
        for data, field in [
            (None, "$ must be an object"),
            ({}, "$.parent is required"),
            (dict(manifest, parent=dict(parent, xml=None)), "$.parent.xml"),
            (dict(manifest, parent=dict(parent, num_records=True)), "$.parent.num_records"),
            (dict(manifest, samples=[]), "$.samples"),
            (dict(manifest, samples=[child, {}]), "$.samples[1].xml is required"),
            (dict(manifest, samples=[dict(child, total_length=1.0)]), "$.samples[0].total_length"),
            (dict(manifest, samples=[dict(child, num_records=-1)]), "$.samples[0].num_records"),
            (dict(manifest, samples=[dict(child, barcode_names="")]), "$.samples[0].barcode_names"),
            (dict(manifest, samples=[dict(child, barcode_names=["ok", 1])]), "$.samples[0].barcode_names[1]"),
            (dict(manifest, samples=[dict(child, uuid="bad")]), "$.samples[0].uuid"),
            (dict(manifest, samples=[child, child]), "$.samples[1].uuid"),
        ]:
            with self.subTest(field=field), TemporaryDirectory() as directory:
                path = Path(directory) / "manifest.json"
                path.write_text(json.dumps(data))
                with self.assertRaises(DatasetError) as raised:
                    validate_bundle(directory)
                self.assertIn(f"{path}: {field}", str(raised.exception))
