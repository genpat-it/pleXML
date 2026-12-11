from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from plexml.module_classes import Sample
from plexml.module_builder import assign_barcodes


class BarcodeMapTests(unittest.TestCase):
    def test_csv_and_tsv_assign_the_same_barcodes(self) -> None:
        """Read both delimiters from the header and preserve commas in barcode names."""
        with TemporaryDirectory() as directory:
            path = Path(directory) / "barcode-map"
            for delimiter in (",", "\t"):
                with self.subTest(delimiter=delimiter):
                    path.write_text(
                        f"barcode_name{delimiter}sample_id\n"
                        f'"barcode,one"{delimiter}A01\n'
                        f"barcode-two{delimiter}A01\n",
                        encoding="utf-8-sig",
                    )
                    sample = Sample("A01", Path("sample.xml"), "", 0, 0, [], None, "A01.xml")
                    assign_barcodes([sample], path)
                    self.assertEqual(sample.barcodes, ["barcode,one", "barcode-two"])
