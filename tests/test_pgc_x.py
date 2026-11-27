import gzip
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
import zipfile

from alzh.pgc_x import region_rows


class PgcResearch(unittest.TestCase):
    def test_coordinates_and_effect_alleles_are_preserved(self):
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp) / "x.zip"
            table = ("variant_id\tchromosome\tbase_pair_location\teffect_allele\tbeta\tp_value\n"
                     "rs1\t23\t10\tG\t-0.04\t0.02\n"
                     "rs2\t23\t12\tA\t0.10\t1e-9\n")
            with zipfile.ZipFile(path, "w") as z:
                z.writestr("x_chromosome/combined/xchr_twent_combined_all_neff0.6_nsumstats1.txt.gz",
                           gzip.compress(table.encode()))
            with patch("alzh.pgc_x._archive", return_value=path):
                result = region_rows("chrX:10-12", offset=1, limit=1)
                self.assertEqual((result["assembly"], result["total"]), ("GRCh37", 2))
                self.assertEqual(result["source"]["licence"], "CC BY-NC-SA 4.0")
                self.assertEqual((result["rows"][0]["effect_allele"], result["rows"][0]["beta"]), ("A", "0.10"))
                self.assertEqual(region_rows("X:13-14")["rows"], [])

    def test_invalid_region_never_downloads(self):
        for text in ("X:0-10", "X:12-11", "19:10-12", "X:1-200000000", "10"):
            with self.assertRaises(ValueError):
                region_rows(text)
