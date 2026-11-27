import unittest

from alzh.mpra_benchmark import assay_labels, compare


class ReporterBenchmark(unittest.TestCase):
    def test_denominator_excludes_unmeasured_and_qc_failures(self):
        def row(i, fdr, active="active"):
            return {
                "rsID": f"rs{i}",
                "chr": "chr1",
                "bp": str(i),
                "effect_allele": "A",
                "non_effect_allele": "G",
                "fdr": str(fdr),
                "CRS": active,
            }

        labels, omitted = assay_labels(
            [
                row(1, 0.04),
                row(2, 0.05),
                row(3, 0.001, "remove"),
                row(4, 0.001) | {"rsID": "NA"},
            ]
        )
        nominated = {("rs9", "1", 9, "AG"), ("rs1", "1", 1, "AG")}
        rates = compare(labels, nominated)
        self.assertEqual(
            (rates["assayed_nominees"], rates["positive_nominees"]), (1, 1)
        )
        self.assertEqual((rates["assayed_others"], rates["positive_others"]), (1, 0))
        self.assertIsNone(rates["rate_ratio"])
        self.assertEqual(
            omitted, {"not_marked_active": 1, "unidentified_or_non_snv": 1}
        )
        with self.assertRaises(ValueError):
            assay_labels([row(1, 0.04), row(1, 0.02)])

    def test_cell_specific_rates_and_chromosome_removal(self):
        labels = {
            ("rs1", "1", 1, "AG"): True,
            ("rs2", "1", 2, "AG"): False,
            ("rs3", "2", 3, "AG"): True,
            ("rs4", "2", 4, "AG"): True,
        }
        r = compare(labels, {("rs1", "1", 1, "AG"), ("rs3", "2", 3, "AG")})
        self.assertEqual(r["rate_ratio"], 2)
        self.assertEqual(r["leave_one_chromosome_out_rate_ratio"], [1, 1])
