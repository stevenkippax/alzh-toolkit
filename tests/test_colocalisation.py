import math
import unittest

from alzh.colocalisation import coloc, log_abf, posterior


class Colocalisation(unittest.TestCase):
    def test_pinned_coloc_R_reference(self):
        # R's coloc::approx.bf.estimates and combine.abf at commit 27776b1.
        first = [log_abf(b, 0.04, 0.2) for b in (-0.09, 0.18, 0.01, 0.035)]
        second = [log_abf(b, 0.07, 0.15) for b in (0.12, -0.20, 0.05, 0.021)]
        actual, _ = posterior(first, second, 1e-4, 1e-4, 1e-5)
        expected = [
            0.5767634541362239,
            0.1914144506860902,
            0.0008332820582883341,
            0.00004560383319711805,
            0.2309432092862004,
        ]
        for a, b in zip(actual, expected):
            self.assertAlmostEqual(a, b, places=12)

    def test_extreme_single_peak_keeps_off_diagonal_mass(self):
        p, _ = posterior([1000, 999], [1000, -50], 1e-4, 1e-4, 1e-5)
        self.assertTrue(all(math.isfinite(x) for x in p))
        self.assertGreater(p[3], 0)
        self.assertAlmostEqual(sum(p), 1)

    def test_incomplete_coverage_and_ambiguous_snps(self):
        def row(pos, a, b, beta):
            return {
                "chromosome": "11",
                "base_pair_location": pos,
                "effect_allele": a,
                "other_allele": b,
                "beta": beta,
                "standard_error": 0.04,
                "rsid": f"rs{pos}",
            }

        a = [
            row(10, "A", "G", 0.2),
            row(11, "A", "C", 0.1),
            row(12, "A", "T", 0.4),
            row(13, "C", "T", 0.12),
        ]
        b = [
            row(10, "G", "A", -0.12),
            row(11, "C", "A", -0.05),
            row(12, "T", "A", 0.12),
            row(14, "T", "C", 0.3),
        ]

        def data(rows):
            return {"region": "11:1-15", "assembly": "GRCh38", "rows": rows}

        c = coloc(data(a), data(b), sd1=0.2, sd2=0.15)
        self.assertEqual(
            (
                c["n_shared"],
                c["diagnostics"]["first_only"],
                c["diagnostics"]["second_only"],
            ),
            (2, 1, 1),
        )
        with self.assertRaises(ValueError):
            coloc(data(a), data(b) | {"assembly": "GRCh37"}, sd1=0.2, sd2=0.15)
        with self.assertRaises(ValueError):
            coloc(data(a), data(b[:-3]), sd1=0.2, sd2=0.15)


class AssayPanel(unittest.TestCase):
    def test_records_the_seven_primary_settings_and_both_distinct_probes(self):
        import contextlib
        import json
        import sqlite3
        import tempfile
        from pathlib import Path
        from unittest.mock import patch

        from alzh.sources import colocalisation as panel

        def study(source_id, url):
            acc = url.rsplit("/", 1)[-1]
            return {
                "accession_id": acc,
                "terms_of_license": "https://creativecommons.org/publicdomain/zero/1.0/",
                "full_summary_stats": "https://example.org/" + acc,
                "cohort": ["ADNI"],
                "disease_trait": acc,
            }

        def window(url, accession, region):
            return {
                "region": region,
                "assembly": "GRCh38",
                "fetches": [],
                "rows": [
                    {
                        "chromosome": "11",
                        "base_pair_location": panel.CENTER + i,
                        "effect_allele": "A",
                        "other_allele": "C",
                        "beta": 0.25 / (i + 1),
                        "standard_error": 0.05,
                        "rsid": f"rs{i + 1}",
                    }
                    for i in range(3)
                ],
            }

        with (
            tempfile.TemporaryDirectory() as tmp,
            patch("alzh.common.PARTS", Path(tmp)),
            patch.object(panel.Part, "get", side_effect=study),
            patch.object(panel, "fetch_window", side_effect=window),
        ):
            panel.run()
            with contextlib.closing(
                sqlite3.connect(Path(tmp) / "colocalisation.sqlite")
            ) as db:
                entries = [
                    (i, json.loads(r))
                    for i, r in db.execute(
                        "SELECT analysis_id,diagnostics FROM regional_colocalisation"
                    )
                ]
        self.assertEqual(
            sum(r["comparison_type"] == "primary_assay" for _, r in entries), 7
        )
        self.assertEqual(
            {
                r["protein_accession"]
                for _, r in entries
                if r["comparison_type"] == "alternate_aptamer_same_cohort"
            },
            {"GCST90421623", "GCST90422809"},
        )
