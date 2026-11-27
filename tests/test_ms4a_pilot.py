import math
import os
from pathlib import Path
import tempfile
import unittest

from alzh import ms4a_pilot as pilot


def row(ea="A", other="G", beta="0.4", eaf="0.36", position="60254475"):
    return dict(zip(pilot.FIELDS, ("11", position, ea, other, beta, "0.02", eaf)))


class MS4APilotTests(unittest.TestCase):
    def test_public_replay_agrees_with_existing_result_and_retains_scope(self):
        result = pilot.discovery()
        self.assertEqual(result["status"], "discovery_replay")
        self.assertEqual(result["decision"], "hold_for_independent_regional_data")
        self.assertEqual(
            [r["rows"] for r in result["provenance"]["inputs"]], [3650, 1370]
        )
        self.assertEqual(result["analyses"][0]["n_shared"], 1300)
        self.assertAlmostEqual(result["analyses"][0]["h4"], 0.98047396, places=6)

    def test_signed_alleles_palindromes_and_frequency_mismatch(self):
        ad = [
            row(beta="-0.4"),
            row(position="60254500"),
            row("A", "T", position="60254600"),
        ]
        csf = [row("G", "A", "-0.3", "0.64"), row(eaf="0.08", position="60254500")]
        aligned, metrics = pilot.align(ad, csf)
        self.assertEqual(len(aligned), 1)
        self.assertEqual(aligned[0], (pilot.ANCHOR, -0.4, 0.02, 0.36, 0.3, 0.02, 0.36))
        self.assertEqual(metrics["discordant_frequency_pairs"], 1)
        self.assertEqual(metrics["excluded_disease"]["non_snv_or_palindromic"], 1)
        self.assertEqual(pilot.harmonize([row(), row()])[0], {})

    def test_missing_ld_and_unknown_overlap_cannot_trigger_an_experiment(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            config = pilot.demo_inputs(root, "shared")
            config["mode"] = "external"
            config["overlap"]["csf_vs_disease"] = "unknown"
            config["csf"].pop("ld")
            config["disease"].pop("ld")
            output = pilot.run(config, root)
        self.assertIsNone(output["multi_signal"])
        self.assertEqual(output["alignment"]["n_aligned"], 120)
        self.assertEqual(output["decision"]["action"], "hold")
        self.assertTrue(any("independence" in r for r in output["decision"]["reasons"]))
        self.assertTrue(any("LD" in r for r in output["decision"]["reasons"]))
        self.assertTrue(
            all(math.isfinite(row["h4"]) for row in output["single_signal_screen"])
        )

    @unittest.skipUnless(
        os.environ.get("ALZH_TEST_R_LD"), "Requires R with coloc, susieR and jsonlite"
    )
    def test_full_signed_ld_controls(self):
        expected = {
            "shared": "prioritize_ms4a_vs_direct_agonism",
            "distinct": "deprioritize_shared_signal",
        }
        for scenario, decision in expected.items():
            with (
                self.subTest(scenario=scenario),
                tempfile.TemporaryDirectory() as directory,
            ):
                root = Path(directory)
                result = pilot.run(pilot.demo_inputs(root, scenario), root)
                self.assertTrue(
                    result["multi_signal"]["fits_converged"], result["multi_signal"]
                )
                self.assertGreaterEqual(result["multi_signal"]["disease_sets"], 2)
                self.assertGreaterEqual(result["multi_signal"]["csf_sets"], 2)
                self.assertEqual(result["decision"]["action"], "validation_control")
                self.assertEqual(
                    result["decision"]["control_decision"]["action"], decision
                )


if __name__ == "__main__":
    unittest.main()
