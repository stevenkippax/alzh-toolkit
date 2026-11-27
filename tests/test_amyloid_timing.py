import json
import tempfile
import unittest
from pathlib import Path

from alzh import amyloid_timing, amyloid_timing_page, evidence


class AmyloidTimingTest(unittest.TestCase):
    def test_replay_matches_locked_prediction(self):
        fit, score, files = amyloid_timing.bundle()
        self.assertEqual(fit["holdout"], "NCT03367403")
        (holdout,) = (r for r in fit["features"] if r["role"] == "holdout")
        self.assertIsNone(holdout["development_cdr_benefit"])
        self.assertEqual(score["holdout"]["benefit_points"], 0.36)
        self.assertAlmostEqual(score["models"]["final_pet"]["prediction"], 0.400311902)
        self.assertAlmostEqual(
            score["models"]["final_plus_timing"]["prediction"], 0.511339077
        )
        self.assertFalse(score["comparison"]["final_plus_timing"]["passes"])
        self.assertEqual(score["figure_sensitivity"]["scenarios"], 16)
        self.assertEqual(json.loads(files["heldout-score.json"]), score)
        self.assertIn("inputs/pet.tsv", files)

    def test_cli_rejects_changed_prediction(self):
        with tempfile.TemporaryDirectory() as directory:
            out = Path(directory)
            evidence.main(["amyloid-timing", "fit", "--out", directory])
            evidence.main(["amyloid-timing", "score", "--out", directory])
            self.assertTrue((out / "heldout-score.json").is_file())
            (out / "predictions-before-clinical-scoring.json").write_text("{}")
            with self.assertRaisesRegex(SystemExit, "Predictions differ"):
                evidence.main(["amyloid-timing", "score", "--out", directory])

    def test_web_downloads_use_replay(self):
        page, assets = amyloid_timing_page.render()
        self.assertIn("Final PET reduction plus timing", page)
        self.assertIn("../interventions/#NCT03887455", page)
        self.assertIn("models.tsv", assets)
        self.assertIn("0.511", page)


if __name__ == "__main__":
    unittest.main()
