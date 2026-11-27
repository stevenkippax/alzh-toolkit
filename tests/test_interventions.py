import csv
import hashlib
import io
import tempfile
import unittest
from pathlib import Path

from alzh import intervention_page, interventions


class InterventionReleaseTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.release = interventions.report()
        cls.trials = {t["id"]: t for t in cls.release["trials"]}

    def endpoint(self, trial, key):
        return next(e for e in self.trials[trial]["endpoints"] if e["key"] == key)

    def test_fixed_trial_set_and_selected_groups(self):
        self.assertEqual(len(self.trials), 12)
        self.assertEqual(sum(len(t["arms"]) for t in self.trials.values()), 29)
        self.assertEqual(
            sorted(t["decision"] for t in self.trials.values()),
            ["met"] * 3 + ["missed"] * 8 + ["safety"],
        )
        graduate = self.trials["NCT03443973"]
        self.assertEqual(graduate["randomized_total"], 980)
        self.assertEqual(
            {a["id"]: a["flow_count"] for a in graduate["arms"]},
            {"gantenerumab": 498, "placebo": 477},
        )
        inv = self.trials["NCT04592874"]
        self.assertEqual(inv["randomized_total"], 381)
        efficacy = self.endpoint(inv["id"], "cdr-sb")
        self.assertEqual({m["visit"] for m in efficacy["measurements"]}, {"Week 96"})
        self.assertEqual(
            {c["arm"]: c["estimate"] for c in efficacy["contrasts"]},
            {"15mgkg": "-0.31", "40mgkg": "0.13", "60mgkg": "-0.17"},
        )

    def test_clarity_and_graduate_comparisons_have_separate_populations(self):
        for nct, cdr, pet, n, aria in (
            ("NCT03887455", "-0.45", "-59.12", 859, (113, 898)),
            ("NCT03444870", "-0.31", "-66.44", 499, (105, 497)),
            ("NCT03443973", "-0.19", "-56.46", 497, (128, 496)),
        ):
            with self.subTest(trial=nct):
                endpoint = self.endpoint(nct, "cdr-sb")
                (estimate,) = endpoint["contrasts"]
                self.assertEqual(estimate["estimate"], cdr)
                self.assertEqual(
                    self.endpoint(nct, "amyloid-pet")["contrasts"][0]["estimate"], pet
                )
                active = estimate["arm"]
                self.assertEqual(
                    next(
                        m["denominator"]
                        for m in endpoint["measurements"]
                        if m["arm"] == active
                    ),
                    n,
                )
                harm = next(
                    h
                    for h in self.trials[nct]["harms"]
                    if h["name"] == "ARIA-E (protocol MRI)" and h["arm"] == active
                )
                self.assertEqual((harm["affected"], harm["denominator"]), aria)
        clarity = self.endpoint("NCT03887455", "cdr-sb")
        self.assertEqual(clarity["source"]["kind"], "Primary publication")
        self.assertFalse(
            interventions._read("source-receipts.json")["records"]["NCT03887455"][
                "has_results"
            ]
        )

    def test_contrast_adjudication_and_interval_levels(self):
        engage = self.endpoint("NCT02477800", "cdr-sb")
        self.assertEqual(engage["source"]["kind"], "ClinicalTrials.gov")
        self.assertEqual(engage["contrast_source"]["kind"], "Primary publication")
        self.assertEqual(
            {c["arm"]: c["estimate"] for c in engage["contrasts"]},
            {"low": "-0.18", "high": "0.03"},
        )
        self.assertEqual(
            self.endpoint("NCT01953601", "cdr-sb")["contrasts"][1]["ci_level"], "97.51"
        )
        self.assertEqual(
            self.endpoint("NCT05318976", "emacc")["contrasts"][0]["ci_level"], "90"
        )

    def test_pinned_source_changes_are_rejected(self):
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp)
            (path / "NCT03887455.json").write_text("{}")
            with self.assertRaisesRegex(
                ValueError, "differs from the pinned API revision"
            ):
                interventions.report(path)

    def test_website_and_cli_bundle_share_data_and_checksums(self):
        page, files = intervention_page.render()
        self.assertEqual(files, interventions.bundle(self.release))
        for name, raw in files.items():
            if name != "SHA256SUMS":
                self.assertIn(
                    f"{hashlib.sha256(raw).hexdigest()}  {name}\n".encode(),
                    files["SHA256SUMS"],
                )
        rows = list(
            csv.DictReader(io.StringIO(files["contrasts.tsv"].decode()), delimiter="\t")
        )
        self.assertGreater(len(rows), 40)
        self.assertTrue(all(r["source_url"].startswith("https://") for r in rows))
        self.assertEqual(page.count('class="intervention-study"'), 12)
        self.assertIn("../data/interventions/harms.tsv", page)


if __name__ == "__main__":
    unittest.main()
