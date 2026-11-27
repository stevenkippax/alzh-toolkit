import gzip
import itertools
import math
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

from alzh import clinical_validation as clinical
from alzh import evidence, raw_mirna


class EvidenceCases(unittest.TestCase):
    def test_cohort_estimates_and_scope(self):
        r = evidence.report("trem2")
        self.assertEqual(r["combined"]["n"], 127)
        self.assertAlmostEqual(r["combined"]["two_sided_p"], 0.00751928335)
        self.assertEqual(len(r["vanderbilt"]), 4)
        self.assertEqual(r["vanderbilt"][1]["effect_allele"], "C")
        self.assertGreater(r["vanderbilt"][1]["western_beta"], 0)
        self.assertLess(r["biofinder"]["eadb_beta"], 0)
        self.assertIsNone(r["comparison"]["external_h4"])

    def test_clinical_cutoff_molecule_exclusion_and_challenger(self):
        rows = clinical.read_trials()
        r = clinical.analyse(rows)
        for t in r["predictions"]:
            eligible = [
                p
                for p in rows
                if p["drug"] != t["drug"] and p["publication"] < t["registered"]
            ]
            self.assertEqual(len(eligible), t["training_trials"])
        before = {
            "drug": "a",
            "mechanism": "x",
            "outcome": 1,
            "publication": "2010-01-01",
        }
        simultaneous = dict(before, drug="b", publication="2011-01-01")
        own = dict(before, drug="c")
        self.assertEqual(
            clinical.estimate([before, simultaneous, own], "2011-01-01", "x", "c")[
                "training_trials"
            ],
            1,
        )
        neutral = {p["trial"]: 0.5 for p in r["predictions"]}
        self.assertAlmostEqual(
            clinical.challenger(r["predictions"], neutral)["submitted"]["brier"], 0.25
        )
        with self.assertRaises(ValueError):
            clinical.challenger(r["predictions"], {})
        odd = {**neutral, next(iter(neutral)): float("nan")}
        with self.assertRaises(ValueError):
            clinical.challenger(r["predictions"], odd)

    def test_exact_test_with_ties_and_fdr(self):
        cases, controls = [0, 1, 1], [0, 2, 4]
        observed = raw_mirna.contrast(cases, controls)
        x = raw_mirna.ranks(cases + controls)
        middle = sum(x) / 2
        expect = sum(
            abs(sum(v) - middle) >= abs(sum(x[:3]) - middle)
            for v in itertools.combinations(x, 3)
        ) / math.comb(6, 3)
        self.assertAlmostEqual(observed["p"], expect)
        rows = [{"p": p} for p in (0.05, 0.01, 0.001)]
        raw_mirna.adjust_fdr(rows)
        self.assertEqual([r["q"] for r in rows], [0.05, 0.015, 0.003])

    @unittest.skipUnless(shutil.which("c++"), "native C++ compiler required")
    def test_native_counter_spacer_barcode_ambiguity_and_insert(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            binary = tmp / "counter"
            ref = tmp / "reference.tsv"
            run = tmp / "reads.gz"
            sequence = "TACAGTATTACGCTGTTTACCG"
            ambig = "AAACCGGTTAACCGGTTA"
            ref.write_text(f"one\t{sequence}\ntwo\t{ambig}\nthree\t{ambig}\n")
            subprocess.run(
                [
                    "c++",
                    "-std=c++17",
                    Path(raw_mirna.__file__).with_name("raw") / "count_mirna.cpp",
                    "-lz",
                    "-o",
                    binary,
                ],
                check=True,
            )
            spacer = "AACTGTAGGCACCATCAAT"

            def count(reads, protocol):
                with gzip.open(run, "wt") as f:
                    for i, v in enumerate(reads):
                        f.write(f"@r{i}\n{v}\n+\n{'I' * len(v)}\n")
                return subprocess.check_output(
                    [binary, ref, run, protocol], text=True
                ).splitlines()

            a = sequence + spacer + "G" * 12
            result = count(
                [
                    a,
                    a,
                    sequence + spacer + "C" * 12,
                    ambig + spacer + "A" * 12,
                    sequence,
                    sequence + spacer + "N" * 12,
                ],
                "qiaseq-umi",
            )
            self.assertEqual(result, ["#qc\t6\t4\t1\t3\t2", "one\t3\t2"])
            self.assertEqual(
                count(
                    [
                        sequence + "TGGAATTC",
                        sequence + "TGGAATTCTCGGG",
                        sequence + "TGGAATTCAC",
                        sequence + "TGGAATT",
                        ambig + "TGGAATTC",
                    ],
                    "truseq-small-rna",
                ),
                ["#qc\t5\t3\t1\t2\t2", "one\t2\t2"],
            )
            self.assertEqual(
                count([sequence, sequence, ambig], "archived-insert"),
                ["#qc\t3\t3\t1\t2\t2", "one\t2\t2"],
            )

    def test_followup_trial_denominator_and_registration_replay(self):
        from alzh import followup

        result = followup.trial_replay()
        self.assertEqual(result["screened"], 120)
        self.assertEqual(sum(result["core_decisions"].values()), 30)
        by_nct = {r["trial"]: r for r in result["predictions"]}
        self.assertEqual(by_nct["NCT00814801"]["outcome"], 0)
        self.assertNotIn("NCT04623242", by_nct)
        for row in by_nct.values():
            eligible = [
                r
                for r in clinical.read_trials()
                if r["drug"] != row["drug"] and r["publication"] < row["registered"]
            ]
            self.assertEqual(len(eligible), row["training_trials"])
        scored = result["metrics"]["original_test_period"]
        self.assertEqual(
            (scored["n"], scored["met"], scored["p"]["auroc"]), (9, 0, None)
        )
        self.assertAlmostEqual(
            result["metrics"]["combined_same_period"]["p"]["brier"], 0.152226479
        )

    def test_followup_trem2_selected_scope(self):
        from alzh import followup

        t = followup.trem2()
        self.assertEqual(
            (t["selected_rows"], t["with_non_european_estimate"]), (488, 436)
        )
        self.assertEqual((t["allele"], t["n"]), ("A", 250))
        self.assertAlmostEqual(t["p"], 0.000372713)
        self.assertIsNone(t["external_regional_h4"])
        self.assertAlmostEqual(float(t["wang_rs7232"]["noneur_p"]), 0.795218)

    def test_followup_stage_statistics_replay(self):
        from alzh import stage_mirna

        stage = stage_mirna.analyse(stage_mirna.DATA / "stage")
        self.assertEqual((stage["reads"], len(stage["donors"])), (165932186, 12))
        self.assertEqual(stage["eligible_mirnas"], 573)
        self.assertAlmostEqual(stage["primary"]["p"], 2 / math.comb(12, 6))
        self.assertLess(stage["primary"]["leave_one_donor_out"][1], 0)
        self.assertEqual(sum(d["target_reads"] for d in stage["donors"]), 41812)

    def test_followup_downloads_match_replay_and_offline_export(self):
        import base64
        import csv
        import io
        import json
        from html.parser import HTMLParser

        from alzh import followup_page

        class Downloads(HTMLParser):
            def __init__(self):
                super().__init__()
                self.urls = {}

            def handle_starttag(self, tag, attrs):
                attrs = dict(attrs)
                if tag == "a" and "download" in attrs:
                    self.urls[attrs["download"]] = attrs["href"]

        page, published = followup_page.render()
        offline, embedded = followup_page.render(standalone=True)
        self.assertEqual(published, embedded)
        web, local = Downloads(), Downloads()
        web.feed(page)
        local.feed(offline)
        self.assertEqual(len(web.urls), 6)
        self.assertEqual(set(web.urls), set(local.urls))
        for name in web.urls:
            self.assertEqual(web.urls[name], "../data/followup/" + name)
            self.assertEqual(
                base64.b64decode(local.urls[name].split(",", 1)[1]), published[name]
            )
        stage = json.loads(published["stage.json"])
        donors = list(
            csv.DictReader(
                io.StringIO(published["stage-donors.tsv"].decode()), delimiter="\t"
            )
        )
        self.assertEqual(len(donors), 12)
        self.assertEqual(sum(int(row["target_reads"]) for row in donors), 41812)
        self.assertEqual(len(stage["screen"]), 573)
