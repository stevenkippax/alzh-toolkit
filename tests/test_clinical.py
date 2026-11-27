import copy
import datetime as dt
import sqlite3
import tempfile
import unittest
from pathlib import Path

from alzh import forecast as f
from alzh.sources import trial_results as tr
from alzh.sources import target_safety as ts


class ClinicalTests(unittest.TestCase):
    def setUp(self):
        self.question = {"id": "q1", "trial_id": "NCT00000001", "kind": "registry_results_by",
                         "question": "Will results post?", "deadline": "2022-12-31",
                         "resolution_rule": "First public registry result date by the deadline.",
                         "sources": ["https://clinicaltrials.gov/study/NCT00000001"]}
        self.slate = {"format": f.SLATE_VERSION, "slate_id": "one", "cutoff": "2021-01-01",
                      "forecaster": "Reference", "method": "Fixed probability", "questions": [self.question],
                      "probabilities": {"q1": 0.75}}

    def test_seal_and_immutable_file(self):
        receipt = f.seal(self.slate)
        self.assertEqual(f.verify(receipt, receipt["sha256"]), self.slate)
        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / "one.json"
            f.write_new(path, receipt)
            f.write_new(path, receipt)
            altered = copy.deepcopy(receipt)
            altered["slate"]["probabilities"]["q1"] = 0.25
            with self.assertRaises(ValueError):
                f.verify(altered)
            with self.assertRaises(ValueError):
                f.write_new(path, altered)
            self.assertEqual(f.verify(f.read_json(path)), self.slate)

    def test_dates_and_missing_registry_results(self):
        protocol = {"identificationModule": {"nctId": "NCT00000001"}, "statusModule": {}}
        study = {"protocolSection": protocol, "hasResults": False}
        self.assertIsNone(f.registry_observation(self.question, study, dt.date(2022, 12, 31)))
        self.assertEqual(f.registry_observation(self.question, study, dt.date(2023, 1, 1))["outcome"], 0)
        protocol["statusModule"]["resultsFirstPostDateStruct"] = {"date": "2022-12-31"}
        self.assertEqual(f.registry_observation(self.question, study, dt.date(2023, 1, 1))["outcome"], 1)

    def test_scoring_and_schema(self):
        obs = {"id": "q1", "outcome": 1, "known_from": "2022-08-01", "source_url": "https://example.org/result",
               "reason": "First registry posting."}
        group = {"format": f.RESOLUTION_VERSION, "question_sha256": f.question_hash(self.slate), "observations": [obs]}
        self.assertAlmostEqual(f.score(self.slate, [group])["scores"]["brier"], 0.0625)
        self.assertIsNone(f.score(self.slate, [])["scores"]["log_loss"])
        with self.assertRaises(ValueError):
            f.score(self.slate, [group, group])
        obs["known_from"] = "2020-01-01"
        with self.assertRaises(ValueError):
            f.score(self.slate, [group])
        obs["known_from"] = "2023-01-01"
        with self.assertRaises(ValueError):
            f.score(self.slate, [group])
        self.slate["probabilities"]["q1"] = True
        with self.assertRaises(ValueError):
            f.seal(self.slate)

    def test_extract_preserves_bounds_and_revision(self):
        status = {"resultsFirstPostDateStruct": {"date": "2021-03-01"},
                  "lastUpdatePostDateStruct": {"date": "2023-01-01"}}
        primary = {"type": "PRIMARY", "title": "Test", "groups": [{"id": "OG001", "title": "Arm"}],
                   "analyses": [{"groupIds": ["OG001", "OG002"], "pValue": "<0.05", "paramValue": "-0.3"}],
                   "classes": [{"title": "Age", "categories": [{"title": "Older", "measurements": [
                       {"groupId": "OG001", "value": "NA", "comment": "Not measured"}]}]}]}
        study = {"protocolSection": {"identificationModule": {"nctId": "NCT00000001", "briefTitle": "Test"},
                                      "statusModule": status}, "resultsSection": {
                                          "outcomeMeasuresModule": {"outcomeMeasures": [primary]}}}
        study["resultsSection"]["adverseEventsModule"] = {
            "timeFrame": "24 weeks", "eventGroups": [{"id": "EG1", "title": "Arm", "seriousNumAffected": 2,
                                                       "seriousNumAtRisk": 45}],
            "seriousEvents": [{"term": "Fall", "stats": [{"groupId": "EG1", "numAffected": 2,
                                                         "numEvents": 3, "numAtRisk": 45}]}]}
        tables = tr.extract(study, "2025-01-01")
        self.assertEqual(tables["trial_safety_events"][0]["num_events"], 3)
        self.assertEqual(tables["trial_safety_events"][0]["num_affected"], 2)
        self.assertIsNone(tables["trial_safety_groups"][0]["deaths_affected"])
        self.assertEqual(tables["trial_safety_groups"][0]["serious_at_risk"], 45)
        self.assertEqual(tables["trial_result_measures"][0]["known_from"], "2023-01-01")
        self.assertEqual(tables["trial_result_records"][0]["first_posted"], "2021-03-01")
        self.assertEqual(tables["trial_result_values"][0]["category_label"], "Older")
        self.assertEqual(tables["trial_result_values"][0]["value"], "NA")
        self.assertEqual(tables["trial_result_analyses"][0]["p_value"], "<0.05")
        self.assertEqual(tr.nominal_relation("5e-2"), "at_or_above_0.05")
        self.assertEqual(tr.nominal_relation("<0.05"), "below_0.05")
        self.assertIsNone(tr.nominal_relation("<=0.05"))
        self.assertIsNone(tr.nominal_relation("> 0.001"))
        self.assertIsNone(tr.nominal_relation("1.1"))

    def test_backtest_excludes_revisions_and_ambiguous_measures(self):
        db = sqlite3.connect(":memory:")
        self.addCleanup(db.close)
        db.executescript(tr.SCHEMA)
        for i, first, known in [(1, "2017-01-01", "2017-12-31"), (2, "2018-01-01", "2022-06-01"),
                                (3, "2022-01-01", "2022-01-31"), (4, "2022-02-01", "2022-02-28")]:
            db.execute("INSERT INTO trial_result_records(trial_id,phase,known_from,first_posted) VALUES(?,?,?,?)",
                       (str(i), "PHASE3", known, first))
            db.execute("INSERT INTO trial_result_measures(trial_id,measure_index,measure_type) VALUES(?,1,'PRIMARY')", (str(i),))
            db.execute("INSERT INTO trial_result_analyses(trial_id,measure_index,analysis_index,test_type,group_ids,nominal_relation)"
                       " VALUES(?,1,1,'SUPERIORITY',?,?)", (str(i), '["a","b"]', "below_0.05"))
        db.execute("INSERT INTO trial_result_measures(trial_id,measure_index,measure_type) VALUES('4',2,'PRIMARY')")
        report = f.endpoint_benchmark(db, "2020-12-31")
        self.assertEqual(report["training_ids"], ["1"])
        self.assertEqual(report["held_out_outcomes"], {"3": 1})

    def test_constraint_isoforms_and_missing_values(self):
        data = dict(gene_id="ENSG1", gene="G", canonical="true", mane_select="false", transcript="ENST001")
        data.update({"lof.oe_ci.upper": "0.4", "lof.exp": "4.1", "lof.obs": "1", "lof.pLI": "NA",
                     "lof.oe": "0.11", "constraint_flags": '["X"]', "gene_flags": '[]'})
        rows = ts.select_transcripts([data, data | {"mane_select": "true", "transcript": "ENST100"},
                                     data | {"gene_id": "1", "transcript": "NM0001"}])
        self.assertEqual(len(rows), 1)
        self.assertEqual(rows[0]["transcript"], "ENST100")
        self.assertIsNone(rows[0]["pli"])
        self.assertEqual(rows[0]["flags"], ["X"])

    def test_product_labels_check_substance(self):
        label = {"set_id": "abc", "version": "2", "effective_time": "20241109", "boxed_warning": ["Amyloid-related imaging abnormalities"],
                 "openfda": {"brand_name": ["Kisunla"], "substance_name": ["DONANEMAB"]}}
        page = {"results": [label], "meta": {"last_updated": "2025-01-01"}}
        rows = ts.label_rows(page)
        self.assertTrue(rows[0]["boxed_warning_present"])
        self.assertTrue(rows[0]["aria_in_boxed_warning"])
        self.assertEqual(rows[0]["known_from"], "2025-01-01")
        label["openfda"]["substance_name"] = ["OTHER"]
        self.assertEqual(ts.label_rows(page), [])
