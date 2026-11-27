import sqlite3
import unittest

from alzh.benchmark import HOLDOUT, replication_benchmark
from alzh.history import as_of, as_of_rows, audit_licences, install_history, publication_bound


class EvidenceDates(unittest.TestCase):
    def setUp(self):
        self.db = sqlite3.connect(":memory:")
        self.addCleanup(self.db.close)
        self.db.executescript("""
            CREATE TABLE build_info(key TEXT, value TEXT);
            INSERT INTO build_info VALUES ('built_at','2026-11-27T12:00:00Z');
            CREATE TABLE sources(source_id TEXT PRIMARY KEY, part TEXT, name TEXT, url TEXT, licence TEXT,
                redistribution TEXT,version TEXT,retrieved_at TEXT,notes TEXT);
            INSERT INTO sources(source_id,redistribution) VALUES ('public','open'),('restricted','link-only');
            CREATE TABLE papers(pmid TEXT PRIMARY KEY, pub_date TEXT,title TEXT,cited_by INT,source_id TEXT);
            INSERT INTO papers VALUES ('123','2020-01-05','Study of dementia',1243,'public');
            INSERT INTO papers VALUES ('456','2020-02-30','Invalid date',0,'public');
            CREATE TABLE trial_result_records(trial_id TEXT PRIMARY KEY, title TEXT, first_posted TEXT,
                known_from TEXT, url TEXT, source_id TEXT);
            INSERT INTO trial_result_records VALUES ('NCT1','Revised title','2021-01-01',
                '2024-01-01','https://clinicaltrials.gov/study/NCT1','public');
        """)
        install_history(self.db)

    def test_publication_is_visible_before_snapshot_but_current_citation_count_is_not(self):
        self.assertEqual(as_of(self.db, "2020-01-04")["total"], 0)
        event = as_of(self.db, "2020-01-05", query="dementia")["events"][0]
        self.assertEqual(event["record_id"], "123")
        self.assertNotIn("cited_by", event)
        self.assertEqual(as_of(self.db, "2020-03-01")["total"], 1)
        self.assertEqual(as_of_rows(self.db, "2020-01-05", "papers")["rows"], [])
        row = as_of_rows(self.db, "2026-11-27", "papers", key="pmid", value="123")["rows"][0]
        self.assertEqual((row["date_basis"], row["cited_by"]), ("build_observation", 1243))

    def test_partial_publication_dates_do_not_expose_early_events(self):
        self.assertEqual(publication_bound("1995-01-01"), ("1995-12-31", "publication_year_upper_bound"))
        self.assertEqual(publication_bound("1995"), ("1995-12-31", "publication_year_upper_bound"))
        self.assertEqual(publication_bound("2024-02-01"), ("2024-02-29", "publication_month_upper_bound"))
        self.assertEqual(publication_bound("2024-02"), ("2024-02-29", "publication_month_upper_bound"))
        self.assertEqual(publication_bound("2024-01-01", "day"), ("2024-01-01", "source_publication_date"))
        self.assertIsNone(publication_bound("2023-02-29"))

    def test_first_result_posting_does_not_expose_revisions(self):
        result = as_of(self.db, "2021-01-01", kind="trial_results")["events"][0]
        self.assertEqual(result["record_id"], "NCT1")
        self.assertNotIn("Revised", result["label"])
        self.assertEqual(as_of_rows(self.db, "2023-12-31", "trial_result_records")["total"], 0)
        self.assertEqual(as_of_rows(self.db, "2024-01-01", "trial_result_records")["total"], 1)

    def test_guardrails(self):
        for day in ["2026", "2025-02-29", "20251102", "2026-W03"]:
            with self.assertRaises(ValueError):
                as_of(self.db, day)
        with self.assertRaises(ValueError):
            as_of_rows(self.db, "2026-11-27", "papers", key='pmid or 1=1', value="123")
        with self.assertRaises(ValueError):
            as_of_rows(self.db, "2026-11-27", "sources")
        self.assertEqual(audit_licences(self.db), [])
        self.db.executemany("INSERT INTO papers(pmid,source_id) VALUES (?,?)",
                            [("x", "restricted"), ("y", None), ("z", "derived")])
        self.assertEqual(len(audit_licences(self.db)), 3)


class Backtest(unittest.TestCase):
    def test_holdout_missing_dates_and_overlap(self):
        db = sqlite3.connect(":memory:")
        self.addCleanup(db.close)
        db.executescript("""
            CREATE TABLE gwas_studies(study_id, group_key, pub_date, pmid, role);
            CREATE TABLE credible_sets(cs_id, chrom, pos, log10p, study_id, gw);
            CREATE TABLE gc_studies(study_id, cohorts);
        """)
        studies = [
            ("a", "team A", "2020-01-01", "10", 100, '["cohort one"]'),
            ("b", "team B", "2021-01-01", "11", 200, '["other"]'),
            ("c", "team C", "2025-10-23", "12", 500, '[]'),
            ("d", "team D", None, "13", 100, '[]'),
            ("alias", "alias", "2020-10-23", "42237039", 100, '[]'),
        ] + [(h, "EADB", "2020-01-01", "42237039", 500200, '["Cohort One"]') for h in HOLDOUT]
        for sid, group, day, pmid, pos, cohorts in studies:
            db.execute("INSERT INTO gwas_studies VALUES (?,?,?,?,'primary')", (sid, group, day, pmid))
            db.execute("INSERT INTO credible_sets VALUES (?,'1',?,-10,?,1)", (sid, pos, sid))
            db.execute("INSERT INTO gc_studies VALUES (?,?)", (sid, cohorts))
        result = replication_benchmark(db)
        self.assertEqual(result["groups"]["multi"]["matched"], 1)
        self.assertEqual(result["loci"][0]["study_ids"], ["a", "b"])
        self.assertEqual(result["excluded_undated_studies"], ["d"])
        self.assertEqual(result["cohort_sensitivity"]["groups"]["single"]["matched"], 1)
        with self.assertRaises(ValueError):
            replication_benchmark(db, cutoff="2025-10-23")
        db.execute("DELETE FROM credible_sets WHERE study_id=?", (HOLDOUT[0],))
        self.assertEqual(replication_benchmark(db)["status"], "unavailable")
