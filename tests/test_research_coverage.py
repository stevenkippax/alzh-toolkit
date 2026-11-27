import sqlite3
import tempfile
import unittest
from pathlib import Path

from starlette.testclient import TestClient

from alzh.research import opportunities, targets
from alzh.serve import make_app


class PartialSnapshot(unittest.TestCase):
    def test_unknown_drug_coverage_is_distinct_from_no_links(self):
        db = sqlite3.connect(":memory:")
        self.addCleanup(db.close)
        db.executescript("""
            CREATE TABLE sources(source_id);
            CREATE TABLE loci(locus_id,label,chrom,start,end,lead_variant_id,n_groups,
                top_gene_id,top_gene_score,support,best_log10p);
            INSERT INTO loci VALUES ('L1','GENE',1,10,20,'1_10_A_T',2,'E1',1,'multi',-20);
            CREATE TABLE gene_summary(gene_id,symbol,name,genetic_association,n_coloc_contexts,n_drugs,n_papers);
            INSERT INTO gene_summary VALUES('E1','GENE','Gene',0.7,0,0,NULL);
            CREATE TABLE genes(gene_id,symbol);
            INSERT INTO genes VALUES('E1','GENE');
            CREATE TABLE drug_targets(gene_id,drug_id);
            CREATE TABLE drugs(drug_id);
            CREATE TABLE trial_interventions(drug_id,trial_id);
            CREATE TABLE trials(trial_id);
        """)
        self.assertIsNone(targets(db, ["gene"])[0]["n_drugs"])
        self.assertIsNone(opportunities(db)[0]["linked_trials"])
        db.execute("INSERT INTO sources VALUES('chembl_ot')")
        self.assertEqual(opportunities(db)[0]["mapped_drugs"], 0)
        self.assertIsNone(targets(db)[0]["linked_trials"])
        db.execute("INSERT INTO sources VALUES('ctgov')")
        self.assertEqual(targets(db)[0]["linked_trials"], 0)
        db.execute("UPDATE loci SET top_gene_id=NULL")
        self.assertIsNone(opportunities(db)[0]["mapped_drugs"])

    def test_http_capability_error_identifies_missing_source(self):
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp) / "snapshot.sqlite"
            sqlite3.connect(path).close()
            with TestClient(make_app(path)) as client:
                for endpoint, command in [
                    ("/v1/as-of?as_of=2024-01-01", "alzh build"),
                    ("/v1/safety/APOE", "alzh fetch target_safety"),
                    ("/v1/molecular/APOE", "alzh fetch molecular"),
                ]:
                    result = client.get(endpoint)
                    self.assertEqual(result.status_code, 409)
                    self.assertEqual(result.json()["status"], "unavailable_in_snapshot")
                    self.assertIn(command, result.json()["error"])
