import gzip
import io
import sqlite3
import struct
import unittest

from alzh.gwas_range import bgzf_slice, chunks_for, parse_region
from alzh.molecular import (
    align_locus,
    derive_assay_targets,
    derive_molecular,
    region_evidence,
)
from alzh.sources.molecular import TABLES, eqtl_row


class Molecular(unittest.TestCase):
    def test_missing_fujita_coordinate_keeps_gene_test(self):
        row = dict(
            feature="ENSG00000000001.1",
            MarkerID="rs1",
            CHR="NA",
            POS="NA",
            Allele1="NA",
            Allele2="NA",
            BETA="NA",
            SE="NA",
            ACAT_p="0.003",
            **{"p.value": "0.01"},
        )
        evidence = eqtl_row(row, "microglia", "fujita_saige", "2025-07-11")
        self.assertIsNone(evidence["pos"])
        self.assertIsNone(evidence["effect_allele"])
        self.assertIsNone(evidence["qvalue"])
        self.assertEqual(evidence["gene_pvalue"], 0.003)

    def test_tabix_one_based_bin_and_inclusive_limits(self):
        buf = io.BytesIO()
        buf.write(b"TBI\x01" + struct.pack("<8i", 1, 0, 1, 2, 2, 35, 1, 3) + b"19\x00")
        buf.write(struct.pack("<i", 2))
        buf.write(struct.pack("<IiQQ", 4681, 1, 0, 140))
        buf.write(struct.pack("<IiQQ", 4682, 1, 140, 400))
        buf.write(struct.pack("<iQQ", 2, 0, 160))
        idx = gzip.compress(buf.getvalue())
        self.assertEqual(chunks_for(idx, "19", 16384, 16384), [(0, 140)])
        self.assertEqual(chunks_for(idx, "19", 16385, 16385), [(160, 400)])
        self.assertEqual(chunks_for(idx, "X", 1, 1), [])
        self.assertEqual(parse_region("chr19:1-1"), ("19", 1, 1))
        for invalid in ("1:0-1", "1:2-1", "23:1-2", "1:1-1000001"):
            with self.assertRaises(ValueError):
                parse_region(invalid)

    def test_bgzf_multiblock(self):
        def block(data):
            body = gzip.compress(data, mtime=0)
            total = len(body) + 8
            return (
                body[:3]
                + b"\x04"
                + body[4:10]
                + b"\x06\x00BC\x02\x00"
                + struct.pack("<H", total - 1)
                + body[10:]
            )

        a, b = block(b"foo\nbar\n"), block(b"baz\nqux\n")
        self.assertEqual(bgzf_slice(a + b, 4, (len(a) << 16) + 4), "bar\nbaz\n")
        self.assertEqual(bgzf_slice(a, 4, len(a) << 16), "bar\n")

    def test_allele_alignment(self):
        db = sqlite3.connect(":memory:")
        self.addCleanup(db.close)
        left = {
            "region": "6:30-30",
            "study": {"study_id": "disease"},
            "rows": [
                {
                    "chromosome": "6",
                    "base_pair_location": "30",
                    "effect_allele": "T",
                    "other_allele": "C",
                    "beta": "0.5",
                }
            ],
        }
        right = {
            "study": {"study_id": "protein", "trait": "CSF protein"},
            "rows": [
                {
                    "chromosome": "6",
                    "base_pair_location": "30",
                    "effect_allele": "C",
                    "other_allele": "T",
                    "beta": "0.25",
                },
                {
                    "chromosome": "6",
                    "base_pair_location": "30",
                    "effect_allele": "C",
                    "other_allele": "A",
                    "beta": "0.25",
                },
            ],
        }
        self.assertEqual(
            [r["aligned_beta"] for r in align_locus(db, left, right)], [-0.25]
        )
        for rows in (left["rows"], right["rows"]):
            rows[0].update(effect_allele="T", other_allele="A")
        self.assertEqual(align_locus(db, left, right), [])

    def test_audited_terms_checked_before_network(self):
        db = sqlite3.connect(":memory:")
        self.addCleanup(db.close)
        db.execute("""CREATE TABLE gc_studies(study_id,trait,first_author,pub_title,pmid,sumstats_url,sumstats_licence,
                       licence_note,licence_url,has_full_sumstats)""")
        for licence in [
            "CC BY-NC-SA 4.0 (authors' release)",
            "use restrictions (README)",
        ]:
            db.execute("DELETE FROM gc_studies")
            db.execute(
                "INSERT INTO gc_studies(study_id,sumstats_licence,has_full_sumstats) VALUES(?,?,1)",
                ("GCST123456", licence),
            )
            with self.assertRaisesRegex(ValueError, "noncommercial|No regional"):
                region_evidence(db, "GCST123456", "1:1-2")
        with self.assertRaisesRegex(ValueError, "No regional"):
            region_evidence(db, "GCST123456", "1:1-2", noncommercial=True)

    def test_exact_reviewed_assay_mapping_and_ambiguity(self):
        db = sqlite3.connect(":memory:")
        self.addCleanup(db.close)
        db.executescript("""
          CREATE TABLE proteins(gene_id,gene_symbol,uniprot_id,protein_name,source_id,reviewed);
          CREATE TABLE sources(source_id,retrieved_at);
          CREATE TABLE csf_assays(study_id,trait,source_id,known_from);
          INSERT INTO sources VALUES('uniprot','2026-11-27');
          INSERT INTO proteins VALUES ('g1','G1','u1','A target','uniprot',1),
               ('g2','G2','u2','Similar target','uniprot',1),('g3','G3','u3','Similar target','uniprot',1),
               ('g4','G4','u4','Target','uniprot',0);
          INSERT INTO csf_assays VALUES ('s1','A target (analyte X1765.2) levels','assays','2026-11-26'),
               ('s2','Similar target levels','assays','2026-11-26'),('s3','Target levels','assays','2026-11-26');
        """)
        derive_assay_targets(db)
        derive_assay_targets(db)
        self.assertEqual(
            db.execute(
                "SELECT study_id,gene_id,uniprot_id,known_from FROM csf_assay_targets"
            ).fetchall(),
            [("s1", "g1", "u1", "2026-11-27")],
        )

    def test_protective_catalog_or_reverses_disease_risk_allele(self):
        db = sqlite3.connect(":memory:")
        self.addCleanup(db.close)
        db.executescript("""
           CREATE TABLE sources(source_id,retrieved_at);
           INSERT INTO sources VALUES('catalog','2026-11-27');
           CREATE TABLE gc_studies(study_id,source_id,category,trait);
           INSERT INTO gc_studies VALUES('risk','catalog','risk','AD');
           CREATE TABLE gc_associations(assoc_id,risk_allele,or_beta,effect_type,pvalue,study_id,rsid,chrom,pos,multi_snp);
           INSERT INTO gc_associations VALUES('A','C',0.8,'OR',1e-10,'risk','rs1','1',12,0);
        """)
        db.execute("CREATE TABLE brain_eqtl " + TABLES["brain_eqtl"])
        db.execute("""INSERT INTO brain_eqtl(gene_id,feature,cell_type,rsid,chrom,pos,ref,alt,effect_allele,beta,qvalue,
            source_id,known_from) VALUES('gene','gene.1','microglia','rs1','1',12,'C','T','C',0.2,0.04,'singlebrain','2025-02-28')""")
        derive_molecular(db)
        self.assertEqual(
            db.execute(
                "SELECT ad_risk_allele,expression_beta_on_risk_allele,expression_direction FROM molecular_directions"
            ).fetchone(),
            ("T", -0.2, "lower"),
        )
