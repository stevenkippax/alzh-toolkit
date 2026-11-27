"""Measured GWAS and CSF pQTL examples at four prespecified GRCh38 positions.

Three are SingleBrain microglial lead eQTLs. The fourth is an MS4A-region
comparison for the TREM2 CSF assay. Every row is a deposited measurement,
including weak and null results. "gene_symbol" describes the research question,
not a claim that the locus acts through that gene.
"""

from __future__ import annotations

import argparse

from alzh.common import Part
from alzh.gwas_range import fetch_window
from alzh.sources.gwas_catalog import API
from alzh.sources.molecular import number

EADB = "GCST90704646"
TREM2_CSF = "GCST90426419"  # Western et al., SOMAmer X5635.66 (GWAS Catalog trait)
WINDOWS = [
    ("BIN1", "rs6733839", "2", 127135234, "SingleBrain microglial lead", [EADB]),
    ("SORL1", "rs11218343", "11", 121564878, "SingleBrain microglial lead", [EADB]),
    (
        "TREM2",
        "rs11753804",
        "6",
        41238996,
        "SingleBrain microglial lead",
        [EADB, TREM2_CSF],
    ),
    (
        "TREM2",
        "rs1582763",
        "11",
        60254475,
        "MS4A trans-locus comparison",
        [EADB, TREM2_CSF],
    ),
]
COLUMNS = """(gene_symbol TEXT, study_id TEXT, trait TEXT, rsid TEXT, chrom TEXT, pos INTEGER,
    effect_allele TEXT, other_allele TEXT, beta REAL, se REAL, pvalue REAL, allele_frequency REAL,
    selection TEXT, raw_record TEXT, known_from TEXT, source_id TEXT,
    PRIMARY KEY(gene_symbol,study_id,chrom,pos,effect_allele,other_allele))"""


def run():
    part = Part("molecular_windows")
    for table in ("csf_protein_qtl", "risk_window_stats"):
        part.exec(f"CREATE TABLE {table} {COLUMNS}")
    for accession, table, citation in (
        (EADB, "risk_window_stats", "EADB consensus, PMID 42237039"),
        (
            TREM2_CSF,
            "csf_protein_qtl",
            "Western et al., PMID 39528825, TREM2 analyte X5635.66",
        ),
    ):
        sid = "sumstats_" + accession.lower()
        part.source(
            sid,
            name=citation,
            url=f"https://www.ebi.ac.uk/gwas/studies/{accession}",
            licence="CC0 1.0",
            redistribution="open",
            version=accession,
            notes="Harmonised GWAS-SSF range selections. The CSF phenotype is an aptamer signal.",
        )
        study = part.get(sid, f"{API}/studies/{accession}")
        if (
            study["terms_of_license"]
            != "https://creativecommons.org/publicdomain/zero/1.0/"
        ):
            raise ValueError(f"Cannot republish this release under CC0: {accession}")
        base = study["full_summary_stats"].replace("http://", "https://").rstrip("/")
        for symbol, rsid, chrom, pos, selection, studies in WINDOWS:
            if accession not in studies:
                continue
            result = fetch_window(base, accession, f"{chrom}:{pos}-{pos}")
            for receipt in result["fetches"]:
                part._log(
                    sid,
                    {
                        "method": "GET",
                        "url": receipt["url"],
                        "params": {"range": receipt["range"], "etag": receipt["etag"]},
                        "body_sha256": receipt["sha256"],
                        "bytes": receipt["bytes"],
                        "fetched_at": result["retrieved_at"],
                    },
                )
            hits = [
                r for r in result["rows"] if rsid in (r.get("rsid"), r.get("rs_id"))
            ]
            for row in hits:
                part.insert(
                    table,
                    [
                        {
                            "gene_symbol": symbol,
                            "study_id": accession,
                            "trait": study["disease_trait"],
                            "rsid": rsid,
                            "chrom": chrom,
                            "pos": pos,
                            "effect_allele": row["effect_allele"],
                            "other_allele": row["other_allele"],
                            "beta": number(row.get("beta")),
                            "se": number(row.get("standard_error")),
                            "pvalue": number(row.get("p_value")),
                            "allele_frequency": number(
                                row.get("effect_allele_frequency")
                            ),
                            "selection": selection,
                            "raw_record": row,
                            "known_from": result["retrieved_at"][:10],
                            "source_id": sid,
                        }
                    ],
                )
            print(
                f"[molecular_windows] {accession} {rsid}: {len(hits)} matched rows",
                flush=True,
            )
    return part.close()


def main(argv=None):
    argparse.ArgumentParser(description=__doc__).parse_args(argv)
    run()


if __name__ == "__main__":
    main()
