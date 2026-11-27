"""Window and prior sensitivity for EADB AD risk and Western CSF TREM2 in the MS4A region."""

from __future__ import annotations

import argparse

from alzh.colocalisation import METHOD, coloc
from alzh.common import Part, now_iso
from alzh.gwas_range import fetch_window
from alzh.sources.gwas_catalog import API
from alzh.sources.molecular_windows import EADB, TREM2_CSF

CENTER = 60254475
FULL_REGION = f"11:{CENTER - 250000}-{CENTER + 250000}"
SOURCE = "ms4a_trem2_coloc"
# Vary the width separately from per-SNP and effect-size priors.
SETTINGS = [
    ("main", 250000, 1e-5, 0.20, 0.15),
    ("narrow_window", 50000, 1e-5, 0.20, 0.15),
    ("mid_window", 125000, 1e-5, 0.20, 0.15),
    ("lower_shared_prior", 250000, 1e-6, 0.20, 0.15),
    ("higher_shared_prior", 250000, 5e-5, 0.20, 0.15),
    ("narrow_effects", 250000, 1e-5, 0.10, 0.075),
    ("wide_effects", 250000, 1e-5, 0.40, 0.30),
]


def run():
    p = Part("colocalisation")
    p.source(
        SOURCE,
        name="alzh-toolkit MS4A / CSF TREM2 regional comparison",
        url=METHOD,
        licence="CC0 1.0 (computed from CC0 summary statistics)",
        redistribution="open",
        version="single-causal ABF v1",
        notes="Derived from EADB consensus GCST90704646 and Western et al. TREM2 assays GCST90426419, GCST90422809 and GCST90421623. Selected for an established association near MS4A; an illustrative retrospective analysis.",
    )
    p.exec("""CREATE TABLE regional_colocalisation (analysis_id TEXT PRIMARY KEY,gene_symbol TEXT,region TEXT,n_shared INTEGER,
            n_disease INTEGER,n_protein INTEGER,p1 REAL,p2 REAL,p12 REAL,sd_disease REAL,sd_protein REAL,
            h0 REAL,h1 REAL,h2 REAL,h3 REAL,h4 REAL,diagnostics TEXT,known_from TEXT,source_id TEXT)""")
    results = {}
    studies = {}
    secondaries = ("GCST90422809", "GCST90421623")
    for accession in (EADB, TREM2_CSF, *secondaries):
        study = p.get(SOURCE, f"{API}/studies/{accession}")
        if (
            study["accession_id"] != accession
            or study["terms_of_license"]
            != "https://creativecommons.org/publicdomain/zero/1.0/"
        ):
            raise ValueError(f"Cannot verify CC0 for {accession}")
        studies[accession] = study
        full = fetch_window(
            study["full_summary_stats"].replace("http://", "https://").rstrip("/"),
            accession,
            FULL_REGION,
        )
        for r in full["fetches"]:
            p._log(
                SOURCE,
                {
                    "method": "GET",
                    "url": r["url"],
                    "params": {"range": r["range"], "etag": r["etag"]},
                    "body_sha256": r["sha256"],
                    "bytes": r["bytes"],
                    "fetched_at": full["retrieved_at"],
                },
            )
        results[accession] = full
    settings = [(TREM2_CSF, *setting) for setting in SETTINGS]
    for accession in secondaries:
        settings.append((accession, "alternate_aptamer_" + accession, *SETTINGS[0][1:]))
    for accession, name, radius, p12, sd1, sd2 in settings:
        start, end = CENTER - radius, CENTER + radius
        windows = [
            {
                "region": f"11:{start}-{end}",
                "assembly": r["assembly"],
                "rows": [
                    v for v in r["rows"] if start <= int(v["base_pair_location"]) <= end
                ],
            }
            for r in (results[EADB], results[accession])
        ]
        row = coloc(*windows, sd1=sd1, sd2=sd2, p12=p12)
        row["diagnostics"].update(
            disease_accession=EADB,
            protein_accession=accession,
            protein_trait=studies[accession]["disease_trait"],
            comparison_type="primary_assay"
            if accession == TREM2_CSF
            else "alternate_aptamer_same_cohort",
            disease_prior_units="EADB reported disease-effect beta (consensus includes proxy cases)",
            protein_prior_units="Western z-scored log10 aptamer concentration within each proteomics run (doi:10.1038/s41588-024-01972-8); main effect prior SD 0.15",
            cohort_names_in_both=sorted(
                (set(studies[EADB]["cohort"]) & set(studies[accession]["cohort"]))
                - {"NR", "other"}
            ),
            sample_overlap="Some cohort names appear in both releases. Participant overlap and its magnitude are unknown.",
            design="Fixed window around rs1582763; no association P-value prefilter. Windows and priors are sensitivity analyses.",
        )
        p.insert(
            "regional_colocalisation",
            [
                dict(
                    analysis_id=name,
                    gene_symbol="TREM2",
                    **row,
                    known_from=now_iso()[:10],
                    source_id=SOURCE,
                )
            ],
        )
    p.close()


def main(argv=None):
    argparse.ArgumentParser(description=__doc__).parse_args(argv)
    run()


if __name__ == "__main__":
    main()
