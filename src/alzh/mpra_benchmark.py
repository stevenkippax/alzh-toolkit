"""Retrospective cross-assay test of SingleBrain lead-variant nominations.

The external reporter panel was selected using genetics and QTL evidence. This
benchmark evaluates outcomes within the measured panel, using aggregate counts.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import io
import json
import re
import sqlite3
from collections import Counter
from contextlib import closing
from pathlib import Path

import requests

from alzh.common import ROOT, USER_AGENT

REVISION = "01240c70306f4ded8eae4e3c36689ac6437d4923"
BASE = f"https://raw.githubusercontent.com/RajLabMSSM/AD_MPRA/{REVISION}/finemapping_full_results/MPRA_full_results/"
HASHES = {
    "iMGL": "cdb19f0c9649d725f4363661aaa04559f02f26c0404f00686038d6f12503c58b",
    "HMC3": "d59aec0eb12801ba889439abf664a162e0e56de1c1bca78eaf1b43b088742c80",
}
CELLS = ("microglia", "astrocyte")


def key(rsid, chrom, pos, first, second):
    if not rsid or not re.fullmatch(r"rs[0-9]+", rsid) or not chrom or pos is None:
        return None
    if (
        first not in ("A", "C", "G", "T")
        or second not in ("A", "C", "G", "T")
        or first == second
    ):
        return None
    return (
        rsid,
        str(chrom).removeprefix("chr"),
        int(pos),
        "".join(sorted((first, second))),
    )


def assay_labels(rows):
    labels = {}
    omitted = Counter()
    seen = set()
    for r in rows:
        if r["CRS"] not in ("active", "remove"):
            raise ValueError("Unrecognised assay QC label")
        if r["CRS"] != "active":
            omitted["not_marked_active"] += 1
            continue
        k = key(
            r["rsID"], r["chr"], r["bp"], r["effect_allele"], r["non_effect_allele"]
        )
        if k is None:
            omitted["unidentified_or_non_snv"] += 1
            continue
        if k[0] in seen:
            raise ValueError(
                "Duplicate active reporter rsID; an explicit aggregation rule is needed"
            )
        seen.add(k[0])
        fdr = float(r["fdr"])
        if not 0 <= fdr <= 1:
            raise ValueError("Invalid reporter FDR")
        labels[k] = fdr < 0.05
    return labels, dict(omitted)


def compare(labels, nominations):
    # A missing nomination means the rule did not select this measured SNP.
    # It is not a declaration that its endogenous eQTL effect is zero.
    def counts(ignore=None):
        group = [[0, 0], [0, 0]]
        for k, positive in labels.items():
            if k[1] != ignore:
                group[k in nominations][bool(positive)] += 1
        return group

    def ratio(group):
        a, b = group
        return (b[1] / sum(b)) / (a[1] / sum(a)) if sum(b) and a[1] else None

    other, chosen = counts()
    loo = [ratio(counts(c)) for c in sorted({k[1] for k in labels})]
    loo = [v for v in loo if v is not None]
    return {
        "nominated": len(nominations),
        "assayed_nominees": sum(chosen),
        "positive_nominees": chosen[1],
        "assayed_others": sum(other),
        "positive_others": other[1],
        "nominee_positive_fraction": chosen[1] / sum(chosen) if sum(chosen) else None,
        "other_positive_fraction": other[1] / sum(other) if sum(other) else None,
        "rate_ratio": ratio([other, chosen]),
        "leave_one_chromosome_out_rate_ratio": [min(loo), max(loo)] if loo else None,
    }


def run(db):
    nominations = {}
    for cell in CELLS:
        query = """SELECT rsid,chrom,pos,ref,alt FROM brain_eqtl
             WHERE source_id='singlebrain' AND cell_type=? AND qvalue <= 0.05 AND qvalue >= 0"""
        nominations[cell] = {
            k for row in db.execute(query, (cell,)) if (k := key(*row)) is not None
        }
        if not nominations[cell]:
            raise ValueError(
                "Fetch molecular and build the database before running this benchmark"
            )
    panels = {}
    active = {}
    for model, digest in HASHES.items():
        url = BASE + model + "_MPRA_AllelicActivity.tsv.gz"
        response = requests.get(url, headers={"User-Agent": USER_AGENT}, timeout=30)
        response.raise_for_status()
        payload = response.content
        if hashlib.sha256(payload).hexdigest() != digest:
            raise ValueError(
                "The reporter outcome file did not match its pinned SHA-256"
            )
        with gzip.open(io.BytesIO(payload), "rt") as f:
            labels, omitted = assay_labels(csv.DictReader(f, delimiter="\t"))
        active[model] = labels
        panels[model] = {
            "source": url,
            "sha256": digest,
            "measured_active_snvs": len(labels),
            "omitted": omitted,
            "positive": sum(labels.values()),
            "nominations": {c: compare(labels, n) for c, n in nominations.items()},
        }
    shared = set.intersection(*(set(x) for x in active.values()))
    matched = {
        model: {
            cell: compare({k: ls[k] for k in shared}, n)
            for cell, n in nominations.items()
        }
        for model, ls in active.items()
    }
    fingerprint = hashlib.sha256()
    for cell in sorted(nominations):
        for coords in sorted(nominations[cell]):
            fingerprint.update(
                (cell + "\t" + "\t".join(map(str, coords)) + "\n").encode("utf-8")
            )
    return {
        "assays": panels,
        "common_active_panel": {"n": len(shared), "assays": matched},
        "predictor_sha256": fingerprint.hexdigest(),
        "predictor_fingerprint_method": "SHA-256 of sorted cell, rsID, chromosome, GRCh38 position and sorted alleles, tab-separated with LF.",
        "report_version": 1,
        "report_rights": "alzh-toolkit aggregate calculations. The report contains original counts, comparison statistics and citations. The upstream GitHub repository specifies no general redistribution licence for its files.",
        "provenance": {
            "outcome_authors": "Chia-Yi Lee, Ashvin Ravi and colleagues",
            "outcome_revision": REVISION,
            "predictor_release": "10.5281/zenodo.14908182",
            "predictor_licence": "CC BY 4.0",
        },
        "outcome": "Source-marked active reporter SNP with allelic FDR below 0.05.",
        "selection": "Unique SingleBrain lead rsID, chromosome, position and unordered SNP allele pair, q <= 0.05.",
        "design": "Retrospective, external reporter endpoint. No training or threshold optimisation. The selected assay library includes microglial QTL and AD genetics candidates. Participating research teams overlap.",
        "interpretation": "Rates apply to identified active reporter SNPs. Other variants were not selected by this lead-eQTL rule. Assay context, linkage and selection affect results. This exercise does not test disease causality or therapeutic target choice.",
        "study": "https://doi.org/10.1101/2025.10.13.25337902",
        "predictor_source": "https://doi.org/10.5281/zenodo.14908182",
    }


def main(argv=None):
    parser = argparse.ArgumentParser(prog="alzh mpra-benchmark", description=__doc__)
    parser.add_argument("--db", type=Path, default=ROOT / "build" / "alzmap.sqlite")
    args = parser.parse_args(argv)
    try:
        with closing(
            sqlite3.connect(args.db.resolve().as_uri() + "?mode=ro", uri=True)
        ) as db:
            print(json.dumps(run(db), indent=2, allow_nan=False))
    except (sqlite3.Error, requests.RequestException, ValueError, OSError) as exc:
        parser.exit(1, f"{parser.prog}: {exc}\n")
    return 0


if __name__ == "__main__":
    main()
