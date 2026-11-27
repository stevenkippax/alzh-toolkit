"""Run a two-study small-RNA reanalysis or replay the donor-level statistics offline."""

import csv
import gzip
import hashlib
import itertools
import json
import math
import shutil
import statistics
import subprocess
import tempfile
from collections import Counter
from functools import lru_cache
from pathlib import Path

import requests

DATA = Path(__file__).with_name("data") / "validation"
TARGETS = ("hsa-miR-132-3p", "hsa-miR-129-5p", "hsa-miR-146b-5p")
QC = ("reads", "eligible", "ambiguous", "assigned", "molecules")


def inputs():
    with (DATA / "rna-runs.tsv").open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def verify_fastq(path, row):
    if path.stat().st_size != int(row["bytes"]):
        raise ValueError(f"{row['run']} FASTQ byte count differs from the archive")
    with path.open("rb") as f:
        if hashlib.file_digest(f, "md5").hexdigest() != row["md5"]:
            raise ValueError(f"{row['run']} FASTQ checksum differs from the archive")


def count_run(executable, path, row):
    verify_fastq(path, row)
    proc = subprocess.run(
        [executable, DATA / "human-mature.tsv", path, row["protocol"]],
        check=True,
        text=True,
        capture_output=True,
    )
    lines = proc.stdout.splitlines()
    header, *values = lines[0].split("\t")
    if header != "#qc" or len(values) != len(QC):
        raise ValueError("Missing FASTQ quality summary")
    qc = dict(zip(QC, map(int, values)))
    if qc["reads"] != int(row["archive_reads"]) or not qc["molecules"]:
        raise ValueError(f"Incomplete or unquantifiable run {row['run']}")
    counts = {
        name: (int(reads), int(mols))
        for name, reads, mols in (line.split("\t") for line in lines[1:])
    }
    if sum(x[1] for x in counts.values()) != qc["molecules"]:
        raise ValueError("Molecule total disagrees with the count table")
    return qc, counts


def get_fastq(row, dest):
    # Both copies are checked against the pinned ENA size and digest before use.
    for scheme in ("https", "http"):
        try:
            with requests.get(
                scheme + "://" + row["ena_path"], stream=True, timeout=(6, 90)
            ) as res:
                res.raise_for_status()
                with dest.open("wb") as f:
                    for chunk in res.iter_content(1024 * 1024):
                        f.write(chunk)
            verify_fastq(dest, row)
            return
        except (requests.RequestException, ValueError):
            if scheme == "http":
                raise


def recount(out, fastq_dir=None, *, rows=None):
    """Write portable gene-level counts and QC after every selected run passes."""
    rows = inputs() if rows is None else rows
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    names = ("rna-qc.tsv", "rna-counts.tsv.gz")
    with tempfile.TemporaryDirectory(dir=out) as tmp:
        tmp = Path(tmp)
        exe = tmp / "count_mirna"
        compiler = shutil.which("c++")
        if not compiler:
            raise ValueError("Recounting FASTQ requires a C++17 compiler and zlib")
        subprocess.run(
            [
                compiler,
                "-O2",
                "-std=c++17",
                Path(__file__).with_name("raw") / "count_mirna.cpp",
                "-lz",
                "-o",
                exe,
            ],
            check=True,
        )
        with (
            (tmp / names[0]).open("w") as qcfile,
            gzip.open(tmp / names[1], "wt") as countfile,
        ):
            qw, cw = (
                csv.writer(f, delimiter="\t", lineterminator="\n")
                for f in (qcfile, countfile)
            )
            qw.writerow(["run", *QC])
            cw.writerow(["run", "mirna", "reads", "molecules"])
            for row in rows:
                path = (
                    Path(fastq_dir) / (row["run"] + ".fastq.gz")
                    if fastq_dir
                    else tmp / "reads.fastq.gz"
                )
                if not fastq_dir:
                    get_fastq(row, path)
                qc, counts = count_run(exe, path, row)
                qw.writerow([row["run"], *qc.values()])
                for name, value in sorted(counts.items()):
                    cw.writerow([row["run"], name, *value])
        for name in names:
            (tmp / name).replace(out / name)


def ranks(values):
    ranked = [0.0] * len(values)
    order = sorted(range(len(values)), key=values.__getitem__)
    for _, positions in itertools.groupby(
        enumerate(order, 1), key=lambda t: values[t[1]]
    ):
        group = list(positions)
        rank = statistics.mean(item[0] for item in group)
        for _, i in group:
            ranked[i] = rank
    return ranked


@lru_cache(maxsize=256)
def rank_sums(doubled_ranks, case_count):
    # Dynamic programming counts every index combination, including tied ranks.
    ways = [Counter() for _ in range(case_count + 1)]
    ways[0][0] = 1
    for j, rank in enumerate(doubled_ranks):
        for size in range(min(j + 1, case_count), 0, -1):
            for total, n in ways[size - 1].items():
                ways[size][total + rank] += n
    return ways[case_count]


def adjust_fdr(rows):
    ordered = sorted(rows, key=lambda r: r["p"], reverse=True)
    bound = 1.0
    for rank, row in enumerate(ordered):
        bound = min(bound, row["p"] * (len(ordered) / (len(ordered) - rank)))
        row["q"] = bound


def contrast(cases, controls):
    # Exact two-sided permutation of donor labels with midranks for ties.
    values = cases + controls
    r = ranks(values)
    n = len(cases)
    doubled = tuple(round(2 * x) for x in r)
    centre = n * (len(values) + 1)
    observed = abs(sum(doubled[:n]) - centre)
    distribution = rank_sums(tuple(sorted(doubled)), n)
    extreme = sum(
        count
        for total, count in distribution.items()
        if abs(total - centre) >= observed
    )
    diff = statistics.median(cases) - statistics.median(controls)
    loo = [
        statistics.median(cases[:i] + cases[i + 1 :]) - statistics.median(controls)
        for i in range(n)
    ]
    loo += [
        statistics.median(cases) - statistics.median(controls[:i] + controls[i + 1 :])
        for i in range(len(controls))
    ]
    return {
        "log2_cpm_difference": diff,
        "p": extreme / math.comb(len(values), n),
        "leave_one_donor_out": [min(loo), max(loo)],
    }


AUTHOR_URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE309nnn/GSE309036/suppl/GSE309036_counts_all_mature.tsv.gz"


def analyse(path=DATA, author_matrix=None):
    rows = inputs()
    with (path / "rna-qc.tsv").open() as f:
        quality = {
            r.pop("run"): {k: int(v) for k, v in r.items()}
            for r in csv.DictReader(f, delimiter="\t")
        }
    counts = {r["run"]: {} for r in rows}
    with gzip.open(path / "rna-counts.tsv.gz", "rt") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            counts[r["run"]][r["mirna"]] = (int(r["reads"]), int(r["molecules"]))
    reports = []
    with gzip.open(path / "rna-counts.tsv.gz", "rb") as f:
        counts_digest = hashlib.file_digest(f, "sha256").hexdigest()
    matched_author = None
    published = None
    if author_matrix:
        with gzip.open(author_matrix, "rt") as f:
            published = {
                r.pop("id"): {k: int(v) for k, v in r.items()}
                for r in csv.DictReader(f, delimiter="\t")
            }
    else:
        audit = json.loads((DATA / "rna-author-audit.json").read_text())
        if audit["recount_sha256_uncompressed"] == counts_digest:
            matched_author = audit
    for study in sorted({r["study"] for r in rows}, reverse=True):
        samples = [r for r in rows if r["study"] == study]
        totals = {k: sum(quality[r["run"]][k] for r in samples) for k in QC}
        results = []

        def groups(values, samples=samples):
            return (
                [v for r, v in zip(samples, values) if r["group"] == "AD"],
                [v for r, v in zip(samples, values) if r["group"] == "control"],
            )

        for target in TARGETS:
            vals, rawvals = [], []
            for r in samples:
                run = r["run"]
                rd, mol = counts[run].get(target, (0, 0))
                vals.append(
                    math.log2(1e6 * (mol + 0.5) / (quality[run]["molecules"] + 1))
                )
                rawvals.append(
                    math.log2(1e6 * (rd + 0.5) / (quality[run]["reads"] + 1))
                )
            c, h = groups(rawvals)
            result = {
                "mirna": target,
                **contrast(*groups(vals)),
                "read_depth_sensitivity": statistics.median(c) - statistics.median(h),
            }
            if samples[0]["author_column"] and matched_author:
                result["author_matrix_log2_cpm_difference"] = matched_author[
                    "target_effects"
                ][target]
            if samples[0]["author_column"] and published:
                v = [
                    math.log2(
                        1e6
                        * (published[target][r["author_column"]] + 0.5)
                        / (sum(x[r["author_column"]] for x in published.values()) + 1)
                    )
                    for r in samples
                ]
                c, h = groups(v)
                result["author_matrix_log2_cpm_difference"] = statistics.median(
                    c
                ) - statistics.median(h)
            results.append(result)
        screen = []
        for target in sorted(set().union(*(counts[r["run"]] for r in samples))):
            abundances = [
                (
                    counts[r["run"]].get(target, (0, 0))[1],
                    quality[r["run"]]["molecules"],
                )
                for r in samples
            ]
            detected = sum(1e6 * m / total >= 1 for m, total in abundances)
            if 2 * detected < len(samples):
                continue
            values = [
                math.log2(1e6 * (m + 0.5) / (total + 1)) for m, total in abundances
            ]
            res = contrast(*groups(values))
            screen.append(
                {
                    "mirna": target,
                    "detected_donors": detected,
                    "log2_cpm_difference": res["log2_cpm_difference"],
                    "p": res["p"],
                }
            )
        adjust_fdr(screen)
        correlations = []
        if samples[0]["author_column"] and published:
            for r in samples:
                m = counts[r["run"]]
                col = r["author_column"]
                shared = [
                    g
                    for g, v in published.items()
                    if v[col] > 0 and m.get(g, (0, 0))[1] > 0
                ]
                correlations.append(
                    statistics.correlation(
                        ranks([published[g][col] for g in shared]),
                        ranks([m[g][1] for g in shared]),
                    )
                )
        reports.append(
            {
                "study": study,
                "region": samples[0]["region"],
                "screen": screen,
                "cases": sum(r["group"] == "AD" for r in samples),
                "controls": sum(r["group"] == "control" for r in samples),
                "qc": totals,
                "protocol": samples[0]["protocol"],
                "results": results,
                "quantified_mirnas": len(
                    set().union(*(counts[r["run"]] for r in samples))
                ),
                "author_spearman": {
                    "n": len(correlations),
                    "median": statistics.median(correlations),
                    "range": [min(correlations), max(correlations)],
                }
                if correlations
                else (
                    matched_author["spearman"]
                    if matched_author and samples[0]["author_column"]
                    else None
                ),
            }
        )
    return {
        "question": "Does lower cortical miR-132-3p in Alzheimer’s recur in a second public brain series?",
        "studies": reports,
        "primary": TARGETS[0],
        "screen_method": "All canonical mature features at or above one assigned CPM in at least half the libraries in a study, ignoring case labels for filtering. Two-sided donor permutation tests. Benjamini–Hochberg correction separately in each cohort across all eligible features. Jointly significant, concordant features are exploratory.",
        "method": "Exact, uniquely annotated mature human miRBase 23.1 sequences. Count unique insert–UMI pairs for QIAseq and archived insert reads for GSE153284. Compare median log2 canonical counts per million assigned (+0.5 count, +1 denominator) between AD and control donors. Two-sided exact rank permutation at donor level. The two secondary miRNAs are exploratory and their P values are unadjusted.",
        "scope": "The temporal discovery series informed target selection. The prefrontal series is an external data check. Tissue, cell composition, RNA quality, age and other covariates can differ. Canonical counting excludes isomiRs and does not test mRNA splicing, diagnosis or causation.",
        "sources": [
            {
                "title": "Temporal cortex series and deposited mature counts",
                "url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE309036",
            },
            {
                "title": "Temporal cortex source study",
                "url": "https://doi.org/10.1038/s42003-026-09530-0",
            },
            {
                "title": "Prefrontal cortex series",
                "url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE153284",
            },
            {
                "title": "Prefrontal cortex source study",
                "url": "https://pubmed.ncbi.nlm.nih.gov/32835860/",
            },
            {
                "title": "miRBase mature sequence reference",
                "url": "https://www.mirbase.org/download/",
            },
        ],
    }


def author_comparison(path, matrix_path):
    first = analyse(path, author_matrix=matrix_path)["studies"][0]
    with gzip.open(path / "rna-counts.tsv.gz", "rb") as f:
        digest = hashlib.file_digest(f, "sha256").hexdigest()
    with matrix_path.open("rb") as f:
        source_digest = hashlib.file_digest(f, "sha256").hexdigest()
    return {
        "source": AUTHOR_URL,
        "source_sha256": source_digest,
        "recount_sha256_uncompressed": digest,
        "spearman": first["author_spearman"],
        "target_effects": {
            r["mirna"]: r["author_matrix_log2_cpm_difference"] for r in first["results"]
        },
    }
