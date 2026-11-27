"""GSE48552, a pathology-stage sensitivity analysis from archived human brain small RNA."""

import csv
import gzip
import hashlib
import math
import statistics
from pathlib import Path

from alzh import raw_mirna

DATA = Path(__file__).with_name("data") / "followup"
TARGET = "hsa-miR-132-3p"
AUTHOR_URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE48nnn/GSE48552/suppl/GSE48552_raw_counts.txt.gz"


def samples():
    with (DATA / "stage-runs.tsv").open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def recount(directory, fastq_dir=None):
    raw_mirna.recount(directory, fastq_dir, rows=samples())


def log_cpm(value, total):
    return math.log2(1e6 * (value + 0.5) / (total + 1))


def analyse(directory, author_matrix=None):
    """Reconstruct donor effects and the complete discovery screen from the count tables."""
    rows = samples()
    index = [r["run"] for r in rows]
    directory = Path(directory)
    with (directory / "rna-qc.tsv").open() as f:
        quality = {
            r["run"]: {k: int(r[k]) for k in raw_mirna.QC}
            for r in csv.DictReader(f, delimiter="\t")
        }
    if set(index) != set(quality):
        raise ValueError("QC must contain the twelve GSE48552 runs")
    counts = {run: {} for run in index}
    with gzip.open(directory / "rna-counts.tsv.gz", "rt") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            counts[row["run"]][row["mirna"]] = int(row["reads"])
    for row in rows:
        q = quality[row["run"]]
        if (
            q["reads"] != int(row["archive_reads"])
            or sum(counts[row["run"]].values()) != q["assigned"]
        ):
            raise ValueError(f"Count or FASTQ read total differs for {row['run']}")
    is_late = [r["group"] == "late" for r in rows]

    def groups(values):
        return [v for v, late in zip(values, is_late) if late], [
            v for v, late in zip(values, is_late) if not late
        ]

    screen = []
    for feature in sorted(set().union(*(c.keys() for c in counts.values()))):
        values = [counts[k].get(feature, 0) for k in index]
        detected = sum(
            v * 1e6 / quality[k]["assigned"] >= 1 for k, v in zip(index, values)
        )
        if detected * 2 < len(rows):
            continue
        obs = [log_cpm(v, quality[k]["assigned"]) for k, v in zip(index, values)]
        screen.append(
            {
                "mirna": feature,
                "detected_donors": detected,
                **raw_mirna.contrast(*groups(obs)),
            }
        )
    raw_mirna.adjust_fdr(screen)
    primary = next(r.copy() for r in screen if r["mirna"] == TARGET)
    donors = []
    for row in rows:
        k = row["run"]
        value = counts[k].get(TARGET, 0)
        donors.append(
            {
                **{
                    field: row[field]
                    for field in (
                        "run",
                        "geo_sample",
                        "author_column",
                        "group",
                        "braak",
                        "age",
                        "sex",
                    )
                },
                **quality[k],
                "target_reads": value,
                "log2_cpm": log_cpm(value, quality[k]["assigned"]),
                "log2_cpm_archive": log_cpm(value, quality[k]["reads"]),
            }
        )
    primary["archive_depth_sensitivity"] = raw_mirna.contrast(
        *groups([r["log2_cpm_archive"] for r in donors])
    )
    audit = None
    if author_matrix is not None:
        with gzip.open(author_matrix, "rt") as f:
            source = list(csv.DictReader(f, delimiter="\t"))
        if not source or not all(r["author_column"] in source[0] for r in rows):
            raise ValueError(
                "Deposited count matrix does not match the GSE48552 libraries"
            )
        by_id = {g["miRNA"]: g for g in source}
        published = []
        rank_agreement = []
        for row, donor in zip(rows, donors):
            k, col = row["run"], row["author_column"]
            total = sum(int(g[col]) for g in source)
            published.append(log_cpm(int(by_id[TARGET][col]), total))
            donor["author_log2_cpm"] = published[-1]
            shared = sorted(
                n
                for n, v in counts[k].items()
                if v and n in by_id and int(by_id[n][col]) > 0
            )
            rho = statistics.correlation(
                raw_mirna.ranks([int(by_id[n][col]) for n in shared]),
                raw_mirna.ranks([counts[k][n] for n in shared]),
            )
            rank_agreement.append(
                {
                    "run": k,
                    "common_positive_features": len(shared),
                    "spearman": rho,
                    "deposited_target_reads": int(by_id[TARGET][col]),
                    "deposited_library_total": total,
                    "author_log2_cpm": published[-1],
                }
            )
        with Path(author_matrix).open("rb") as f:
            digest = hashlib.file_digest(f, "sha256").hexdigest()
        audit = {
            "source": AUTHOR_URL,
            "raw_matrix_sha256": digest,
            "authors_counts_contrast": raw_mirna.contrast(*groups(published)),
            "median_within_donor_rank_correlation": statistics.median(
                r["spearman"] for r in rank_agreement
            ),
            "by_donor": rank_agreement,
        }
    return {
        "study": "GSE48552",
        "tissue": "Prefrontal cortex",
        "contrast": "Braak V/VI minus Braak 0/I",
        "early_control": len(rows) - sum(is_late),
        "late": sum(is_late),
        "reads": sum(r["reads"] for r in donors),
        "assigned": sum(r["assigned"] for r in donors),
        "primary": primary,
        "eligible_mirnas": len(screen),
        "fdr_005": sum(r["q"] <= 0.05 for r in screen),
        "donors": donors,
        "screen": screen,
        "author_audit": audit,
    }
