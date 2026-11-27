"""Check the GSE48552 primary count directly in every archived FASTQ and fit donor sensitivities.

Run with Python plus NumPy, SciPy, statsmodels and matplotlib:
python examples/check_stage_mirna.py --fastq-dir DIRECTORY --analysis stage.json --reference human-mature.tsv --out DIRECTORY
"""

import argparse
import csv
import gzip
import itertools
import json
import math
from pathlib import Path

import numpy as np
from scipy import stats
from statsmodels.api import OLS, add_constant
from statsmodels.stats.multitest import multipletests

TARGET = "hsa-miR-132-3p"
ADAPTER = "TGGAATTCTCGGGTGCCAAGGAACTCCAGTCAC"


def direct_count(path, sequence):
    # GEO libraries have 36 cycles. Counting complete sequence lines bypasses the C++ trimmer and reference lookup.
    pattern = ("\n" + (sequence + ADAPTER)[:36] + "\n+").encode()
    tail = b""
    matches = newlines = 0
    with gzip.open(path, "rb") as f:
        while chunk := f.read(4 * 1024 * 1024):
            newlines += chunk.count(b"\n")
            data = tail + chunk
            matches += data.count(pattern)
            tail = data[-(len(pattern) - 1) :]
    if newlines % 4:
        raise ValueError(f"Incomplete FASTQ {path.name}")
    return newlines // 4, matches


def verify(args):
    report = json.loads(args.analysis.read_text())
    donors = report["donors"]
    with args.reference.open() as f:
        seq = dict(csv.reader(f, delimiter="\t"))[TARGET]
    assert 8 <= 36 - len(seq) <= len(ADAPTER)
    direct = []
    for row in donors:
        run = row["run"]
        total, target = direct_count(args.fastq_dir / (run + ".fastq.gz"), seq)
        if (total, target) != (row["reads"], row["target_reads"]):
            raise ValueError(
                f"Independent read count disagrees for {run}: {total}, {target}"
            )
        direct.append({"run": run, "read_count": total, "primary_count": target})
    late = np.array([r["group"] == "late" for r in donors])
    y = np.array([r["log2_cpm"] for r in donors])
    ranks = stats.rankdata(y)
    n = int(late.sum())
    centre = ranks.sum() * n / len(ranks)
    deviation = abs(ranks[late].sum() - centre)
    sums = [sum(group) for group in itertools.combinations(ranks, n)]
    p = sum(abs(s - centre) >= deviation for s in sums) / len(sums)
    effect = float(np.median(y[late]) - np.median(y[~late]))
    if not math.isclose(p, report["primary"]["p"]) or not math.isclose(
        effect, report["primary"]["log2_cpm_difference"]
    ):
        raise ValueError("Exact donor permutation or median difference disagrees")
    screen = report["screen"]
    adjusted = multipletests([r["p"] for r in screen], method="fdr_bh")[1]
    if not np.allclose(adjusted, [r["q"] for r in screen]):
        raise ValueError("Screen-wide multiple-testing correction disagrees")
    age = np.array([int(row["age"]) for row in donors])
    female = np.array([row["sex"] == "female" for row in donors])
    design = add_constant(np.column_stack([late, age - age.mean(), female]))
    fit = OLS(y, design).fit(cov_type="HC3", use_t=True)
    result = {
        "study": report["study"],
        "target": TARGET,
        "fixed_cycle_read_length": 36,
        "direct_read_counts": direct,
        "donor_allocations": len(sums),
        "independent_exact_p": p,
        "independent_median_difference": effect,
        "screen_bh_values_checked": len(screen),
        "age_sex_adjusted_mean_difference": float(fit.params[1]),
        "hc3_t_ci95": fit.conf_int()[1].tolist(),
        "hc3_t_p": float(fit.pvalues[1]),
        "residual_df": int(fit.df_resid),
        "model": "Donor-level OLS. Late minus early adjusted for centered age and recorded sex, HC3 t interval.",
    }
    args.out.mkdir(parents=True, exist_ok=True)
    (args.out / "independent-audit.json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n"
    )
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(6.2, 4.2), layout="constrained")
    for i, (group, color) in enumerate([(False, "#307477"), (True, "#8d4750")]):
        vals = y[late == group]
        dx = np.linspace(-0.15, 0.15, len(vals))
        ax.scatter(
            i + dx, vals, s=54, color=color, linewidth=0.6, edgecolor="white", zorder=3
        )
        ax.plot(
            [i - 0.20, i + 0.20],
            [np.median(vals)] * 2,
            color="#152729",
            linewidth=2,
            zorder=2,
        )
    ax.set(
        xticks=[0, 1],
        xticklabels=["Braak 0 / I\n6 donors", "Braak V / VI\n6 donors"],
        xlim=(-0.5, 1.5),
        ylabel="miR-132-3p abundance (log₂ CPM)",
        title="Prefrontal cortex across pathology stages",
    )
    ax.text(
        0.02,
        -0.18,
        "Each point represents one donor. Bars show group medians.",
        transform=ax.transAxes,
        fontsize=9,
    )
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", alpha=0.18)
    fig.savefig(args.out / "stage-donors.png", dpi=180)
    plt.close(fig)
    print(json.dumps({k: v for k, v in result.items() if k != "direct_read_counts"}))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ["fastq-dir", "analysis", "reference", "out"]:
        parser.add_argument("--" + arg, type=Path, required=True)
    verify(parser.parse_args())
