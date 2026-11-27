"""Plot the 29 donor measurements for the primary brain miRNA (requires matplotlib)."""

import argparse
import csv
import gzip
import math
import statistics
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
from matplotlib import pyplot as plt

from alzh.raw_mirna import DATA, TARGETS, inputs


def plot(out, data):
    with (data / "rna-qc.tsv").open() as f:
        totals = {
            r["run"]: int(r["molecules"]) for r in csv.DictReader(f, delimiter="\t")
        }
    with gzip.open(data / "rna-counts.tsv.gz", "rt") as f:
        values = {
            r["run"]: int(r["molecules"])
            for r in csv.DictReader(f, delimiter="\t")
            if r["mirna"] == TARGETS[0]
        }
    rows = inputs()
    fig, axes = plt.subplots(1, 2, figsize=(8, 3.9), sharey=True, layout="constrained")
    for ax, (study, region) in zip(
        axes, [("GSE309036", "Temporal cortex"), ("GSE153284", "Prefrontal cortex")]
    ):
        ax.spines[["right", "top", "left"]].set_visible(False)
        ax.grid(axis="y", color="#e1e4dc", linewidth=0.7)
        ax.set_axisbelow(True)
        labels = []
        for i, (group, color) in enumerate([("control", "#44675d"), ("AD", "#a14f32")]):
            r = [s["run"] for s in rows if s["study"] == study and s["group"] == group]
            y = sorted(
                math.log2(1e6 * (values.get(run, 0) + 0.5) / (totals[run] + 1))
                for run in r
            )
            # Deterministic horizontal offsets only separate close donor values on the plot.
            offsets = [-0.13, 0.07, -0.03, 0.14, -0.08, 0.10, -0.16, 0.02, -0.01, 0.16]
            ax.scatter(
                [i + offsets[j] for j in range(len(r))],
                y,
                s=39,
                color=color,
                alpha=0.85,
                edgecolor="white",
                linewidth=0.6,
                zorder=3,
            )
            median = statistics.median(y)
            ax.hlines(
                median, i - 0.22, i + 0.22, linewidth=2, color="#242d28", zorder=4
            )
            labels.append(f"{group if group == 'AD' else 'Control'}\n(n={len(r)})")
        ax.set_xticks([0, 1], labels)
        ax.set_xlim(-0.5, 1.5)
        ax.set_title(f"{region}\n{study}", loc="left", fontsize=12)
        ax.tick_params(length=0, pad=5)
    axes[0].set_ylabel("miR-132-3p · log₂ counts per million")
    fig.savefig(out, dpi=170, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output", type=Path)
    p.add_argument("--data", type=Path, default=DATA)
    a = p.parse_args()
    plot(a.output, a.data)
