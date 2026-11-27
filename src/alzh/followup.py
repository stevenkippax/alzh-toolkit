"""Replay the open-data follow-up to the three published Alzheimer’s evidence cases."""

import argparse
import csv
import json
import sys
from collections import Counter
from pathlib import Path

from alzh import clinical_validation, stage_mirna

DATA = Path(__file__).with_name("data") / "followup"
VERSION = "0.4.0"
RELEASE = "https://github.com/stevenkippax/alzh-toolkit/releases/tag/v" + VERSION


def table(path):
    with path.open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def trial_replay():
    reviewed = table(DATA / "trial-adjudication.tsv")
    training = clinical_validation.read_trials()
    queue = table(clinical_validation.DATA / "trial-screen.tsv")
    expected = {r["trial"] for r in queue if r["label_status"] == "unreviewed"}
    trials = {r["trial"] for r in reviewed}
    if (
        len(reviewed) != len(trials)
        or trials != expected
        or trials.intersection(r["trial"] for r in training)
    ):
        raise ValueError(
            "The follow-up must cover each previously unscreened trial exactly once"
        )
    predictions = []
    for r in reviewed:
        if r["decision"] not in ("met", "missed") or not r["mechanism"]:
            continue
        predictions.append(
            {
                "trial": r["trial"],
                "drug": r["drug"],
                "mechanism": r["mechanism"],
                "registered": r["first_registered"],
                "outcome": int(r["decision"] == "met"),
                **clinical_validation.estimate(
                    training,
                    r["first_registered"],
                    r["mechanism"],
                    excluded_drug=r["drug"],
                ),
                "neutral": 0.5,
            }
        )
    later = [
        r for r in predictions if r["registered"] >= clinical_validation.TEST_START
    ]
    earlier_panel = []
    for trial in training:
        if trial["registered"] >= clinical_validation.TEST_START:
            earlier_panel.append(
                {
                    **trial,
                    **clinical_validation.estimate(
                        training, trial["registered"], trial["mechanism"], trial["drug"]
                    ),
                    "neutral": 0.5,
                }
            )
    metrics = {}
    for group, rows in [
        ("all_additional", predictions),
        ("original_test_period", later),
        ("original_benchmark", earlier_panel),
        ("combined_same_period", earlier_panel + later),
    ]:
        metrics[group] = {
            "n": len(rows),
            "drugs": len({r["drug"] for r in rows}),
            "met": sum(r["outcome"] for r in rows),
            **{
                key: clinical_validation.scores(rows, key)
                for key in ("p", "base_rate", "neutral")
            },
        }
    return {
        "screened": len(reviewed),
        "screen": dict(Counter(r["screen"] for r in reviewed)),
        "core_decisions": dict(
            Counter(r["decision"] for r in reviewed if r["screen"] == "core")
        ),
        "predictions": predictions,
        "metrics": metrics,
        "method": "Retrospective single-reviewer extension. The original 35 labelled trials are the only training pool. For every additional prediction, retain only prior publications and exclude the whole test drug. Both co-primary endpoints must pass when jointly required. A blank mechanism excludes a mixed, multi-agent or unresolved decision. Primary test period begins "
        + clinical_validation.TEST_START
        + ".",
    }


def trem2():
    rows = table(DATA / "wang-selected-ms4a.tsv")
    covered = [r for r in rows if r["noneur_beta"] not in ("NA", "")]
    lead = next(r for r in covered if r["variant"] == "rs1582763")
    beta, se = float(lead["noneur_beta"]), float(lead["noneur_se"])
    same_marker = next(r for r in covered if r["variant"] == "rs7232")
    return {
        "other_public_markers": table(DATA / "trem2-other-markers.tsv"),
        "wang_rs7232": {
            key: same_marker[key]
            for key in (
                "variant",
                "effect_allele",
                "other_allele",
                "noneur_n",
                "noneur_beta",
                "noneur_se",
                "noneur_p",
            )
        },
        "rsid": lead["variant"],
        "allele": lead["effect_allele"],
        "n": int(lead["noneur_n"]),
        "beta": beta,
        "se": se,
        "approximate_ci95": [beta - 1.96 * se, beta + 1.96 * se],
        "p": float(lead["noneur_p"]),
        "window_grch38": [60_004_475, 60_504_475],
        "selected_rows": len(rows),
        "with_non_european_estimate": len(covered),
        "external_regional_h4": None,
        "source_audit": table(DATA / "trem2-search.tsv"),
        "scope": "Wang et al. Table S5 selects variants with P < 5e-8 in the European analysis. The non-European group provides a separate ancestry-stratum estimate across overlapping recruitment networks. Public individual IDs do not establish cross-paper deduplication. The selection omits the weak variants needed for an independent regional colocalisation.",
    }


def saved_stage(author_matrix=None):
    directory = DATA / "stage"
    result = stage_mirna.analyse(directory, author_matrix)
    result["independent_audit"] = json.loads(
        (directory / "independent-audit.json").read_text()
    )
    if author_matrix is None:
        audit = json.loads((directory / "author-audit.json").read_text())
        result["author_audit"] = audit
        published = {r["run"]: r["author_log2_cpm"] for r in audit["by_donor"]}
        for donor in result["donors"]:
            donor["author_log2_cpm"] = published[donor["run"]]
    return result


def stage_rows(result):
    return [
        {key: value for key, value in feature.items() if key != "leave_one_donor_out"}
        | {
            "leave_one_out_low": feature["leave_one_donor_out"][0],
            "leave_one_out_high": feature["leave_one_donor_out"][1],
        }
        for feature in result["screen"]
    ]


def main(argv):
    p = argparse.ArgumentParser(prog="alzh evidence followup", description=__doc__)
    p.add_argument("case", choices=("trials", "trem2", "stage"))
    p.add_argument("--format", choices=("text", "json", "tsv"), default="text")
    p.add_argument(
        "--recount",
        type=Path,
        metavar="OUT",
        help="count all 12 public GSE48552 FASTQs into OUT",
    )
    p.add_argument(
        "--fastq-dir", type=Path, help="use existing RUN.fastq.gz files for --recount"
    )
    p.add_argument(
        "--author-matrix",
        type=Path,
        help="compare against the original GSE48552 raw_counts.txt.gz matrix",
    )
    args = p.parse_args(argv)
    if (args.recount or args.fastq_dir or args.author_matrix) and args.case != "stage":
        p.error("FASTQ and deposited-matrix options apply to the stage case")
    if args.fastq_dir and not args.recount:
        p.error("--fastq-dir requires --recount")
    if args.case == "trials":
        obj = trial_replay()
        rows = table(DATA / "trial-adjudication.tsv")
        s = obj["metrics"]["original_test_period"]
        message = (
            f"{len(rows)} trials screened, {obj['screen']['core']} core designs. "
            f"The registration-time model scored {s['n']} additional later trials. "
            f"Brier {s['p']['brier']:.3f} versus {s['base_rate']['brier']:.3f} for the historical base rate."
        )
    elif args.case == "trem2":
        obj = trem2()
        rows = table(DATA / "wang-selected-ms4a.tsv")
        message = (
            f"{obj['rsid']} {obj['allele']} in Wang's non-European ancestry group: "
            f"beta {obj['beta']:+.3f}, SE {obj['se']:.3f}, P {obj['p']:.6g}, n={obj['n']}. "
            f"Regional colocalisation remains unresolved."
        )
    else:
        directory = args.recount or DATA / "stage"
        if args.recount:
            stage_mirna.recount(directory, args.fastq_dir)
        obj = (
            saved_stage(args.author_matrix)
            if not args.recount
            else stage_mirna.analyse(directory, args.author_matrix)
        )
        rows = stage_rows(obj)
        primary = obj["primary"]
        message = (
            f"GSE48552: {obj['reads']:,} reads, {obj['late']} late and {obj['early_control']} early-stage donors. "
            f"miR-132-3p median difference {primary['log2_cpm_difference']:+.3f} log2 CPM, exact P {primary['p']:.5g}."
        )
    if args.format == "json":
        print(json.dumps(obj, indent=2, allow_nan=False))
    elif args.format == "tsv":
        writer = csv.DictWriter(
            sys.stdout, rows[0], delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)
    else:
        print(message)
    return 0
