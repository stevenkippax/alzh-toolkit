"""Replay a mechanism-class predictor at first registration using public primary efficacy outcomes."""

import json
import math
import random
import statistics
from collections import defaultdict
from pathlib import Path

DATA = Path(__file__).with_name("data") / "validation"
TEST_START = "2014-01-01"
PRIOR_STRENGTH = 4


def read_trials():
    return json.loads((DATA / "trial-endpoints.json").read_text())


def estimate(rows, registered, mechanism, excluded_drug=None):
    train = [
        r for r in rows if r["publication"] < registered and r["drug"] != excluded_drug
    ]
    # Each molecule contributes total weight one, regardless of its number of sister trials.
    groups = defaultdict(list)
    for row in train:
        groups[(row["drug"], row["mechanism"])].append(row["outcome"])
    means = {k: statistics.mean(v) for k, v in groups.items()}
    base = (1 + sum(means.values())) / (2 + len(means))
    related = [
        v
        for (drug, family), v in means.items()
        if family == mechanism and family != "Other"
    ]
    return {
        "p": (sum(related) + PRIOR_STRENGTH * base) / (len(related) + PRIOR_STRENGTH),
        "base_rate": base,
        "training_trials": len(train),
        "training_drugs": len(means),
        "same_class_drugs": len(related),
    }


def scores(rows, key):
    prob = [r[key] for r in rows]
    truth = [r["outcome"] for r in rows]
    pos = [p for p, y in zip(prob, truth) if y]
    neg = [p for p, y in zip(prob, truth) if not y]
    return {
        "brier": statistics.mean((p - y) ** 2 for p, y in zip(prob, truth)),
        "log_loss": (
            -statistics.mean(math.log(p if y else 1 - p) for p, y in zip(prob, truth))
            if all((p if y else 1 - p) > 0 for p, y in zip(prob, truth))
            else None
        ),
        "auroc": sum((p > n) + 0.5 * (p == n) for p in pos for n in neg)
        / (len(pos) * len(neg))
        if pos and neg
        else None,
    }


def analyse(rows=None):
    rows = read_trials() if rows is None else rows
    if len({r["trial"] for r in rows}) != len(rows):
        raise ValueError("Duplicate NCT identifier")
    if any(
        r["registered"] >= r["publication"] or r["outcome"] not in (0, 1) for r in rows
    ):
        raise ValueError("Each outcome must be binary and published after registration")
    predictions = []
    for r in sorted(rows, key=lambda r: (r["registered"], r["trial"])):
        if r["registered"] >= TEST_START:
            predictions.append(
                {
                    **r,
                    **estimate(rows, r["registered"], r["mechanism"], r["drug"]),
                    "neutral": 0.5,
                }
            )
    measures = {key: scores(predictions, key) for key in ("p", "base_rate", "neutral")}
    drugs = sorted({r["drug"] for r in predictions})
    blocks = [
        [
            (r["p"] - r["outcome"]) ** 2 - (r["base_rate"] - r["outcome"]) ** 2
            for r in predictions
            if r["drug"] == drug
        ]
        for drug in drugs
    ]
    rng = random.Random(417)
    deltas = sorted(
        statistics.mean(
            v for block in rng.choices(blocks, k=len(blocks)) for v in block
        )
        for _ in range(4000)
    )
    return {
        "question": "Can an Alzheimer’s drug’s mechanism improve prediction of its primary clinical endpoint?",
        "panel_size": len(rows),
        "panel_drugs": len({r["drug"] for r in rows}),
        "holdout": len(predictions),
        "holdout_drugs": len(drugs),
        "holdout_positive": sum(r["outcome"] for r in predictions),
        "test_first_registration_from": TEST_START,
        "metrics": measures,
        "predictions": predictions,
        "brier_difference_cluster_interval": [deltas[99], deltas[3899]],
        "method": "Retrospective registration-time replay. A trial scores 1 only when the publication reports that its prespecified cognitive, functional or global clinical primary success criterion was met versus placebo. Joint co-primary endpoints must both pass. Outcomes enter training only after their paper’s public date. Hold out the entire tested molecule. Give each training drug equal weight. The mechanism estimate shrinks towards the Laplace-smoothed historical drug mean with four prior drug equivalents. Other mechanisms fall back to the base rate.",
        "scope": "Purposively curated, single-reviewer phase 3 and phase 2/3 published trial panel. This is a selected evidence set and retrospective class coding, with publication bias and few successful drugs. Features exclude registry amendments, achieved enrollment and posted results. The 95% percentile interval resamples held-out drugs (4,000 draws); it represents test-sample uncertainty, conditional on the fitted predictions. These values are unsuitable as calibrated probabilities for new trials.",
        "sources": [
            {
                "title": "Trial registry and results",
                "url": "https://clinicaltrials.gov/data-api/about-api",
            },
            {
                "title": "Prior outcome-prediction benchmark, HINT / TOP",
                "url": "https://doi.org/10.1016/j.patter.2022.100445",
            },
        ],
    }


def screen_registry(db):
    """Inventory all registered phase 3 / phase 2–3 posted results, including unlabelled trials."""
    labels = {r["trial"]: r for r in read_trials()}
    query = """
        SELECT r.trial_id,r.title,r.phase,r.status,r.first_posted,
          (SELECT count(*) FROM trial_result_measures m WHERE m.trial_id=r.trial_id
           AND m.measure_type='PRIMARY') AS primary_measures,
          (SELECT count(*) FROM trial_result_analyses a JOIN trial_result_measures m
           USING(trial_id,measure_index) WHERE m.trial_id=r.trial_id
           AND m.measure_type='PRIMARY' AND a.nominal_relation IS NOT NULL) AS reported_primary_p
        FROM trial_result_records r
        WHERE ',' || r.phase || ',' LIKE '%,PHASE3,%' ORDER BY r.trial_id
    """
    return [
        {
            "trial": r[0],
            "title": r[1],
            "phase": r[2],
            "status": r[3],
            "results_posted": r[4],
            "primary_measures": r[5],
            "interpretable_primary_p_values": r[6],
            "label_status": "paper reviewed" if r[0] in labels else "unreviewed",
            "publication": labels.get(r[0], {}).get("source", ""),
            "registry": "https://clinicaltrials.gov/study/" + r[0] + "?tab=results",
        }
        for r in db.execute(query)
    ]


def challenger(rows, submitted):
    expected = {r["trial"] for r in rows}
    if set(submitted) != expected:
        missing = ", ".join(sorted(expected - set(submitted)))
        extra = ", ".join(sorted(set(submitted) - expected))
        raise ValueError(
            f"Need one probability per held-out trial. Missing [{missing}]. Unexpected [{extra}]."
        )
    if any(not math.isfinite(p) or not 0 <= p <= 1 for p in submitted.values()):
        raise ValueError("Probabilities must be finite and between 0 and 1")
    merged = [{**r, "challenger": submitted[r["trial"]]} for r in rows]
    # A certain wrong forecast has infinite log loss. Represent it explicitly in JSON.
    key = "challenger"
    result = scores(merged, key)
    return {
        "n": len(merged),
        "submitted": result,
        "historical_base_rate": scores(merged, "base_rate"),
        "mechanism_model": scores(merged, "p"),
        "design": "Retrospective scores on publicly visible held-out outcomes. This comparison carries no prospective timestamp.",
    }
