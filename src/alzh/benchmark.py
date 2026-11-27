"""Reconstruct earlier genetic signals and match their locations to a held-out GWAS.

The 2026 EADB study posted its preprint in 2025. Its three analyses share cohorts
and count as a single holdout. This is a retrospective comparison from a later
Open Targets release, not a prospectively registered or independent prediction.
"""
from __future__ import annotations

import json
import re
import sqlite3
from collections import Counter, defaultdict
from dataclasses import dataclass

from alzh.build import WINDOW
from alzh.history import PREPRINT_DATE, PREPRINT_URL, iso_date, publication_bound

DEFAULT_CUTOFF = "2025-10-22"
HOLDOUT = ("GCST90704646", "GCST90704647", "GCST90704648")
HOLDOUT_PMIDS = {"41282675", "42237039"}


@dataclass(frozen=True)
class Signal:
    cs_id: str
    chrom: str
    pos: int
    log10p: float
    study: str
    group: str
    pub_date: str | None
    pmid: str | None
    date_precision: str | None = None


def _study_cohorts(db):
    if not any(row[1] == "cohorts" for row in db.execute("PRAGMA table_info(gc_studies)")):
        return {}
    result = {}
    for study, raw in db.execute("SELECT study_id,cohorts FROM gc_studies WHERE cohorts IS NOT NULL"):
        cohorts = {re.sub(r"[^a-z0-9]", "", c.casefold()) for c in json.loads(raw) if isinstance(c, str)}
        result[study] = cohorts - {"other", "others", "na", "nr", "unknown", ""}
    return result


def _cluster(signals):
    clusters = []
    for row in sorted(signals, key=lambda r: (r.chrom, r.pos, r.cs_id)):
        if not clusters or row.chrom != clusters[-1][-1].chrom or row.pos - clusters[-1][-1].pos > WINDOW:
            clusters.append([])
        clusters[-1].append(row)
    return clusters


def _evaluate(training, test_by_chrom):
    rows = []
    for cluster in _cluster(training):
        first, last = cluster[0], cluster[-1]
        matches = [s for s in test_by_chrom[first.chrom] if first.pos - WINDOW <= s.pos <= last.pos + WINDOW]
        lead = min(cluster, key=lambda s: (s.log10p, s.cs_id))
        groups = sorted({s.group for s in cluster})
        rows.append({"locus": f"{first.chrom}:{first.pos}-{last.pos}", "chrom": first.chrom,
                     "start": first.pos, "end": last.pos, "lead_cs_id": lead.cs_id, "lead_pos": lead.pos,
                     "best_log10p": lead.log10p, "groups": groups, "group_count": len(groups),
                     "study_ids": sorted({s.study for s in cluster}), "matched": bool(matches),
                     "holdout_cs_ids": sorted(s.cs_id for s in matches)})
    return rows


def _counts(rows):
    counts = {}
    for name, want_multi in (("multi", True), ("single", False)):
        selected = [r for r in rows if (r["group_count"] >= 2) == want_multi]
        hits = sum(r["matched"] for r in selected)
        counts[name] = {"matched": hits, "total": len(selected), "rate": hits / len(selected) if selected else None}
    return counts


def _ranking(rows, score):
    """Tie-aware AUROC and average precision on a single prespecified candidate universe."""
    strata = defaultdict(lambda: [0, 0])
    positives = sum(r["matched"] for r in rows)
    negatives = len(rows) - positives
    if not positives or not negatives:
        return {"auroc": None, "average_precision": None}
    for row in rows:
        strata[score(row)][0 if row["matched"] else 1] += 1
    tp = fp = 0
    ap = auc_area = 0.0
    for _, (added_tp, added_fp) in sorted(strata.items(), reverse=True):
        # Trapezoids across tied scores give tied positive/negative pairs half credit.
        auc_area += added_fp * (tp + added_tp / 2)
        tp += added_tp
        fp += added_fp
        ap += added_tp / positives * tp / (tp + fp)
    return {"auroc": auc_area / (positives * negatives), "average_precision": ap}


def replication_benchmark(db: sqlite3.Connection, cutoff: str = DEFAULT_CUTOFF) -> dict:
    cutoff = iso_date(cutoff)
    if cutoff >= PREPRINT_DATE:
        raise ValueError(f"cutoff must precede the public EADB preprint of {PREPRINT_DATE}")
    cols = {r[1] for r in db.execute("PRAGMA table_info(gwas_studies)")}
    precision = "s.pub_date_precision" if "pub_date_precision" in cols else "NULL"
    rows = [Signal(*row) for row in db.execute(f"""SELECT c.cs_id, CAST(c.chrom AS TEXT), c.pos,
        c.log10p, s.study_id, s.group_key, s.pub_date, CAST(s.pmid AS TEXT), {precision}
        FROM credible_sets c JOIN gwas_studies s USING(study_id)
        WHERE s.role='primary' AND c.gw=1 AND c.chrom IS NOT NULL AND c.pos>0""")]
    holdout_rows = [r for r in rows if r.study in HOLDOUT]
    result = {"task": "EADB locus recurrence", "cutoff": cutoff, "cutoff_inclusive": True,
              "preprint_date": PREPRINT_DATE, "preprint_url": PREPRINT_URL, "window_bp": WINDOW,
              "publication_url": "https://doi.org/10.1038/s41588-026-02583-1", "holdout_studies": list(HOLDOUT),
              "interpretation": "Retrospective positional recurrence in a later Open Targets release. "
              "First-author groups can share participants. Different ancestry, sample size and "
              "linkage disequilibrium can change whether a signal reaches significance."}
    missing = sorted(set(HOLDOUT) - {r.study for r in holdout_rows})
    if missing:
        return {**result, "status": "unavailable", "reason": "Missing held-out genome-wide signals", "missing": missing}
    test_by_chrom = defaultdict(list)
    for r in holdout_rows:
        test_by_chrom[r.chrom].append(r)
    candidates = [r for r in rows if r.study not in HOLDOUT and r.pmid not in HOLDOUT_PMIDS]
    training = []
    undated = set()
    for r in candidates:
        date_info = publication_bound(r.pub_date, r.date_precision)
        if date_info is None:
            undated.add(r.study)
            continue
        if date_info[0] <= cutoff and r.group:
            training.append(r)
    if not training:
        return {**result, "status": "unavailable", "reason": "No eligible historical signals at this cutoff"}
    loci = _evaluate(training, test_by_chrom)
    studies = {r.study for r in training}
    cohorts = _study_cohorts(db)
    holdout_cohorts = set().union(*(cohorts.get(s, set()) for s in HOLDOUT))
    shared = {s: sorted(cohorts[s] & holdout_cohorts) for s in sorted(studies)
              if cohorts.get(s, set()) & holdout_cohorts}
    # Recluster after exclusion. Removing labels from already-built loci would leave
    # genomic intervals and group memberships influenced by the excluded studies.
    sensitivity = _evaluate([r for r in training if r.study not in shared], test_by_chrom)
    by_group = Counter(r["groups"][0] for r in loci if r["group_count"] == 1)
    by_group_hits = Counter(r["groups"][0] for r in loci if r["group_count"] == 1 and r["matched"])
    matched_holdout = {cs for r in loci for cs in r["holdout_cs_ids"]}
    outcome_clusters = _cluster(holdout_rows)
    result["ranking"] = {
        "candidate_loci": len(loci),
        "outcome_prevalence": sum(r["matched"] for r in loci) / len(loci),
        "two_group_rule": _ranking(loci, lambda r: int(r["group_count"] >= 2)),
        "first_author_group_count": _ranking(loci, lambda r: r["group_count"]),
        "strongest_p_value": _ranking(loci, lambda r: -r["best_log10p"]),
        "interpretation": "Higher scores rank earlier loci more likely to match EADB. Average precision "
                          "for a constant score equals the outcome prevalence. Signals absent before "
                          "the cutoff are outside this candidate set."
    }
    result.update({"status": "evaluated", "training_studies": len(studies), "training_signals": len(training),
                   "holdout_signals": len(holdout_rows), "holdout_loci": len(outcome_clusters),
                   "holdout_loci_without_earlier_match": sum(not any(s.cs_id in matched_holdout for s in cl)
                                                              for cl in outcome_clusters),
                   "excluded_undated_studies": sorted(undated), "groups": _counts(loci),
                   "single_group_breakdown": [{"group": g, "total": n, "matched": by_group_hits[g]}
                                              for g, n in sorted(by_group.items(), key=lambda item: (-item[1], item[0]))],
                   "cohort_sensitivity": {"method": "Exclude training studies listing a cohort name also "
                       "listed by a held-out study, then recluster. Missing cohort metadata stays eligible. "
                       "Names cannot establish participant independence.",
                       "documented_overlap": shared, "missing_training_cohorts": sorted(s for s in studies if not cohorts.get(s)),
                       "holdout_named_cohorts": sorted(holdout_cohorts),
                       "groups": _counts(sensitivity) if holdout_cohorts else None},
                   "loci": loci})
    return result
