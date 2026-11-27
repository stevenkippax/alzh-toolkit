"""Posted Alzheimer Disease outcome measurements and statistical analyses from ClinicalTrials.gov."""
from __future__ import annotations

import argparse
import re
from decimal import Decimal

from alzh.common import Part
from alzh.sources.trials import CONDITION, CT_API, CT_VERSION

SOURCE = "ctgov_results"
FIELDS = ("NCTId,BriefTitle,OverallStatus,Phase,WhyStopped,HasResults,ResultsFirstPostDate,"
          "LastUpdatePostDate,OutcomeMeasure,AdverseEventsModule")
SCHEMA = """
CREATE TABLE trial_result_records (
 trial_id TEXT PRIMARY KEY, title TEXT, status TEXT, phase TEXT, why_stopped TEXT,
 first_posted TEXT, known_from TEXT, url TEXT, source_id TEXT);
CREATE TABLE trial_result_measures (
 trial_id TEXT, measure_index INTEGER, measure_type TEXT, title TEXT, time_frame TEXT,
 units TEXT, param_type TEXT, dispersion_type TEXT, population TEXT, reporting_status TEXT,
 description TEXT, groups_json TEXT, denominators_json TEXT, known_from TEXT, source_id TEXT,
 PRIMARY KEY(trial_id, measure_index));
CREATE TABLE trial_result_analyses (
 trial_id TEXT, measure_index INTEGER, analysis_index INTEGER, group_ids TEXT, method TEXT,
 test_type TEXT, estimate_type TEXT, estimate TEXT, p_value TEXT, ci_pct TEXT, ci_low TEXT,
 ci_high TEXT, nominal_relation TEXT, details_json TEXT, known_from TEXT, source_id TEXT,
 PRIMARY KEY(trial_id, measure_index, analysis_index));
CREATE TABLE trial_result_values (
 trial_id TEXT, measure_index INTEGER, class_index INTEGER, category_index INTEGER, value_index INTEGER,
 class_label TEXT, category_label TEXT, group_id TEXT, value TEXT, spread TEXT, lower_limit TEXT,
 upper_limit TEXT, comment TEXT, known_from TEXT, source_id TEXT,
 PRIMARY KEY(trial_id, measure_index, class_index, category_index, value_index));
CREATE TABLE trial_safety_groups (
 trial_id TEXT, group_id TEXT, title TEXT, time_frame TEXT, frequency_threshold TEXT,
 deaths_affected INTEGER, deaths_at_risk INTEGER, serious_affected INTEGER, serious_at_risk INTEGER,
 other_affected INTEGER, other_at_risk INTEGER, known_from TEXT, source_id TEXT,
 PRIMARY KEY(trial_id,group_id));
CREATE TABLE trial_safety_events (
 trial_id TEXT, event_type TEXT, event_index INTEGER, group_id TEXT, term TEXT, organ_system TEXT,
 vocabulary TEXT, assessment_type TEXT, num_events INTEGER, num_affected INTEGER, num_at_risk INTEGER,
 known_from TEXT, source_id TEXT, PRIMARY KEY(trial_id,event_type,event_index,group_id));
"""


def nominal_relation(raw: str | None) -> str | None:
    """Compare the reported p-value to 0.05 only where the reported bound proves the relation."""
    match = re.fullmatch(r"\s*(<=|>=|<|>|=|≤|≥)?\s*((?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?)\s*", raw or "")
    if not match:
        return None
    op, digits = match.groups()
    value, threshold = Decimal(digits), Decimal("0.05")
    if not 0 <= value <= 1:
        return None
    if op in {None, "="}:
        return "below_0.05" if value < threshold else "at_or_above_0.05"
    if op == "<" and value <= threshold or op in {"<=", "≤"} and value < threshold:
        return "below_0.05"
    if op in {">", ">=", "≥"} and value >= threshold:
        return "at_or_above_0.05"
    return None


def extract(study: dict, snapshot_day: str) -> dict[str, list[dict]]:
    """Keep record-local group IDs, strata, denominators and source strings intact."""
    protocol = study["protocolSection"]
    ident, status = protocol["identificationModule"], protocol["statusModule"]
    nct = ident["nctId"]
    # Later edits can change any result. Only the complete current record revision is dated here.
    known = (status.get("lastUpdatePostDateStruct") or {}).get("date") or snapshot_day
    common = {"trial_id": nct, "known_from": known, "source_id": SOURCE}
    record = {**common, "title": ident["briefTitle"], "status": status.get("overallStatus"),
              "phase": ",".join(protocol.get("designModule", {}).get("phases", [])),
              "why_stopped": status.get("whyStopped"),
              "first_posted": (status.get("resultsFirstPostDateStruct") or {}).get("date"),
              "url": f"https://clinicaltrials.gov/study/{nct}?tab=results"}
    measures, analyses, values = [], [], []
    results = study.get("resultsSection", {}).get("outcomeMeasuresModule", {}).get("outcomeMeasures", [])
    for mi, m in enumerate(results, 1):
        base = {**common, "measure_index": mi}
        measures.append({**base, "measure_type": m.get("type"), "title": m.get("title"),
                         "time_frame": m.get("timeFrame"), "units": m.get("unitOfMeasure"),
                         "param_type": m.get("paramType"), "dispersion_type": m.get("dispersionType"),
                         "population": m.get("populationDescription"), "reporting_status": m.get("reportingStatus"),
                         "description": m.get("description"), "groups_json": m.get("groups", []),
                         "denominators_json": m.get("denoms", [])})
        for ai, a in enumerate(m.get("analyses", []), 1):
            analyses.append({**base, "analysis_index": ai, "group_ids": a.get("groupIds", []),
                             "method": a.get("statisticalMethod"), "test_type": a.get("nonInferiorityType"),
                             "estimate_type": a.get("paramType"), "estimate": a.get("paramValue"),
                             "p_value": a.get("pValue"), "ci_pct": a.get("ciPctValue"),
                             "ci_low": a.get("ciLowerLimit"), "ci_high": a.get("ciUpperLimit"),
                             "nominal_relation": nominal_relation(a.get("pValue")), "details_json": a})
        for ci, cl in enumerate(m.get("classes", []), 1):
            for ki, cat in enumerate(cl.get("categories", []), 1):
                for vi, val in enumerate(cat.get("measurements", []), 1):
                    values.append({**base, "class_index": ci, "category_index": ki, "value_index": vi,
                                   "class_label": cl.get("title"), "category_label": cat.get("title"),
                                   "group_id": val.get("groupId"), "value": val.get("value"),
                                   "spread": val.get("spread"), "lower_limit": val.get("lowerLimit"),
                                   "upper_limit": val.get("upperLimit"), "comment": val.get("comment")})
    safety = study.get("resultsSection", {}).get("adverseEventsModule", {})
    safety_groups, safety_events = [], []
    for g in safety.get("eventGroups", []):
        safety_groups.append({**common, "group_id": g["id"], "title": g.get("title"),
                              "time_frame": safety.get("timeFrame"), "frequency_threshold": safety.get("frequencyThreshold"),
                              "deaths_affected": g.get("deathsNumAffected"), "deaths_at_risk": g.get("deathsNumAtRisk"),
                              "serious_affected": g.get("seriousNumAffected"), "serious_at_risk": g.get("seriousNumAtRisk"),
                              "other_affected": g.get("otherNumAffected"), "other_at_risk": g.get("otherNumAtRisk")})
    for field, kind in (("seriousEvents", "serious"), ("otherEvents", "other")):
        for i, event in enumerate(safety.get(field, []), 1):
            for stat in event.get("stats", []):
                safety_events.append({**common, "event_type": kind, "event_index": i, "group_id": stat["groupId"],
                                      "term": event.get("term"), "organ_system": event.get("organSystem"),
                                      "vocabulary": event.get("sourceVocabulary"), "assessment_type": event.get("assessmentType"),
                                      "num_events": stat.get("numEvents"), "num_affected": stat.get("numAffected"),
                                      "num_at_risk": stat.get("numAtRisk")})
    return {"trial_safety_groups": safety_groups, "trial_safety_events": safety_events,
            "trial_result_records": [record], "trial_result_measures": measures,
            "trial_result_analyses": analyses, "trial_result_values": values}


def run(limit: int | None = None) -> None:
    if limit is not None and limit < 1:
        raise ValueError("limit must be a positive number of studies")
    part = Part("trial_results")
    part.source(SOURCE, name="ClinicalTrials.gov posted outcome results", url=CT_API,
                licence="ClinicalTrials.gov Terms and Conditions (attribution; third-party rights may apply)",
                redistribution="open", notes="Registry results normalised to tables; p-value strings compared "
                "to 0.05 without direction or multiplicity adjustment. https://clinicaltrials.gov/about-site/terms-conditions")
    timestamp = part.get(SOURCE, CT_VERSION, cache_days=0)["dataTimestamp"]
    part.db.execute("UPDATE _sources SET version=?", (timestamp,))
    part.exec(SCHEMA)
    params = {"query.cond": CONDITION, "filter.advanced": "AREA[HasResults]true", "fields": FIELDS,
              "format": "json", "pageSize": min(40, limit or 40), "countTotal": "true"}
    seen, expected = set(), None
    while True:
        page = part.get(SOURCE, CT_API, params=params.copy(), cache_days=0, pause=0.15)
        if expected is None:
            expected = min(limit or page["totalCount"], page["totalCount"])
        for study in page["studies"]:
            if len(seen) == expected:
                break
            tables = extract(study, timestamp[:10])
            nct = tables["trial_result_records"][0]["trial_id"]
            if nct in seen:
                raise ValueError(f"Registry pagination repeated {nct}; retry the fetch")
            seen.add(nct)
            for table, rows in tables.items():
                part.insert(table, rows)
        if len(seen) == expected or not page.get("nextPageToken"):
            break
        params["pageToken"] = page["nextPageToken"]
    if len(seen) != expected or part.get(SOURCE, CT_VERSION, cache_days=0)["dataTimestamp"] != timestamp:
        raise RuntimeError("Registry release changed or results were incomplete during pagination; retry the fetch")
    part.close()


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--limit", type=int, help="build a partial result set with the first N registry records")
    run(parser.parse_args(argv).limit)


if __name__ == "__main__":
    main()
