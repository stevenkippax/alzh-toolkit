"""Inspect trial results and record, verify, resolve and score binary research forecasts."""
from __future__ import annotations

import argparse
from contextlib import closing
import datetime as dt
import hashlib
import json
import math
import os
import re
import sqlite3
import sys
import tempfile
from importlib.resources import files
from pathlib import Path
from urllib.parse import urlparse

from alzh import common
from alzh.sources.trials import CT_API, CT_VERSION

SLATE_VERSION = "alzh-slate/v1"
RESOLUTION_VERSION = "alzh-resolution/v1"


def canonical_bytes(data) -> bytes:
    return json.dumps(data, ensure_ascii=False, sort_keys=True, separators=(",", ":"), allow_nan=False).encode("utf-8")


def digest(data) -> str:
    return hashlib.sha256(canonical_bytes(data)).hexdigest()


def today() -> dt.date:
    return dt.datetime.now(dt.timezone.utc).date()


def day(value: str) -> dt.date:
    if not isinstance(value, str) or not re.fullmatch(r"\d{4}-\d{2}-\d{2}", value):
        raise ValueError(f"Expected YYYY-MM-DD, got {value!r}")
    return dt.date.fromisoformat(value)


def http_url(value: str) -> bool:
    parsed = urlparse(value)
    return parsed.scheme in {"http", "https"} and bool(parsed.hostname)


def read_json(path: Path):
    def unique(pairs):
        parsed = {}
        for key, value in pairs:
            if key in parsed:
                raise ValueError(f"Duplicate JSON key {key!r} in {path}")
            parsed[key] = value
        return parsed
    return json.loads(path.read_text(), object_pairs_hook=unique)


def write_new(path: Path, value) -> None:
    """Atomically publish a complete file; a retry with identical content is a no-op."""
    encoded = json.dumps(value, sort_keys=True, indent=2, ensure_ascii=False, allow_nan=False) + "\n"
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(mode="w", dir=path.parent, delete=False, encoding="utf-8") as tmp:
        tmp_path = Path(tmp.name)
        try:
            tmp.write(encoded)
            tmp.flush()
            os.fsync(tmp.fileno())
            try:
                os.link(tmp_path, path)
            except FileExistsError:
                if path.read_text() != encoded:
                    raise ValueError(f"{path} exists with different contents; choose a new filename") from None
        finally:
            tmp_path.unlink(missing_ok=True)


def require_text(obj: dict, *keys: str) -> None:
    for key in keys:
        if not isinstance(obj.get(key), str) or not obj[key].strip():
            raise ValueError(f"Missing text for {key!r}")


def validate_slate(slate: dict) -> None:
    if slate["format"] != SLATE_VERSION:
        raise ValueError("Unsupported slate format")
    require_text(slate, "slate_id", "forecaster", "method")
    cutoff = day(slate["cutoff"])
    if cutoff > today():
        raise ValueError("A forecast cutoff cannot be in the future")
    questions = slate["questions"]
    if not isinstance(questions, list) or not questions:
        raise ValueError("A slate must contain questions")
    ids = set()
    for q in questions:
        require_text(q, "id", "question", "resolution_rule", "trial_id", "kind")
        if q["id"] in ids or not re.fullmatch(r"NCT\d{8}", q["trial_id"]):
            raise ValueError("Duplicate question ID or invalid trial ID")
        ids.add(q["id"])
        if q["kind"] not in {"registry_results_by", "adjudicated_endpoint"}:
            raise ValueError("Unknown resolution kind")
        if day(q["deadline"]) <= cutoff:
            raise ValueError("Every deadline must follow the cutoff")
        if not isinstance(q["sources"], list) or not q["sources"] or not all(http_url(s) for s in q["sources"]):
            raise ValueError("Provide HTTP source URLs for every question")
    if set(slate["probabilities"]) != ids:
        raise ValueError("Exactly one probability is required for each question")
    for prob in slate["probabilities"].values():
        if type(prob) not in {int, float} or not 0 < prob < 1:
            raise ValueError("Give an unrounded probability strictly between zero and one for finite log loss")


def seal(slate: dict) -> dict:
    validate_slate(slate)
    return {"sha256": digest(slate), "slate": slate}


def verify(receipt: dict, expected: str | None = None) -> dict:
    slate = receipt["slate"]
    calculated = seal(slate)["sha256"]
    if calculated != receipt["sha256"] or expected is not None and calculated != expected:
        raise ValueError("The slate does not match its SHA-256 commitment")
    return slate


def question_hash(slate: dict) -> str:
    # Competitors share question wording, deadlines and cutoff. Model name and forecasts can differ.
    return digest({"cutoff": slate["cutoff"], "questions": sorted(slate["questions"], key=lambda q: q["id"])})


def registry_observation(q: dict, study: dict, observed: dt.date) -> dict | None:
    protocol = study["protocolSection"]
    if protocol["identificationModule"]["nctId"] != q["trial_id"]:
        raise ValueError("The registry returned the wrong study")
    posted = protocol["statusModule"].get("resultsFirstPostDateStruct", {}).get("date")
    deadline = day(q["deadline"])
    if study.get("hasResults") and not posted:
        raise ValueError("Posted results are missing a posting date")
    published = day(posted) if posted else None
    if published and published > observed:
        raise ValueError("Posting date is newer than the registry snapshot")
    if published and published <= deadline:
        outcome, basis, known = 1, "First registry results posted by the deadline.", published
    elif observed > deadline:
        outcome, basis, known = 0, "No first registry results posting by the deadline.", deadline + dt.timedelta(days=1)
    else:
        return None
    return {"id": q["id"], "outcome": outcome, "known_from": known.isoformat(), "reason": basis,
            "source_url": f"{CT_API}/{q['trial_id']}"}


def resolve_registry(slate: dict) -> dict:
    version, _ = common.http("GET", CT_VERSION, cache_days=0)
    release = json.loads(version)["dataTimestamp"]
    observed = day(release[:10])
    checked = {}
    rows = []
    for q in slate["questions"]:
        if q["kind"] == "registry_results_by":
            raw, receipt = common.http("GET", f"{CT_API}/{q['trial_id']}",
                                       params={"fields": "NCTId,HasResults,ResultsFirstPostDate,OverallStatus"}, cache_days=0)
            checked[q["id"]] = receipt["body_sha256"]
            row = registry_observation(q, json.loads(raw), observed)
            if row:
                row["record_sha256"] = receipt["body_sha256"]
                rows.append(row)
    result = {"format": RESOLUTION_VERSION, "question_sha256": question_hash(slate),
              "registry_release": release, "registry_data_date": observed.isoformat(),
              "checked_record_sha256": checked, "observations": rows}
    score(slate, [result])  # enforce chronology, including an outcome already known at cutoff
    return result


def metrics(probabilities: list[float], labels: list[int]) -> dict:
    n = len(labels)
    if not n:
        return {"n": 0, "brier": None, "log_loss": None, "calibration": []}
    buckets = {}
    for p, y in zip(probabilities, labels, strict=True):
        buckets.setdefault(min(int(p * 10), 9), []).append((p, y))
    calibration = [{"lower": b / 10, "upper": (b + 1) / 10, "n": len(samples),
                    "mean_probability": sum(x for x, _ in samples) / len(samples),
                    "observed_rate": sum(y for _, y in samples) / len(samples)} for b, samples in sorted(buckets.items())]
    return {"n": n, "brier": sum((p - y) ** 2 for p, y in zip(probabilities, labels, strict=True)) / n,
            "log_loss": -sum(math.log(p) if y else math.log1p(-p)
                             for p, y in zip(probabilities, labels, strict=True)) / n,
            "calibration": calibration}


def score(slate: dict, resolutions: list[dict]) -> dict:
    questions = {q["id"]: q for q in slate["questions"]}
    resolved, void = {}, set()
    for file in resolutions:
        if file["format"] != RESOLUTION_VERSION or file["question_sha256"] != question_hash(slate):
            raise ValueError("Resolution refers to a different question set or cutoff")
        for r in file["observations"]:
            key = r["id"]
            if key not in questions or key in resolved or key in void:
                raise ValueError(f"Unknown or repeated resolution {key}")
            require_text(r, "source_url", "reason")
            known = day(r["known_from"])
            if not day(slate["cutoff"]) < known <= today() or not http_url(r["source_url"]):
                raise ValueError("Each outcome needs a dated source after cutoff and no later than today")
            y = r["outcome"]
            deadline = day(questions[key]["deadline"])
            if questions[key]["kind"] == "adjudicated_endpoint":
                if y == "void" and known <= deadline or y != "void" and known > deadline:
                    raise ValueError("Adjudicate a binary endpoint by its deadline or mark it void after the deadline")
            elif y == "void" or y == 1 and known > deadline or y == 0 and known <= deadline:
                raise ValueError("Registry posting decisions must respect the question deadline")
            if y == "void":
                void.add(key)
            elif type(y) is int and y in {0, 1}:
                resolved[key] = y
            else:
                raise ValueError("An outcome must be 0, 1 or void")
    pending = sorted(questions.keys() - resolved.keys() - void)
    probabilities = [slate["probabilities"][k] for k in resolved]
    labels = list(resolved.values())
    return {"forecaster": slate["forecaster"], "slate_sha256": digest(slate), "question_sha256": question_hash(slate),
            "total": len(questions), "pending": pending, "void": sorted(void), "outcomes": resolved,
            "scores": metrics(probabilities, labels), "neutral_baseline": metrics([0.5] * len(labels), labels)}


def search_results(db: sqlite3.Connection, term: str, relation: str, limit: int, offset: int) -> dict:
    """Search reported primary comparisons, including neutral or inconclusive studies."""
    if not 1 <= limit <= 200 or offset < 0:
        raise ValueError("Use a limit of 1–200 and a nonnegative offset")
    fragment = """
        FROM trial_result_analyses a JOIN trial_result_measures m USING(trial_id,measure_index)
        JOIN trial_result_records r USING(trial_id)
        WHERE m.measure_type='PRIMARY' AND json_array_length(a.group_ids)=2
        AND (instr(lower(m.title),lower(?))>0 OR instr(lower(r.title),lower(?))>0)
        AND (?='any' OR a.nominal_relation=?)"""
    params = (term, term, relation, relation)
    count = db.execute("SELECT count(*)" + fragment, params).fetchone()[0]
    results = [dict(row) for row in db.execute("""SELECT r.trial_id,r.title AS study,r.url,r.known_from,
        m.title AS measure,m.measure_index,m.time_frame,m.units,m.groups_json,a.group_ids,
        a.analysis_index,a.test_type,a.method,a.estimate_type,a.estimate,a.ci_pct,a.ci_low,a.ci_high,
        a.p_value,a.nominal_relation """ + fragment + """
        ORDER BY r.first_posted DESC,r.trial_id,m.measure_index,a.analysis_index LIMIT ? OFFSET ?""", (*params, limit, offset))]
    for row in results:
        groups = {g["id"]: g.get("title") for g in json.loads(row.pop("groups_json"))}
        row["compared_groups"] = [{"id": gid, "title": groups.get(gid)} for gid in json.loads(row.pop("group_ids"))]
    return {"total_comparisons": count, "offset": offset, "limit": limit, "results": results}


def endpoint_benchmark(db: sqlite3.Connection, cutoff: str) -> dict:
    """Test a historical frequency baseline on later, newly posted Phase 3 result records."""
    day(cutoff)
    rows = db.execute("""
        WITH per_measure AS (
          SELECT m.trial_id,m.measure_index, COUNT(a.analysis_index) AS analyses,
            SUM(a.test_type='SUPERIORITY' AND json_array_length(a.group_ids)=2 AND a.nominal_relation IS NOT NULL) AS usable,
            MAX(a.nominal_relation='below_0.05') AS positive
          FROM trial_result_measures m LEFT JOIN trial_result_analyses a USING(trial_id,measure_index)
          WHERE m.measure_type='PRIMARY' GROUP BY m.trial_id,m.measure_index
        )
        SELECT r.trial_id,r.known_from,r.first_posted,
               MIN(CASE WHEN m.analyses=1 AND m.usable=1 THEN 1 ELSE 0 END) AS eligible,
               MIN(m.positive) AS label
        FROM trial_result_records r LEFT JOIN per_measure m USING(trial_id)
        WHERE instr(','||r.phase||',', ',PHASE3,') > 0
        GROUP BY r.trial_id ORDER BY r.trial_id""").fetchall()
    train = [(nct, label) for nct, known, first, ok, label in rows if ok and known <= cutoff and first]
    test = [(nct, label) for nct, known, first, ok, label in rows if ok and first and first > cutoff]
    probability = (1 + sum(y for _, y in train)) / (2 + len(train))
    labels = [y for _, y in test]
    return {"cutoff": cutoff, "task": "All reported primary measures have a single, two-group superiority analysis "
            "with an interpretable p-value below 0.05. Treatment direction and multiplicity are not inferred.",
            "selection": "Phase 3 with one explicit two-group superiority analysis and an interpretable p-value "
            "for every reported primary measure. Training uses current revisions public by cutoff; test uses "
            "results first posted later. Earlier results revised after the cutoff are omitted.",
            "phase3_result_records": len(rows), "eligible": sum(r[3] for r in rows),
            "train_n": len(train), "train_positive": sum(y for _, y in train),
            "method": "Historical proportion with one pseudo-observation per class",
            "probability": probability, "test_scores": metrics([probability] * len(test), labels),
            "neutral_baseline": metrics([0.5] * len(test), labels),
            "training_ids": [nct for nct, _ in train], "held_out_outcomes": dict(test)}


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="alzh forecast", description=__doc__)
    cmds = parser.add_subparsers(dest="cmd", required=True)
    cmds.add_parser("example", help="print the distributed local reference slate, including its commitment")
    s = cmds.add_parser("seal", help="make a deterministic local SHA-256 commitment")
    s.add_argument("slate", type=Path)
    s.add_argument("output", type=Path)
    v = cmds.add_parser("verify", help="verify a sealed slate, optionally against an independently recorded hash")
    v.add_argument("sealed", type=Path)
    v.add_argument("--sha256")
    raw = cmds.add_parser("canonical", help="emit the exact committed bytes for independent hashing or timestamping")
    raw.add_argument("sealed", type=Path)
    r = cmds.add_parser("resolve", help="check registry posting events and write a resolution snapshot")
    r.add_argument("sealed", type=Path)
    r.add_argument("output", type=Path)
    m = cmds.add_parser("adjudicate", help="record one source-backed human endpoint decision")
    m.add_argument("sealed", type=Path)
    m.add_argument("id")
    m.add_argument("outcome", choices=["0", "1", "void"])
    m.add_argument("output", type=Path)
    m.add_argument("--known-from", required=True)
    m.add_argument("--source-url", required=True)
    m.add_argument("--reason", required=True)
    c = cmds.add_parser("score", help="score only resolved questions, show coverage and the neutral baseline")
    c.add_argument("sealed", type=Path)
    c.add_argument("resolutions", nargs="*", type=Path)
    c.add_argument("--compare", action="append", default=[], type=Path, help="additional sealed entry on the same questions")
    b = cmds.add_parser("backtest", help="evaluate an endpoint-reporting baseline on subsequently posted trial results")
    b.add_argument("--cutoff", required=True)
    t = cmds.add_parser("results", help="read posted arm measurements and all analyses for a trial")
    t.add_argument("trial_id")
    search = cmds.add_parser("search-results", help="find trial primary comparisons by endpoint, study or nominal p-value")
    search.add_argument("term", nargs="?", default="", help="literal substring of an endpoint or study title")
    search.add_argument("--relation", choices=["at_or_above_0.05", "below_0.05", "any"], default="any")
    search.add_argument("--limit", type=int, default=25)
    search.add_argument("--offset", type=int, default=0)
    for opt in (b, t, search):
        opt.add_argument("--db", type=Path, default=common.ROOT / "build" / "alzmap.sqlite")
    a = parser.parse_args(argv)
    try:
        if a.cmd == "example":
            result = json.loads(files("alzh").joinpath("data/forecasts/2026-11-27.json").read_text())
            verify(result)
        elif a.cmd in {"backtest", "results", "search-results"}:
            from alzh.research import read_db
            with closing(read_db(a.db)) as db:
                db.row_factory = sqlite3.Row
                if a.cmd == "search-results":
                    result = search_results(db, a.term, a.relation, a.limit, a.offset)
                elif a.cmd == "backtest":
                    result = endpoint_benchmark(db, a.cutoff)
                else:
                    from alzh.research import result_record
                    result = result_record(db, a.trial_id)
                    if result is None:
                        raise ValueError(f"No posted result in this build for {a.trial_id}")
        elif a.cmd == "seal":
            receipt = seal(read_json(a.slate))
            write_new(a.output, receipt)
            result = {"sha256": receipt["sha256"], "file": str(a.output)}
        else:
            receipt = read_json(a.sealed)
            slate = verify(receipt, getattr(a, "sha256", None))
            if a.cmd == "canonical":
                sys.stdout.buffer.write(canonical_bytes(slate))
                return 0
            if a.cmd == "verify":
                result = {"verified_sha256": receipt["sha256"], "question_sha256": question_hash(slate),
                          "timestamp": "External publication time requires independent evidence."}
            elif a.cmd == "resolve":
                result = resolve_registry(slate)
                write_new(a.output, result)
            elif a.cmd == "adjudicate":
                if not any(q["id"] == a.id and q["kind"] == "adjudicated_endpoint" for q in slate["questions"]):
                    raise ValueError("Select a registered question with kind adjudicated_endpoint")
                result = {"format": RESOLUTION_VERSION, "question_sha256": question_hash(slate),
                          "observations": [{"id": a.id, "outcome": a.outcome if a.outcome == "void" else int(a.outcome),
                                            "known_from": a.known_from, "source_url": a.source_url, "reason": a.reason}]}
                score(slate, [result])
                write_new(a.output, result)
            else:
                outcomes = [read_json(f) for f in a.resolutions]
                result = score(slate, outcomes)
                if a.compare:
                    peers = [verify(read_json(f)) for f in a.compare]
                    if any(question_hash(peer) != question_hash(slate) for peer in peers):
                        raise ValueError("Comparisons require identical questions and cutoff")
                    result = [result, *(score(peer, outcomes) for peer in peers)]
        print(json.dumps(result, indent=2, ensure_ascii=False, allow_nan=False))
        return 0
    except (KeyError, TypeError, ValueError, OSError, RuntimeError, sqlite3.Error) as error:
        parser.exit(2, f"alzh forecast: {error}\n")


if __name__ == "__main__":
    raise SystemExit(main())
