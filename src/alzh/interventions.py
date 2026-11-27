"""Replay the 12-trial Alzheimer’s intervention evidence release."""

import argparse
import csv
import hashlib
import io
import json
import sys
from pathlib import Path

DATA = Path(__file__).parent / "data" / "interventions"
ASSETS = (
    "trials.json",
    "registry-facts.json",
    "paper-facts.json",
    "source-receipts.json",
    "methods.md",
)


def _read(name):
    return json.loads((DATA / name).read_bytes())


def _json(data):
    return (json.dumps(data, ensure_ascii=False, indent=2) + "\n").encode("utf-8")


def _tsv(rows):
    stream = io.StringIO(newline="")
    writer = csv.DictWriter(
        stream, fieldnames=rows[0].keys(), delimiter="\t", lineterminator="\n"
    )
    writer.writeheader()
    writer.writerows(rows)
    return stream.getvalue().encode("utf-8")


def _keep(record, fields):
    return {key: record[key] for key in fields.split() if key in record}


def _registry_facts(folder, specs, receipts):
    """Project facts from the exact source revisions used at release."""
    captures = {}
    for spec in specs:
        nct = spec["id"]
        raw = (folder / f"{nct}.json").read_bytes()
        receipt = receipts["records"][nct]
        if hashlib.sha256(raw).hexdigest() != receipt["sha256"]:
            raise ValueError(
                f"{nct} differs from the pinned API revision. Use the bundled projection for an offline replay."
            )
        record = json.loads(raw)
        if record["protocolSection"]["identificationModule"]["nctId"] != nct:
            raise ValueError(f"Registry identifier mismatch for {nct}")
        results = record.get("resultsSection")
        if bool(results) != receipt["has_results"]:
            raise ValueError(f"Registry results availability mismatch for {nct}")
        if not results:
            continue
        registry = spec["registry"]
        flow = results["participantFlowModule"]["periods"][0]
        (start,) = (m for m in flow["milestones"] if m["type"] == "STARTED")
        selected_groups = {a["group"] for a in spec["arms"]}
        event_module = results["adverseEventsModule"]
        captures[nct] = {
            "flow": {
                f["groupId"]: int(f["numSubjects"])
                for f in start["achievements"]
                if int(f["groupId"][2:]) in selected_groups
            },
            "safety": [
                _keep(
                    g,
                    "id seriousNumAffected seriousNumAtRisk deathsNumAffected deathsNumAtRisk",
                )
                for g in event_module["eventGroups"]
                if int(g["id"][2:]) in selected_groups
            ],
            "endpoints": {},
        }
        capture = captures[nct]
        if "aria_event" in registry:
            (event,) = (
                e
                for e in event_module.get("otherEvents", [])
                if e["term"] == registry["aria_event"]
            )
            capture["aria"] = [
                _keep(s, "groupId numAffected numAtRisk")
                for s in event["stats"]
                if int(s["groupId"][2:]) in selected_groups
            ]
        outcomes = results["outcomeMeasuresModule"]["outcomeMeasures"]
        for selector in registry["outcomes"]:
            index = selector["index"]
            measure = outcomes[index]
            if selector["match"].casefold() not in measure["title"].casefold():
                raise ValueError(
                    f"{nct} outcome index {index} does not match {selector['match']!r}"
                )
            capture["endpoints"][str(index)] = {
                **_keep(measure, "type paramType dispersionType"),
                "groups": [g["id"] for g in measure["groups"]],
                "counts": [_keep(d, "units counts") for d in measure.get("denoms", [])],
                "classes": [
                    {
                        "label": cl.get("title", ""),
                        "categories": [
                            {
                                "label": cat.get("title", ""),
                                "values": [
                                    _keep(
                                        v, "groupId value spread lowerLimit upperLimit"
                                    )
                                    for v in cat.get("measurements", [])
                                ],
                            }
                            for cat in cl.get("categories", [])
                        ],
                    }
                    for cl in measure.get("classes", [])
                ],
                "analyses": [
                    _keep(
                        a,
                        "groupIds paramType paramValue pValue ciPctValue ciLowerLimit ciUpperLimit",
                    )
                    for a in measure.get("analyses", [])
                ],
            }
    return captures


def _measurement(arm, value, denominator, visit, spread=None, lower=None, upper=None):
    return {
        "arm": arm,
        "value": value,
        "denominator": denominator,
        "visit": visit,
        "spread": spread,
        "lower": lower,
        "upper": upper,
    }


def _contrast(arm, comparator, value, lower, upper, level, p, statistic):
    return {
        "arm": arm,
        "comparator": comparator,
        "estimate": value,
        "ci_lower": lower,
        "ci_upper": upper,
        "ci_level": level,
        "p": p,
        "statistic": statistic,
    }


def _registry_endpoint(spec, selector, raw):
    groups = {f"OG{a['group']:03d}": a["id"] for a in spec["arms"]}
    if set(raw["groups"]) != groups.keys():
        raise ValueError(f"{spec['id']} outcome groups do not match selected arms")
    (placebo,) = (g for g, arm in groups.items() if arm == "placebo")
    denom = {}
    for d in raw["counts"]:
        if d["units"].casefold() == "participants":
            for c in d["counts"]:
                denom[c["groupId"]] = int(c["value"])

    measurements = []
    for cl in raw["classes"]:
        if "class" in selector and cl["label"] != selector["class"]:
            continue
        for cat in cl["categories"]:
            visit = selector["visit"] or cl["label"]
            if cat["label"]:
                raise ValueError(
                    f"{spec['id']} requires a categorical outcome selector"
                )
            for v in cat["values"]:
                measurements.append(
                    _measurement(
                        groups[v["groupId"]],
                        v["value"],
                        denom.get(v["groupId"]),
                        visit=visit,
                        spread=v.get("spread"),
                        lower=v.get("lowerLimit"),
                        upper=v.get("upperLimit"),
                    )
                )
    if not measurements:
        raise ValueError(f"{spec['id']} has no measurements at {selector['name']}")
    contrasts = []
    if not selector.get("paper_contrasts"):
        for a in raw["analyses"]:
            (active,) = (g for g in a["groupIds"] if g != placebo)
            if placebo not in a["groupIds"]:
                raise ValueError(
                    f"{spec['id']} has a contrast without the selected placebo"
                )
            contrasts.append(
                _contrast(
                    groups[active],
                    "placebo",
                    a.get("paramValue"),
                    a.get("ciLowerLimit"),
                    a.get("ciUpperLimit"),
                    a.get("ciPctValue"),
                    a.get("pValue"),
                    a.get("paramType"),
                )
            )
    identity = (
        f"resultsSection.outcomeMeasuresModule.outcomeMeasures[{selector['index']}]"
    )
    return {
        **_keep(selector, "key name domain unit visit population interpretation"),
        "role": raw["type"].lower(),
        "statistic": selector.get(
            "statistic", raw["paramType"].replace("_", " ").lower()
        ),
        "dispersion": raw.get("dispersionType"),
        "measurements": measurements,
        "contrasts": contrasts,
        "source": {
            "kind": "ClinicalTrials.gov",
            "url": _registry_url(spec["id"]),
            "locator": identity,
        },
    }


def _registry_url(nct):
    return f"https://clinicaltrials.gov/study/{nct}?tab=results"


def _paper_source(spec, locator):
    return {
        "kind": "Primary publication",
        "url": spec["publication"],
        "locator": locator,
    }


def _paper_endpoint(spec, entry):
    return {
        **_keep(
            entry, "key name domain unit visit population interpretation role statistic"
        ),
        "dispersion": None,
        "measurements": [
            _measurement(arm, value, denom, visit=entry["visit"])
            for arm, value, denom in entry.get("measurements", [])
        ],
        "contrasts": [
            _contrast(arm, "placebo", value, lo, hi, level, p, statistic)
            for arm, value, lo, hi, level, p, statistic in entry.get("contrasts", [])
        ],
        "source": _paper_source(spec, entry["locator"]),
    }


def _harm(arm, name, events, denominator, window, source):
    if (
        denominator is not None
        and events is not None
        and not 0 <= events <= denominator
    ):
        raise ValueError(f"Impossible count for {arm}, {name}: {events}/{denominator}")
    return {
        "arm": arm,
        "name": name,
        "affected": events,
        "denominator": denominator,
        "window": window,
        "source": source,
    }


def _trial(spec, facts, paper, receipt):
    nct = spec["id"]
    arms, endpoints, harms = [], [], []
    registry_url = _registry_url(nct)
    if facts:
        for a in spec["arms"]:
            group = a["group"]
            fg, eg = f"FG{group:03d}", f"EG{group:03d}"
            (safety,) = (s for s in facts["safety"] if s["id"] == eg)
            arms.append(
                {
                    **_keep(a, "id label regimen"),
                    "flow_count": facts["flow"][fg],
                    "flow_basis": "Started, registry participant flow",
                    "flow_source": {
                        "kind": "ClinicalTrials.gov",
                        "url": registry_url,
                        "locator": f"resultsSection.participantFlowModule.periods[0], STARTED, {fg}",
                    },
                }
            )
            for name, numerator, denominator, window in (
                (
                    "Serious adverse events",
                    "seriousNumAffected",
                    "seriousNumAtRisk",
                    spec["safety_window"],
                ),
                (
                    "All-cause deaths",
                    "deathsNumAffected",
                    "deathsNumAtRisk",
                    spec.get("death_window", spec["safety_window"]),
                ),
            ):
                source = {
                    "kind": "ClinicalTrials.gov",
                    "url": registry_url,
                    "locator": f"resultsSection.adverseEventsModule.eventGroups, {eg}, {numerator}/{denominator}",
                }
                harms.append(
                    _harm(
                        a["id"],
                        name,
                        safety.get(numerator),
                        safety.get(denominator),
                        window,
                        source,
                    )
                )
            if "aria" in facts:
                (row,) = (s for s in facts["aria"] if s["groupId"] == eg)
                source = {
                    "kind": "ClinicalTrials.gov",
                    "url": registry_url,
                    "locator": f"resultsSection.adverseEventsModule.otherEvents, {spec['registry']['aria_event']}, {eg}",
                }
                harms.append(
                    _harm(
                        a["id"],
                        "ARIA-E (reported AE)",
                        row.get("numAffected"),
                        row.get("numAtRisk"),
                        spec["safety_window"],
                        source,
                    )
                )
        for item in spec["registry"]["outcomes"]:
            endpoints.append(
                _registry_endpoint(spec, item, facts["endpoints"][str(item["index"])])
            )
    else:
        for a, count in zip(spec["arms"], paper["randomized_arms"], strict=True):
            arms.append(
                {
                    **_keep(a, "id label regimen"),
                    "flow_count": count,
                    "flow_basis": "Randomized, publication",
                    "flow_source": _paper_source(spec, paper["randomized_locator"]),
                }
            )

    arms_by_id = {a["id"] for a in arms}
    for entry in paper.get("endpoints", []):
        result = _paper_endpoint(spec, entry)
        existing = next((e for e in endpoints if e["key"] == result["key"]), None)
        if existing is None:
            endpoints.append(result)
        elif (
            result["contrasts"]
            and not existing["contrasts"]
            and not result["measurements"]
        ):
            existing["contrasts"] = result["contrasts"]
            existing["contrast_source"] = result["source"]
            existing["contrast_population"] = result["population"]
        else:
            raise ValueError(f"Ambiguous merge for {nct}, {result['key']}")
    endpoints.sort(key=lambda e: (e["domain"] != "clinical", e["role"] != "primary"))
    for name, locator, window, counts in paper.get("harms", []):
        for a, (events, denominator) in zip(arms, counts, strict=True):
            harms.append(
                _harm(
                    a["id"],
                    name,
                    events,
                    denominator,
                    window,
                    _paper_source(spec, locator),
                )
            )

    # MRI-evaluable ARIA-E has a different denominator from the AE table.
    for e in endpoints:
        if e["domain"] == "safety":
            for m in e["measurements"]:
                harms.append(
                    _harm(
                        m["arm"],
                        e["name"],
                        int(m["value"]),
                        m["denominator"],
                        e["visit"],
                        e["source"],
                    )
                )
        if any(m["arm"] not in arms_by_id for m in e["measurements"]):
            raise ValueError(f"Unrecognised measurement arm in {nct}, {e['key']}")
        if any(
            c["arm"] not in arms_by_id or c["arm"] == c["comparator"]
            for c in e["contrasts"]
        ):
            raise ValueError(f"Unrecognised treatment comparison in {nct}, {e['key']}")

    return {
        **{k: v for k, v in spec.items() if k not in {"registry", "arms"}},
        "registry_url": registry_url,
        "registry_last_update": receipt["last_update"],
        "arms": arms,
        "endpoints": [e for e in endpoints if e["domain"] != "safety"],
        "harms": harms,
    }


def report(registry_dir=None):
    spec = _read("trials.json")
    receipts = _read("source-receipts.json")
    facts = _read("registry-facts.json")
    if registry_dir is not None:
        actual = _registry_facts(registry_dir, spec["trials"], receipts)
        if actual != facts:
            raise ValueError(
                "The raw API revisions do not reproduce the bundled registry facts"
            )
    papers = _read("paper-facts.json")
    return {
        "release": spec["release"],
        "registry_snapshot": {k: v for k, v in receipts.items() if k != "records"},
        "trials": [
            _trial(
                t,
                facts.get(t["id"]),
                papers.get(t["id"], {}),
                receipts["records"][t["id"]],
            )
            for t in spec["trials"]
        ],
    }


def _rows(data):
    tables = {
        name: [] for name in ("trials", "arms", "measurements", "contrasts", "harms")
    }
    for t in data["trials"]:
        ident = {"trial": t["id"]}
        tables["trials"].append(
            {
                **ident,
                **_keep(
                    t,
                    "name drug category mechanism stage phase readout decision randomized_total "
                    "clinical_summary biology_summary interpretation population_note publication "
                    "registry_url registry_last_update",
                ),
            }
        )
        for a in t["arms"]:
            s = a["flow_source"]
            tables["arms"].append(
                {
                    **ident,
                    **_keep(a, "id label regimen flow_count flow_basis"),
                    "source_url": s["url"],
                    "source_locator": s["locator"],
                }
            )
        for e in t["endpoints"]:
            keys = {
                **ident,
                "endpoint": e["key"],
                **_keep(e, "name domain role unit population"),
            }
            s = e["source"]
            for m in e["measurements"]:
                tables["measurements"].append(
                    {
                        **keys,
                        **m,
                        "statistic": e["statistic"],
                        "dispersion": e["dispersion"],
                        "source_url": s["url"],
                        "source_locator": s["locator"],
                    }
                )
            cs = e.get("contrast_source", s)
            for c in e["contrasts"]:
                tables["contrasts"].append(
                    {
                        **keys,
                        "population": e.get("contrast_population", e["population"]),
                        "visit": e["visit"],
                        **c,
                        "source_url": cs["url"],
                        "source_locator": cs["locator"],
                    }
                )
        for h in t["harms"]:
            s = h["source"]
            tables["harms"].append(
                {
                    **ident,
                    **_keep(h, "arm name affected denominator window"),
                    "source_url": s["url"],
                    "source_locator": s["locator"],
                }
            )
    return tables


def bundle(data):
    files = {name: (DATA / name).read_bytes() for name in ASSETS}
    files["report.json"] = _json(data)
    files.update({name + ".tsv": _tsv(rows) for name, rows in _rows(data).items()})
    files["SHA256SUMS"] = "".join(
        f"{hashlib.sha256(raw).hexdigest()}  {name}\n"
        for name, raw in sorted(files.items())
    ).encode("utf-8")
    return files


def main(argv=None):
    parser = argparse.ArgumentParser(
        prog="alzh evidence interventions", description=__doc__
    )
    parser.add_argument("--trial", help="look up one trial by exact NCT identifier")
    parser.add_argument(
        "--out", type=Path, help="write the complete replay and tables to a directory"
    )
    parser.add_argument(
        "--registry-dir",
        type=Path,
        help="verify and project the exact captured API JSON files",
    )
    args = parser.parse_args(argv)
    if args.trial and args.out:
        parser.error(
            "--out exports the complete release. Use --trial to print one trial as JSON."
        )
    try:
        data = report(args.registry_dir)
    except (OSError, ValueError) as error:
        parser.error(str(error))
    if args.out:
        args.out.mkdir(parents=True, exist_ok=True)
        for name, raw in bundle(data).items():
            (args.out / name).write_bytes(raw)
        print(f"Wrote {len(data['trials'])} trials to {args.out}")
    elif args.trial:
        trial = next((t for t in data["trials"] if t["id"] == args.trial.upper()), None)
        if trial is None:
            parser.error(f"{args.trial} is outside the 12-trial release")
        sys.stdout.buffer.write(_json(trial))
    else:
        sys.stdout.buffer.write(_json(data))
