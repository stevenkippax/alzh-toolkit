"""Commands that interrogate a built snapshot."""

import argparse
import json
from contextlib import closing

from alzh import research
from alzh.common import ROOT


def main(cmd, argv):
    ap = argparse.ArgumentParser(prog=f"alzh {cmd}")
    ap.add_argument(
        "--db", default=ROOT / "build/alzmap.sqlite", help="SQLite snapshot"
    )
    if cmd == "as-of":
        ap.add_argument("date", help="inclusive cutoff YYYY-MM-DD")
        ap.add_argument("--query")
        ap.add_argument(
            "--table", help="return whole version-dated rows from this evidence table"
        )
        ap.add_argument("--key", help="column for exact match in --table")
        ap.add_argument("--value", help="value for exact match in --table")
        ap.add_argument("--kind")
        ap.add_argument("--limit", type=int, default=100)
        ap.add_argument("--offset", type=int, default=0)
    if cmd == "benchmark":
        ap.add_argument("--cutoff", default="2025-10-22")
    if cmd == "compare":
        ap.add_argument("genes", nargs="+")
    if cmd in ("regulatory", "result"):
        ap.add_argument("identifier")
    a = ap.parse_args(argv)
    with closing(research.read_db(a.db)) as db:
        if cmd == "as-of":
            from alzh.history import as_of, as_of_rows

            if a.table:
                if a.kind or a.query:
                    ap.error("--kind and --query only apply to event searches")
                result = as_of_rows(
                    db,
                    a.date,
                    a.table,
                    key=a.key,
                    value=a.value,
                    limit=a.limit,
                    offset=a.offset,
                )
            else:
                if a.key or a.value:
                    ap.error("--key and --value need --table")
                result = as_of(
                    db,
                    a.date,
                    kind=a.kind,
                    query=a.query,
                    limit=a.limit,
                    offset=a.offset,
                )
        elif cmd == "benchmark":
            from alzh.benchmark import replication_benchmark

            result = replication_benchmark(db, cutoff=a.cutoff)
        elif cmd == "opportunities":
            result = {
                "loci": research.opportunities(db),
                "sources": research.source_notes(
                    db, ["opentargets", "chembl_ot", "ctgov"]
                ),
            }
        elif cmd == "compare":
            result = {
                "genes": research.targets(db, a.genes),
                "sources": research.source_notes(
                    db, ["opentargets", "chembl_ot", "ctgov", "europepmc"]
                ),
            }
        elif cmd == "regulatory":
            result = {
                "rows": research.regulatory(db, a.identifier),
                "sources": research.source_notes(db, ["encode_rush", "opentargets"]),
            }
        else:
            result = research.result_record(db, a.identifier)
            if result is None:
                ap.exit(
                    1, "No posted study results in this snapshot for that identifier.\n"
                )
    print(json.dumps(result, indent=2, ensure_ascii=False, allow_nan=False))
    return 0
