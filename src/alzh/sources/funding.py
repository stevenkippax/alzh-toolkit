"""NIH RePORTER awards classified under Alzheimer's Disease (category 40)."""

import argparse
import re
import sqlite3

from alzh.common import PARTS, Part

API = "https://api.reporter.nih.gov/v2/projects/search"
TOKEN = re.compile(r"(?<![A-Za-z0-9])[A-Za-z0-9]+(?:-[A-Za-z0-9]+)*(?![A-Za-z0-9])")
SOURCE = "nih_reporter"


def mentions(title, symbols):
    """Match explicit symbols in titles. Discard short ambiguous words and do not infer grant targets."""
    hits = {
        word
        for word in TOKEN.findall(title)
        if word in symbols
        and len(word) >= 3
        and (len(word) >= 4 or any(c.isdigit() for c in word))
    }
    if (
        re.search(r"\bAPO[- ]?E(?:[234]|[ -]?ε[234])?\b", title, re.IGNORECASE)
        and "APOE" in symbols
    ):
        hits.add("APOE")
    return sorted(hits)


def run(year):
    ot = PARTS / "opentargets.sqlite"
    if not ot.exists():
        ot = PARTS.parent / "alzmap.sqlite"
    if not ot.exists():
        raise ValueError(
            "Fetch opentargets before funding to supply the target gene symbols."
        )
    with sqlite3.connect(f"{ot.as_uri()}?mode=ro", uri=True) as db:
        symbols = {
            symbol: gid
            for gid, symbol in db.execute(
                "SELECT gene_id,symbol FROM genes ORDER BY gene_id"
            )
        }
    part = Part("funding")
    part.source(
        SOURCE,
        name="NIH RePORTER Alzheimer’s Disease (RCDC 40)",
        url="https://reporter.nih.gov/",
        licence="U.S. public award metadata; attribute NIH RePORTER",
        redistribution="open",
        version=f"FY{year}",
        notes="Public project identifiers, titles and administrative fields. Gene links are toolkit title matches.",
    )
    part.exec("""CREATE TABLE nih_awards(appl_id INTEGER PRIMARY KEY,core_project TEXT,project_num TEXT,title TEXT,
        fiscal_year INTEGER,institute TEXT,url TEXT,known_from TEXT,source_id TEXT);
        CREATE TABLE nih_gene_mentions(appl_id INTEGER,gene_id TEXT,symbol TEXT,known_from TEXT,source_id TEXT,
        PRIMARY KEY(appl_id,gene_id));""")
    offset = 0
    while True:
        page = part.post(
            SOURCE,
            API,
            {
                "criteria": {
                    "fiscal_years": [year],
                    "spending_categories": {"values": [40], "match_all": False},
                },
                "include_fields": [
                    "ApplId",
                    "CoreProjectNum",
                    "ProjectNum",
                    "ProjectTitle",
                    "FiscalYear",
                    "AgencyIcAdmin",
                ],
                "sort_field": "appl_id",
                "sort_order": "asc",
                "offset": offset,
                "limit": 500,
            },
            pause=1.0,
        )
        total = page["meta"]["total"]
        observed = part.db.execute(
            "SELECT substr(fetched_at,1,10) FROM _fetches ORDER BY rowid DESC LIMIT 1"
        ).fetchone()[0]
        for r in page["results"]:
            key, title = r["appl_id"], r["project_title"]
            part.db.execute(
                "INSERT INTO nih_awards VALUES (?,?,?,?,?,?,?,?,?)",
                (
                    key,
                    r["core_project_num"],
                    r["project_num"],
                    title,
                    r["fiscal_year"],
                    (r.get("agency_ic_admin") or {}).get("abbreviation"),
                    f"https://reporter.nih.gov/project-details/{key}",
                    observed,
                    SOURCE,
                ),
            )
            part.db.executemany(
                "INSERT INTO nih_gene_mentions VALUES (?,?,?,?,?)",
                [
                    (key, symbols[s], s, observed, SOURCE)
                    for s in mentions(title, symbols)
                ],
            )
        offset += len(page["results"])
        if offset >= total:
            break
        if not page["results"]:
            raise ValueError("NIH RePORTER returned an incomplete result set.")
    if offset != total or not offset:
        raise ValueError(
            "Incomplete Alzheimer’s category release for this fiscal year."
        )
    return part.close()


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--year", type=int, default=2025, help="NIH fiscal year (default: 2025)"
    )
    run(ap.parse_args(argv).year)
