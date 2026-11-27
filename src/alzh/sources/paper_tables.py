"""Search the published tables of two openly licensed Alzheimer's genetics studies."""
from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import json
import re
import sqlite3
import xml.etree.ElementTree as ET
from contextlib import closing
from pathlib import Path
from urllib.parse import urlsplit

import requests

from alzh import common

ARTICLES = {"PMC9005347": "10.1038/s41588-022-01024-z", "PMC9729101": "10.1038/s41588-022-01208-7"}
XLINK = "{http://www.w3.org/1999/xlink}href"
SCHEMA = """
CREATE TABLE paper_tables (
 table_id TEXT PRIMARY KEY,pmcid TEXT,jats_id TEXT,label TEXT,caption TEXT,footnotes TEXT,
 title TEXT,attribution TEXT,authors_json TEXT,copyright TEXT,doi TEXT,publication_date TEXT,
 licence_url TEXT,url TEXT,table_xml TEXT,table_sha256 TEXT,known_from TEXT,source_id TEXT);
CREATE TABLE paper_table_rows (
 table_id TEXT,row_index INTEGER,section TEXT,cells_json TEXT,inherited_json TEXT,search_text TEXT,known_from TEXT,source_id TEXT,
 PRIMARY KEY(table_id,row_index));
"""


def txt(node) -> str:
    return "" if node is None else " ".join("".join(node.itertext()).split())


def by_license(node) -> str:
    links = [n.attrib.get(XLINK, "") for n in node.iter()] + [
        n.text or "" for n in node.iter() if n.tag.split("}")[-1] == "license_ref"]
    matches = set()
    for url in links:
        parsed = urlsplit(url.strip())
        if parsed.hostname in {"creativecommons.org", "www.creativecommons.org"} and parsed.path.startswith("/licenses/"):
            matches.add(parsed.path.rstrip("/"))
    if matches != {"/licenses/by/4.0"}:
        raise ValueError("Expected one verified CC BY 4.0 license for this article or table")
    return "https://creativecommons.org/licenses/by/4.0/"


def publication_day(meta):
    for pub in meta.findall("pub-date"):
        if all(pub.findtext(k) for k in ("year", "month", "day")):
            return dt.date(*(int(pub.findtext(k)) for k in ("year", "month", "day"))).isoformat()
    return None


def table_rows(table, table_id, known, source):
    rows = []
    for group in table:
        if group.tag not in {"thead", "tbody", "tfoot", "tr"}:
            continue
        section = group.tag if group.tag != "tr" else "tbody"
        spans = []
        for row in ([group] if group.tag == "tr" else group.findall("tr")):
            index = len(rows) + 1
            spans = [s for s in spans if s["from_row"] + s["rowspan"] > index]
            inherited = list(spans)
            occupied = {col for s in inherited for col in range(s["column"], s["column"] + s["colspan"])}
            cells = []
            column = 1
            for cell in row:
                if cell.tag not in {"th", "td"}:
                    continue
                width, height = int(cell.get("colspan", 1)), int(cell.get("rowspan", 1))
                while any(c in occupied for c in range(column, column + width)):
                    column += 1
                value = {"tag": cell.tag, "text": txt(cell), "column": column, "colspan": width, "rowspan": height}
                cells.append(value)
                if height > 1:
                    spans.append(value | {"from_row": index})
                column += width
            rows.append({"table_id": table_id, "row_index": index, "section": section, "cells_json": cells,
                         "inherited_json": inherited, "search_text": " | ".join(c["text"] for c in [*inherited, *cells]).casefold(),
                         "known_from": known, "source_id": source})
    return rows


def extract(raw: bytes, pmcid: str, observed: str):
    root = ET.fromstring(raw)
    meta = root.find(".//article-meta")
    if meta is None:
        raise ValueError(f"Missing article metadata for {pmcid}")
    ids = {n.attrib.get("pub-id-type"): n.text for n in meta.findall("article-id")}
    if ids.get("pmcid") != pmcid or ids.get("doi") != ARTICLES[pmcid]:
        raise ValueError(f"Response does not match expected article {pmcid}")
    license_node = meta.find("permissions/license")
    if license_node is None:
        raise ValueError(f"Missing publisher license for {pmcid}")
    licence = by_license(license_node)
    authors = []
    for contributor in meta.findall("./contrib-group/contrib"):
        if contributor.get("contrib-type", "author") != "author":
            continue
        name = contributor.find("name")
        authors.append(" ".join(filter(None, [name.findtext("given-names"), name.findtext("surname")]))
                       if name is not None else txt(contributor.find("collab")))
    authors = list(dict.fromkeys(a for a in authors if a))
    if not authors:
        raise ValueError(f"Missing credited authors for {pmcid}")
    tables, rows = [], []
    source = pmcid.lower() + "_tables"
    for wrap in root.findall(".//body//table-wrap"):
        table = wrap.find("table")
        if table is None:
            continue
        own_license = wrap.find("permissions/license")
        if own_license is not None:
            by_license(own_license)
        tid = wrap.get("id")
        label, caption = txt(wrap.find("label")), txt(wrap.find("caption"))
        foot = txt(wrap.find("table-wrap-foot"))
        if not tid or (own_license is None and re.search(
            r"\breprinted\b|\breproduced (?:with|by|from)\b|\bby permission\b|\bcourtesy of\b|©", caption + " " + foot, re.I)):
            raise ValueError(f"{pmcid} table {label} needs source-specific rights or identifier review")
        tid_full = f"{pmcid}/{tid}"
        markup = ET.tostring(wrap, encoding="unicode")
        tables.append({"table_id": tid_full, "pmcid": pmcid, "jats_id": tid, "label": label, "caption": caption,
                       "footnotes": foot, "title": txt(meta.find("title-group/article-title")),
                       "attribution": authors[0] + (" et al." if len(authors) > 1 else ""),
                       "authors_json": authors, "copyright": txt(meta.find("permissions/copyright-statement")),
                       "doi": ids["doi"], "publication_date": publication_day(meta), "licence_url": licence,
                       "url": f"https://pmc.ncbi.nlm.nih.gov/articles/{pmcid}/#{tid}", "table_xml": markup,
                       "table_sha256": hashlib.sha256(markup.encode()).hexdigest(), "known_from": observed,
                       "source_id": source})
        rows.extend(table_rows(table, tid_full, observed, source))
    if not rows:
        raise ValueError(f"No machine-readable article table rows in {pmcid}")
    return tables, rows


def fetch_article(pmcid):
    urls = (f"https://www.ebi.ac.uk/europepmc/webservices/rest/{pmcid}/fullTextXML",
            f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id={pmcid[3:]}&retmode=xml")
    errors = []
    for url in urls:
        try:
            # Only extracted tables persist. Full text is read once in memory to inspect article/table licences.
            r = requests.get(url, timeout=(5, 12), headers={"User-Agent": common.USER_AGENT})
            r.raise_for_status()
            if not r.content or ET.fromstring(r.content).find(".//article-meta") is None:
                raise ValueError("Publisher article metadata missing from this XML response")
            return r.content, url
        except (requests.RequestException, ET.ParseError, ValueError) as error:
            errors.append(str(error))
    raise RuntimeError(f"{pmcid} unavailable from Europe PMC and NCBI PMC: {' | '.join(errors)}")


def run():
    p = common.Part("paper_tables")
    p.exec(SCHEMA)
    for pmcid in ARTICLES:
        raw, url = fetch_article(pmcid)
        stamp = common.now_iso()
        tables, rows = extract(raw, pmcid, stamp[:10])
        ref = tables[0]
        p.source(ref["source_id"], name=f'{ref["attribution"]} · {ref["title"]}',
                 url=f"https://doi.org/{ref['doi']}", licence="CC BY 4.0", redistribution="open",
                 version=hashlib.sha256(raw).hexdigest(), notes=f'{ref["copyright"]}. {ref["licence_url"]} '
                 "Structured published tables and normalized searchable rows. Article table markup retains headings, "
                 "footnotes, spans and cross-references. Known from is the observation date of this XML rendition.")
        p._log(ref["source_id"], {"method": "GET", "url": url, "body_sha256": hashlib.sha256(raw).hexdigest(),
                                  "bytes": len(raw), "fetched_at": stamp})
        p.insert("paper_tables", tables)
        p.insert("paper_table_rows", rows)
    p.close()


def search(db: sqlite3.Connection, query: str, table_id: str | None = None, limit: int = 30, offset: int = 0) -> dict:
    if not 1 <= limit <= 250 or offset < 0:
        raise ValueError("Use a limit of 1–250 and a nonnegative offset")
    db.row_factory = sqlite3.Row
    catalog = [dict(x) for x in db.execute("""SELECT table_id,pmcid,label,caption,footnotes,title,attribution,
        doi,publication_date,licence_url,url,known_from FROM paper_tables WHERE (? IS NULL OR table_id=?)
        ORDER BY pmcid,jats_id""", (table_id, table_id))]
    if table_id and not catalog:
        raise ValueError(f"No published table {table_id}")
    if not query.strip() and not table_id:
        return {"tables": catalog}
    where = " FROM paper_table_rows WHERE section='tbody' AND instr(search_text,?)>0 AND (? IS NULL OR table_id=?)"
    params = (query.strip().casefold(), table_id, table_id)
    count = db.execute("SELECT count(*)" + where, params).fetchone()[0]
    has_spans = any(row[1] == "inherited_json" for row in db.execute("PRAGMA table_info(paper_table_rows)"))
    projected = "inherited_json" if has_spans else "'[]' AS inherited_json"
    matches = [dict(row) for row in db.execute("SELECT table_id,row_index,cells_json," + projected + where +
        " ORDER BY table_id,row_index LIMIT ? OFFSET ?", (*params, limit, offset))]
    for row in matches:
        row["cells"] = json.loads(row.pop("cells_json"))
        row["continued_cells"] = json.loads(row.pop("inherited_json"))
    used = {row["table_id"] for row in matches}
    for t in catalog:
        t["headers"] = [json.loads(r[0]) for r in db.execute(
            "SELECT cells_json FROM paper_table_rows WHERE table_id=? AND section='thead' ORDER BY row_index", (t["table_id"],))]
    return {"total_rows": count, "offset": offset, "tables": [t for t in catalog if t["table_id"] in used], "rows": matches}


def query_main(argv=None):
    parser = argparse.ArgumentParser(prog="alzh tables", description=__doc__)
    parser.add_argument("query", nargs="?", default="", help="case-insensitive substring of a published row")
    parser.add_argument("--table", help="e.g. PMC9729101/Tab1")
    parser.add_argument("--limit", type=int, default=30)
    parser.add_argument("--offset", type=int, default=0)
    parser.add_argument("--db", type=Path, default=common.ROOT / "build/alzmap.sqlite")
    a = parser.parse_args(argv)
    from alzh.research import read_db
    try:
        with closing(read_db(a.db)) as db:
            print(json.dumps(search(db,a.query,a.table,a.limit,a.offset),indent=2,ensure_ascii=False))
        return 0
    except (ValueError,sqlite3.Error) as e:
        parser.exit(2,f"alzh tables: {e}\n")


def main(argv=None):
    argparse.ArgumentParser(description=__doc__).parse_args(argv)
    run()


if __name__ == "__main__":
    main()
