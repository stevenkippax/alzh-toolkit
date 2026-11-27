"""Human loss-of-function constraint and product-level labeling context for Alzheimer's targets."""
from __future__ import annotations

import argparse
from contextlib import closing
import csv
import gzip
import hashlib
import io
import json
import re
import sqlite3
from pathlib import Path

import requests

from alzh import common

RELEASE = "4.1.1"
CONSTRAINT_URL = ("https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1.1/constraint/"
                  "gnomad.v4.1.1.constraint_metrics.tsv.bgz")
CONSTRAINT_BYTES = 574_537_855
CONSTRAINT_MD5 = "86f473b8ef0aa6f0ff6fbbf7aa4363ec"
CONSTRAINT_DATE = "2026-03-30"
LABELS_URL = "https://api.fda.gov/drug/label.json"
BRANDS = {
    "KISUNLA": ("DONANEMAB", "CHEMBL4297245"),
    "LEQEMBI": ("LECANEMAB", "CHEMBL3833321"),
    "EXELON": ("RIVASTIGMINE", "CHEMBL636"),
    "ARICEPT": ("DONEPEZIL HYDROCHLORIDE", "CHEMBL1678"),
}
SCHEMA = """
CREATE TABLE gene_constraint (
 gene_id TEXT PRIMARY KEY, symbol TEXT, transcript TEXT, transcript_selection TEXT, loeuf REAL,
 lof_observed INTEGER, lof_expected REAL, lof_oe REAL, pli REAL, flags TEXT, known_from TEXT, source_id TEXT);
CREATE TABLE drug_label_safety (
 set_id TEXT PRIMARY KEY, drug_id TEXT, brand TEXT, substance TEXT, application_numbers TEXT,
 label_version TEXT, effective_date TEXT, boxed_warning_present INTEGER, aria_in_boxed_warning INTEGER, warnings_section_present INTEGER,
 contraindications_section_present INTEGER, url TEXT, known_from TEXT, source_id TEXT);
"""


class DigestReader(io.RawIOBase):
    """Compute remote object digests while the gzip decoder consumes a bounded stream."""
    def __init__(self, raw):
        self.raw = raw
        self.size = 0
        self.sha = hashlib.sha256()
        self.md5 = hashlib.md5(usedforsecurity=False)

    def readable(self):
        return True

    def readinto(self, buf):
        data = self.raw.read(len(buf))
        self.size += len(data)
        self.sha.update(data)
        self.md5.update(data)
        buf[:len(data)] = data
        return len(data)


def number(value: str, cast=float):
    return None if value in {"NA", "", "."} else cast(value)


def select_transcripts(rows) -> list[dict]:
    selected = {}
    for r in rows:
        gid, tid = r["gene_id"], r["transcript"]
        mane, canonical = r["mane_select"] == "true", r["canonical"] == "true"
        if not gid.startswith("ENSG") or not tid.startswith("ENST") or not (mane or canonical):
            continue
        # Same transcript may also have a RefSeq representation in this file. Keep the Ensembl record.
        order = (not mane, not canonical, tid)
        if gid in selected and selected[gid][0] <= order:
            continue
        selected[gid] = (order, {
            "gene_id": gid, "symbol": r["gene"], "transcript": tid,
            "transcript_selection": "MANE Select" if mane else "Ensembl canonical",
            "loeuf": number(r["lof.oe_ci.upper"]), "lof_observed": number(r["lof.obs"], int),
            "lof_expected": number(r["lof.exp"]), "lof_oe": number(r["lof.oe"]), "pli": number(r["lof.pLI"]),
            "flags": sorted(set(json.loads(r["gene_flags"]) + json.loads(r["constraint_flags"]))),
            "known_from": CONSTRAINT_DATE, "source_id": "gnomad_constraint",
        })
    return [selected[k][1] for k in sorted(selected)]


def fetch_constraint(part: common.Part) -> None:
    # The compressed 548 MiB table expands to several GiB. Stream both layers and retain selected rows only.
    with requests.get(CONSTRAINT_URL, stream=True, headers={"User-Agent": common.USER_AGENT}, timeout=(15, 90)) as response:
        response.raise_for_status()
        raw = DigestReader(response.raw)
        with io.BufferedReader(raw, 256 * 1024) as data, gzip.GzipFile(fileobj=data) as archive:
            with io.TextIOWrapper(archive, encoding="utf-8", newline="") as text:
                rows = select_transcripts(csv.DictReader(text, delimiter="\t"))
        if raw.size != CONSTRAINT_BYTES or raw.md5.hexdigest() != CONSTRAINT_MD5:
            raise ValueError("gnomAD v4.1.1 bytes differ from the verified public release object")
        part._log("gnomad_constraint", {"method": "GET", "url": CONSTRAINT_URL, "body_sha256": raw.sha.hexdigest(),
                                       "bytes": raw.size, "fetched_at": common.now_iso()})
        part.insert("gene_constraint", rows)


def label_rows(response: dict) -> list[dict]:
    rows = []
    for label in response["results"]:
        fda = label.get("openfda", {})
        for name in fda.get("brand_name", []):
            brand = name.upper()
            if brand not in BRANDS:
                continue
            ingredient, chembl = BRANDS[brand]
            if ingredient not in {s.upper() for s in fda.get("substance_name", [])}:
                continue
            date = label["effective_time"]
            rows.append({"set_id": label["set_id"], "drug_id": chembl, "brand": name, "substance": ingredient,
                         "application_numbers": fda.get("application_number", []),
                         "label_version": label["version"], "effective_date": f"{date[:4]}-{date[4:6]}-{date[6:]}",
                         "boxed_warning_present": bool(label.get("boxed_warning")),
                         "aria_in_boxed_warning": bool(re.search(r"\bARIA\b|amyloid[ -]related imaging abnormalit",
                                                                 " ".join(label.get("boxed_warning", [])), re.I)),
                         "warnings_section_present": bool(label.get("warnings_and_cautions") or label.get("warnings")),
                         "contraindications_section_present": bool(label.get("contraindications")),
                         "url": f"https://dailymed.nlm.nih.gov/dailymed/drugInfo.cfm?setid={label['set_id']}",
                         "known_from": response["meta"]["last_updated"], "source_id": "openfda_labels"})
            break
    return rows


def run() -> None:
    part = common.Part("target_safety")
    part.source("gnomad_constraint", name="gnomAD v4.1.1 exome constraint", url=CONSTRAINT_URL,
                licence="gnomAD data terms (CC0 primary data; attribution requested)",
                redistribution="open", version=RELEASE, notes="This tool includes data from the gnomAD v4.1.1 release. "
                "First-party gene constraint metrics on MANE Select or canonical Ensembl transcripts. "
                "https://gnomad.broadinstitute.org/policies")
    part.source("openfda_labels", name="openFDA drug labeling metadata", url=LABELS_URL,
                licence="openFDA terms; factual identifiers and section-presence flags only", redistribution="open",
                notes="Curated Alzheimer drug brand/substance pairs linked by ChEMBL ID. "
                "Manufacturer text remains at the source. https://open.fda.gov/terms/")
    part.exec(SCHEMA)
    search = " OR ".join(f'openfda.brand_name:"{b}"' for b in sorted(BRANDS))
    page = part.get("openfda_labels", LABELS_URL, params={"search": search, "limit": 100}, cache_days=1)
    if len(page["results"]) != page["meta"]["results"]["total"]:
        raise ValueError("Additional openFDA result pages are required for this brand set")
    part.insert("drug_label_safety", label_rows(page))
    part.db.execute("UPDATE _sources SET version=? WHERE source_id='openfda_labels'", (page["meta"]["last_updated"],))
    fetch_constraint(part)
    part.close()


def card(db: sqlite3.Connection, key: str) -> dict:
    db.row_factory = sqlite3.Row
    genes = db.execute("SELECT * FROM gene_constraint WHERE gene_id=? OR symbol=? COLLATE NOCASE "
                       "ORDER BY gene_id", (key, key)).fetchall()
    if len(genes) != 1:
        raise ValueError("No unique constraint record for this identifier; try an Ensembl gene ID")
    gene = dict(genes[0])
    gene["flags"] = json.loads(gene["flags"])
    gene["url"] = f"https://gnomad.broadinstitute.org/gene/{gene['gene_id']}?dataset=gnomad_r4"
    table_names = {r[0] for r in db.execute("SELECT name FROM sqlite_master WHERE type='table'")}
    label_coverage = {"drug_targets", "drug_label_safety"} <= table_names
    if label_coverage:
        label_coverage = bool(db.execute("SELECT EXISTS(SELECT 1 FROM drug_targets)").fetchone()[0])
    labels = []
    if label_coverage:
        labels = [dict(r) for r in db.execute("SELECT DISTINCT s.*, dt.action_type, dt.source_id AS target_source_id "
            "FROM drug_targets dt JOIN drug_label_safety s USING(drug_id) WHERE dt.gene_id=? ORDER BY s.brand,s.set_id",
            (gene["gene_id"],))]
    return {"constraint": gene, "product_labels": labels, "label_target_join_available": label_coverage,
            "interpretation": "Lower LOEUF indicates stronger depletion of predicted loss-of-function variants in "
            "population exomes. Product warnings are observed at the drug level. Neither measure estimates "
            "the safety of modifying this gene in a particular brain cell, at a particular dose or age.",
            "label_scope": sorted(BRANDS)}


def query_main(argv=None) -> int:
    parser = argparse.ArgumentParser(prog="alzh safety", description=__doc__)
    parser.add_argument("gene", help="gene symbol or Ensembl gene ID")
    parser.add_argument("--db", type=Path, default=common.ROOT / "build" / "alzmap.sqlite")
    a = parser.parse_args(argv)
    try:
        from alzh.research import read_db
        with closing(read_db(a.db)) as db:
            print(json.dumps(card(db, a.gene), ensure_ascii=False, indent=2))
        return 0
    except (ValueError, sqlite3.Error) as e:
        parser.exit(2, f"alzh safety: {e}\n")


def main(argv=None) -> None:
    argparse.ArgumentParser(description=__doc__).parse_args(argv)
    run()


if __name__ == "__main__":
    main()
