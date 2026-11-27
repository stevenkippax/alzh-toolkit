"""Read PGC-ALZ3 X-chromosome results for a non-commercial research project.

The release is separate from the redistributable map database. Coordinates are
one-based GRCh37 and effect sizes refer to the listed effect allele.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import io
import json
import os
from pathlib import Path
import re
import tempfile
import zipfile

import requests

from alzh.common import ROOT
from alzh.snapshot import _lock

RECORD = "https://zenodo.org/records/23556486"
URL = "https://zenodo.org/api/records/23556486/files/x_chromosome.zip/content"
SIZE = 50_119_596
MD5 = "7ed394e13ee1a2cf2308bc00a8604985"
ANALYSES = ("combined", "case_control", "proxy")
ANCESTRIES = ("all", "eur", "afr", "sas")
ATTRIBUTION = {
    "title": "PGC-ALZ3 summary statistics",
    "creators": ["Emil Uffelmann", "D. P. Wightman", "Danielle Posthuma", "Ole A. Andreassen"],
    "resource": RECORD, "article": "https://doi.org/10.1038/s41586-026-11206-y",
    "licence": "CC BY-NC-SA 4.0",
    "licence_url": "https://creativecommons.org/licenses/by-nc-sa/4.0/",
    "terms_url": "https://cncr.nl/research/summary_statistics/",
    "terms": "Non-commercial research with attribution and share-alike. The authors also prohibit "
             "re-identification attempts and uses that could stigmatise individuals or groups.",
    "modifications": "Filtered by GRCh37 X-chromosome coordinates. The reported values and field names are preserved.",
}


def _archive(cache: Path, offline: bool) -> Path:
    cache.mkdir(parents=True, exist_ok=True)
    dest = cache / "x_chromosome.zip"

    def valid(path):
        if not path.is_file() or path.stat().st_size != SIZE:
            return False
        with path.open("rb") as src:
            return hashlib.file_digest(src, lambda: hashlib.md5(usedforsecurity=False)).hexdigest() == MD5

    with _lock(cache):
        if valid(dest):
            return dest
        if offline:
            raise ValueError("A verified PGC-ALZ3 X archive is required in the research-only cache for offline use")
        with tempfile.NamedTemporaryFile(dir=cache, delete=False) as f:
            tmp = Path(f.name)
        try:
            with requests.get(URL, timeout=(10, 90), stream=True) as response, tmp.open("wb") as f:
                response.raise_for_status()
                for block in response.iter_content(1024**2):
                    if f.tell() + len(block) > SIZE:
                        raise ValueError("PGC-ALZ3 archive exceeds the pinned release size")
                    f.write(block)
            if not valid(tmp):
                raise ValueError("PGC-ALZ3 archive failed its size or Zenodo checksum check")
            os.replace(tmp, dest)
        finally:
            tmp.unlink(missing_ok=True)
    return dest


def _region(text):
    match = re.fullmatch(r"(?:chr)?(?:X|23):([0-9]+)-([0-9]+)", text, re.I)
    if not match:
        raise ValueError("Use one-based GRCh37 coordinates such as X:2699600-2700100")
    lo, hi = map(int, match.groups())
    if not 1 <= lo <= hi <= 155_270_560:
        raise ValueError("Region falls outside chromosome X on GRCh37")
    return lo, hi


def region_rows(region, *, analysis="combined", ancestry="all", limit=100, offset=0, offline=False, cache=None):
    lo, hi = _region(region)
    if analysis not in ANALYSES or ancestry not in ANCESTRIES:
        raise ValueError("Unknown PGC-ALZ3 analysis or ancestry group")
    if not 1 <= limit <= 1000 or offset < 0:
        raise ValueError("limit must be 1–1000 and offset must be non-negative")
    folder = Path(cache or ROOT / "cache" / "research-only" / "pgc-alz3" / "23556486")
    file = _archive(folder, offline)
    member = f"x_chromosome/{analysis}/xchr_twent_{analysis}_{ancestry}_neff0.6_nsumstats1.txt.gz"
    rows, total = [], 0
    with zipfile.ZipFile(file) as archive, archive.open(member) as src:
        with gzip.GzipFile(fileobj=src) as gz, io.TextIOWrapper(gz, encoding="utf8") as table:
            reader = csv.DictReader(table, delimiter="\t")
            required = {"variant_id", "chromosome", "base_pair_location", "effect_allele", "beta", "p_value"}
            if not required <= set(reader.fieldnames or []):
                raise ValueError("Unexpected PGC-ALZ3 summary statistics schema")
            for row in reader:
                if row["chromosome"] not in ("23", "X"):
                    raise ValueError("A non-X record was found in the pinned X-chromosome release")
                if lo <= int(row["base_pair_location"]) <= hi:
                    if offset <= total < offset + limit:
                        rows.append(row)
                    total += 1
    return {"source": ATTRIBUTION, "release": "10.5281/zenodo.23556486", "archive_md5": MD5,
            "member": member, "assembly": "GRCh37", "region": f"X:{lo}-{hi}", "analysis": analysis,
            "ancestry": ancestry, "total": total, "offset": offset, "limit": limit, "rows": rows}


def main(argv=None):
    ap = argparse.ArgumentParser(prog="alzh pgc-x", description=__doc__)
    ap.add_argument("region", help="one-based GRCh37 X:START-END")
    ap.add_argument("--analysis", choices=ANALYSES, default="combined")
    ap.add_argument("--ancestry", choices=ANCESTRIES, default="all")
    ap.add_argument("--limit", type=int, default=100)
    ap.add_argument("--offset", type=int, default=0)
    ap.add_argument("--offline", action="store_true")
    args = ap.parse_args(argv)
    try:
        result = region_rows(**vars(args))
    except (ValueError, OSError, zipfile.BadZipFile, requests.RequestException) as exc:
        ap.exit(1, f"Research-only data unavailable: {exc}\n")
    print(json.dumps(result, ensure_ascii=False, indent=2))
    return 0
