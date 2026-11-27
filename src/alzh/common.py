"""Shared helpers for alzh-map source modules.

Each source module writes only to its own part database, build/parts/<name>.sqlite.
Every row carries a source_id that points at a row in that part's _sources table
(name, URL, licence, version, retrieval time). Every HTTP response used is logged in
_fetches with its SHA-256, so any number on the site can be traced to the exact bytes
it came from. build.py merges the parts into build/alzmap.sqlite.

Usage in a source module:

    from alzh.common import Part

    def run():
        p = Part("trials")
        p.source("ctgov", name="ClinicalTrials.gov API v2", url="https://clinicaltrials.gov/api/v2",
                 licence="Public domain (US NLM)", redistribution="open", version="2026-11-27")
        p.exec("CREATE TABLE trials (trial_id TEXT PRIMARY KEY, title TEXT, source_id TEXT)")
        data = p.get("ctgov", "https://clinicaltrials.gov/api/v2/studies", params={...})
        p.insert("trials", [{"trial_id": "NCT01", "title": "...", "source_id": "ctgov"}])
        p.close()
"""
from __future__ import annotations

import datetime as _dt
import hashlib
import json
import os
import pathlib
import sqlite3
import time
import tempfile
from typing import Any, Iterable

import requests

# Working directory for cache/ and build/: $ALZH_HOME, or the current directory.
ROOT = pathlib.Path(os.environ.get("ALZH_HOME") or os.getcwd()).resolve()
CACHE = ROOT / "cache" / "http"
PARTS = ROOT / "build" / "parts"
UNIVERSE = ROOT / "build" / "gene_universe.tsv"

USER_AGENT = "alzh-toolkit/0.2 (open Alzheimer's research toolkit; +https://github.com/stevenkippax/alzh-toolkit)"
REDISTRIBUTION = {"open", "share-alike", "link-only"}

_session = requests.Session()
_session.headers["User-Agent"] = USER_AGENT


def now_iso() -> str:
    return _dt.datetime.now(_dt.timezone.utc).replace(microsecond=0).isoformat()


def _cache_path(method: str, url: str, params: Any, body: Any) -> pathlib.Path:
    key = hashlib.sha256(json.dumps([method, url, params, body], sort_keys=True, default=str).encode()).hexdigest()
    return CACHE / key[:2] / key


def http(method: str, url: str, *, params: Any = None, json_body: Any = None, headers: dict | None = None,
         cache_days: float = 14, retries: int = 5, timeout: float = 120, pause: float = 0.0) -> tuple[bytes, dict]:
    """Fetch with an on-disk cache and exponential backoff. Returns (body_bytes, receipt).

    The cache is reproducible public data, so it can be deleted at any time; it is not a backup.
    """
    path = _cache_path(method, url, params, json_body)
    meta_path = path.with_suffix(".meta.json")
    if path.exists() and meta_path.exists():
        meta = json.loads(meta_path.read_text())
        age_days = (time.time() - meta.get("fetched_epoch", 0)) / 86400
        if age_days < cache_days:
            cached = path.read_bytes()
            if hashlib.sha256(cached).hexdigest() == meta.get("body_sha256"):
                return cached, meta | {"from_cache": True}
    last_err: Exception | None = None
    for attempt in range(retries):
        try:
            r = _session.request(method, url, params=params, json=json_body, headers=headers, timeout=timeout)
            if r.status_code in (429, 500, 502, 503, 504):
                raise requests.HTTPError(f"HTTP {r.status_code}: {r.text[:200]}")
            if r.status_code >= 400:
                raise RuntimeError(f"HTTP {r.status_code} for {url}: {r.text[:500]}")
            body = r.content
            meta = {
                "method": method,
                "url": url,
                "final_url": r.url,
                "params": params,
                "body_sha256": hashlib.sha256(body).hexdigest(),
                "bytes": len(body),
                "fetched_at": now_iso(),
                "fetched_epoch": time.time(),
                "status": r.status_code,
            }
            path.parent.mkdir(parents=True, exist_ok=True)
            for dest, content in ((path, body), (meta_path, json.dumps(meta, default=str).encode())):
                with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as tmp:
                    tmp.write(content)
                os.replace(tmp.name, dest)
            if pause:
                time.sleep(pause)
            return body, meta | {"from_cache": False}
        except RuntimeError:
            raise
        except Exception as e:  # network errors, 429/5xx
            last_err = e
            time.sleep(min(60, 2 ** attempt + 0.5))
    raise RuntimeError(f"failed after {retries} attempts: {url}: {last_err}")


class Part:
    """One source module's output database."""

    def __init__(self, name: str):
        PARTS.mkdir(parents=True, exist_ok=True)
        self.name = name
        self.path = PARTS / f"{name}.sqlite"
        with tempfile.NamedTemporaryFile(dir=PARTS, prefix=f"{name}.", suffix=".building.sqlite", delete=False) as tmp:
            self.tmp_path = pathlib.Path(tmp.name)
        self.db = sqlite3.connect(self.tmp_path)
        self.db.execute("PRAGMA journal_mode=OFF")
        self.db.execute("PRAGMA synchronous=OFF")
        self.db.executescript(
            """
            CREATE TABLE _sources (
              source_id TEXT PRIMARY KEY, part TEXT, name TEXT, url TEXT, licence TEXT,
              redistribution TEXT, version TEXT, retrieved_at TEXT, notes TEXT);
            CREATE TABLE _fetches (
              source_id TEXT, method TEXT, url TEXT, params TEXT, body_sha256 TEXT,
              bytes INTEGER, fetched_at TEXT);
            """
        )
        self._sources: set[str] = set()

    # provenance -----------------------------------------------------------
    def source(self, source_id: str, *, name: str, url: str, licence: str, redistribution: str,
               version: str = "", notes: str = "") -> None:
        if redistribution not in REDISTRIBUTION:
            raise ValueError(f"redistribution must be one of {REDISTRIBUTION}")
        self.db.execute(
            "INSERT OR REPLACE INTO _sources VALUES (?,?,?,?,?,?,?,?,?)",
            (source_id, self.name, name, url, licence, redistribution, version, now_iso(), notes),
        )
        self._sources.add(source_id)

    def _log(self, source_id: str, meta: dict) -> None:
        if source_id not in self._sources:
            raise ValueError(f"register source {source_id!r} with Part.source() before fetching")
        self.db.execute(
            "INSERT INTO _fetches VALUES (?,?,?,?,?,?,?)",
            (source_id, meta["method"], meta["url"], json.dumps(meta.get("params"), default=str),
             meta["body_sha256"], meta["bytes"], meta["fetched_at"]),
        )

    def get(self, source_id: str, url: str, *, params: Any = None, as_json: bool = True, **kw) -> Any:
        body, meta = http("GET", url, params=params, **kw)
        self._log(source_id, meta)
        return json.loads(body) if as_json else body

    def post(self, source_id: str, url: str, json_body: Any, *, as_json: bool = True, **kw) -> Any:
        body, meta = http("POST", url, json_body=json_body, **kw)
        self._log(source_id, meta)
        return json.loads(body) if as_json else body

    # writing --------------------------------------------------------------
    def exec(self, sql: str, args: Iterable = ()) -> None:
        if ";" in sql.strip().rstrip(";"):
            self.db.executescript(sql)
        else:
            self.db.execute(sql, tuple(args))

    def insert(self, table: str, rows: Iterable[dict], *, replace: bool = False) -> int:
        rows = list(rows)
        if not rows:
            return 0
        cols = list(rows[0].keys())
        verb = "INSERT OR REPLACE" if replace else "INSERT"
        sql = f"{verb} INTO {table} ({','.join(cols)}) VALUES ({','.join('?' * len(cols))})"
        vals = []
        for r in rows:
            v = []
            for c in cols:
                x = r.get(c)
                if isinstance(x, (list, dict)):
                    x = json.dumps(x, separators=(",", ":"))
                elif isinstance(x, bool):
                    x = int(x)
                v.append(x)
            vals.append(v)
        self.db.executemany(sql, vals)
        return len(rows)

    def close(self) -> dict:
        """Validate, commit and atomically move the part into place. Returns row counts."""
        cur = self.db.execute("SELECT name FROM sqlite_master WHERE type='table'")
        tables = [r[0] for r in cur.fetchall()]
        counts = {}
        for t in tables:
            counts[t] = self.db.execute(f"SELECT COUNT(*) FROM {t}").fetchone()[0]
            cols = [r[1] for r in self.db.execute(f"PRAGMA table_info({t})")]
            if not t.startswith("_") and "source_id" in cols:
                bad = self.db.execute(
                    f"SELECT COUNT(*) FROM {t} WHERE source_id IS NULL OR source_id NOT IN (SELECT source_id FROM _sources)"
                ).fetchone()[0]
                if bad:
                    raise ValueError(f"{t}: {bad} rows have a missing or unregistered source_id")
            elif not t.startswith("_"):
                raise ValueError(f"table {t} has no source_id column (every data table needs one)")
        self.db.commit()
        self.db.close()
        os.replace(self.tmp_path, self.path)
        print(f"[{self.name}] wrote {self.path.name}: " + ", ".join(f"{k}={v}" for k, v in counts.items()))
        return counts


def gene_universe() -> list[dict]:
    """Genes in scope (written by the opentargets module): gene_id, symbol, ot_score, tier."""
    if not UNIVERSE.exists():
        raise FileNotFoundError(f"{UNIVERSE} missing: run `alzh fetch opentargets --universe` first")
    rows = []
    with UNIVERSE.open() as f:
        header = f.readline().rstrip("\n").split("\t")
        for line in f:
            rows.append(dict(zip(header, line.rstrip("\n").split("\t"))))
    return rows
