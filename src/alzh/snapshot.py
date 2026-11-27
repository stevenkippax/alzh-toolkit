"""Resolve the public map's SQLite release by its uncompressed SHA-256."""
from __future__ import annotations

import argparse
import contextlib
import datetime as dt
import gzip
import hashlib
import json
import os
from pathlib import Path
import re
import sqlite3
import tempfile
import time
from urllib.parse import urljoin, urlsplit

import requests
from urllib3.exceptions import ProtocolError

from alzh.common import ROOT

SITE = "https://map.alzh.ai"
CAPACITY = 4 * 1024**3
BLOCK = 1024**2
DIGEST = re.compile(r"[0-9a-f]{64}")


def _retry(operation, *args):
    for attempt in range(2):
        try:
            return operation(*args)
        except requests.HTTPError as exc:
            if attempt or exc.response is None or exc.response.status_code not in {429, 500, 502, 503, 504}:
                raise
        except (requests.ConnectionError, requests.Timeout, ProtocolError, EOFError):
            if attempt:
                raise
        time.sleep(1)


def _utc():
    return dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds")


@contextlib.contextmanager
def _lock(root):
    # Locks are released by the OS even after an interrupted download.
    with (root / ".lock").open("a+b") as f:
        if os.name == "nt":
            import msvcrt
            if f.tell() == 0:
                f.write(b"\0")
                f.flush()
            f.seek(0)
            msvcrt.locking(f.fileno(), msvcrt.LK_LOCK, 1)
        else:
            import fcntl
            fcntl.flock(f, fcntl.LOCK_EX)
        yield


def _save(path, data):
    with tempfile.NamedTemporaryFile(mode="w", encoding="utf8", dir=path.parent, delete=False) as f:
        tmp = Path(f.name)
        try:
            json.dump(data, f, indent=2, sort_keys=True)
            f.write("\n")
            f.flush()
            os.fsync(f.fileno())
        except BaseException:
            tmp.unlink(missing_ok=True)
            raise
    try:
        os.replace(tmp, path)
    finally:
        tmp.unlink(missing_ok=True)


def _read(path):
    return json.loads(path.read_text()) if path.is_file() else None


def _manifest(site):
    with requests.get(site + "/api/index.json", timeout=(10, 30)) as response:
        response.raise_for_status()
        index = response.json()
    obj = index["database"]
    digest = obj["sha256_uncompressed"]
    if not isinstance(digest, str) or not DIGEST.fullmatch(digest):
        raise ValueError("Release index has no valid uncompressed SHA-256")
    url = urljoin(site + "/", obj["path"])
    if urlsplit(url)[:2] != urlsplit(site)[:2]:
        raise ValueError("Snapshot URL is outside the selected map origin")
    return {"artifact_id": "sha256:" + digest, "site": site, "url": url, "built_at": index["built_at"],
            "sha256": digest, "declared_bytes": obj.get("bytes_uncompressed")}


def _hydrate(meta, dest, capacity):
    used = sum(p.stat().st_size for p in dest.parent.glob("*.sqlite"))
    room = capacity - used
    if room <= 0 or meta.get("declared_bytes") is not None and meta["declared_bytes"] > room:
        raise ValueError("Snapshot cache capacity reached; choose a larger --max-cache-mib or another cache")
    digest = hashlib.sha256()
    with tempfile.NamedTemporaryFile(dir=dest.parent, prefix=".snapshot-", suffix=".partial", delete=False) as f:
        partial = Path(f.name)
    try:
        with requests.get(meta["url"], stream=True, timeout=(10, 90),
                          headers={"Accept-Encoding": "identity"}) as response:
            response.raise_for_status()
            with gzip.GzipFile(fileobj=response.raw) as src, partial.open("wb") as dst:
                size = 0
                while chunk := src.read(BLOCK):
                    size += len(chunk)
                    if size > room:
                        raise ValueError("Snapshot exceeds cache capacity; increase --max-cache-mib")
                    digest.update(chunk)
                    dst.write(chunk)
                dst.flush()
                os.fsync(dst.fileno())
        if digest.hexdigest() != meta["sha256"]:
            raise ValueError("Snapshot digest mismatch; refresh the release index and retry")
        if meta.get("declared_bytes") is not None and size != meta["declared_bytes"]:
            raise ValueError("Uncompressed size differs from the release index")
        with contextlib.closing(sqlite3.connect(partial.as_uri() + "?mode=ro&immutable=1", uri=True)) as db:
            built = db.execute("SELECT value FROM build_info WHERE key='built_at'").fetchone()
            if not built or built[0] != meta["built_at"]:
                raise ValueError("Release index and database build date disagree")
            db.execute("SELECT gene_id FROM gene_summary LIMIT 1").fetchone()
        os.replace(partial, dest)
        return size
    finally:
        partial.unlink(missing_ok=True)


def resolve(identifier="latest", *, cache=None, site=SITE, offline=False, pin=False, capacity=CAPACITY):
    """Return a verified SQLite path and receipt. Existing pinned versions are preserved."""
    if identifier != "latest" and not (identifier.startswith("sha256:") and DIGEST.fullmatch(identifier[7:])):
        raise ValueError("identifier must be latest or sha256: followed by a lowercase SHA-256")
    if capacity <= 0:
        raise ValueError("cache capacity must be positive")
    site = site.rstrip("/")
    url = urlsplit(site)
    if url.scheme != "https" and not (url.scheme == "http" and url.hostname in {"localhost", "127.0.0.1", "::1"}):
        raise ValueError("Use an HTTPS map origin or a loopback preview server")
    if url.username or url.password or url.query or url.fragment:
        raise ValueError("Use a map origin without credentials, query or fragment")
    root = Path(cache or ROOT / "cache" / "snapshots").expanduser().resolve()
    root.mkdir(parents=True, exist_ok=True)
    site_key = hashlib.sha256(site.encode()).hexdigest()
    latest = root / f"latest-{site_key}.json"
    with _lock(root):
        # A killed writer can leave a partial, never a falsely ready object.
        # The lock proves no other resolver is writing here. Only remove its
        # own temporary files in this dedicated cache.
        for interrupted in root.glob(".snapshot-*.partial"):
            interrupted.unlink(missing_ok=True)
        observed = False
        meta = _read(latest) if identifier == "latest" else _read(root / f"{identifier[7:]}.json")
        if not offline and (identifier == "latest" or not meta):
            try:
                release = _retry(_manifest, site)
                if identifier != "latest" and release["artifact_id"] != identifier:
                    raise ValueError("This version is absent from the cache and the map now serves a different release")
                meta, observed = release, True
            except (requests.ConnectionError, requests.Timeout):
                if meta is None:
                    raise
                offline = True
        if not meta:
            raise ValueError("Snapshot is unavailable offline; resolve it online first")
        digest = meta["sha256"]
        if not DIGEST.fullmatch(digest) or (identifier != "latest" and identifier != "sha256:" + digest):
            raise ValueError("Invalid digest in local snapshot metadata")
        dest, receipt = root / f"{digest}.sqlite", root / f"{digest}.json"
        prior = _read(receipt) or {}
        if dest.is_file():
            with dest.open("rb") as cached:
                good = hashlib.file_digest(cached, "sha256").hexdigest() == digest
        else:
            good = False
        if good:
            size = dest.stat().st_size
        elif offline:
            raise ValueError("Offline snapshot is missing or failed SHA-256 verification")
        else:
            # An older ID may point to a mutable source path. Always verify it
            # against the requested digest before atomically replacing a cache file.
            size = _retry(_hydrate, meta, dest, capacity)
        receipt_data = {**meta, "bytes": size, "pinned": bool(prior.get("pinned") or pin),
                        "verified_at": _utc()}
        _save(receipt, receipt_data)
        if observed:
            _save(latest, receipt_data)
        return {**receipt_data, "path": str(dest), "availability": "offline cache" if offline else
                ("verified cache" if good else "download verified")}


def main(argv=None):
    ap = argparse.ArgumentParser(prog="alzh snapshot", description=__doc__)
    ap.add_argument("identifier", nargs="?", default="latest", help="latest or sha256:<digest>")
    ap.add_argument("--site", default=SITE, help="map origin")
    ap.add_argument("--cache", help="snapshot cache (default: ALZH_HOME/cache/snapshots)")
    ap.add_argument("--offline", action="store_true")
    ap.add_argument("--pin", action="store_true", help="record this release as an offline pin")
    ap.add_argument("--max-cache-mib", default=CAPACITY // BLOCK, type=int)
    ap.add_argument("--path-only", action="store_true", help="print only the verified SQLite path")
    args = ap.parse_args(argv)
    try:
        result = resolve(args.identifier, site=args.site, cache=args.cache, offline=args.offline, pin=args.pin,
                         capacity=args.max_cache_mib * BLOCK)
    except (ValueError, OSError, EOFError, KeyError, sqlite3.DatabaseError, ProtocolError, requests.RequestException) as exc:
        ap.exit(1, f"Snapshot unavailable: {exc}\n")
    print(result["path"] if args.path_only else json.dumps(result, indent=2, ensure_ascii=False))
    return 0
