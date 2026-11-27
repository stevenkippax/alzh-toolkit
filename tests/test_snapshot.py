import contextlib
import gzip
import hashlib
import http.server
import json
from pathlib import Path
import sqlite3
import tempfile
import threading
import unittest
from concurrent.futures import ThreadPoolExecutor

import requests

from alzh.snapshot import resolve


class SnapshotResolver(unittest.TestCase):
    def setUp(self):
        work = tempfile.TemporaryDirectory()
        self.addCleanup(work.cleanup)
        root = Path(work.name)
        self.cache = root / "cache"
        fixture = root / "fixture.sqlite"
        with contextlib.closing(sqlite3.connect(fixture)) as db:
            db.executescript("""CREATE TABLE build_info(key TEXT,value TEXT);
                INSERT INTO build_info VALUES('built_at','2026-11-27');
                CREATE TABLE gene_summary(gene_id TEXT);
                INSERT INTO gene_summary VALUES ('ENSG1');""")
            db.commit()
        raw = fixture.read_bytes()
        self.sha = hashlib.sha256(raw).hexdigest()
        self.gzip = gzip.compress(raw)
        self.advertised = self.sha
        self.status, self.downloads = 200, 0
        fixture_state = self

        class Handler(http.server.BaseHTTPRequestHandler):
            def do_GET(self):
                if self.path == "/api/index.json":
                    self.send_response(fixture_state.status)
                    data = json.dumps({"built_at": "2026-11-27", "database": {"path": "/download/db.gz",
                        "sha256_uncompressed": fixture_state.advertised, "bytes_uncompressed": len(raw)}}).encode()
                elif self.path == "/download/db.gz":
                    self.send_response(200)
                    fixture_state.downloads += 1
                    data = fixture_state.gzip
                else:
                    self.send_error(404)
                    return
                self.end_headers()
                self.wfile.write(data)

            def log_message(self, *args):
                pass
        self.server = http.server.ThreadingHTTPServer(("127.0.0.1", 0), Handler)
        self.addCleanup(self.server.server_close)
        thread = threading.Thread(target=self.server.serve_forever, daemon=True)
        thread.start()
        self.addCleanup(self.server.shutdown)
        self.site = f"http://127.0.0.1:{self.server.server_port}"

    def get(self, identifier="latest", **opts):
        return resolve(identifier, cache=self.cache, site=self.site, **opts)

    def test_cold_concurrent_pinned_and_offline(self):
        with ThreadPoolExecutor(max_workers=2) as pool:
            found = list(pool.map(lambda _: self.get(pin=True), range(2)))
        self.assertEqual(self.downloads, 1)
        self.assertTrue(all(r["artifact_id"] == f"sha256:{self.sha}" for r in found))
        result = self.get(found[0]["artifact_id"], offline=True)
        self.assertTrue(result["pinned"])
        with contextlib.closing(sqlite3.connect(result["path"])) as db:
            self.assertEqual(db.execute("select gene_id from gene_summary").fetchone()[0], "ENSG1")
        Path(result["path"]).write_bytes(b"corrupt fixture cache")
        with self.assertRaisesRegex(ValueError, "verification"):
            self.get(offline=True)
        self.assertEqual(self.get()["availability"], "download verified")

    def test_changed_release_auth_and_interrupted_cache(self):
        old = self.get()
        self.advertised = "a" * 64
        with self.assertRaisesRegex(ValueError, "digest mismatch"):
            self.get()
        self.assertEqual(self.get(offline=True)["sha256"], old["sha256"])
        self.assertEqual(list(self.cache.glob("*.partial")), [])
        self.status = 403
        with self.assertRaises(requests.HTTPError):
            self.get()

    def test_quota_and_bad_id(self):
        with self.assertRaisesRegex(ValueError, "capacity"):
            self.get(capacity=32)
        self.assertEqual(list(self.cache.glob("*.sqlite")), [])
        with self.assertRaises(ValueError):
            self.get("../outside")
        with self.assertRaisesRegex(ValueError, "different release"):
            self.get("sha256:" + "c" * 64)
