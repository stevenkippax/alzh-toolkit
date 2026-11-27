"""Read GWAS-SSF windows using tabix virtual offsets and bounded HTTP byte ranges.

Format specifications: https://github.com/samtools/hts-specs (tabix and BGZF).
The input is the Catalog's harmonised 1-based GRCh38 point format only.
"""

from __future__ import annotations

import csv
import gzip
import hashlib
import io
import re
import struct
from datetime import UTC, datetime

import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

from alzh.common import USER_AGENT

MAX_RANGE = 1_000_000
MAX_BYTES = 16 * 1024 * 1024
REGION = re.compile(r"(?:chr)?([1-9]|1[0-9]|2[0-2]|X|Y|MT):([0-9]+)-([0-9]+)")


def parse_region(value):
    match = REGION.fullmatch(value)
    if not match:
        raise ValueError("Use GRCh38 coordinates, e.g. 19:44908684-44908684")
    chrom, start, end = match.group(1), int(match.group(2)), int(match.group(3))
    if not 1 <= start <= end < 2**29 or end - start + 1 > MAX_RANGE:
        raise ValueError("The inclusive interval must span 1 to 1,000,000 bases")
    return chrom, start, end


def chunks_for(compressed_index, chrom, start, end):
    # The linear index and bin tests use zero-based half-open coordinates.
    with gzip.GzipFile(fileobj=io.BytesIO(compressed_index)) as f:
        if f.read(4) != b"TBI\x01":
            raise ValueError("Invalid tabix index")
        nref, _, seq_col, beg_col, _, _, _, name_size = struct.unpack("<8i", f.read(32))
        if (seq_col, beg_col) != (1, 2) or not 0 < name_size <= 100_000:
            raise ValueError("Unsupported index coordinates")
        names = f.read(name_size).rstrip(b"\0").decode().split("\0")
        if len(names) != nref:
            raise ValueError("Invalid chromosome dictionary")
        if chrom not in names:
            return []
        bins = {0}
        for base, shift in ((1, 26), (9, 23), (73, 20), (585, 17), (4681, 14)):
            bins.update(
                range(base + ((start - 1) >> shift), base + ((end - 1) >> shift) + 1)
            )
        for name in names:
            candidates = []
            (n_bins,) = struct.unpack("<i", f.read(4))
            for _ in range(n_bins):
                bin_id, n = struct.unpack("<Ii", f.read(8))
                chunk_data = f.read(16 * n)
                if name == chrom and bin_id in bins:
                    candidates.extend(struct.iter_unpack("<QQ", chunk_data))
            (n_lin,) = struct.unpack("<i", f.read(4))
            linear = f.read(8 * n_lin)
            if name == chrom:
                window = (start - 1) >> 14
                floor = (
                    struct.unpack_from("<Q", linear, 8 * window)[0]
                    if window < n_lin
                    else 0
                )
                merged = []
                for lo, hi in sorted(candidates):
                    lo = max(lo, floor)
                    if hi <= lo:
                        continue
                    if merged and lo <= merged[-1][1]:
                        merged[-1] = (merged[-1][0], max(merged[-1][1], hi))
                    else:
                        merged.append((lo, hi))
                return merged
    return []


def bgzf_slice(raw, first_virtual, last_virtual):
    """Extract complete rows between virtual offsets from a block-aligned range."""
    block0, offset0 = divmod(first_virtual, 65536)
    block1, offset1 = divmod(last_virtual, 65536)
    pos = 0
    result = bytearray()
    while block0 + pos < block1 or (block0 + pos == block1 and offset1):
        # GWAS-SSF uses standard 18-byte BGZF headers with BC in the first subfield.
        if (
            raw[pos : pos + 4] != b"\x1f\x8b\x08\x04"
            or raw[pos + 12 : pos + 16] != b"BC\x02\x00"
        ):
            raise ValueError("Invalid BGZF block in selected window")
        size = struct.unpack_from("<H", raw, pos + 16)[0] + 1
        dec = gzip.decompress(raw[pos : pos + size])
        first = offset0 if pos == 0 else 0
        stop = offset1 if block0 + pos == block1 else len(dec)
        if stop > len(dec) or first > stop:
            raise ValueError("Index points outside a BGZF block")
        result.extend(dec[first:stop])
        pos += size
    return result.decode("utf-8")


def fetch_window(base, accession, region):
    chrom, start, end = parse_region(region)
    file_url = f"{base}/harmonised/{accession}.h.tsv.gz"
    receipts = []
    session = requests.Session()
    retries = Retry(total=2, backoff_factor=0.5, status_forcelist=(429, 502, 503, 504))
    session.mount("https://", HTTPAdapter(max_retries=retries))
    session.headers.update({"User-Agent": USER_AGENT, "Accept-Encoding": "identity"})
    byte_count = 0

    def fetch(url, *, limit, interval=None, etag=None):
        nonlocal byte_count
        headers = {"Range": f"bytes={interval[0]}-{interval[1]}"} if interval else {}
        if etag and not etag.startswith("W/"):
            headers["If-Match"] = etag
        with session.get(
            url, headers=headers, stream=True, timeout=(30, 60)
        ) as response:
            if response.status_code == 404:
                raise ValueError(
                    f"{accession} lacks a harmonised GRCh38 file, metadata or tabix index at {url}"
                )
            response.raise_for_status()
            if interval:
                content_range = re.fullmatch(
                    r"bytes (\d+)-(\d+)/(\d+)",
                    response.headers.get("Content-Range", ""),
                )
                if response.status_code != 206 or not content_range:
                    raise ValueError("Archive did not honour the byte range")
                lo, hi, total = map(int, content_range.groups())
                if (lo, hi) != (interval[0], min(interval[1], total - 1)):
                    raise ValueError("Archive returned a different byte range")
            body = response.raw.read(min(limit, MAX_BYTES - byte_count) + 1)
            byte_count += len(body)
            if len(body) > limit or byte_count > MAX_BYTES:
                raise ValueError(
                    "Archive query exceeded its read budget; use a smaller interval"
                )
            if interval and len(body) != hi - lo + 1:
                raise ValueError("Incomplete archive range")
            receipts.append(
                {
                    "url": url,
                    "range": headers.get("Range"),
                    "bytes": len(body),
                    "sha256": hashlib.sha256(body).hexdigest(),
                    "etag": response.headers.get("ETag"),
                    "last_modified": response.headers.get("Last-Modified"),
                }
            )
            return body

    with session:
        metadata = fetch(file_url + "-meta.yaml", limit=131072).decode()
        if not all(
            re.search(rf"^{key}:\s*{value}\s*$", metadata, re.MULTILINE)
            for key, value in (
                ("genome_assembly", "GRCh38"),
                ("coordinate_system", "1-based"),
                ("gwas_id", accession),
                ("is_harmonised", "true"),
            )
        ):
            raise ValueError(
                "The file metadata does not confirm the selected study and GRCh38 coordinates"
            )
        index = fetch(file_url + ".tbi", limit=4 * 1024 * 1024)
        first = fetch(file_url, limit=65536, interval=(0, 65535))
        etag = receipts[-1]["etag"]
        header = (
            gzip.GzipFile(fileobj=io.BytesIO(first))
            .readline()
            .decode()
            .strip()
            .lstrip("#")
            .split("\t")
        )
        if (
            header[:2] != ["chromosome", "base_pair_location"]
            or "effect_allele" not in header
        ):
            raise ValueError("Unsupported summary-statistics header")
        rows = []
        for lo, hi in chunks_for(index, chrom, start, end):
            begin = lo >> 16
            finish = (hi >> 16) + (65535 if hi % 65536 else -1)
            if finish - begin + 1 > MAX_BYTES - byte_count:
                raise ValueError(
                    "Index window is too large; request a smaller interval"
                )
            data = fetch(
                file_url, limit=finish - begin + 1, interval=(begin, finish), etag=etag
            )
            for row in csv.DictReader(
                io.StringIO(bgzf_slice(data, lo, hi)), fieldnames=header, delimiter="\t"
            ):
                if (
                    row["chromosome"] == chrom
                    and start <= int(row["base_pair_location"]) <= end
                ):
                    rows.append(row)
    return {
        "assembly": "GRCh38",
        "region": region,
        "rows": rows,
        "transferred_bytes": byte_count,
        "fetches": receipts,
        "retrieved_at": datetime.now(UTC).isoformat(),
    }
