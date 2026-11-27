"""Public rare-variant burden, brain-cell lead eQTLs and CSF proteogenomic assays.

Read the released top-association files for seven broad cell classes, retaining
tested nulls as well as significant results. Full chromosome matrices are never
downloaded. Consult the source records for the cohort and phenotype definitions.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import io
import json
import math
from concurrent.futures import ThreadPoolExecutor
from datetime import date

from alzh.common import Part, http
from alzh.sources.gwas_catalog import API

CELLS = {
    "Ast": "astrocyte",
    "End": "endothelial cell",
    "Ext": "excitatory neuron",
    "IN": "inhibitory neuron",
    "MG": "microglia",
    "OD": "oligodendrocyte",
    "OPC": "oligodendrocyte progenitor cell",
}
RECORDS = {
    "holstege_burden": "6818051",
    "singlebrain": "14908182",
    "fujita_saige": "15860973",
}
WESTERN = "western_csf_catalog"
PMID = 39528825

TABLES = {
    "exome_burden": """(gene_id TEXT, symbol TEXT, mask TEXT, pvalue REAL, beta REAL,
        se REAL, cmac REAL, known_from TEXT, source_id TEXT, PRIMARY KEY(gene_id, mask))""",
    "brain_eqtl": """(gene_id TEXT, feature TEXT, cell_type TEXT, rsid TEXT, chrom TEXT, pos INTEGER,
        ref TEXT, alt TEXT, effect_allele TEXT, beta REAL, se REAL, pvalue REAL, qvalue REAL,
        gene_pvalue REAL, known_from TEXT, source_id TEXT,
        PRIMARY KEY(gene_id, feature, cell_type, rsid, pos, alt, source_id))""",
    "csf_assays": """(study_id TEXT PRIMARY KEY, trait TEXT, sample TEXT, sumstats_url TEXT,
        licence_url TEXT, publication_date TEXT, known_from TEXT, source_id TEXT)""",
}


def number(value):
    if value in (None, "", "NA", "NaN", "nan", "."):
        return None
    value = float(value)
    if not math.isfinite(value):
        return None
    return value


def zenodo(p, source_id):
    record_id = RECORDS[source_id]
    url = f"https://zenodo.org/records/{record_id}"
    # Register provisionally so the metadata request itself gets a receipt.
    p.source(
        source_id, name=source_id, url=url, licence="CC BY 4.0", redistribution="open"
    )
    record = p.get(source_id, f"https://zenodo.org/api/records/{record_id}")
    meta = record["metadata"]
    if meta["license"]["id"].lower() != "cc-by-4.0" or str(record["id"]) != record_id:
        raise ValueError(f"Unexpected record identity or licence: {url}")
    creators = ", ".join(c["name"] for c in meta["creators"])
    p.source(
        source_id,
        name=meta["title"],
        url=url,
        licence="CC BY 4.0",
        redistribution="open",
        version=record["doi"],
        notes=f"Credit: {creators}. Values selected and columns normalised by alzh-toolkit.",
    )
    # Some records carry a backdated publication date. Bound availability by
    # both the indexed version timestamp and the depositor's release date.
    known = max(record["updated"][:10], meta["publication_date"][:10])
    date.fromisoformat(known)
    return {f["key"]: f for f in record["files"]}, known


def tsv(p, source_id, entry):
    # Only the named top hits or burden table may be requested through here.
    if entry["size"] > 8_000_000:
        raise ValueError(f"Unexpected lead-file size: {entry['key']}")
    raw = p.get(source_id, entry["links"]["self"], as_json=False, cache_days=365)
    checksum = "md5:" + hashlib.md5(raw, usedforsecurity=False).hexdigest()
    if len(raw) != entry["size"] or entry["checksum"] != checksum:
        raise ValueError(f"File integrity failure for {entry['key']} from {source_id}")
    stream = io.BytesIO(raw)
    if entry["key"].endswith(".gz"):
        stream = gzip.GzipFile(fileobj=stream)
    with io.TextIOWrapper(stream, encoding="utf-8-sig", newline="") as text:
        yield from csv.DictReader(text, delimiter="\t")


def eqtl_row(r, cell, source_id, known):
    meta = source_id == "singlebrain"
    feature = r["feature"]

    def field(key):
        return None if r[key] in ("NA", ".", "") else r[key]

    pos = field("pos" if meta else "POS")
    chrom = field("chr" if meta else "CHR")
    return {
        "gene_id": feature.split(".")[0],
        "feature": feature,
        "cell_type": cell,
        "rsid": r["variant_id" if meta else "MarkerID"],
        "chrom": chrom.removeprefix("chr") if chrom else None,
        "pos": int(pos) if pos else None,
        "ref": field("ref" if meta else "Allele1"),
        "alt": field("alt" if meta else "Allele2"),
        "effect_allele": field("Allele" if meta else "Allele2"),
        "beta": number(r["fixed_beta" if meta else "BETA"]),
        "se": number(r["fixed_sd" if meta else "SE"]),
        "pvalue": number(r["Fixed_P" if meta else "p.value"]),
        "qvalue": number(r["qval"]) if meta else None,
        "gene_pvalue": number(r["ACAT_p"]) if not meta else None,
        "known_from": known,
        "source_id": source_id,
    }


def csf(p):
    p.source(
        WESTERN,
        name="Western et al. CSF proteogenomics · GWAS Catalog assay inventory",
        url=f"https://www.ebi.ac.uk/gwas/publications/{PMID}",
        licence="EMBL-EBI Terms of Use (catalogue metadata)",
        redistribution="open",
        version=f"PMID {PMID}",
        notes="Western et al. Nature Genetics (2024). Each summary-statistics file retains its own recorded licence.",
    )
    publication = p.get(WESTERN, f"{API}/publications/{PMID}")["publication_date"]

    def page(index):
        raw, receipt = http(
            "GET",
            f"{API}/studies",
            params={"pubmed_id": PMID, "page": index, "size": 200},
        )
        return json.loads(raw), receipt

    seen = set()

    def ingest(result):
        data, receipt = result
        p._log(WESTERN, receipt)
        # The paper date predates the observed Catalog mapping.
        observed = receipt["fetched_at"][:10]
        for s in data["_embedded"]["studies"]:
            if s["pubmed_id"] != PMID:
                raise ValueError("Unexpected publication in CSF assay inventory")
            seen.add(s["accession_id"])
            p.insert(
                "csf_assays",
                [
                    {
                        "study_id": s["accession_id"],
                        "trait": s["disease_trait"],
                        "sample": s.get("initial_sample_size"),
                        "sumstats_url": (s.get("full_summary_stats") or "").replace(
                            "http://", "https://"
                        ),
                        "licence_url": s.get("terms_of_license"),
                        "publication_date": publication,
                        "known_from": observed,
                        "source_id": WESTERN,
                    }
                ],
                replace=True,
            )

    first = page(0)
    pagination = first[0]["page"]
    ingest(first)
    with ThreadPoolExecutor(max_workers=2) as pool:
        for result in pool.map(page, range(1, pagination["totalPages"])):
            ingest(result)
    if len(seen) != pagination["totalElements"]:
        raise ValueError(
            "Incomplete CSF inventory; catalogues changed while paging. Re-fetch before publishing."
        )


def run():
    p = Part("molecular")
    for name, columns in TABLES.items():
        p.exec(f"CREATE TABLE {name} {columns}")
    files, known = zenodo(p, "holstege_burden")
    rows = (
        {
            "gene_id": r["gene_stable_id"],
            "symbol": r["gene_name"],
            "mask": r["group"],
            "pvalue": number(r["pvalue"]),
            "beta": number(r["beta"]),
            "se": number(r["se"]),
            "cmac": number(r["cmac_all"]),
            "known_from": known,
            "source_id": "holstege_burden",
        }
        for r in tsv(p, "holstege_burden", files["AD_burden_summary_stats.tsv"])
    )
    p.insert("exome_burden", rows)
    for source_id in ("singlebrain", "fujita_saige"):
        files, known = zenodo(p, source_id)
        for code, cell in CELLS.items():
            filename = (
                code
                + ("_eqtl" if source_id == "singlebrain" else "")
                + "_top_assoc.tsv.gz"
            )
            p.insert(
                "brain_eqtl",
                (
                    eqtl_row(r, cell, source_id, known)
                    for r in tsv(p, source_id, files[filename])
                ),
            )
        print(
            f"[molecular] {source_id}: seven brain-cell lead files verified", flush=True
        )
    csf(p)
    return p.close()


def main(argv=None):
    argparse.ArgumentParser(description=__doc__).parse_args(argv)
    run()


if __name__ == "__main__":
    main()
