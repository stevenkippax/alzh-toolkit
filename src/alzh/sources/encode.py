"""Rush brain assays and Alzheimer credible-set SNVs overlapping ENCODE enhancer predictions."""

import argparse
import bisect
import csv
import gzip
import hashlib
import io
import sqlite3
from collections import defaultdict

from alzh.common import PARTS, Part, now_iso

HOST = "https://www.encodeproject.org"
ANNOTATION = "ENCSR211YDO"
FILE = "ENCFF352RWS"  # Guigó lab, EPIraction v1.2.0, GRCh38 / GENCODE V40.
SOURCE = "encode_rush"
FIELDS = [
    "accession",
    "assay_title",
    "biosample_summary",
    "biosample_ontology.term_name",
    "target.label",
    "date_released",
    "lab.title",
]


def diagnosis(summary):
    """Use only explicit portal labels. A missing label does not establish a healthy control."""
    label = summary.casefold().split(";")[0]
    if "alzheimer" in label:
        return "Alzheimer’s disease"
    if "mild cognitive impairment" in label:
        return "Mild cognitive impairment"
    if "cognitive impairment" in label:
        return "Cognitive impairment"
    return "No diagnosis in summary"


def run():
    ot_path = PARTS / "opentargets.sqlite"
    if not ot_path.is_file():
        ot_path = PARTS.parent / "alzmap.sqlite"
    if not ot_path.is_file():
        raise ValueError(
            "Fetch opentargets before encode to supply the credible-set variants."
        )
    variants = defaultdict(list)
    with sqlite3.connect(f"{ot_path.as_uri()}?mode=ro", uri=True) as ot:
        for chrom, pos, vid in ot.execute("""SELECT chrom,pos,variant_id FROM variants
                WHERE length(ref)=1 AND length(alt)=1 ORDER BY chrom,pos,variant_id"""):
            variants[chrom].append((pos, vid))
    positions = {chrom: [v[0] for v in hits] for chrom, hits in variants.items()}
    part = Part("encode")
    observed = now_iso()[:10]
    part.source(
        SOURCE,
        name="ENCODE Consortium / Rush Alzheimer's brain collection and Guigó lab EPIraction",
        url=f"{HOST}/annotations/{ANNOTATION}/",
        redistribution="open",
        licence="ENCODE unrestricted use with attribution (encodeproject.org/help/citing-encode/)",
        version=f"{FILE} v1.2.0; RushAD collection retrieved {observed}",
        notes="Cite ENCODE, the experiment labs, and Roderic Guigó, CRG for the model. Variant coordinates from Open Targets.",
    )
    part.exec("""CREATE TABLE encode_experiments(accession TEXT PRIMARY KEY,assay TEXT,region TEXT,
        diagnosis_label TEXT,target TEXT,lab TEXT,release_date TEXT,known_from TEXT,date_basis TEXT,source_id TEXT);
        CREATE TABLE regulatory_overlaps(variant_id TEXT,chrom TEXT,pos INTEGER,element_start INTEGER,
        element_end INTEGER,gene_id TEXT,symbol TEXT,score REAL,file_accession TEXT,known_from TEXT,
        date_basis TEXT,source_id TEXT,PRIMARY KEY(variant_id,element_start,element_end,gene_id));""")
    graph = part.get(
        SOURCE,
        f"{HOST}/search/",
        params={
            "type": "Experiment",
            "internal_tags": "RushAD",
            "status": "released",
            "format": "json",
            "limit": "all",
            "field": FIELDS,
        },
    )
    if not graph["@graph"] or len(graph["@graph"]) != graph["total"]:
        raise ValueError("Incomplete released RushAD collection")
    part.insert(
        "encode_experiments",
        [
            dict(
                accession=e["accession"],
                assay=e["assay_title"],
                region=e["biosample_ontology"]["term_name"],
                diagnosis_label=diagnosis(e["biosample_summary"]),
                target=e.get("target", {}).get("label"),
                lab=e["lab"]["title"],
                release_date=e["date_released"],
                known_from=observed,
                date_basis="observation of current experiment metadata",
                source_id=SOURCE,
            )
            for e in graph["@graph"]
        ],
    )
    annotation = part.get(
        SOURCE, f"{HOST}/annotations/{ANNOTATION}/", params={"format": "json"}
    )
    f = next(f for f in annotation["files"] if f["accession"] == FILE)
    if (
        f["assembly"] != "GRCh38"
        or f["status"] != "released"
        or f["output_type"] != "thresholded element gene links"
    ):
        raise ValueError("Unexpected ENCODE file version or assembly")
    body = part.get(SOURCE, HOST + f["href"], as_json=False)
    if hashlib.md5(body, usedforsecurity=False).hexdigest() != f["md5sum"]:
        raise ValueError("ENCODE file checksum mismatch")
    rows = csv.DictReader(
        io.TextIOWrapper(gzip.GzipFile(fileobj=io.BytesIO(body))), delimiter="\t"
    )
    for r in rows:
        if r["class"] != "enhancer":
            continue
        chrom = r["#chr"].removeprefix("chr")
        start, end = int(r["start"]), int(r["end"])
        # A one-based SNV lies in a zero-based half-open BED interval iff start < pos <= end.
        coords = positions.get(chrom, [])
        for pos, vid in variants[chrom][
            bisect.bisect_right(coords, start) : bisect.bisect_right(coords, end)
        ]:
            part.db.execute(
                "INSERT INTO regulatory_overlaps VALUES (?,?,?,?,?,?,?,?,?,?,?,?)",
                (
                    vid,
                    chrom,
                    pos,
                    start,
                    end,
                    r["TargetGeneEnsemblID"],
                    r["TargetGene"],
                    float(r["Score"]),
                    FILE,
                    observed,
                    "date this ENCODE / Open Targets intersection was computed",
                    SOURCE,
                ),
            )
    return part.close()


def main(argv=None):
    argparse.ArgumentParser(description=__doc__).parse_args(argv)
    run()
