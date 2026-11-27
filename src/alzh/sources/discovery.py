"""Discover AD and Parkinson brain studies across scBaseCount, ENA/GEO and CELLxGENE.

Only repository and publication identifiers, study titles and aggregate coverage
are retained. Supply the DuckDB executable or install the Python duckdb package.
"""
from __future__ import annotations

import argparse
from collections import defaultdict
import json
import re
import shutil
import subprocess
from urllib.parse import quote
import xml.etree.ElementTree as ET

from alzh.common import Part, now_iso
from alzh.sources.cells import CURATION

ARC, CZI, ENA, EPMC = "scbasecount_discovery", "cellxgene_discovery", "ena_discovery", "epmc_discovery"
OBJECT = "scbasecount/2026-01-12/metadata/GeneFull_Ex50pAS/Homo_sapiens/sample_metadata.parquet"
BUCKET = "arc-institute-virtual-cell-atlas"
INFO = "https://storage.googleapis.com/storage/v1/b/" + BUCKET + "/o/" + quote(OBJECT, safe="")
OBJECT_URL = f"https://storage.googleapis.com/{BUCKET}/{OBJECT}"
DISEASES = {"MONDO:0004975": "Alzheimer disease", "MONDO:0005180": "Parkinson disease"}
BRAIN = re.compile(r"brain|cortex|cortical|hippocamp|entorhinal|cereb|substantia nigra|\bnigra\b|"
                   r"striatu|caudate|putamen|amygdal|thalam|white matter|basal gangli|cingulate|\bBA\d{1,2}\b", re.I)
MODEL = re.compile(r"organoid|mouse|murine|graft|iPSC|in vitro|cultured|cell line|kidney|adrenal|renal", re.I)
DOI_PREFIX = re.compile(r"^(?:https?://(?:dx\.)?doi\.org/|doi:\s*)", re.I)


def _doi(value):
    return DOI_PREFIX.sub("", value or "").strip().lower()


def _brain(label):
    return bool(label and BRAIN.search(label) and not MODEL.search(label))


def _arc_rows(part):
    meta = part.get(ARC, INFO, params={"fields": "size,generation,md5Hash,updated"})
    if not str(meta["generation"]).isdigit() or int(meta["size"]) > 8_000_000:
        raise ValueError("Unexpected scBaseCount experiment metadata object")
    url = OBJECT_URL + "?generation=" + meta["generation"]
    # Read selected metadata columns only from the immutable cloud generation.
    # Neither cell matrices nor free-text donor/health annotations enter a build.
    sql = f"""SELECT DISTINCT srx_accession, czi_collection_id, disease_ontology_term_id, tissue
        FROM read_parquet('{url}') WHERE contains(disease_ontology_term_id,'MONDO:0004975')
        OR contains(disease_ontology_term_id,'MONDO:0005180') ORDER BY srx_accession"""
    executable = shutil.which("duckdb")
    if executable:
        proc = subprocess.run([executable, "-json", "-c", sql], check=True, capture_output=True, text=True)
        rows = json.loads(proc.stdout)
    else:
        try:
            import duckdb
        except ImportError:
            raise RuntimeError("Install the duckdb CLI or run uv run --with duckdb alzh fetch discovery") from None
        with duckdb.connect() as db:
            cur = db.execute(sql)
            rows = [dict(zip((c[0] for c in cur.description), row)) for row in cur.fetchall()]
    return rows, meta


def _collections(catalogue):
    groups = {}
    for dataset in catalogue:
        if not any(o["ontology_term_id"] == "NCBITaxon:9606" for o in dataset["organism"]):
            continue
        tissues = {t["label"] for t in dataset["tissue"] if t.get("tissue_type") == "tissue" and _brain(t["label"])}
        if not tissues:
            continue
        for d in {DISEASES[x["ontology_term_id"]] for x in dataset["disease"] if x["ontology_term_id"] in DISEASES}:
            cid = dataset["collection_id"]
            item = groups.setdefault((cid, d), {"title": dataset["collection_name"], "doi": _doi(dataset["collection_doi"]),
                                               "datasets": set(), "tissues": set()})
            item["datasets"].add(dataset["dataset_id"])
            item["tissues"].update(tissues)
    return groups


def _archive_studies(part, experiments):
    by_exp = {}
    for i in range(0, len(experiments), 35):
        batch = experiments[i:i + 35]
        query = " OR ".join(f'experiment_accession="{e}"' for e in batch)
        results = part.get(ENA, "https://www.ebi.ac.uk/ena/portal/api/search", params={
            "result": "read_experiment", "query": query, "format": "json",
            "fields": "experiment_accession,study_accession", "limit": "0"}, pause=0.1)
        for item in results:
            accession, project = item["experiment_accession"], item["study_accession"]
            if accession not in batch or not re.fullmatch(r"PRJ[A-Z]{2}\d+", project):
                raise ValueError("Unexpected ENA experiment-to-study mapping")
            if accession in by_exp and by_exp[accession] != project:
                raise ValueError("Conflicting ENA experiment-to-study mapping")
            by_exp[accession] = project
    return by_exp


def _provenance(part, projects):
    result = {}
    for project in sorted(set(projects)):
        xml = ET.fromstring(part.get(ENA, "https://www.ebi.ac.uk/ena/browser/api/xml/" + project,
                                     as_json=False, pause=0.08))
        pmids = {x.findtext("ID") for x in xml.findall(".//XREF_LINK") if x.findtext("DB") == "PUBMED"}
        gses = {e.text for e in xml.findall(".//EXTERNAL_ID") if re.fullmatch(r"GSE\d+", e.text or "")}
        result[project] = {"title": xml.findtext(".//TITLE") or project, "pmids": {p for p in pmids if p and p.isdigit()},
                           "gses": gses}
    pmids = sorted(set().union(*(item["pmids"] for item in result.values())))
    doi_by_pmid = {}
    for i in range(0, len(pmids), 40):
        batch = pmids[i:i + 40]
        data = part.get(EPMC, "https://www.ebi.ac.uk/europepmc/webservices/rest/search", params={
            "format": "json", "query": "SRC:MED AND (" + " OR ".join("EXT_ID:" + pm for pm in batch) + ")",
            "pageSize": 100})
        for r in data["resultList"]["result"]:
            if r.get("id") in batch and r.get("doi"):
                doi_by_pmid[r["id"]] = _doi(r["doi"])
    return result, doi_by_pmid


def run():
    p = Part("discovery")
    day = now_iso()[:10]
    p.source(ARC, name="Arc scBaseCount human experiment metadata", url="https://arcinstitute.org/tools/virtualcellatlas",
             licence="CC0 1.0", redistribution="open", version="2026-01-12 GeneFull_Ex50pAS")
    p.source(CZI, name="CZ CELLxGENE public dataset catalogue", url=CURATION, licence="CC BY 4.0; cite contributors",
             redistribution="open", version=day)
    p.source(ENA, name="European Nucleotide Archive study records and GEO cross-references", url="https://www.ebi.ac.uk/ena/",
             licence="EMBL-EBI Terms of Use; study identifiers, titles and links only", redistribution="open", version=day)
    p.source(EPMC, name="Europe PMC publication identifiers", url="https://europepmc.org/",
             licence="Bibliographic identifiers only", redistribution="open", version=day)
    p.exec("""CREATE TABLE atlas_collections(collection_id TEXT, disease TEXT, title TEXT, doi TEXT,
        n_datasets INTEGER, tissues_json TEXT, url TEXT, known_from TEXT, date_basis TEXT, source_id TEXT,
        PRIMARY KEY(collection_id,disease));
        CREATE TABLE atlas_study_coverage(study_id TEXT,disease TEXT,title TEXT,geo_accessions TEXT,pmids TEXT,
        dois TEXT,n_experiments INTEGER,collection_ids TEXT,match_basis TEXT,url TEXT,known_from TEXT,
        date_basis TEXT,source_id TEXT,PRIMARY KEY(study_id,disease));""")
    arc, object_info = _arc_rows(p)
    p.exec("UPDATE _sources SET version=?,notes=? WHERE source_id=?",
           ("2026-01-12 GeneFull_Ex50pAS, GCS generation " + object_info["generation"],
            "Cloud object MD5 (base64) " + object_info["md5Hash"] + ". Derived coverage uses ENA project and GEO "
            "identifiers, Europe PMC DOI links and the CELLxGENE catalogue. Overlap describes recorded links.", ARC))
    catalog = _collections(p.get(CZI, CURATION))
    present = defaultdict(set)
    by_doi = defaultdict(set)
    for (cid, d), item in sorted(catalog.items()):
        present[d].add(cid)
        if item["doi"]:
            by_doi[d, item["doi"]].add(cid)
        p.insert("atlas_collections", [dict(collection_id=cid, disease=d, title=item["title"], doi=item["doi"] or None,
            n_datasets=len(item["datasets"]), tissues_json=sorted(item["tissues"]),
            url=f"https://cellxgene.cziscience.com/collections/{cid}",
            known_from=day, date_basis="catalogue_observation", source_id=CZI)])
    chosen = [r for r in arc if _brain(r["tissue"])]
    codes = sorted({r["srx_accession"] for r in chosen if re.fullmatch(r"[SED]RX\d+", r["srx_accession"] or "")})
    projects = _archive_studies(p, codes)
    info, doi_by_pmid = _provenance(p, projects.values())
    groups = defaultdict(lambda: {"experiments": set(), "explicit": set()})
    for r in chosen:
        exp, cid = r["srx_accession"], r["czi_collection_id"]
        study = projects.get(exp) or (f"CZI:{cid}" if cid else "unresolved")
        for term in set(re.findall(r"MONDO:\d+", r["disease_ontology_term_id"] or "")) & DISEASES.keys():
            d = DISEASES[term]
            group = groups[study, d]
            group["experiments"].add(exp)
            if cid in present[d]:
                group["explicit"].add(cid)
    for (study, d), group in sorted(groups.items()):
        item = info.get(study, {})
        pmids = item.get("pmids", set())
        dois = sorted({doi_by_pmid[pm] for pm in pmids if pm in doi_by_pmid})
        related = set().union(*(by_doi[d, doi] for doi in dois))
        explicit = group["explicit"]
        basis = ("explicit_collection" if explicit else "shared_publication" if related else
                 "unresolved_study" if study == "unresolved" else "no_identifier_match")
        # The strongest available relation is reported; weaker DOI matches cannot
        # acquire the stronger "explicit collection" label by union.
        ids = sorted(explicit or related)
        url = ("https://www.ebi.ac.uk/ena/browser/view/" + study if study in info else
               "https://cellxgene.cziscience.com/collections/" + study[4:] if study.startswith("CZI:") else None)
        title = item.get("title") or (catalog.get((study[4:], d), {}).get("title") if study.startswith("CZI:") else None)
        p.insert("atlas_study_coverage", [dict(study_id=study,disease=d,title=title or "Unresolved archive study",
            geo_accessions=sorted(item.get("gses", set())), pmids=sorted(pmids), dois=dois,
            n_experiments=len(group["experiments"]),collection_ids=ids,match_basis=basis,url=url,
            known_from=day,date_basis="cross_catalogue_observation",source_id=ARC)])
    return p.close()


def main(argv=None):
    argparse.ArgumentParser(description=__doc__).parse_args(argv)
    run()
