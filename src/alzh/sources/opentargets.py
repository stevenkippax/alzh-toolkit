"""Open Targets Platform (CC0): gene-disease scores, Alzheimer's GWAS credible sets, fine-mapped
variants, locus-to-gene scores and molecular-QTL colocalisations.

    alzh fetch opentargets              # full run
    alzh fetch opentargets --universe   # gene scores + gene_universe.tsv only (fast)
    alzh fetch opentargets --limit 5    # first 5 studies only
"""
from __future__ import annotations

import argparse
import json

from alzh.common import UNIVERSE, Part

API = "https://api.platform.opentargets.org/api/v4/graphql"
SRC = "opentargets"
DISEASE = "MONDO_0004975"  # Alzheimer disease
EXTRA_TRAITS = ["EFO_0009268"]  # family history of Alzheimer's disease (proxy GWAS)
QTL_TYPES = ["eqtl", "pqtl", "sqtl", "tuqtl", "sceqtl", "scpqtl", "scsqtl", "sctuqtl"]
DATATYPES = ["genetic_association", "somatic_mutation", "known_drug", "affected_pathway",
             "rna_expression", "literature", "animal_model"]
TIER1_TOP = 2000


def gql(p: Part, query: str, variables: dict | None = None) -> dict:
    res = p.post(SRC, API, {"query": query, "variables": variables or {}}, pause=0.15)
    if res.get("errors"):
        raise RuntimeError(f"Open Targets error: {res['errors'][0].get('message', '')[:400]}")
    return res["data"]


def data_version(p: Part) -> str:
    d = gql(p, "{ meta { dataVersion { year month iteration } } }")["meta"]["dataVersion"]
    return f"{d['year']}.{d['month']}" + (f".{d['iteration']}" if d.get("iteration") else "")


def fetch_associations(p: Part) -> list[dict]:
    q = """query($i:Int!){ disease(efoId:"%s"){ associatedTargets(enableIndirect:true, page:{index:$i,size:3000}){
            count rows{ score target{ id approvedSymbol } datatypeScores{ id score } } } } }""" % DISEASE
    rows, i = [], 0
    while True:
        at = gql(p, q, {"i": i})["disease"]["associatedTargets"]
        rows.extend(at["rows"])
        if len(rows) >= at["count"] or not at["rows"]:
            break
        i += 1
    out = []
    for r in rows:
        ds = {d["id"]: d["score"] for d in r["datatypeScores"]}
        out.append({"gene_id": r["target"]["id"], "symbol": r["target"]["approvedSymbol"],
                    "disease_id": DISEASE, "score": r["score"], **{k: ds.get(k) for k in DATATYPES},
                    "source_id": SRC})
    return out


def write_universe(assoc: list[dict], l2g_genes: set[str] | None = None) -> None:
    l2g_genes = l2g_genes or set()
    ranked = sorted(assoc, key=lambda r: -r["score"])
    top = {r["gene_id"] for r in ranked[:TIER1_TOP]}
    UNIVERSE.parent.mkdir(parents=True, exist_ok=True)
    seen = set()
    with UNIVERSE.open("w") as f:
        f.write("gene_id\tsymbol\tot_score\ttier\n")
        for r in ranked:
            t1 = (r["gene_id"] in top or (r.get("genetic_association") or 0) > 0
                  or (r.get("known_drug") or 0) > 0 or r["gene_id"] in l2g_genes)
            f.write(f"{r['gene_id']}\t{r['symbol']}\t{r['score']:.5f}\t{1 if t1 else 2}\n")
            seen.add(r["gene_id"])
        for g in sorted(l2g_genes - seen):
            f.write(f"{g}\t\t0\t1\n")
    n1 = sum(1 for line in UNIVERSE.read_text().splitlines()[1:] if line.endswith("\t1"))
    print(f"[opentargets] gene_universe.tsv: {len(seen) + len(l2g_genes - seen)} genes, tier 1 = {n1}")


STUDY_FIELDS = """id studyType traitFromSource publicationFirstAuthor publicationDate pubmedId publicationJournal
    nCases nControls nSamples hasSumstats diseases{ id } discoverySamples{ ancestry sampleSize }
    credibleSets(page:{index:0,size:1}){ count }"""


def fetch_studies(p: Part) -> list[dict]:
    studies: dict[str, dict] = {}
    for did, indirect in [(DISEASE, "true")] + [(t, "false") for t in EXTRA_TRAITS]:
        i = 0
        while True:
            q = """query($i:Int!){ studies(diseaseIds:["%s"], enableIndirect:%s, page:{index:$i,size:100}){
                    count rows{ %s } } }""" % (did, indirect, STUDY_FIELDS)
            s = gql(p, q, {"i": i})["studies"]
            for r in s["rows"]:
                studies[r["id"]] = r
            if (i + 1) * 100 >= s["count"] or not s["rows"]:
                break
            i += 1
    return list(studies.values())


CS_FIELDS = """studyLocusId studyId chromosome position beta standardError pValueMantissa pValueExponent
    finemappingMethod confidence variant{ id rsIds chromosome position referenceAllele alternateAllele
      mostSevereConsequence{ label } }
    locus(page:{index:0,size:100}){ count rows{ posteriorProbability variant{ id rsIds chromosome position
      referenceAllele alternateAllele mostSevereConsequence{ label } } } }
    l2GPredictions(page:{index:0,size:20}){ rows{ score target{ id } } }"""

LOCUS_MORE_Q = """query($id:String!,$i:Int!){ credibleSet(studyLocusId:$id){ locus(page:{index:$i,size:100}){
    count rows{ posteriorProbability variant{ id rsIds chromosome position referenceAllele alternateAllele
      mostSevereConsequence{ label } } } } } }"""
CS_PAGE = 8

COLOC_Q = """query($ids:[String!]!,$i:Int!){ credibleSets(studyLocusIds:$ids, page:{index:0,size:10}){ rows{
    studyLocusId colocalisation(studyTypes:[%s], page:{index:$i,size:150}){ count rows{
      rightStudyType h4 clpp colocalisationMethod
      otherStudyLocus{ studyId qtlGeneId study{ projectId biosample{ biosampleName biosampleId } condition } } } } } } }"""


def variant_row(v: dict) -> dict:
    return {"variant_id": v["id"], "rsids": v.get("rsIds") or [], "chrom": v.get("chromosome"),
            "pos": v.get("position"), "ref": v.get("referenceAllele"), "alt": v.get("alternateAllele"),
            "consequence": (v.get("mostSevereConsequence") or {}).get("label"), "source_id": SRC}


def run(universe_only: bool = False, limit: int | None = None) -> None:
    p = Part("opentargets")
    p.source(SRC, name="Open Targets Platform", url="https://platform.opentargets.org",
             licence="CC0 1.0 (Open Targets data; some upstream sources keep their own terms)",
             redistribution="open", version="pending")
    version = data_version(p)
    p.exec("UPDATE _sources SET version=? WHERE source_id=?", (version, SRC))
    p.exec("""
    CREATE TABLE genes (gene_id TEXT PRIMARY KEY, symbol TEXT, name TEXT, biotype TEXT, chrom TEXT,
      start INTEGER, end INTEGER, strand INTEGER, uniprot_ids TEXT, function_text TEXT, source_id TEXT);
    CREATE TABLE gene_disease (gene_id TEXT, disease_id TEXT, score REAL, genetic_association REAL,
      somatic_mutation REAL, known_drug REAL, affected_pathway REAL, rna_expression REAL, literature REAL,
      animal_model REAL, source_id TEXT, PRIMARY KEY (gene_id, disease_id));
    CREATE TABLE gwas_studies (study_id TEXT PRIMARY KEY, trait TEXT, disease_ids TEXT, first_author TEXT,
      pub_date TEXT, pmid TEXT, journal TEXT, n_cases INTEGER, n_controls INTEGER, n_samples INTEGER,
      ancestry TEXT, has_sumstats INTEGER, n_credible_sets INTEGER, source_id TEXT);
    CREATE TABLE credible_sets (cs_id TEXT PRIMARY KEY, study_id TEXT, lead_variant_id TEXT, chrom TEXT,
      pos INTEGER, pvalue_mantissa REAL, pvalue_exponent INTEGER, beta REAL, se REAL, finemapping_method TEXT,
      confidence TEXT, n_variants INTEGER, source_id TEXT);
    CREATE TABLE cs_variants (cs_id TEXT, variant_id TEXT, pip REAL, source_id TEXT, PRIMARY KEY (cs_id, variant_id));
    CREATE TABLE variants (variant_id TEXT PRIMARY KEY, rsids TEXT, chrom TEXT, pos INTEGER, ref TEXT, alt TEXT,
      consequence TEXT, source_id TEXT);
    CREATE TABLE l2g (cs_id TEXT, gene_id TEXT, score REAL, source_id TEXT, PRIMARY KEY (cs_id, gene_id));
    CREATE TABLE coloc (cs_id TEXT, right_study_id TEXT, right_study_type TEXT, right_gene_id TEXT, biosample TEXT,
      project TEXT, h4 REAL, clpp REAL, method TEXT, source_id TEXT);
    """)

    assoc = fetch_associations(p)
    p.insert("gene_disease", [{k: v for k, v in r.items() if k != "symbol"} for r in assoc])
    print(f"[opentargets] {version}: {len(assoc)} genes associated with Alzheimer's")
    write_universe(assoc)

    l2g_genes: set[str] = set()
    if not universe_only:
        studies = fetch_studies(p)
        studies.sort(key=lambda s: -(s["credibleSets"]["count"] or 0))
        if limit:
            studies = studies[:limit]
        p.insert("gwas_studies", [{
            "study_id": s["id"], "trait": s["traitFromSource"], "disease_ids": [d["id"] for d in s["diseases"] or []],
            "first_author": s["publicationFirstAuthor"], "pub_date": s["publicationDate"], "pmid": s["pubmedId"],
            "journal": s["publicationJournal"], "n_cases": s["nCases"], "n_controls": s["nControls"],
            "n_samples": s["nSamples"], "ancestry": s["discoverySamples"] or [], "has_sumstats": s["hasSumstats"],
            "n_credible_sets": s["credibleSets"]["count"], "source_id": SRC} for s in studies])
        print(f"[opentargets] {len(studies)} GWAS studies")

        variants: dict[str, dict] = {}
        cs_ids: list[str] = []
        for n, s in enumerate(studies, 1):
            if not s["credibleSets"]["count"]:
                continue
            i = 0
            while True:
                q = """query($sid:String!,$i:Int!){ study(studyId:$sid){ credibleSets(page:{index:$i,size:%d}){
                        count rows{ %s } } } }""" % (CS_PAGE, CS_FIELDS)
                page = gql(p, q, {"sid": s["id"], "i": i})["study"]["credibleSets"]
                for cs in page["rows"]:
                    v = cs["variant"] or {}
                    if v.get("id"):
                        variants.setdefault(v["id"], variant_row(v))
                    loc = list(cs["locus"]["rows"])
                    j = 1
                    while len(loc) < (cs["locus"]["count"] or 0) and j < 50:
                        more = gql(p, LOCUS_MORE_Q, {"id": cs["studyLocusId"], "i": j})["credibleSet"]["locus"]["rows"]
                        if not more:
                            break
                        loc.extend(more)
                        j += 1
                    cs_ids.append(cs["studyLocusId"])
                    p.insert("credible_sets", [{
                        "cs_id": cs["studyLocusId"], "study_id": cs["studyId"], "lead_variant_id": v.get("id"),
                        "chrom": cs["chromosome"], "pos": cs["position"], "pvalue_mantissa": cs["pValueMantissa"],
                        "pvalue_exponent": cs["pValueExponent"], "beta": cs["beta"], "se": cs["standardError"],
                        "finemapping_method": cs["finemappingMethod"], "confidence": cs["confidence"],
                        "n_variants": cs["locus"]["count"], "source_id": SRC}])
                    rows = {}
                    for lr in loc:
                        lv = lr["variant"]
                        variants.setdefault(lv["id"], variant_row(lv))
                        rows[lv["id"]] = {"cs_id": cs["studyLocusId"], "variant_id": lv["id"],
                                          "pip": lr["posteriorProbability"], "source_id": SRC}
                    p.insert("cs_variants", rows.values(), replace=True)
                    l2g = [{"cs_id": cs["studyLocusId"], "gene_id": r["target"]["id"], "score": r["score"],
                            "source_id": SRC} for r in cs["l2GPredictions"]["rows"] if r["score"] >= 0.05]
                    p.insert("l2g", l2g, replace=True)
                    l2g_genes.update(r["gene_id"] for r in l2g if r["score"] >= 0.1)
                if (i + 1) * CS_PAGE >= page["count"] or not page["rows"]:
                    break
                i += 1
            print(f"[opentargets] study {n}/{len(studies)} {s['id']}: {s['credibleSets']['count']} credible sets")

        n_coloc = 0
        for b in range(0, len(cs_ids), 4):
            batch = cs_ids[b:b + 4]
            i = 0
            while True:
                rows = gql(p, COLOC_Q % ",".join(QTL_TYPES), {"ids": batch, "i": i})["credibleSets"]["rows"]
                more = False
                for cs in rows:
                    col = cs["colocalisation"]
                    out = []
                    for c in col["rows"]:
                        o = c["otherStudyLocus"] or {}
                        st = o.get("study") or {}
                        bs = st.get("biosample") or {}
                        out.append({"cs_id": cs["studyLocusId"], "right_study_id": o.get("studyId"),
                                    "right_study_type": c["rightStudyType"], "right_gene_id": o.get("qtlGeneId"),
                                    "biosample": bs.get("biosampleName") or st.get("condition"),
                                    "project": st.get("projectId"), "h4": c["h4"], "clpp": c["clpp"],
                                    "method": c["colocalisationMethod"], "source_id": SRC})
                    n_coloc += p.insert("coloc", out)
                    if (i + 1) * 150 < (col["count"] or 0):
                        more = True
                if not more:
                    break
                i += 1
        print(f"[opentargets] {len(cs_ids)} credible sets, {len(variants)} variants, {n_coloc} QTL colocalisations")
        p.insert("variants", variants.values(), replace=True)
        write_universe(assoc, l2g_genes)

    # gene details for every gene in the universe
    ids = [line.split("\t")[0] for line in UNIVERSE.read_text().splitlines()[1:]]
    q = """query($ids:[String!]!){ targets(ensemblIds:$ids){ id approvedSymbol approvedName biotype
            genomicLocation{ chromosome start end strand } proteinIds{ id source } functionDescriptions } }"""
    n_genes = 0
    for b in range(0, len(ids), 250):
        for t in gql(p, q, {"ids": ids[b:b + 250]})["targets"]:
            gl = t.get("genomicLocation") or {}
            uni = [x["id"] for x in (t.get("proteinIds") or []) if x.get("source") == "uniprot_swissprot"]
            n_genes += p.insert("genes", [{
                "gene_id": t["id"], "symbol": t["approvedSymbol"], "name": t["approvedName"], "biotype": t["biotype"],
                "chrom": gl.get("chromosome"), "start": gl.get("start"), "end": gl.get("end"),
                "strand": gl.get("strand"), "uniprot_ids": uni,
                "function_text": " ".join(t.get("functionDescriptions") or [])[:4000] or None,
                "source_id": SRC}], replace=True)
    print(f"[opentargets] {n_genes} gene records")
    p.close()


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--universe", action="store_true", help="gene scores and gene_universe.tsv only")
    ap.add_argument("--limit", type=int, help="only the first N studies (by credible-set count)")
    a = ap.parse_args(argv)
    run(universe_only=a.universe, limit=a.limit)


if __name__ == "__main__":
    main()
