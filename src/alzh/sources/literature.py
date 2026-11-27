"""Alzheimer's literature per gene: Open Targets' disambiguated Europe PMC text-mining (CC0) for the
papers that co-mention each tier-1 gene and Alzheimer's disease, plus Europe PMC bibliographic
metadata for the papers we show. Abstracts are never fetched or stored.

    alzh fetch literature            # all tier-1 genes
    alzh fetch literature --limit 20 # first 20 tier-1 genes only

Method:
- Open Targets GraphQL `disease(efoId:"MONDO_0004975"){ evidences(ensemblIds:[...],
  datasourceIds:["europepmc"], enableIndirect:true) }`, genes batched, cursor-paged. enableIndirect
  adds Alzheimer's subtypes (late-onset, early-onset autosomal dominant, familial, AD3, AD18, ...);
  a paper mapped to several of them counts once per gene. Open Targets' Europe PMC pipeline uses
  dictionary-based named-entity recognition with disambiguation, so ambiguous symbols (APP, REST,
  SET, MAX) are not matched as plain words.
- gene_paper_counts: distinct papers (PMID, Europe PMC preprint id, or PMCID) per gene, and those published in
  the last five calendar years (2022-2026).
- gene_papers: up to 25 papers per gene that have a PMID. First the 10 highest-scoring (Open Targets
  resourceScore, the summed co-mention sentence score, then evidence score, then newest), ranks 1-10,
  pick='top'; then the 15 most recent of the rest, ranks 11-25, pick='recent'. PMIDs that neither
  Europe PMC nor PubMed knows (deleted records, about 1%) are skipped and the next paper takes the slot.
- papers: Europe PMC REST search (resultType=lite, `(EXT_ID:x OR ...) AND SRC:MED`, 100 per call,
  0.3 s pause): title, journal, year, first publication date, first author, DOI, open-access flag,
  cited-by count. PMIDs that Europe PMC search misses (mostly PubMed-indexed preprints) come from
  PubMed esummary (source_id 'pubmed', no OA flag or citation count), then, for the last few, from the
  Europe PMC article endpoint.

Extra columns beyond SCHEMA.md:
  papers: pmcid, is_review, is_preprint
  gene_papers: pick, ot_score, ot_resource_score, year
  gene_paper_counts: symbol, n_evidence (raw evidence rows), n_no_pmid (preprints or PMC-only papers,
                     counted but not listed), latest_year
"""
from __future__ import annotations

import argparse
import datetime as dt

from alzh.common import Part, gene_universe

OT_API = "https://api.platform.opentargets.org/api/v4/graphql"
EPMC_API = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
EPMC_ARTICLE = "https://www.ebi.ac.uk/europepmc/webservices/rest/article/MED"
ESUMMARY = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"
PUBMED_SRC = "pubmed"
MAX_ARTICLE_LOOKUPS = 300
OT_SRC = "opentargets_epmc"
EPMC_SRC = "europepmc"
DISEASE = "MONDO_0004975"
GENE_BATCH = 100
PAGE = 3000          # the evidences cursor repeats page 1 forever when size > 3000 (27 Nov 2026)
EPMC_BATCH = 100
N_TOP, N_RECENT = 10, 15
YEAR_NOW = dt.date.today().year
YEAR_5Y = YEAR_NOW - 4   # last five calendar years, inclusive

EVID_Q = """query($ids:[String!]!,$c:String){ disease(efoId:"%s"){ evidences(ensemblIds:$ids,
  enableIndirect:true, datasourceIds:["europepmc"], size:%d, cursor:$c){ count cursor
  rows{ id target{ id } literature pubMedCentralIds publicationYear publicationDate score resourceScore } } } }""" % (
    DISEASE, PAGE)


def gql(p: Part, query: str, variables: dict | None = None) -> dict:
    res = p.post(OT_SRC, OT_API, {"query": query, "variables": variables or {}}, pause=0.1, timeout=300)
    if res.get("errors"):
        raise RuntimeError(f"Open Targets error: {res['errors'][0].get('message', '')[:400]}")
    return res["data"]


def ot_version(p: Part) -> str:
    d = gql(p, "{ meta { dataVersion { year month iteration } } }")["meta"]["dataVersion"]
    return f"{d['year']}.{d['month']}" + (f".{d['iteration']}" if d.get("iteration") else "")


def fetch_evidence(p: Part, gene_ids: list[str]) -> tuple[dict[str, dict[str, dict]], dict[str, int]]:
    """Return (gene_id -> paper key -> {pmid, pmcid, year, date, score, rscore}, gene_id -> raw rows)."""
    papers: dict[str, dict[str, dict]] = {g: {} for g in gene_ids}
    raw: dict[str, int] = {g: 0 for g in gene_ids}
    for b in range(0, len(gene_ids), GENE_BATCH):
        batch = gene_ids[b:b + GENE_BATCH]
        cursor, seen, count = None, set(), 0
        while True:
            ev = gql(p, EVID_Q, {"ids": batch, "c": cursor})["disease"]["evidences"]
            count = ev["count"]
            new = [r for r in ev["rows"] if r["id"] not in seen]
            if ev["rows"] and not new:
                raise RuntimeError("Open Targets cursor returned a repeated page")
            for r in new:
                seen.add(r["id"])
                g = r["target"]["id"]
                raw[g] = raw.get(g, 0) + 1
                lit = (r.get("literature") or [None])[0]   # a PMID, or a Europe PMC preprint id (PPR...)
                pmid = lit if lit and lit.isdigit() else None
                pmcid = (r.get("pubMedCentralIds") or [None])[0]
                key = lit or pmcid
                if not key:
                    continue
                cur = papers.setdefault(g, {}).get(key)
                rec = {"pmid": pmid, "pmcid": pmcid, "year": r.get("publicationYear"),
                       "date": r.get("publicationDate"), "score": r.get("score") or 0,
                       "rscore": r.get("resourceScore") or 0}
                if cur is None:
                    papers[g][key] = rec
                else:  # same paper mapped to several Alzheimer's terms: keep the best scores
                    cur["score"] = max(cur["score"], rec["score"])
                    cur["rscore"] = max(cur["rscore"], rec["rscore"])
                    cur["year"] = cur["year"] or rec["year"]
                    cur["date"] = cur["date"] or rec["date"]
            cursor = ev.get("cursor")
            if not cursor or not ev["rows"] or len(seen) >= count:
                break
        if len(seen) != count:
            print(f"[literature] warning: batch {b // GENE_BATCH}: {len(seen)} rows fetched, API reports {count}")
        print(f"[literature] genes {b + 1}-{b + len(batch)}: {count} evidence rows")
    return papers, raw


def pick_papers(papers: dict[str, dict]) -> list[tuple[dict, str]]:
    with_pmid = [x for x in papers.values() if x["pmid"]]
    top = sorted(with_pmid, key=lambda x: (-x["rscore"], -x["score"], -(x["year"] or 0)))[:N_TOP]
    chosen = {x["pmid"] for x in top}
    rest = [x for x in with_pmid if x["pmid"] not in chosen]
    recent = sorted(rest, key=lambda x: (x["date"] or f"{x['year'] or 0}-00-00", x["rscore"]), reverse=True)[:N_RECENT]
    return [(x, "top") for x in top] + [(x, "recent") for x in recent]


def paper_row(r: dict) -> dict:
    authors = (r.get("authorString") or "").split(",")
    year = r.get("pubYear")
    types = (r.get("pubType") or "").lower()
    return {
        "pmid": r["pmid"], "title": r.get("title"), "journal": r.get("journalTitle"),
        "year": int(year) if year and year.isdigit() else None,
        "pub_date": r.get("firstPublicationDate"), "first_author": authors[0].strip().rstrip(".") or None,
        "doi": r.get("doi"), "is_open_access": r.get("isOpenAccess") == "Y", "cited_by": r.get("citedByCount"),
        "source_id": EPMC_SRC, "pmcid": r.get("pmcid"), "is_review": "review" in types,
        "is_preprint": "preprint" in types,
    }


def search(p: Part, field: str, ids: list[str], out: dict[str, dict]) -> None:
    for b in range(0, len(ids), EPMC_BATCH):
        batch = ids[b:b + EPMC_BATCH]
        q = "(" + " OR ".join(f"{field}:{x}" for x in batch) + ") AND SRC:MED"
        d = p.get(EPMC_SRC, EPMC_API, params={"query": q, "resultType": "lite", "format": "json",
                                              "pageSize": 1000}, pause=0.3, timeout=300)
        for r in d.get("resultList", {}).get("result", []):
            if r.get("source") == "MED" and r.get("pmid"):
                out[r["pmid"]] = paper_row(r)
        if (b // EPMC_BATCH) % 50 == 0:
            print(f"[literature] Europe PMC {field} {b + len(batch)}/{len(ids)}")


def esummary(p: Part, pmids: list[str], out: dict[str, dict]) -> None:
    """PubMed E-utilities esummary (NLM), 200 PMIDs per call: title, journal, date, first author, DOI.
    It has no open-access flag or comparable citation count, so those stay NULL."""
    for b in range(0, len(pmids), 200):
        d = p.get(PUBMED_SRC, ESUMMARY, params={"db": "pubmed", "id": ",".join(pmids[b:b + 200]),
                                                 "retmode": "json"}, pause=0.4, timeout=120)
        res = d.get("result", {})
        for uid in res.get("uids", []):
            r = res[uid]
            if r.get("error") or not r.get("title"):
                continue
            ids = {a.get("idtype"): a.get("value") for a in r.get("articleids") or []}
            date = (r.get("sortpubdate") or "")[:10].replace("/", "-") or None
            types = " ".join(r.get("pubtype") or []).lower()
            out[uid] = {
                "pmid": uid, "title": r.get("title"), "journal": r.get("source"),
                "year": int(date[:4]) if date else None, "pub_date": date,
                "first_author": ((r.get("authors") or [{}])[0].get("name")) or None, "doi": ids.get("doi"),
                "is_open_access": None, "cited_by": None, "source_id": PUBMED_SRC, "pmcid": ids.get("pmc"),
                "is_review": "review" in types, "is_preprint": "preprint" in types,
            }


def fetch_papers(p: Part, pmids: list[str]) -> list[dict]:
    out: dict[str, dict] = {}
    search(p, "EXT_ID", pmids, out)
    # Europe PMC's search index leaves out some PubMed records (mostly PubMed-indexed preprints, which
    # it merges into its own PPR records). PubMed esummary covers them in batches; the Europe PMC
    # article endpoint (5-20 s per call on 27 Nov 2026) is the last resort for a few.
    missing = [x for x in pmids if x not in out]
    print(f"[literature] {len(missing)} PMIDs not found by Europe PMC search; trying PubMed esummary")
    esummary(p, missing, out)
    missing = [x for x in pmids if x not in out]
    print(f"[literature] {len(missing)} PMIDs still missing; trying the Europe PMC article endpoint")
    for pm in missing[:MAX_ARTICLE_LOOKUPS]:
        try:
            r = p.get(EPMC_SRC, f"{EPMC_ARTICLE}/{pm}", params={"resultType": "lite", "format": "json"},
                      pause=0.3, timeout=120).get("result")
        except RuntimeError:
            continue
        if r and r.get("pmid"):
            out[r["pmid"]] = paper_row(r)
    return list(out.values())


def run(limit: int | None = None) -> None:
    p = Part("literature")
    p.source(OT_SRC, name="Open Targets Platform: Europe PMC text-mining evidence", url=OT_API,
             licence="CC0 1.0", redistribution="open", version="pending",
             notes="Gene-disease co-mentions from Europe PMC, disambiguated by Open Targets; we store "
                   "PMIDs, counts and scores only.")
    p.source(EPMC_SRC, name="Europe PMC REST API (bibliographic metadata)", url=EPMC_API,
             licence="Bibliographic metadata (title, journal, dates, first author, DOI, open-access flag, "
                     "citation count) is freely reusable; abstracts and full text are excluded because "
                     "they can be copyrighted by publishers",
             redistribution="open", version=dt.date.today().isoformat(),
             notes="Abstracts are never fetched (resultType=lite) or stored.")
    p.source(PUBMED_SRC, name="NCBI PubMed E-utilities esummary (fallback bibliographic metadata)",
             url=ESUMMARY, licence="NLM PubMed citation data, freely reusable; abstracts excluded",
             redistribution="open", version=dt.date.today().isoformat(),
             notes="Used only for PMIDs missing from Europe PMC search (mostly PubMed-indexed preprints); "
                   "no abstracts; is_open_access and cited_by left NULL.")
    p.exec("UPDATE _sources SET version=? WHERE source_id=?", (ot_version(p), OT_SRC))
    p.exec("""
    CREATE TABLE papers (pmid TEXT PRIMARY KEY, title TEXT, journal TEXT, year INTEGER, pub_date TEXT,
      first_author TEXT, doi TEXT, is_open_access INTEGER, cited_by INTEGER, source_id TEXT,
      pmcid TEXT, is_review INTEGER, is_preprint INTEGER);
    CREATE TABLE gene_papers (gene_id TEXT, pmid TEXT, rank INTEGER, source_id TEXT, pick TEXT,
      ot_score REAL, ot_resource_score REAL, year INTEGER, PRIMARY KEY (gene_id, pmid));
    CREATE TABLE gene_paper_counts (gene_id TEXT PRIMARY KEY, n_ad_papers INTEGER, n_ad_papers_5y INTEGER,
      query TEXT, source_id TEXT, symbol TEXT, n_evidence INTEGER, n_no_pmid INTEGER, latest_year INTEGER);
    CREATE INDEX gene_papers_pmid ON gene_papers(pmid);
    """)

    genes = [g for g in gene_universe() if g["tier"] == "1"]
    if limit:
        genes = genes[:limit]
    symbols = {g["gene_id"]: g["symbol"] for g in genes}
    print(f"[literature] {len(genes)} tier-1 genes")
    papers, raw = fetch_evidence(p, [g["gene_id"] for g in genes])

    query = (f"Open Targets europepmc evidence for {DISEASE} incl. subtypes (enableIndirect); distinct "
             f"papers; 5y = publication year {YEAR_5Y}-{YEAR_NOW}")
    counts = []
    for g in symbols:
        ps = papers.get(g, {})
        years = [x["year"] for x in ps.values() if x["year"]]
        counts.append({"gene_id": g, "n_ad_papers": len(ps),
                       "n_ad_papers_5y": sum(1 for y in years if y >= YEAR_5Y), "query": query,
                       "source_id": OT_SRC, "symbol": symbols[g], "n_evidence": raw.get(g, 0),
                       "n_no_pmid": sum(1 for x in ps.values() if not x["pmid"]),
                       "latest_year": max(years) if years else None})
    p.insert("gene_paper_counts", counts)

    # Pick papers, fetch their metadata, and re-pick around PMIDs that neither Europe PMC nor PubMed
    # knows (deleted or withdrawn PubMed records), so every listed paper has a title.
    meta: dict[str, dict] = {}
    dead: set[str] = set()
    for _round in range(4):
        links = []
        for g in symbols:
            ps = {k: x for k, x in papers.get(g, {}).items() if x["pmid"] not in dead}
            for rank, (x, pick) in enumerate(pick_papers(ps), 1):
                links.append({"gene_id": g, "pmid": x["pmid"], "rank": rank, "source_id": OT_SRC, "pick": pick,
                              "ot_score": x["score"], "ot_resource_score": x["rscore"], "year": x["year"]})
        need = sorted({x["pmid"] for x in links} - set(meta), key=int)
        print(f"[literature] {len(links)} gene-paper links; fetching metadata for {len(need)} PMIDs")
        if not need:
            break
        meta.update({m["pmid"]: m for m in fetch_papers(p, need)})
        dead |= set(need) - set(meta)
        print(f"[literature] {len(dead)} PMIDs found in neither Europe PMC nor PubMed so far")
    links = [x for x in links if x["pmid"] in meta]
    p.insert("gene_papers", links)
    p.insert("papers", [meta[x] for x in sorted({x["pmid"] for x in links}, key=int)], replace=True)
    print(f"[literature] {len(links)} gene-paper links over {len({x['pmid'] for x in links})} papers; "
          f"{len(dead)} unknown PMIDs skipped")
    p.close()


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--limit", type=int, help="only the first N tier-1 genes")
    a = ap.parse_args(argv)
    run(limit=a.limit)


if __name__ == "__main__":
    main()
