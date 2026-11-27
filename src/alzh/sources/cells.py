"""CZ CELLxGENE Discover (CC BY 4.0): how much each gene is expressed in each brain cell type in
Alzheimer's and normal donors, brain cell type sizes, Alzheimer's-vs-normal differential expression
for the major brain cell types, and the catalogue of single-cell datasets with Alzheimer's or
dementia donors.

    alzh fetch cells               # full run: every gene in build/gene_universe.tsv
    alzh fetch cells --tier1       # tier-1 genes only
    alzh fetch cells --limit 50    # first 50 genes (by Open Targets score), quick test
    alzh fetch cells --genes ENSG00000130203,ENSG00000095970
    alzh fetch cells --no-de       # skip cell_de

Where the numbers come from
---------------------------
Gene expression ("Where's My Gene", WMG v2: POST /wmg/v2/query). Read from the portal code
(chanzuckerberg/single-cell-data-portal: backend/wmg/api/v2.py, backend/wmg/pipeline/expression_summary.py,
constants.py, backend/wmg/api/common/rollup.py) and its doc page "Gene Expression Data Processing":
  * Cells: primary data only (duplicate submissions removed), cells with >= 500 genes detected,
    assays in the Census (10x, Drop-seq, Seq-Well, sci-RNA-seq, CEL-seq2...; full-length assays such as
    Smart-seq are divided by gene length first).
  * Per cell: counts scaled to 10,000 per cell (CPTT); values below 3 CPTT are dropped as noise; the rest
    become ln(CPTT+1). The cube stores, per gene x tissue x cell type x metadata, the sum of ln(CPTT+1),
    the number of non-zero cells (nnz) and the number of cells.
  * expression_summary[gene][tissue][cell type]["aggregated"]:
      n   = nnz: number of cells of that type "expressing" the gene (>= 3 CPTT)
      me  = sum / nnz: mean ln(CPTT+1) over the EXPRESSING cells only (not over all cells)
      pc  = nnz / cells of that type: fraction of the cell type expressing the gene
      tpc = nnz / all cells in the tissue: fraction of the whole tissue that is this type and expressing
    Mean over all cells (non-expressers as 0) is me * pc.
  * is_rollup=true: each cell type also counts the cells annotated with any of its Cell Ontology
    descendants ("neuron" includes "glutamatergic neuron" and its subtypes), because datasets annotate at
    different depths. Rows therefore overlap their parents and children: never sum across cell types.
  * term_id_labels.cell_types[tissue][cell type]["aggregated"] gives name (the Cell Ontology label),
    total_count (cells of that type after rollup) and order (the WMG display order). Ancestors that hold
    exactly the same cells as one child ("redundant nodes") are dropped from the labels but stay in
    expression_summary; we keep labelled cell types only, and where a type is labelled in one condition
    but redundant in another we recover its cell count there as n / pc.
  * Cell type labels are the data contributors' own annotations, mapped by curators to the closest Cell
    Ontology term at submission (schema field cell_type_ontology_term_id). CELLxGENE does not re-annotate.
  * The API has no tissue filter, so we pass dataset_ids = every dataset holding brain cells of that
    condition (from POST /wmg/v2/filters) and keep UBERON:0000955 (brain, which rolls up all brain
    regions) from the response. Brain values are identical to an unfiltered query; the response is
    6-60 times smaller.

Our groups
  * Alzheimer's (disease_id MONDO:0004975): brain cells whose disease annotation includes MONDO:0004975,
    alone or with co-annotated conditions (CELLxGENE schema 5 allows several, e.g. "dementia ||
    Alzheimer disease", which is most of the PsychAD cohort; exact MONDO:0004975 alone is only ~20% of
    the Alzheimer's cells). The pooled annotation strings are listed in _sources.notes. Donors annotated
    with dementia but not Alzheimer's (e.g. SEA-AD) are not included.
  * normal (PATO:0000461): normal brain cells from every dataset (adult and developing brain alike).
  * *_matched columns: the same statistics restricted to the datasets that contain Alzheimer's donors,
    i.e. normal donors from the same studies. For Alzheimer's rows they equal the main columns.
  * Rows exist only where at least 3 cells of the type express the gene; a missing row means
    frac_expressing is 0 or negligible (1-2 cells). n_cells = all cells of the type in that condition,
    n_expressing = the API's n.

Caveat: these aggregates pool many datasets, donors, brain regions, assays and ages. They are
descriptive, not a controlled case-control test: a difference between Alzheimer's and normal can come
from which studies contribute cells as much as from disease. The *_matched columns reduce this but do
not remove it.

Differential expression (cell_de; POST /de/v1/differentialExpression, spec backend/de/api/de-api.yml,
code backend/de/api/v1.py): for each major brain cell type (and its descendants), Alzheimer's vs normal
brain cells within the publications that include Alzheimer's donors ("No Publication" excluded). Per gene
the API runs a Welch t-test on per-cell ln(CPTT+1) values (sub-threshold values as 0) using cube sums
and sums of squares: log_fc = difference in mean ln(CPTT+1) (natural-log units, all cells),
effect_size = difference / pooled SD (Cohen's d), adj_p = Benjamini-Hochberg over all ~36k genes the
API returns; a few marker-blacklisted genes are omitted by the API. Cells are treated as independent
replicates (pseudoreplication across donors), so p-values are far too small; use direction and
effect size. n_ad / n_normal are the cell counts of each group (POST /de/v1/filters).

sc_datasets: GET /curation/v1/datasets (every public dataset), kept when any disease label mentions
Alzheimer or dementia (any organism).

Licence: CELLxGENE Discover's publishing terms ("Contribute and Publish Data" docs) state that public
data are available under CC BY 4.0, attribution to the original data contributors. The run re-checks
that sentence in the docs source and fails if it is gone.
"""
from __future__ import annotations

import argparse
import datetime as dt
import math
import re

from alzh.common import Part, gene_universe

API = "https://api.cellxgene.cziscience.com"
WMG = API + "/wmg/v2"
DE = API + "/de/v1"
CURATION = API + "/curation/v1/datasets"
LICENCE_DOC = ("https://raw.githubusercontent.com/chanzuckerberg/single-cell-data-portal/main/"
               "frontend/doc-site/032__Contribute%20and%20Publish%20Data.mdx")
LICENCE = "CC BY 4.0 (public data on CZ CELLxGENE Discover; attribute the original data contributors)"

SRC_WMG, SRC_DE, SRC_CUR = "cellxgene_wmg", "cellxgene_de", "cellxgene_curation"
HUMAN = "NCBITaxon:9606"
BRAIN, BRAIN_LABEL = "UBERON:0000955", "brain"
AD, NORMAL = "MONDO:0004975", "PATO:0000461"
BATCH = 200
PAUSE = 0.3
MIN_EXPRESSING = 3  # rows with fewer expressing cells are left out (keeps the part under ~500 MB)
MAJOR = {  # cell_de targets; the DE API includes each type's ontology descendants
    "CL:0000129": "microglia",
    "CL:0000127": "astrocytes",
    "CL:0000128": "oligodendrocytes",
    "CL:0002453": "oligodendrocyte precursor cells",
    "CL:0000679": "excitatory (glutamatergic) neurons",
    "CL:0000617": "inhibitory (GABAergic) neurons",
    "CL:0000115": "endothelial cells",
}
DE_METHOD = "cellxgene_de_welch_t; pooled cells; AD vs normal within publications with AD donors"


def snapshot_date(snap: str) -> str:
    try:
        return dt.datetime.fromtimestamp(int(snap), dt.timezone.utc).date().isoformat()
    except (TypeError, ValueError, OverflowError, OSError):
        return "unknown date"


class Wmg:
    """WMG v2 / DE calls that must all come from one data snapshot."""

    def __init__(self, p: Part):
        self.p = p
        # The snapshot anchor is always fetched fresh; any cached response from another snapshot is refetched.
        pfd = p.get(SRC_WMG, WMG + "/primary_filter_dimensions", timeout=300, cache_days=0)
        self.snapshot = str(pfd["snapshot_id"])
        self.genes = {k for d in pfd["gene_terms"][HUMAN] for k in d}

    def post(self, src: str, url: str, body: dict, timeout: float = 600, check: bool = True) -> dict:
        r = self.p.post(src, url, body, pause=PAUSE, timeout=timeout)
        if check and str(r.get("snapshot_id")) != self.snapshot:
            r = self.p.post(src, url, body, pause=PAUSE, timeout=timeout, cache_days=0)
            if str(r.get("snapshot_id")) != self.snapshot:
                raise RuntimeError(f"CELLxGENE snapshot changed during the run ({r.get('snapshot_id')} != "
                                   f"{self.snapshot}); rerun")
        return r

    def filters(self, diseases: list[str] | None = None) -> dict:
        f = {"organism_ontology_term_id": HUMAN, "tissue_ontology_term_ids": [BRAIN]}
        if diseases:
            f["disease_ontology_term_ids"] = diseases
        return self.post(SRC_WMG, WMG + "/filters", {"filter": f})["filter_dims"]

    def query(self, genes: list[str], diseases: list[str], datasets: list[str], failed: list) -> list[dict]:
        """One query; on a persistent error split the batch so one bad gene cannot sink 200."""
        body = {"filter": {"gene_ontology_term_ids": genes, "organism_ontology_term_id": HUMAN,
                           "disease_ontology_term_ids": diseases, "dataset_ids": datasets}, "is_rollup": True}
        try:
            return [self.post(SRC_WMG, WMG + "/query", body)]
        except RuntimeError as e:
            if "snapshot changed" in str(e):
                raise
            if len(genes) == 1:
                failed.append((genes[0], str(e)[:200]))
                if len(failed) > 20:
                    raise RuntimeError(f"too many failing WMG queries, last: {e}") from e
                return []
            mid = len(genes) // 2
            return (self.query(genes[:mid], diseases, datasets, failed)
                    + self.query(genes[mid:], diseases, datasets, failed))


def parse(responses: list[dict]) -> tuple[dict, dict]:
    """-> (cell types {id: (label, total_count, order)}, expression {gene: {cell type: (me, n, pc)}}) for brain."""
    cts: dict[str, tuple] = {}
    expr: dict[str, dict] = {}
    for r in responses:
        labels = ((r.get("term_id_labels") or {}).get("cell_types") or {}).get(BRAIN) or {}
        for ct, v in labels.items():
            a = v.get("aggregated") or {}
            if ct != "tissue_stats" and a:
                cts[ct] = (a.get("name"), a.get("total_count"), a.get("order"))
        for g, tissues in (r.get("expression_summary") or {}).items():
            brain = tissues.get(BRAIN) or {}
            expr[g] = {ct: (a["me"], a["n"], a["pc"]) for ct, v in brain.items()
                       if ct != "tissue_stats" and (a := v.get("aggregated")) and a.get("n")}
    return cts, expr


def clean(x):
    return None if x is None or (isinstance(x, float) and not math.isfinite(x)) else x


def run(limit: int | None = None, tier1: bool = False, genes: list[str] | None = None, do_de: bool = True) -> None:
    p = Part("cells")
    common = dict(licence=LICENCE, redistribution="open")
    p.source(SRC_WMG, name="CZ CELLxGENE Discover Gene Expression (Where's My Gene API v2)",
             url="https://cellxgene.cziscience.com/gene-expression", version="pending", **common)
    p.source(SRC_DE, name="CZ CELLxGENE Discover Differential Expression API v1",
             url="https://cellxgene.cziscience.com/differential-expression", version="pending", **common)
    p.source(SRC_CUR, name="CZ CELLxGENE Discover Curation API v1 (dataset catalogue)",
             url="https://cellxgene.cziscience.com/datasets", version="pending", **common)

    # licence check: the publishing terms must still say CC-BY 4.0
    try:
        doc = p.get(SRC_CUR, LICENCE_DOC, as_json=False).decode("utf-8", "replace")
        if "CC-BY 4.0" not in doc and "CC BY 4.0" not in doc:
            raise ValueError(f"CC BY 4.0 statement no longer found in {LICENCE_DOC}; re-verify the licence")
        licence_note = f"Licence re-verified this run from {LICENCE_DOC}."
    except RuntimeError as e:
        licence_note = f"Licence NOT re-verified this run ({str(e)[:120]})."
        print(f"[cells] warning: {licence_note}")

    w = Wmg(p)
    snap = w.snapshot
    version = f"snapshot {snap} ({snapshot_date(snap)})"

    p.exec("""
    CREATE TABLE cell_expression (gene_id TEXT, tissue_id TEXT, tissue TEXT, cell_type_id TEXT, cell_type TEXT,
      disease_id TEXT, mean_expr REAL, frac_expressing REAL, n_cells INTEGER, n_expressing INTEGER,
      mean_expr_matched REAL, frac_expressing_matched REAL, n_cells_matched INTEGER, n_expressing_matched INTEGER,
      source_id TEXT, PRIMARY KEY (gene_id, tissue_id, cell_type_id, disease_id)) WITHOUT ROWID;
    CREATE TABLE cell_types (cell_type_id TEXT PRIMARY KEY, label TEXT, n_cells_ad INTEGER, n_cells_normal INTEGER,
      n_cells_normal_matched INTEGER, display_order INTEGER, is_major INTEGER, source_id TEXT);
    CREATE TABLE sc_datasets (dataset_id TEXT PRIMARY KEY, collection_id TEXT, collection TEXT, title TEXT,
      n_cells INTEGER, n_donors INTEGER, assays TEXT, diseases TEXT, tissues TEXT, licence TEXT, url TEXT,
      organisms TEXT, suspension_types TEXT, primary_cell_count INTEGER, mean_genes_per_cell REAL, doi TEXT,
      published_at TEXT, revised_at TEXT, dataset_version_id TEXT, explorer_url TEXT, in_ad_expression INTEGER,
      source_id TEXT);
    CREATE TABLE cell_de (gene_id TEXT, cell_type_id TEXT, log_fc REAL, effect_size REAL, adj_p REAL,
      n_ad INTEGER, n_normal INTEGER, method TEXT, source_id TEXT, PRIMARY KEY (gene_id, cell_type_id));
    """)

    # --- cohorts --------------------------------------------------------------------------------
    brain_diseases = sorted(k for d in w.filters()["disease_terms"] for k in d)
    ad_terms = [t for t in brain_diseases if AD in t.split(" || ")]
    ad_dims = w.filters(ad_terms)
    ad_ds = sorted(d["id"] for d in ad_dims["datasets"])
    ad_pubs = sorted(x for x in ad_dims["publication_citations"] if x != "No Publication")
    normal_ds = sorted(d["id"] for d in w.filters([NORMAL])["datasets"])
    print(f"[cells] {version}: {len(ad_terms)} Alzheimer's annotations in {len(ad_ds)} brain datasets "
          f"({len(ad_pubs)} publications); normal brain cells in {len(normal_ds)} datasets")

    # --- genes ----------------------------------------------------------------------------------
    uni = gene_universe()
    if genes:
        todo = list(dict.fromkeys(genes))
    else:
        todo = [g["gene_id"] for g in uni if not tier1 or g["tier"] == "1"]
        if limit:
            todo = todo[:limit]
    missing = [g for g in todo if g not in w.genes]
    todo = sorted(g for g in todo if g in w.genes)
    print(f"[cells] {len(todo)} genes to query ({len(missing)} not in the CELLxGENE gene list)")

    groups = {"ad": (ad_terms, ad_ds), "normal": ([NORMAL], normal_ds), "matched": ([NORMAL], ad_ds)}
    labels: dict[str, dict] = {k: {} for k in groups}      # condition -> {ct: (label, total, order)}
    derived: dict[str, dict] = {k: {} for k in groups}     # condition -> {ct: total from n / pc}

    def total(k: str, ct: str) -> int | None:
        v = labels[k].get(ct)
        return v[1] if v and v[1] is not None else derived[k].get(ct)

    failed: list = []
    n_rows = 0
    for b in range(0, len(todo), BATCH):
        batch = todo[b:b + BATCH]
        expr = {}
        for k, (dis, ds) in groups.items():
            cts, expr[k] = parse(w.query(batch, dis, ds, failed))
            if labels[k] and cts and set(cts) != set(labels[k]):
                print(f"[cells] warning: {k} cell types differ between batches ({len(cts)} vs {len(labels[k])})")
            labels[k].update(cts)
            for ge in expr[k].values():
                for ct, (_, n, pc) in ge.items():
                    if ct not in derived[k] and pc:
                        derived[k][ct] = round(n / pc)
        names = {ct: v[0] for k in ("matched", "normal", "ad") for ct, v in labels[k].items() if v[0]}
        rows = []
        for g in batch:
            for k, disease_id in (("ad", AD), ("normal", NORMAL)):
                for ct, (me, n, pc) in expr[k].get(g, {}).items():
                    if ct not in names or n < MIN_EXPRESSING:
                        continue  # redundant ontology node in every condition, or noise-level support
                    if k == "ad":
                        m, n_m = (me, n, pc), total("ad", ct)
                    else:
                        m, n_m = expr["matched"].get(g, {}).get(ct), total("matched", ct)
                    rows.append({
                        "gene_id": g, "tissue_id": BRAIN, "tissue": BRAIN_LABEL, "cell_type_id": ct,
                        "cell_type": names[ct], "disease_id": disease_id, "mean_expr": round(me, 4),
                        "frac_expressing": round(pc, 6), "n_cells": total(k, ct), "n_expressing": n,
                        "mean_expr_matched": round(m[0], 4) if m else None,
                        "frac_expressing_matched": round(m[2], 6) if m else (0.0 if n_m else None),
                        "n_cells_matched": n_m, "n_expressing_matched": m[1] if m else 0,
                        "source_id": SRC_WMG})
        n_rows += p.insert("cell_expression", rows)
        print(f"[cells] genes {b + len(batch)}/{len(todo)}: {n_rows} expression rows")
    if failed:
        print(f"[cells] {len(failed)} genes failed and were skipped: {[g for g, _ in failed][:10]}")

    # --- cell types -----------------------------------------------------------------------------
    all_cts = {ct: v for k in ("matched", "normal", "ad") for ct, v in labels[k].items() if v[0]}
    p.insert("cell_types", [{
        "cell_type_id": ct, "label": v[0], "n_cells_ad": total("ad", ct), "n_cells_normal": total("normal", ct),
        "n_cells_normal_matched": total("matched", ct), "display_order": v[2], "is_major": ct in MAJOR,
        "source_id": SRC_WMG} for ct, v in sorted(all_cts.items())])

    # --- differential expression ----------------------------------------------------------------
    de_note, de_version = "not run", version
    if do_de:
        keep = set(todo)
        for ct, name in MAJOR.items():
            base = {"organism_ontology_term_id": HUMAN, "tissue_ontology_term_ids": [BRAIN],
                    "cell_type_ontology_term_ids": [ct], "publication_citations": ad_pubs}
            g1, g2 = dict(base, disease_ontology_term_ids=ad_terms), dict(base, disease_ontology_term_ids=[NORMAL])
            n1 = w.post(SRC_DE, DE + "/filters", {"filter": g1}, check=False)["n_cells"]
            n2 = w.post(SRC_DE, DE + "/filters", {"filter": g2}, check=False)["n_cells"]
            r = w.post(SRC_DE, DE + "/differentialExpression",
                       {"exclude_overlapping_cells": "excludeTwo", "queryGroup1Filters": g1, "queryGroup2Filters": g2},
                       timeout=900, check=False)
            de_snap = str(r.get("snapshot_id"))
            de_version = f"snapshot {de_snap} ({snapshot_date(de_snap)})"
            if r.get("successCode") != 0:
                print(f"[cells] DE {name}: API successCode {r.get('successCode')}, skipped")
                continue
            res = r["differentialExpressionResults"]
            rows = [{"gene_id": x["gene_ontology_term_id"], "cell_type_id": ct,
                     "log_fc": clean(x.get("log_fold_change")), "effect_size": clean(x.get("effect_size")),
                     "adj_p": clean(x.get("adjusted_p_value")),
                     "n_ad": n1, "n_normal": n2, "method": DE_METHOD, "source_id": SRC_DE}
                    for x in res if x["gene_ontology_term_id"] in keep]
            p.insert("cell_de", rows, replace=True)
            print(f"[cells] DE {name}: {n1} AD vs {n2} normal cells, {len(res)} genes tested, {len(rows)} kept")
        de_note = (f"{len(MAJOR)} cell types; publications: {'; '.join(ad_pubs)}; {DE_METHOD}; "
                   "p-values treat cells as independent and are anti-conservative")

    # --- dataset catalogue ----------------------------------------------------------------------
    cat = p.get(SRC_CUR, CURATION, timeout=900)
    in_ad = set(ad_ds)
    ds_rows = []
    for x in cat:
        dis = x.get("disease") or []
        if not any(re.search(r"alzheimer|dementia", d.get("label") or "", re.I) for d in dis):
            continue
        ds_rows.append({
            "dataset_id": x["dataset_id"], "collection_id": x.get("collection_id"),
            "collection": x.get("collection_name"), "title": x.get("title"), "n_cells": x.get("cell_count"),
            "n_donors": len(set(x.get("donor_id") or [])) or None,
            "assays": [{"id": a["ontology_term_id"], "label": a["label"]} for a in x.get("assay") or []],
            "diseases": [{"id": d["ontology_term_id"], "label": d["label"]} for d in dis],
            "tissues": [{"id": t["ontology_term_id"], "label": t["label"]} for t in x.get("tissue") or []],
            "licence": "CC BY 4.0", "url": f"https://cellxgene.cziscience.com/collections/{x.get('collection_id')}",
            "organisms": [o["label"] for o in x.get("organism") or []],
            "suspension_types": sorted(set(x.get("suspension_type") or [])),
            "primary_cell_count": x.get("primary_cell_count"), "mean_genes_per_cell": x.get("mean_genes_per_cell"),
            "doi": x.get("collection_doi"), "published_at": x.get("published_at"), "revised_at": x.get("revised_at"),
            "dataset_version_id": x.get("dataset_version_id"), "explorer_url": x.get("explorer_url"),
            "in_ad_expression": x["dataset_id"] in in_ad, "source_id": SRC_CUR})
    p.insert("sc_datasets", ds_rows)
    print(f"[cells] {len(ds_rows)} of {len(cat)} datasets have Alzheimer's or dementia donors")

    today = dt.date.today().isoformat()
    p.exec("UPDATE _sources SET version=?, notes=? WHERE source_id=?", (version, (
        "Brain (UBERON:0000955) only; is_rollup=true; values are ln(CPTT+1) after dropping <3 CPTT. "
        f"Alzheimer's = cells whose disease annotation includes {AD}: {' | '.join(ad_terms)}. "
        f"Alzheimer's brain datasets ({len(ad_ds)}): {', '.join(ad_ds)}. "
        f"Normal = {NORMAL} cells from {len(normal_ds)} brain datasets; *_matched = normal cells from the "
        f"Alzheimer's datasets only. Pooled across datasets and donors: descriptive, not a case-control test. "
        f"{len(missing)} universe genes not in the snapshot gene list. {licence_note}"), SRC_WMG))
    p.exec("UPDATE _sources SET version=?, notes=? WHERE source_id=?", (de_version, de_note, SRC_DE))
    cur_note = (f"{len(cat)} public datasets listed; kept those with a disease label mentioning Alzheimer or "
                f"dementia. {licence_note}")
    p.exec("UPDATE _sources SET version=?, notes=? WHERE source_id=?", (f"retrieved {today}", cur_note, SRC_CUR))
    p.close()


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--limit", type=int, help="only the first N genes of the universe (by Open Targets score)")
    ap.add_argument("--tier1", action="store_true", help="tier-1 genes only")
    ap.add_argument("--genes", help="comma-separated Ensembl gene IDs (overrides --limit/--tier1)")
    ap.add_argument("--no-de", action="store_true", help="skip the differential expression calls")
    a = ap.parse_args(argv)
    run(limit=a.limit, tier1=a.tier1, genes=a.genes.split(",") if a.genes else None, do_de=not a.no_de)


if __name__ == "__main__":
    main()
