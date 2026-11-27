"""alzh.ai Alzheimer's map: MCP server over alzmap.sqlite (read-only).

    alzh mcp --db build/alzmap.sqlite                     # inside the toolkit
    uv run --with mcp python mcp_server.py --db alzmap.sqlite   # standalone copy of this one file
    claude mcp add alzh-map -- alzh mcp --db /abs/path/alzmap.sqlite

Needs only the `mcp` package and the standard library. The database is opened read-only.
"""
from __future__ import annotations

import argparse
import json
import math
import os
import pathlib
import re
import sqlite3

try:  # mcp 2.x renamed FastMCP to MCPServer; support both
    from mcp.server.mcpserver import MCPServer as FastMCP
except ImportError:  # mcp 1.x
    from mcp.server.fastmcp import FastMCP

ap = argparse.ArgumentParser()
ap.add_argument("--db", default=str(pathlib.Path(os.environ.get("ALZH_HOME") or ".") / "build" / "alzmap.sqlite"))
ARGS, _ = ap.parse_known_args()
DB_PATH = pathlib.Path(ARGS.db).expanduser().resolve()

mcp = FastMCP(
    "alzh-map",
    instructions=(
        "The alzh.ai Alzheimer's map: Alzheimer's disease genetics (GWAS credible sets, loci, locus-to-gene scores, "
        "molecular-QTL colocalisations), genes, brain single-cell expression, proteins, drugs, trials and papers, built only "
        "from openly licensed data. Start with `search`, then `get_gene`, `get_locus`, `get_variant` or `get_drug`. "
        "Use `query_sql` for anything else (call `describe_schema` first). Locus-to-gene scores are model predictions, "
        "not proof. Cite the source of each record (see `sources`)."
    ),
)


def _db() -> sqlite3.Connection:
    con = sqlite3.connect(f"file:{DB_PATH}?mode=ro", uri=True)
    con.row_factory = sqlite3.Row
    con.execute("PRAGMA query_only = 1")
    return con


def _rows(sql: str, args=()) -> list[dict]:
    with _db() as con:
        return [dict(r) for r in con.execute(sql, args).fetchall()]


def _one(sql: str, args=()) -> dict | None:
    r = _rows(sql, args)
    return r[0] if r else None


def _p(log10p) -> str | None:
    if log10p is None:
        return None
    e = math.floor(log10p)
    return f"{10 ** (log10p - e):.2g}e{e}"


def _gene_id(gene: str) -> str | None:
    g = gene.strip()
    if re.fullmatch(r"ENSG\d{11}", g, re.I):
        return g.upper()
    r = _one("SELECT gene_id FROM genes WHERE symbol = ? COLLATE NOCASE ORDER BY gene_id LIMIT 1", (g,))
    return r["gene_id"] if r else None


@mcp.tool()
def search(query: str, kinds: list[str] | None = None, limit: int = 10) -> list[dict]:
    """Search genes, loci, variants, drugs, trials and GWAS studies by name, symbol, rsID, ChEMBL ID or NCT ID.
    kinds: optional subset of ["gene","locus","variant","drug","trial","study"]."""
    q = re.sub(r"[^\w\s.-]", " ", query).strip()
    if not q:
        return []
    fts = " ".join(f'"{t}"*' for t in q.split())
    sql = "SELECT kind, key, label, detail, boost FROM search WHERE search MATCH ?"
    args: list = [fts]
    if kinds:
        sql += f" AND kind IN ({','.join('?' * len(kinds))})"
        args += kinds
    sql += " ORDER BY (label = ? COLLATE NOCASE) DESC, bm25(search) - boost * 2 LIMIT ?"
    args += [q, max(1, min(limit, 50))]
    return _rows(sql, args)


@mcp.tool()
def get_gene(gene: str) -> dict:
    """Everything the map holds on one gene (symbol such as "TREM2" or Ensembl ID): Open Targets scores, Alzheimer's loci
    where it is a locus-to-gene candidate, QTL colocalisations, GWAS Catalog hits, brain cell expression, protein, drugs,
    trials and recent papers."""
    gid = _gene_id(gene)
    if not gid:
        return {"error": f"no gene matching {gene!r}"}
    g = _one("SELECT gs.*, ge.function_text, ge.uniprot_ids FROM gene_summary gs JOIN genes ge USING(gene_id) WHERE gene_id=?", (gid,))
    loci = _rows("""SELECT l.locus_id, l.label, l.chrom, l.start, l.end, l.lead_variant_id, l.best_log10p, l.n_groups, l.support,
                    lg.max_l2g, lg.rank FROM locus_genes lg JOIN loci l USING(locus_id) WHERE lg.gene_id=? ORDER BY lg.rank, lg.max_l2g DESC""", (gid,))
    for l in loci:
        l["best_p"] = _p(l.pop("best_log10p"))
    coloc = _rows("""SELECT right_study_type AS qtl_type, biosample, project, MAX(h4) AS best_h4, MAX(clpp) AS best_clpp,
                     COUNT(DISTINCT cs_id) AS n_gwas_signals FROM coloc WHERE right_gene_id=? AND (h4>=0.8 OR clpp>=0.01)
                     GROUP BY 1,2,3 ORDER BY best_h4 DESC LIMIT 25""", (gid,))
    cells = _rows("""SELECT cell_type, cell_type_id, disease_id, round(frac_expressing,3) AS frac_expressing, round(mean_expr,3) AS mean_expr,
                     n_cells FROM cell_expression WHERE gene_id=? AND cell_type_id IN ('CL:0000129','CL:0000127','CL:0000128','CL:0002453',
                     'CL:0000679','CL:0000617','CL:0000115','CL:0000669','CL:0000881') ORDER BY cell_type, disease_id""", (gid,))
    de = _rows("""SELECT cell_type_id, round(log_fc,3) AS log_fc, round(effect_size,3) AS effect_size, n_ad, n_normal FROM cell_de
                  WHERE gene_id=? ORDER BY ABS(effect_size) DESC""", (gid,))
    uni = json.loads(g.get("uniprot_ids") or "[]")
    protein = _one(f"SELECT uniprot_id, protein_name, length, function_text, subcellular, n_pdb FROM proteins WHERE uniprot_id IN ({','.join('?' * len(uni))})", uni) if uni else None
    drugs = _rows("""SELECT d.drug_id, d.name, d.drug_type, d.phase_label, dt.action_type, dt.mechanism FROM drug_targets dt
                     JOIN drugs d USING(drug_id) WHERE dt.gene_id=? GROUP BY d.drug_id ORDER BY d.phase_num DESC""", (gid,))
    papers = _rows("""SELECT p.pmid, p.title, p.journal, p.year, p.doi FROM gene_papers gp JOIN papers p USING(pmid)
                      WHERE gp.gene_id=? ORDER BY gp.rank LIMIT 10""", (gid,))
    return {"gene": g, "loci": loci, "qtl_colocalisations": coloc, "brain_cell_expression": cells,
            "alzheimers_vs_normal_by_cell_type": de, "protein": protein,
            "drugs": drugs, "papers": papers,
            "page": f"gene/{g['symbol']}/ (relative to the map's root)",
            "notes": "Cell expression pools CELLxGENE datasets: descriptive, not a case-control test. disease_id MONDO:0004975 = Alzheimer's. "
                     "Differential expression treats cells as independent: use effect_size, not p-values."}


@mcp.tool()
def get_locus(locus_id: str) -> dict:
    """One Alzheimer's GWAS locus (IDs like "BIN1_2_1271", from search or list_loci): candidate genes with locus-to-gene
    scores, each study's credible set, and the variants most likely to be causal."""
    l = _one("SELECT * FROM loci WHERE locus_id=?", (locus_id,))
    if not l:
        return {"error": f"no locus {locus_id!r}; use search or list_loci"}
    l["best_p"] = _p(l.pop("best_log10p"))
    genes = _rows("""SELECT lg.gene_id, g.symbol, lg.max_l2g, lg.mean_l2g, lg.n_cs, lg.rank FROM locus_genes lg
                     LEFT JOIN genes g USING(gene_id) WHERE locus_id=? ORDER BY rank LIMIT 15""", (locus_id,))
    cs = _rows("""SELECT c.cs_id, c.study_id, s.first_author, s.pub_date, s.trait, s.n_cases, c.lead_variant_id, c.log10p,
                  c.finemapping_method, c.n_variants FROM locus_cs lc JOIN credible_sets c USING(cs_id)
                  LEFT JOIN gwas_studies s USING(study_id) WHERE lc.locus_id=? ORDER BY c.log10p""", (locus_id,))
    for c in cs:
        c["p"] = _p(c.pop("log10p"))
    variants = _rows("""SELECT cv.variant_id, v.rsids, v.consequence, MAX(cv.pip) AS best_pip, COUNT(*) AS n_sets
                        FROM locus_cs lc JOIN cs_variants cv USING(cs_id) LEFT JOIN variants v USING(variant_id)
                        WHERE lc.locus_id=? GROUP BY cv.variant_id ORDER BY best_pip DESC, n_sets DESC LIMIT 15""", (locus_id,))
    return {"locus": l, "candidate_genes": genes, "credible_sets": cs, "top_variants": variants}


@mcp.tool()
def get_variant(variant: str) -> dict:
    """A variant by GRCh38 ID ("19_44908684_T_C") or rsID ("rs429358"): the Alzheimer's credible sets containing it with
    posterior inclusion probabilities, their top genes, and GWAS Catalog associations."""
    v = variant.strip()
    if v.lower().startswith("rs"):
        hit = _one("SELECT variant_id FROM variants WHERE EXISTS (SELECT 1 FROM json_each(rsids) WHERE value=?)", (v.lower(),))
        vid = hit["variant_id"] if hit else None
    else:
        vid = v
    rec = _one("SELECT * FROM variants WHERE variant_id=?", (vid,)) if vid else None
    gc = _rows("""SELECT a.study_id, s.trait, s.category, a.rsid, a.risk_allele, a.pvalue, a.pvalue_mlog, a.or_beta, a.mapped_genes
                  FROM gc_associations a LEFT JOIN gc_studies s USING(study_id) WHERE a.variant_id=? OR a.rsid=?
                  ORDER BY a.pvalue_mlog DESC LIMIT 25""", (vid or "", v if v.lower().startswith("rs") else ""))
    if not rec and not gc:
        return {"error": f"{variant!r} is not in any Alzheimer's credible set or catalogued association in the map"}
    cs = _rows("""SELECT cv.cs_id, cv.pip, c.study_id, s.first_author, s.trait, c.log10p FROM cs_variants cv
                  JOIN credible_sets c USING(cs_id) LEFT JOIN gwas_studies s USING(study_id) WHERE cv.variant_id=? ORDER BY cv.pip DESC""", (vid,))
    for c in cs:
        c["p"] = _p(c.pop("log10p"))
        c["top_genes"] = _rows("SELECT g.symbol, l.score FROM l2g l LEFT JOIN genes g USING(gene_id) WHERE l.cs_id=? ORDER BY l.score DESC LIMIT 3", (c["cs_id"],))
    return {"variant": rec, "credible_sets": cs, "gwas_catalog": gc}


@mcp.tool()
def get_drug(drug: str) -> dict:
    """A drug by name or ChEMBL ID: targets and every linked Alzheimer's trial with phase, status and why it stopped."""
    d = _one("SELECT * FROM drugs WHERE drug_id=? OR name=? COLLATE NOCASE OR name_source=? COLLATE NOCASE", (drug.upper(), drug, drug))
    if not d:
        return {"error": f"no drug matching {drug!r}; try search(kinds=['drug'])"}
    targets = _rows("""SELECT dt.gene_id, g.symbol, dt.action_type, dt.mechanism FROM drug_targets dt LEFT JOIN genes g USING(gene_id)
                       WHERE dt.drug_id=? GROUP BY dt.gene_id""", (d["drug_id"],))
    trials = _rows("""SELECT DISTINCT t.trial_id, t.acronym, t.title, t.phase, t.status, t.why_stopped, t.stop_category,
                      t.start_date, t.has_results FROM trial_interventions ti JOIN trials t USING(trial_id)
                      WHERE ti.drug_id=? ORDER BY t.start_date DESC""", (d["drug_id"],))
    return {"drug": d, "targets": targets, "trials": trials}


@mcp.tool()
def list_loci(well_supported_only: bool = True) -> list[dict]:
    """All Alzheimer's loci with lead variant, best p-value, number of study groups and top locus-to-gene candidate.
    well_supported_only keeps loci seen in at least two study groups."""
    sql = """SELECT l.locus_id, l.label, l.chrom, l.start, l.end, l.lead_variant_id, l.best_log10p, l.n_groups, l.support,
             g.symbol AS top_gene, l.top_gene_score FROM loci l LEFT JOIN genes g ON g.gene_id=l.top_gene_id"""
    if well_supported_only:
        sql += " WHERE l.support='multi'"
    out = _rows(sql + " ORDER BY l.best_log10p")
    for l in out:
        l["best_p"] = _p(l.pop("best_log10p"))
    return out


@mcp.tool()
def describe_schema() -> dict:
    """Tables, columns and row counts, for writing query_sql queries."""
    with _db() as con:
        tables = [r[0] for r in con.execute("SELECT name FROM sqlite_master WHERE type='table' AND name NOT LIKE 'search%' ORDER BY name")]
        out = {}
        for t in tables:
            cols = [r[1] for r in con.execute(f"PRAGMA table_info({t})")]
            out[t] = {"columns": cols, "rows": con.execute(f"SELECT COUNT(*) FROM {t}").fetchone()[0]}
    return {"tables": out, "conventions": "gene_id = Ensembl; variant_id = GRCh38 CHR_POS_REF_ALT; credible_sets.log10p is log10 p; "
            "gw=1 means p<5e-8; loci.support='multi' means seen in 2+ study groups; JSON lists are stored as text (use json_each)."}


@mcp.tool()
def query_sql(sql: str, limit: int = 200) -> dict:
    """Run one read-only SELECT (or WITH ... SELECT) over the whole database. Returns at most `limit` rows (max 2000)."""
    s = sql.strip().rstrip(";")
    if not re.match(r"(?is)^\s*(select|with)\b", s) or ";" in s:
        return {"error": "only a single SELECT or WITH query is allowed"}
    limit = max(1, min(limit, 2000))
    try:
        with _db() as con:
            cur = con.execute(s)
            cols = [c[0] for c in cur.description]
            rows = cur.fetchmany(limit + 1)
    except sqlite3.Error as e:
        return {"error": str(e)}
    return {"columns": cols, "rows": [list(r) for r in rows[:limit]], "truncated": len(rows) > limit}


@mcp.tool()
def sources() -> list[dict]:
    """Every data source with its licence, version, retrieval date and how its values may be reused."""
    return _rows("SELECT source_id, name, url, licence, redistribution, version, retrieved_at, notes FROM sources ORDER BY part")


if __name__ == "__main__":
    if not DB_PATH.exists():
        raise SystemExit(f"database not found: {DB_PATH}")
    mcp.run()
