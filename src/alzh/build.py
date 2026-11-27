"""Merge every part database into build/alzmap.sqlite and compute the derived tables the site,
the JSON API and the MCP server read.

    alzh build

Derived tables:
  sources, fetches       union of every part's provenance
  credible_sets.log10p   log10 p-value, gw = genome-wide significant (p < 5e-8)
  loci                   genome-wide significant credible sets clustered within 500 kb
  locus_genes            locus-to-gene scores aggregated per locus
  gene_summary           one row per gene with the counts shown on lists and used for ranking
  search                 FTS5 index over genes, loci, variants, drugs, trials and studies
"""
from __future__ import annotations

import json
import math
import os
import re
import sqlite3
import tempfile
from collections import defaultdict

from alzh.common import PARTS, ROOT, now_iso

OUT = ROOT / "build" / "alzmap.sqlite"

# Tables the site expects; created empty if a module has not run yet.
EXPECTED = {
    "genes": "gene_id,symbol,name,biotype,chrom,start,end,strand,uniprot_ids,function_text,source_id",
    "gene_disease": "gene_id,disease_id,score,genetic_association,somatic_mutation,known_drug,affected_pathway,rna_expression,literature,animal_model,source_id",
    "gwas_studies": "study_id,trait,disease_ids,first_author,pub_date,pmid,journal,n_cases,n_controls,n_samples,ancestry,has_sumstats,n_credible_sets,source_id",
    "credible_sets": "cs_id,study_id,lead_variant_id,chrom,pos,pvalue_mantissa,pvalue_exponent,beta,se,finemapping_method,confidence,n_variants,source_id",
    "cs_variants": "cs_id,variant_id,pip,source_id",
    "variants": "variant_id,rsids,chrom,pos,ref,alt,consequence,source_id",
    "l2g": "cs_id,gene_id,score,source_id",
    "coloc": "cs_id,right_study_id,right_study_type,right_gene_id,biosample,project,h4,clpp,method,source_id",
    "trials": "trial_id,title,acronym,phase,status,why_stopped,stop_category,start_date,completion_date,enrollment,sponsor,sponsor_class,has_results,study_type,conditions,url,source_id",
    "trial_interventions": "trial_id,name,type,drug_id,source_id",
    "drugs": "drug_id,name,drug_type,max_phase_ad,mechanism_summary,source_id",
    "drug_targets": "drug_id,gene_id,action_type,mechanism,source_id",
    "drug_indications": "drug_id,disease_id,phase,status,trial_ids,source_id",
    "cell_expression": "gene_id,tissue_id,tissue,cell_type_id,cell_type,disease_id,mean_expr,frac_expressing,n_cells,source_id",
    "cell_types": "cell_type_id,label,n_cells_ad,n_cells_normal,source_id",
    "sc_datasets": "dataset_id,collection_id,collection,title,n_cells,n_donors,assays,diseases,tissues,licence,url,source_id",
    "cell_de": "gene_id,cell_type_id,log_fc,effect_size,adj_p,n_ad,n_normal,method,source_id",
    "proteins": "uniprot_id,gene_symbol,protein_name,length,function_text,subcellular,pdb_ids,n_pdb,reviewed,source_id",
    "gc_studies": "study_id,trait,efo_traits,category,first_author,pub_date,pmid,journal,initial_sample,ancestry,n_total,has_full_sumstats,sumstats_url,licence_note,source_id",
    "gc_associations": "assoc_id,study_id,rsid,variant_id,chrom,pos,risk_allele,risk_allele_freq,pvalue,pvalue_mlog,or_beta,ci,mapped_genes,reported_genes,source_id",
    "papers": "pmid,title,journal,year,pub_date,first_author,doi,is_open_access,cited_by,source_id",
    "gene_papers": "gene_id,pmid,rank,source_id",
    "gene_paper_counts": "gene_id,n_ad_papers,n_ad_papers_5y,query,source_id",
}

GW_LOG10P = math.log10(5e-8)
WINDOW = 500_000
MIN_CASES, MIN_SAMPLES = 1_000, 10_000

_EXCLUDE = re.compile(r"polygenic risk score|pleiotropy|interaction|\bMTAG\b", re.I)
_ENDO = re.compile(r"biomarker|cerebrospinal|pathology|co-pathology|brain volume|ventricular volume|cognitive decline", re.I)
_SUBGROUP = re.compile(r"\bin (apoe|smokers|non-smokers|hypertension)|adjusted for|onset|rapidly progressive|clinical subgroup|"
                       r"psychosis|posterior cortical|apoe e4|homozygosity|atypical|undefined", re.I)
_OK_OR = re.compile(r" or (family history of alzheimer|related dementias|proxy)", re.I)


def study_role(trait: str, n_cases: int, n_samples: int) -> str:
    """primary: overall Alzheimer's risk (clinical, proxy or family history) of reasonable size; these define loci.
    cross-trait: PRS-derived, pleiotropy, MTAG or interaction analyses. endophenotype: biomarkers and pathology.
    subgroup: stratified or adjusted analyses. small: primary-type but under the size threshold."""
    if _EXCLUDE.search(trait) or (" or " in trait.lower() and not _OK_OR.search(trait)):
        return "cross-trait"
    if _ENDO.search(trait):
        return "endophenotype"
    if _SUBGROUP.search(trait):
        return "subgroup"
    if n_cases < MIN_CASES and n_samples < MIN_SAMPLES:
        return "small"
    return "primary"


def phase_parse(ph) -> tuple[float | None, str | None]:
    if ph is None or ph == "":
        return None, None
    if isinstance(ph, (int, float)):
        return float(ph), ("Approved" if ph >= 4 else f"Phase {ph:g}")
    s = str(ph).upper().replace("PHASE", "").strip("_ ")
    table = {"APPROVAL": (4.0, "Approved"), "4": (4.0, "Phase 4"), "3": (3.0, "Phase 3"), "2_3": (2.5, "Phase 2/3"),
             "2": (2.0, "Phase 2"), "1_2": (1.5, "Phase 1/2"), "1": (1.0, "Phase 1"), "EARLY_1": (0.5, "Early phase 1"),
             "0": (0.5, "Early phase 1")}
    if s in table:
        return table[s]
    try:
        f = float(s)
        return f, f"Phase {f:g}"
    except ValueError:
        return None, str(ph).replace("_", " ").title()


def merge(db: sqlite3.Connection) -> list[str]:
    db.executescript("""
      CREATE TABLE sources (source_id TEXT PRIMARY KEY, part TEXT, name TEXT, url TEXT, licence TEXT,
        redistribution TEXT, version TEXT, retrieved_at TEXT, notes TEXT);
      CREATE TABLE fetches (source_id TEXT, method TEXT, url TEXT, params TEXT, body_sha256 TEXT,
        bytes INTEGER, fetched_at TEXT);
    """)
    merged = []
    for part in sorted(PARTS.glob("*.sqlite")):
        if part.name.endswith(".building.sqlite"):
            continue
        db.execute("ATTACH DATABASE ? AS p", (str(part),))
        tables = db.execute("SELECT name, sql FROM p.sqlite_master WHERE type='table'").fetchall()
        for name, sql in tables:
            if name == "_sources":
                db.execute("INSERT OR REPLACE INTO sources SELECT * FROM p._sources")
            elif name == "_fetches":
                db.execute("INSERT INTO fetches SELECT * FROM p._fetches")
            else:
                exists = db.execute("SELECT 1 FROM main.sqlite_master WHERE type='table' AND name=?", (name,)).fetchone()
                if exists:
                    raise RuntimeError(f"table {name} is written by two modules (second: {part.name})")
                db.execute(sql)
                db.execute(f"INSERT INTO main.{name} SELECT * FROM p.{name}")
        db.commit()
        db.execute("DETACH DATABASE p")
        merged.append(part.stem)
    for t, cols in EXPECTED.items():
        if not db.execute("SELECT 1 FROM sqlite_master WHERE type='table' AND name=?", (t,)).fetchone():
            db.execute(f"CREATE TABLE {t} ({cols})")
            print(f"[build] {t}: module not run yet, created empty")
    return merged


def derive(db: sqlite3.Connection) -> None:
    db.executescript("""
      CREATE INDEX IF NOT EXISTS ix_l2g_gene ON l2g(gene_id);
      CREATE INDEX IF NOT EXISTS ix_l2g_cs ON l2g(cs_id);
      CREATE INDEX IF NOT EXISTS ix_cs_study ON credible_sets(study_id);
      CREATE INDEX IF NOT EXISTS ix_csv_variant ON cs_variants(variant_id);
      CREATE INDEX IF NOT EXISTS ix_csv_cs ON cs_variants(cs_id);
      CREATE INDEX IF NOT EXISTS ix_coloc_cs ON coloc(cs_id);
      CREATE INDEX IF NOT EXISTS ix_coloc_gene ON coloc(right_gene_id);
      CREATE INDEX IF NOT EXISTS ix_dt_gene ON drug_targets(gene_id);
      CREATE INDEX IF NOT EXISTS ix_dt_drug ON drug_targets(drug_id);
      CREATE INDEX IF NOT EXISTS ix_ti_drug ON trial_interventions(drug_id);
      CREATE INDEX IF NOT EXISTS ix_ti_trial ON trial_interventions(trial_id);
      CREATE INDEX IF NOT EXISTS ix_ce_gene ON cell_expression(gene_id);
      CREATE INDEX IF NOT EXISTS ix_gp_gene ON gene_papers(gene_id);
      CREATE INDEX IF NOT EXISTS ix_gca_rsid ON gc_associations(rsid);
      CREATE INDEX IF NOT EXISTS ix_gca_study ON gc_associations(study_id);
      CREATE INDEX IF NOT EXISTS ix_genes_symbol ON genes(symbol);
    """)
    # p-values on a log scale; significance flag
    db.execute("ALTER TABLE credible_sets ADD COLUMN log10p REAL")
    db.execute("ALTER TABLE credible_sets ADD COLUMN gw INTEGER")
    rows = db.execute("SELECT cs_id, pvalue_mantissa, pvalue_exponent FROM credible_sets").fetchall()
    upd = []
    for cs_id, m, e in rows:
        lp = (math.log10(m) + e) if (m and m > 0 and e is not None) else None
        upd.append((lp, 1 if (lp is not None and lp < GW_LOG10P) else 0, cs_id))
    db.executemany("UPDATE credible_sets SET log10p=?, gw=? WHERE cs_id=?", upd)

    # join GWAS Catalog associations to fine-mapped variants by rsID
    if "variant_id" in [r[1] for r in db.execute("PRAGMA table_info(gc_associations)")]:
        rs = {}
        for vid, rsids in db.execute("SELECT variant_id, rsids FROM variants"):
            for r in json.loads(rsids or "[]"):
                rs.setdefault(r, vid)
        upd = [(rs[r], aid) for aid, r in db.execute(
            "SELECT assoc_id, rsid FROM gc_associations WHERE variant_id IS NULL") if r in rs]
        db.executemany("UPDATE gc_associations SET variant_id=? WHERE assoc_id=?", upd)
        print(f"[build] joined {len(upd)} GWAS Catalog associations to fine-mapped variants by rsID")

    # study roles: only overall Alzheimer's risk studies of reasonable size define loci
    db.execute("ALTER TABLE gwas_studies ADD COLUMN role TEXT")
    db.execute("ALTER TABLE gwas_studies ADD COLUMN group_key TEXT")
    roles = {}
    for sid, trait, author, date, n_cases, n_samples in db.execute(
            "SELECT study_id, trait, first_author, pub_date, n_cases, n_samples FROM gwas_studies").fetchall():
        role = study_role(trait or "", n_cases or 0, n_samples or 0)
        # one group per first author: the same team's reanalyses of overlapping data are not independent
        group = "FinnGen" if sid.startswith("FINNGEN") else (author or sid)
        roles[sid] = role
        db.execute("UPDATE gwas_studies SET role=?, group_key=? WHERE study_id=?", (role, group, sid))
    print("[build] study roles: " + ", ".join(f"{r}={sum(1 for x in roles.values() if x == r)}"
                                              for r in sorted(set(roles.values()))))

    # drug phase as a number for sorting, and a readable label
    if "max_phase_ad" in [r[1] for r in db.execute("PRAGMA table_info(drugs)")]:
        db.execute("ALTER TABLE drugs ADD COLUMN phase_num REAL")
        db.execute("ALTER TABLE drugs ADD COLUMN phase_label TEXT")
        for did, ph in db.execute("SELECT drug_id, max_phase_ad FROM drugs").fetchall():
            num, label = phase_parse(ph)
            db.execute("UPDATE drugs SET phase_num=?, phase_label=? WHERE drug_id=?", (num, label, did))

    # ChEMBL drug names are upper case; keep the original and show sentence case
    if "name" in [r[1] for r in db.execute("PRAGMA table_info(drugs)")]:
        db.execute("ALTER TABLE drugs ADD COLUMN name_source TEXT")
        db.execute("UPDATE drugs SET name_source = name")
        for did, nm in db.execute("SELECT drug_id, name FROM drugs").fetchall():
            if nm and nm.upper() == nm and any(ch.isalpha() for ch in nm):
                db.execute("UPDATE drugs SET name=? WHERE drug_id=?", (nm[0] + nm[1:].lower(), did))

    # loci: cluster genome-wide significant credible sets from primary studies within 500 kb
    sym = dict(db.execute("SELECT gene_id, symbol FROM genes"))
    cs = db.execute("""SELECT c.cs_id, c.study_id, c.chrom, c.pos, c.log10p, c.lead_variant_id, s.group_key
                       FROM credible_sets c JOIN gwas_studies s USING(study_id)
                       WHERE c.gw=1 AND s.role='primary' AND c.chrom IS NOT NULL AND c.pos IS NOT NULL
                       ORDER BY c.chrom, c.pos""").fetchall()
    l2g_by_cs = defaultdict(list)
    for cs_id, g, s in db.execute("SELECT cs_id, gene_id, score FROM l2g"):
        l2g_by_cs[cs_id].append((g, s))
    clusters, cur = [], []
    for row in cs:
        if cur and (row[2] != cur[-1][2] or row[3] - cur[-1][3] > WINDOW):
            clusters.append(cur)
            cur = []
        cur.append(row)
    if cur:
        clusters.append(cur)
    db.executescript("""
      CREATE TABLE loci (locus_id TEXT PRIMARY KEY, label TEXT, chrom TEXT, start INTEGER, end INTEGER,
        lead_cs_id TEXT, lead_variant_id TEXT, best_log10p REAL, n_credible_sets INTEGER, n_studies INTEGER,
        n_groups INTEGER, top_gene_id TEXT, top_gene_score REAL, source_id TEXT);
      CREATE TABLE locus_cs (locus_id TEXT, cs_id TEXT, source_id TEXT);
      CREATE TABLE locus_genes (locus_id TEXT, gene_id TEXT, max_l2g REAL, mean_l2g REAL, n_cs INTEGER,
        rank INTEGER, source_id TEXT);
    """)
    used_ids = set()
    for cl in clusters:
        lead = min(cl, key=lambda r: r[4])
        agg = defaultdict(list)
        for r in cl:
            for g, s in l2g_by_cs.get(r[0], []):
                agg[g].append(s)
        genes = sorted(((g, max(v), sum(v) / len(cl), len(v)) for g, v in agg.items()), key=lambda x: (-x[1], -x[2]))
        top = genes[0] if genes else (None, None, None, 0)
        chrom = cl[0][2]
        label = sym.get(top[0]) or f"chr{chrom}:{lead[3]:,}"
        lid = f"{(sym.get(top[0]) or 'chr' + chrom)}_{chrom}_{lead[3] // 100000}"
        while lid in used_ids:
            lid += "b"
        used_ids.add(lid)
        db.execute("INSERT INTO loci VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?)",
                   (lid, label, chrom, min(r[3] for r in cl), max(r[3] for r in cl), lead[0], lead[5], lead[4],
                    len(cl), len({r[1] for r in cl}), len({r[6] for r in cl}), top[0], top[1], "derived"))
        db.executemany("INSERT INTO locus_cs VALUES (?,?,?)", [(lid, r[0], "derived") for r in cl])
        db.executemany("INSERT INTO locus_genes VALUES (?,?,?,?,?,?,?)",
                       [(lid, g, mx, mn, n, i + 1, "derived") for i, (g, mx, mn, n) in enumerate(genes)])
    db.execute("ALTER TABLE loci ADD COLUMN support TEXT")
    db.execute("UPDATE loci SET support = CASE WHEN n_groups >= 2 THEN 'multi' ELSE 'single' END")
    sup = dict(db.execute("SELECT support, COUNT(*) FROM loci GROUP BY 1"))
    print(f"[build] {len(cs)} genome-wide significant credible sets -> {len(clusters)} loci {sup}")

    # per-gene summary for lists, ranking and search
    db.executescript("""
      CREATE TABLE gene_summary AS
      SELECT g.gene_id, g.symbol, g.name, g.biotype, g.chrom, g.start,
        gd.score AS ot_score, gd.genetic_association, gd.known_drug, gd.literature, gd.animal_model,
        gd.affected_pathway, gd.rna_expression,
        (SELECT COUNT(*) FROM locus_genes lg WHERE lg.gene_id=g.gene_id AND lg.rank=1) AS n_loci_top,
        (SELECT MAX(lg.max_l2g) FROM locus_genes lg WHERE lg.gene_id=g.gene_id) AS best_l2g,
        (SELECT COUNT(DISTINCT c.biosample) FROM coloc c WHERE c.right_gene_id=g.gene_id
            AND (c.h4 >= 0.8 OR c.clpp >= 0.01)) AS n_coloc_contexts,
        (SELECT COUNT(DISTINCT dt.drug_id) FROM drug_targets dt WHERE dt.gene_id=g.gene_id) AS n_drugs,
        (SELECT MAX(d.phase_num) FROM drug_targets dt JOIN drugs d ON d.drug_id=dt.drug_id
            WHERE dt.gene_id=g.gene_id) AS max_phase,
        (SELECT n_ad_papers FROM gene_paper_counts pc WHERE pc.gene_id=g.gene_id) AS n_papers,
        (SELECT n_ad_papers_5y FROM gene_paper_counts pc WHERE pc.gene_id=g.gene_id) AS n_papers_5y,
        'derived' AS source_id
      FROM genes g LEFT JOIN gene_disease gd ON gd.gene_id=g.gene_id;
      CREATE INDEX ix_gs_score ON gene_summary(ot_score);
    """)

    # full-text search
    db.execute("CREATE VIRTUAL TABLE search USING fts5(kind, key, label, detail, boost UNINDEXED)")
    db.execute("""INSERT INTO search SELECT 'gene', gene_id, symbol, COALESCE(name,'') || ' ' || gene_id,
                  COALESCE(ot_score,0) FROM gene_summary""")
    db.execute("""INSERT INTO search SELECT 'locus', locus_id, label || ' locus',
                  'chr' || chrom || ':' || start || '-' || end, 1 FROM loci""")
    db.execute("""INSERT INTO search SELECT 'variant', v.variant_id, COALESCE(json_extract(v.rsids,'$[0]'), v.variant_id),
                  v.variant_id || ' ' || COALESCE(v.consequence,''), 0.5 FROM variants v
                  WHERE v.variant_id IN (SELECT lead_variant_id FROM credible_sets)
                     OR v.variant_id IN (SELECT variant_id FROM cs_variants WHERE pip >= 0.1)""")
    db.execute("""INSERT INTO search SELECT 'drug', drug_id, name, COALESCE(mechanism_summary,'') || ' ' || drug_id,
                  COALESCE(phase_num,0)/4.0 FROM drugs""")
    db.execute("""INSERT INTO search SELECT 'trial', trial_id, COALESCE(acronym, trial_id),
                  COALESCE(title,''), 0.2 FROM trials""")
    db.execute("""INSERT INTO search SELECT 'study', study_id, COALESCE(first_author,'') || ' ' || COALESCE(substr(pub_date,1,4),''),
                  COALESCE(trait,''), 0.3 FROM gwas_studies""")
    db.execute("CREATE TABLE build_info (key TEXT PRIMARY KEY, value TEXT)")
    db.execute("INSERT INTO build_info VALUES ('built_at', ?)", (now_iso(),))


def main() -> None:
    OUT.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=OUT.parent, prefix=".alzh-", suffix=".building.sqlite", delete=False) as f:
        tmp = type(OUT)(f.name)
    db = sqlite3.connect(tmp)
    db.execute("PRAGMA journal_mode=OFF")
    merged = merge(db)
    derive(db)
    db.execute("INSERT INTO build_info VALUES ('parts', ?)", (json.dumps(merged),))
    from alzh.molecular import derive_molecular
    if "molecular" in merged:
        derive_molecular(db)
    from alzh.history import install_history, audit_licences
    install_history(db)
    errors = audit_licences(db)
    if errors:
        raise ValueError("Evidence licence audit failed: " + "; ".join(map(str, errors)))
    db.commit()
    counts = {t: db.execute(f"SELECT COUNT(*) FROM {t}").fetchone()[0]
              for (t,) in db.execute("SELECT name FROM sqlite_master WHERE type='table' AND name NOT LIKE 'search%'")}
    db.execute("VACUUM")
    db.close()
    os.replace(tmp, OUT)
    print(f"[build] {OUT.name} ({OUT.stat().st_size / 1e6:.1f} MB) from parts {merged}")
    print("[build] " + ", ".join(f"{k}={v}" for k, v in sorted(counts.items())))


if __name__ == "__main__":
    main()
