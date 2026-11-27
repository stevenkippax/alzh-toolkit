"""Research queries shared by the map, CLI, and MCP. Inputs are public aggregate evidence."""

import json
import sqlite3
from pathlib import Path


def read_db(path):
    if str(path) == "latest" or str(path).startswith("sha256:"):
        from alzh.snapshot import resolve

        path = resolve(str(path))["path"]
    db = sqlite3.connect(Path(path).resolve().as_uri() + "?mode=ro", uri=True)
    db.execute("PRAGMA query_only=1")
    return db


def rows(db, sql, params=()):
    cur = db.execute(sql, params)
    return [dict(zip((desc[0] for desc in cur.description), row)) for row in cur]


def has(db, table):
    return bool(
        db.execute(
            "SELECT 1 FROM sqlite_master WHERE name=? AND type IN ('table','view')",
            (table,),
        ).fetchone()
    )


def _clinical_coverage(db):
    sources = {r[0] for r in db.execute(
        "SELECT source_id FROM sources WHERE source_id IN ('chembl_ot','ctgov')"
    )}
    return "chembl_ot" in sources, {"chembl_ot", "ctgov"} <= sources


def targets(db, genes=None):
    """Comparable evidence counts; count support at the locus only for its first-ranked gene."""
    args = []
    clause = ""
    if genes is not None:
        args = list(dict.fromkeys(g.strip().upper() for g in genes if g.strip()))
        if not 1 <= len(args) <= 12:
            raise ValueError("Choose one to twelve gene symbols or Ensembl IDs.")
        marks = ",".join("?" for _ in args)
        clause = f"WHERE upper(gs.symbol) IN ({marks}) OR gs.gene_id IN ({marks})"
        args *= 2
    return rows(
        db,
        f"""WITH leading AS (
        SELECT l.top_gene_id AS gene_id, count(*) AS loci, MAX(l.n_groups) AS most_groups
        FROM loci l WHERE l.support='multi' GROUP BY l.top_gene_id
      ), tested AS (
        SELECT dt.gene_id, COUNT(DISTINCT t.trial_id) AS trials
        FROM drug_targets dt JOIN trial_interventions ti USING(drug_id) JOIN trials t USING(trial_id)
        GROUP BY dt.gene_id
      )
      SELECT gs.gene_id,gs.symbol,gs.name,gs.genetic_association,gs.n_coloc_contexts,
             CASE WHEN ? THEN gs.n_drugs END AS n_drugs,gs.n_papers,COALESCE(leading.loci,0) AS supported_loci,
             leading.most_groups,CASE WHEN ? THEN COALESCE(tested.trials,0) END AS linked_trials
      FROM gene_summary gs LEFT JOIN leading USING(gene_id) LEFT JOIN tested USING(gene_id)
      {clause} ORDER BY supported_loci DESC, most_groups DESC, gs.symbol, gs.gene_id""",
        [*_clinical_coverage(db), *args],
    )


def opportunities(db):
    """Return the denominator as well as every locus, to make absent drug links inspectable."""
    return rows(
        db,
        """SELECT l.locus_id,l.label,l.chrom,l.start,l.end,l.lead_variant_id,l.n_groups,
           l.top_gene_id AS gene_id,g.symbol,l.top_gene_score,
           CASE WHEN ? AND l.top_gene_id IS NOT NULL THEN COUNT(DISTINCT d.drug_id) END AS mapped_drugs,
           CASE WHEN ? AND l.top_gene_id IS NOT NULL THEN COUNT(DISTINCT ti.trial_id) END AS linked_trials
        FROM loci l LEFT JOIN genes g ON g.gene_id=l.top_gene_id
        LEFT JOIN drug_targets dt ON dt.gene_id=l.top_gene_id LEFT JOIN drugs d USING(drug_id)
        LEFT JOIN trial_interventions ti ON ti.drug_id=d.drug_id
        WHERE l.support='multi' GROUP BY l.locus_id
        ORDER BY l.n_groups DESC,l.best_log10p,l.locus_id""",
        _clinical_coverage(db),
    )


def result_record(db, trial_id):
    if not has(db, "trial_result_records"):
        raise ValueError("Fetch trial_results and rebuild the database first.")
    trial_id = trial_id.strip().upper()
    record = rows(
        db, "SELECT * FROM trial_result_records WHERE trial_id=?", (trial_id,)
    )
    if not record:
        return None
    record = record[0]
    measures = rows(
        db,
        "SELECT * FROM trial_result_measures WHERE trial_id=? ORDER BY measure_index",
        (trial_id,),
    )
    lookup = {m["measure_index"]: m for m in measures}
    for m in measures:
        m["groups"] = json.loads(m.pop("groups_json") or "[]")
        m["denominators"] = json.loads(m.pop("denominators_json") or "[]")
        m["analyses"], m["values"] = [], []
    for key, table, order in [
        ("analyses", "trial_result_analyses", "measure_index,analysis_index"),
        (
            "values",
            "trial_result_values",
            "measure_index,class_index,category_index,value_index",
        ),
    ]:
        for item in rows(
            db, f"SELECT * FROM {table} WHERE trial_id=? ORDER BY {order}", (trial_id,)
        ):
            lookup[item["measure_index"]][key].append(item)
    for key, table in [
        ("safety_groups", "trial_safety_groups"),
        ("safety_events", "trial_safety_events"),
    ]:
        record[key] = (
            rows(db, f"SELECT * FROM {table} WHERE trial_id=?", (trial_id,))
            if has(db, table)
            else []
        )
    return dict(record, measures=measures)


def regulatory(db, query, limit=100):
    if not has(db, "regulatory_overlaps"):
        raise ValueError("Fetch encode and rebuild the database first.")
    return rows(
        db,
        """SELECT * FROM regulatory_overlaps WHERE symbol=? COLLATE NOCASE
        OR gene_id=? OR variant_id=? ORDER BY score DESC,variant_id,gene_id LIMIT ?""",
        (query.strip(), query.strip(), query.strip(), max(1, min(1000, limit))),
    )


def source_notes(db, ids):
    marks = ",".join("?" for _ in ids)
    return rows(
        db,
        f"SELECT source_id,name,url,licence,redistribution,version,retrieved_at FROM sources WHERE source_id IN ({marks}) ORDER BY source_id",
        ids,
    )
