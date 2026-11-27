"""Positive controls for a build: known Alzheimer's biology the map must reproduce. Run after `alzh build`.

    alzh check            # exits non-zero if any control fails

A failing control means a source changed shape or a join broke; do not publish that build.
"""
from __future__ import annotations

import sqlite3
import sys

from alzh.build import OUT


def main() -> int:
    db = sqlite3.connect(f"file:{OUT}?mode=ro", uri=True)
    q = lambda sql, *a: db.execute(sql, a).fetchall()
    has = lambda t: q("SELECT COUNT(*) FROM " + t)[0][0] > 0
    checks: list[tuple[str, bool, str]] = []

    def check(name, ok, detail=""):
        checks.append((name, bool(ok), detail))

    top = q("SELECT g.symbol FROM loci l JOIN genes g ON g.gene_id=l.top_gene_id ORDER BY l.best_log10p LIMIT 1")
    check("strongest locus is APOE", top and top[0][0] == "APOE", str(top))
    known = ["APOE", "BIN1", "CLU", "PICALM", "CR1", "TREM2", "ABCA7", "SORL1", "MS4A6A", "CD2AP", "PTK2B", "BIN1"]
    got = {r[0] for r in q("""SELECT g.symbol FROM locus_genes lg JOIN loci l USING(locus_id) JOIN genes g USING(gene_id)
                             WHERE l.support='multi' AND lg.rank <= 3""")}
    miss = [k for k in sorted(set(known)) if k not in got]
    check("well-known loci are well supported (top-3 gene)", len(miss) <= 2, f"missing: {miss}")
    lead = q("""SELECT v.rsids, MAX(cv.pip) AS pip, COUNT(*) AS n FROM loci l JOIN genes g ON g.gene_id=l.top_gene_id
                JOIN locus_cs lc USING(locus_id) JOIN cs_variants cv ON cv.cs_id=lc.cs_id JOIN variants v ON v.variant_id=cv.variant_id
                WHERE g.symbol='BIN1' GROUP BY cv.variant_id ORDER BY pip DESC, n DESC LIMIT 1""")
    check("BIN1 top variant is rs6733839", lead and "rs6733839" in lead[0][0], str(lead))
    n_multi = q("SELECT COUNT(*) FROM loci WHERE support='multi'")[0][0]
    check("40-200 well-supported loci", 40 <= n_multi <= 200, str(n_multi))
    if has("drug_targets"):
        lec = q("""SELECT g.symbol FROM drugs d JOIN drug_targets dt USING(drug_id) JOIN genes g USING(gene_id)
                   WHERE d.name_source='LECANEMAB' OR d.name='Lecanemab'""")
        check("lecanemab targets APP", ("APP",) in lec, str(lec))
        n_int = q("SELECT COUNT(*) FROM trials WHERE study_type='INTERVENTIONAL'")[0][0]
        check("3,000+ interventional trials", n_int >= 3000, str(n_int))
    if has("cell_expression"):
        trem2 = q("""SELECT cell_type FROM cell_expression ce JOIN genes g USING(gene_id) WHERE g.symbol='TREM2'
                     AND n_cells >= 1000 ORDER BY frac_expressing DESC LIMIT 1""")
        check("TREM2 highest in microglia", trem2 and "microglia" in trem2[0][0].lower(), str(trem2))
        major = "('CL:0000129','CL:0000127','CL:0000128','CL:0002453','CL:0000679','CL:0000617','CL:0000115','CL:0000669')"
        apoe = q(f"""SELECT cell_type FROM cell_expression ce JOIN genes g USING(gene_id) WHERE g.symbol='APOE'
                    AND cell_type_id IN {major} AND disease_id LIKE 'PATO%' ORDER BY frac_expressing DESC LIMIT 1""")
        check("APOE highest in astrocytes or microglia (major types, normal donors)",
              apoe and ("astrocyte" in apoe[0][0].lower() or "microglia" in apoe[0][0].lower()), str(apoe))
    if has("proteins"):
        app = q("SELECT n_pdb FROM proteins WHERE uniprot_id='P05067'")
        check("APP has many PDB structures", app and app[0][0] >= 50, str(app))
    if has("gc_studies"):
        bel = q("SELECT has_full_sumstats FROM gc_studies WHERE study_id='GCST90027158'")
        check("Bellenguez 2022 listed with full summary statistics", bel and bel[0][0], str(bel))
        n_gc = q("SELECT COUNT(*) FROM gc_studies")[0][0]
        check("GWAS Catalog has 500+ studies", n_gc >= 500, str(n_gc))
        bin1 = q("""SELECT MAX(pvalue_mlog) FROM gc_associations WHERE rsid='rs6733839'
                    AND mapped_genes LIKE '%"BIN1"%'""")
        check("BIN1 rs6733839 catalogued at p < 1e-100", bin1 and (bin1[0][0] or 0) > 100, str(bin1))
        nc = q("""SELECT COUNT(*) FROM gc_studies WHERE study_id IN ('GCST007320','GCST013196','GCST013197')
                  AND sumstats_licence LIKE '%NC%'""")[0][0]
        check("non-commercial summary statistics flagged (Jansen, Wightman)", nc == 3, str(nc))
    if has("gene_paper_counts"):
        top = q("""SELECT g.symbol FROM gene_paper_counts pc JOIN genes g USING(gene_id) ORDER BY n_ad_papers DESC LIMIT 5""")
        check("APP, APOE or MAPT among the most-published genes", any(r[0] in ("APP", "APOE", "MAPT") for r in top), str(top))
    bad = q("SELECT COUNT(*) FROM sources WHERE redistribution NOT IN ('open','share-alike','link-only')")[0][0]
    check("every source has a redistribution class", bad == 0, str(bad))

    from alzh.history import audit_licences
    errors = audit_licences(db)
    check("redistributed evidence passes row-level licence audit", not errors, str(errors))
    tables = {r[0] for r in q("SELECT name FROM sqlite_master WHERE type='table'")}
    controls = [
        ("brain_eqtl", "both brain eQTL releases cover seven cell classes", """SELECT count(*)=2 AND min(n)=7 FROM
            (SELECT source_id,count(DISTINCT cell_type) n FROM brain_eqtl GROUP BY source_id)"""),
        ("csf_assays", "TREM2 CSF assay has a source accession", "SELECT EXISTS(SELECT 1 FROM csf_assays WHERE study_id='GCST90426419')"),
        ("molecular_directions", "BIN1 microglial risk direction retains a matched allele", """SELECT EXISTS(SELECT 1 FROM molecular_directions
            WHERE cell_type='microglia' AND rsid='rs6733839' AND expression_direction IN ('lower','higher'))"""),
        ("gene_constraint", "measured APP constraint includes its transcript", """SELECT EXISTS(SELECT 1 FROM gene_constraint
            WHERE symbol='APP' AND transcript IS NOT NULL AND lof_expected>0 AND loeuf>0)"""),
        ("regulatory_overlaps", "every ENCODE SNV uses GRCh38 BED interval bounds", """SELECT count(*)>0 AND
            sum(pos<=element_start OR pos>element_end)=0 FROM regulatory_overlaps"""),
        ("trial_result_measures", "both simufilam primary endpoints are retained", """SELECT count(*)=2 FROM
            trial_result_measures WHERE trial_id='NCT04994483' AND measure_type='PRIMARY'"""),
        ("nih_awards", "NIH gene-title matches resolve to a project", """SELECT count(*)>0 AND count(a.appl_id)=count(*)
            FROM nih_gene_mentions m LEFT JOIN nih_awards a USING(appl_id)"""),
        ("regional_colocalisation", "all five regional hypotheses sum to one", """SELECT count(*)>0 AND
            min(n_shared)>0 AND max(abs(h0+h1+h2+h3+h4-1))<1e-9 FROM regional_colocalisation"""),
        ("paper_table_rows", "table cells retain their source table and column structure", """SELECT count(*)>0 AND
            count(t.table_id)=count(*) AND min(json_valid(r.cells_json))=1 FROM paper_table_rows r LEFT JOIN paper_tables t USING(table_id)"""),
        ("atlas_study_coverage", "study discovery records retain the strength of their archive links", """SELECT count(*)>0 AND
            count(*)=sum(match_basis IN ('explicit_collection','shared_publication','no_identifier_match','unresolved_study'))
            FROM atlas_study_coverage"""),
    ]
    for table, caption, query in controls:
        if table in tables:
            check(caption, q(query)[0][0])
    width = max(len(c[0]) for c in checks)
    for name, ok, detail in checks:
        print(f"{'PASS' if ok else 'FAIL'}  {name.ljust(width)}  {detail if not ok else ''}")
    failed = sum(1 for c in checks if not c[1])
    print(f"\n{len(checks) - failed}/{len(checks)} controls passed")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
