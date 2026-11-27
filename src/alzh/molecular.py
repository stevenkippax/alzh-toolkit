"""Gene-centred molecular evidence and indexed regional summary statistics."""

from __future__ import annotations

import argparse
import json
import math
import re
import sqlite3
from contextlib import closing
from pathlib import Path

import requests

from alzh.common import ROOT
from alzh.gwas_range import fetch_window


def records(db, sql, params=()):
    cursor = db.execute(sql, params)
    names = [col[0] for col in cursor.description]
    return [dict(zip(names, row)) for row in cursor]


def has_table(db, name):
    return bool(
        db.execute(
            "SELECT 1 FROM sqlite_master WHERE type='table' AND name=?", (name,)
        ).fetchone()
    )


def columns(db, table):
    return {row[1] for row in db.execute(f'PRAGMA table_info("{table}")')}


def derive_assay_targets(db):
    db.execute("""CREATE TABLE IF NOT EXISTS csf_assay_targets (
        study_id TEXT, gene_id TEXT, gene_symbol TEXT, uniprot_id TEXT, matched_protein_name TEXT,
        source_id TEXT, assay_source_id TEXT, known_from TEXT, PRIMARY KEY(study_id,gene_id,uniprot_id))""")
    db.execute(
        "CREATE INDEX IF NOT EXISTS ix_csf_targets_gene ON csf_assay_targets(gene_id)"
    )
    if "gene_id" not in columns(db, "proteins") or not has_table(db, "csf_assays"):
        return
    db.execute("DELETE FROM csf_assay_targets")
    db.execute("""WITH named AS (
        SELECT *, CASE WHEN trait LIKE '% (analyte %) levels'
                    THEN substr(trait,1,instr(lower(trait),' (analyte ')-1)
                    ELSE substr(trait,1,length(trait)-7) END AS protein
        FROM csf_assays WHERE trait LIKE '% levels'
    ), matched AS (
        SELECT n.study_id,p.gene_id,p.gene_symbol,p.uniprot_id,p.protein_name,
               p.source_id,n.source_id AS assay_source_id,
               max(n.known_from,substr(s.retrieved_at,1,10)) AS known_from
        FROM named n JOIN proteins p ON p.protein_name=n.protein COLLATE NOCASE
        JOIN sources s ON p.source_id=s.source_id
        WHERE p.gene_id IS NOT NULL AND p.reviewed=1
    )
    INSERT INTO csf_assay_targets(study_id,gene_id,gene_symbol,uniprot_id,matched_protein_name,source_id,assay_source_id,known_from) SELECT * FROM matched
      WHERE study_id IN (SELECT study_id FROM matched GROUP BY study_id HAVING COUNT(DISTINCT gene_id)=1)""")


def derive_molecular(db):
    """Materialise allele-aligned AD associations with molecular evidence from both sources."""
    db.execute("""CREATE TABLE IF NOT EXISTS molecular_directions (
        gene_id TEXT, cell_type TEXT, rsid TEXT, chrom TEXT, pos INTEGER, study_id TEXT,
        category TEXT, trait TEXT, ad_risk_allele TEXT, ad_effect_type TEXT, ad_effect REAL, ad_pvalue REAL,
        expression_beta_on_risk_allele REAL, expression_direction TEXT, qvalue REAL, source_id TEXT,
        study_source_id TEXT, known_from TEXT, assoc_id TEXT, ad_reported_effect_allele TEXT,
        ad_risk_or REAL, PRIMARY KEY(gene_id,cell_type,assoc_id))""")
    db.execute(
        "CREATE INDEX IF NOT EXISTS ix_molecular_directions_gene ON molecular_directions(gene_id)"
    )
    derive_assay_targets(db)
    if not has_table(db, "brain_eqtl"):
        return
    db.execute(
        "CREATE INDEX IF NOT EXISTS ix_brain_eqtl_position ON brain_eqtl(chrom,pos)"
    )
    db.execute("CREATE INDEX IF NOT EXISTS ix_brain_eqtl_rsid ON brain_eqtl(rsid)")
    if has_table(db, "exome_burden"):
        db.execute(
            "CREATE INDEX IF NOT EXISTS ix_burden_symbol ON exome_burden(symbol COLLATE NOCASE)"
        )
    if not {"multi_snp", "effect_type"} <= columns(db, "gc_associations"):
        return
    db.execute("DELETE FROM molecular_directions")
    db.execute("""WITH matched AS (
        SELECT e.*,a.assoc_id,a.risk_allele,a.or_beta,a.effect_type,a.pvalue AS ad_p,
            s.study_id,s.category,s.trait,s.source_id AS study_source,src.retrieved_at AS catalogued,
            CASE WHEN a.risk_allele=e.ref THEN e.alt ELSE e.ref END AS other,
            a.or_beta-1 AS risk_sign
        FROM gc_associations a JOIN gc_studies s USING(study_id)
        JOIN brain_eqtl e ON e.rsid=a.rsid AND e.chrom=a.chrom AND e.pos=a.pos
        JOIN sources src ON s.source_id=src.source_id
        WHERE s.category IN ('risk','proxy') AND a.multi_snp=0 AND a.pvalue<=5e-8
        AND a.pvalue>=0 AND e.source_id='singlebrain' AND e.qvalue<=0.05 AND e.beta IS NOT NULL
        AND e.ref IN ('A','C','G','T') AND e.alt IN ('A','C','G','T') AND e.ref<>e.alt
        AND e.ref||e.alt NOT IN ('AT','TA','CG','GC')
        AND e.effect_allele IN (e.ref,e.alt) AND a.risk_allele IN (e.ref,e.alt)
        AND a.effect_type='OR' AND a.or_beta>0
    ), aligned AS (
        SELECT *, CASE WHEN risk_sign>0 THEN risk_allele ELSE other END AS allele FROM matched
        WHERE risk_sign<>0
    ) INSERT INTO molecular_directions(gene_id,cell_type,rsid,chrom,pos,study_id,category,trait,ad_risk_allele,ad_effect_type,ad_effect,ad_pvalue,expression_beta_on_risk_allele,expression_direction,qvalue,source_id,study_source_id,known_from,assoc_id,ad_reported_effect_allele,ad_risk_or) SELECT gene_id,cell_type,rsid,chrom,pos,study_id,category,
        trait,allele,effect_type,or_beta,ad_p,CASE WHEN allele=effect_allele THEN beta ELSE -beta END,
        CASE WHEN beta=0 THEN 'unchanged' WHEN (allele=effect_allele)=(beta>0) THEN 'higher' ELSE 'lower' END,
        qvalue,source_id,study_source,MAX(known_from,substr(catalogued,1,10)),assoc_id,risk_allele,CASE WHEN risk_sign>0 THEN or_beta ELSE 1.0/or_beta END FROM aligned""")
    date_bases = {
        "exome_burden": "versioned_deposit_upper_bound",
        "brain_eqtl": "versioned_deposit_upper_bound",
        "csf_assays": "catalogue_metadata_observed",
        "csf_assay_targets": "latest_input_observation",
        "molecular_directions": "latest_input_observation",
        "risk_window_stats": "harmonised_archive_observed",
        "csf_protein_qtl": "harmonised_archive_observed",
    }
    for table, basis in date_bases.items():
        existing = columns(db, table)
        if existing and "known_from_basis" not in existing:
            db.execute(
                f"ALTER TABLE {table} ADD COLUMN known_from_basis TEXT DEFAULT '{basis}'"
            )
    # ad_effect is the reported effect, so retain the allele it was fitted to even if protective.
    # gc_associations joins also retain the original interval, frequency and contributor attribution.


def allele_effect(row):
    """Return a signed beta or log odds ratio on the reported effect allele."""
    for key in ("beta", "odds_ratio"):
        try:
            value = float(row[key])
        except (ValueError, TypeError, KeyError):
            continue
        if math.isfinite(value):
            if key == "beta":
                return value, key
            if value > 0:
                return math.log(value), "log_odds_ratio"
    return None, None


def variant_key(chrom, pos, a, b):
    # Both sources must already be on GRCh38. Palindromes, indels and missing
    # alleles are deliberately excluded from cross-study direction comparisons.
    if a not in ("A", "C", "G", "T") or b not in ("A", "C", "G", "T") or a == b:
        return None
    pair = "".join(sorted((a, b)))
    if pair in ("AT", "CG"):
        return None
    return (str(chrom), int(pos), pair)


def align_locus(db, left, right=None):
    from alzh.gwas_range import parse_region

    chrom, start, end = parse_region(left["region"])
    eqtls = []
    if has_table(db, "brain_eqtl"):
        eqtls = records(
            db,
            """SELECT gene_id,cell_type,rsid,chrom,pos,ref,alt,effect_allele,beta,se,pvalue,
            qvalue,gene_pvalue,source_id FROM brain_eqtl WHERE chrom=? AND pos BETWEEN ? AND ?""",
            (chrom, start, end),
        )
    candidates = {}
    for e in eqtls:
        key = variant_key(e["chrom"], e["pos"], e["ref"], e["alt"])
        if key and e["effect_allele"] in (e["ref"], e["alt"]) and e["beta"] is not None:
            candidates.setdefault(key, []).append(dict(type="brain_eqtl", **e))
    if right:
        for r in right["rows"]:
            key = variant_key(
                r["chromosome"],
                r["base_pair_location"],
                r["effect_allele"],
                r["other_allele"],
            )
            beta, scale = allele_effect(r)
            if key and beta is not None:
                candidates.setdefault(key, []).append(
                    {
                        "type": "second_study",
                        "study_id": right["study"]["study_id"],
                        "trait": right["study"]["trait"],
                        "effect_allele": r["effect_allele"],
                        "beta": beta,
                        "scale": scale,
                        "pvalue": r.get("p_value"),
                    }
                )
    aligned = []
    for r in left["rows"]:
        a = r["effect_allele"]
        key = variant_key(
            r["chromosome"], r["base_pair_location"], a, r["other_allele"]
        )
        beta, scale = allele_effect(r)
        if not key or beta is None:
            continue
        for other in candidates.get(key, []):
            sign = 1 if other["effect_allele"] == a else -1
            aligned.append(
                {
                    "chrom": key[0],
                    "pos": key[1],
                    "index_effect_allele": a,
                    "other_allele": r["other_allele"],
                    "index_study": left["study"]["study_id"],
                    "index_beta": beta,
                    "index_scale": scale,
                    "index_pvalue": r.get("p_value"),
                    "aligned_beta": sign * other["beta"],
                    "source_measurement": other,
                }
            )
    return aligned


def gene_evidence(db, gene):
    if not has_table(db, "exome_burden"):
        raise ValueError(
            "This build needs 'alzh fetch molecular' followed by 'alzh build'"
        )
    genes = records(
        db,
        """SELECT DISTINCT gene_id,symbol FROM exome_burden WHERE symbol=? COLLATE NOCASE OR gene_id=?
                           UNION SELECT gene_id,symbol FROM genes WHERE symbol=? COLLATE NOCASE OR gene_id=?""",
        (gene, gene, gene, gene),
    )
    ids = {g["gene_id"] for g in genes}
    if (
        not ids
        and re.fullmatch(r"ENSG[0-9]{11}", gene)
        and db.execute(
            "SELECT 1 FROM brain_eqtl WHERE gene_id=? LIMIT 1", (gene,)
        ).fetchone()
    ):
        ids.add(gene)
        genes = [{"gene_id": gene, "symbol": None}]
    if len(ids) != 1:
        raise ValueError(
            f"No unique match for {gene!r}. Use an Ensembl gene ID or approved symbol."
        )
    gene_id = ids.pop()
    symbol = genes[0]["symbol"]
    burden = records(
        db, "SELECT * FROM exome_burden WHERE gene_id=? ORDER BY mask", (gene_id,)
    )
    eqtls = records(
        db,
        "SELECT * FROM brain_eqtl WHERE gene_id=? ORDER BY source_id,cell_type",
        (gene_id,),
    )
    overlaps = []
    for row in eqtls:
        if not all(row[k] for k in ("chrom", "pos", "ref", "alt")):
            continue
        variant = f"{row['chrom']}_{row['pos']}_{row['ref']}_{row['alt']}"
        hits = records(
            db,
            """SELECT v.cs_id, c.study_id, v.pip, v.source_id FROM cs_variants v
                               JOIN credible_sets c ON c.cs_id=v.cs_id WHERE v.variant_id=? ORDER BY v.pip DESC""",
            (variant,),
        )
        if hits:
            overlaps.append(
                {
                    "variant_id": variant,
                    "cell_type": row["cell_type"],
                    "qtl_source": row["source_id"],
                    "credible_sets": hits,
                }
            )
    assays = (
        records(
            db,
            """SELECT a.*,m.uniprot_id,m.matched_protein_name FROM csf_assays a
            JOIN csf_assay_targets m USING(study_id) WHERE m.gene_id=? ORDER BY a.study_id""",
            (gene_id,),
        )
        if has_table(db, "csf_assay_targets")
        else []
    )
    if has_table(db, "csf_protein_qtl"):
        sentinels = records(
            db,
            "SELECT * FROM csf_protein_qtl WHERE gene_symbol=? ORDER BY pvalue",
            (symbol,),
        )
    else:
        sentinels = []
    risk_windows = (
        records(
            db,
            "SELECT * FROM risk_window_stats WHERE gene_symbol=? ORDER BY pos",
            (symbol,),
        )
        if has_table(db, "risk_window_stats")
        else []
    )
    aligned_windows = []
    for row in risk_windows:
        same_position = [
            s for s in sentinels if (s["chrom"], s["pos"]) == (row["chrom"], row["pos"])
        ]
        left = {
            "region": f"{row['chrom']}:{row['pos']}-{row['pos']}",
            "rows": [json.loads(row["raw_record"])],
            "study": {"study_id": row["study_id"]},
        }
        right = (
            {
                "rows": [json.loads(r["raw_record"]) for r in same_position],
                "study": {
                    "study_id": same_position[0]["study_id"],
                    "trait": same_position[0]["trait"],
                },
            }
            if same_position
            else None
        )
        aligned_windows.extend(
            a
            for a in align_locus(db, left, right)
            if a["source_measurement"].get("gene_id", gene_id) == gene_id
        )
    source_ids = {
        r["source_id"]
        for rows in (burden, eqtls, assays, sentinels, risk_windows)
        for r in rows
    }
    if overlaps:
        source_ids.add("opentargets")
    if assays:
        source_ids.add("uniprot")
    if (
        has_table(db, "molecular_directions")
        and db.execute(
            "SELECT 1 FROM molecular_directions WHERE gene_id=? LIMIT 1", (gene_id,)
        ).fetchone()
    ):
        source_ids.add("gwas_catalog")
    sources = []
    for sid in sorted(source_ids):
        sources.extend(
            records(
                db,
                "SELECT source_id,name,url,version,licence,notes FROM sources WHERE source_id=?",
                (sid,),
            )
        )
    directions = (
        records(
            db,
            "SELECT * FROM molecular_directions WHERE gene_id=? ORDER BY ad_pvalue",
            (gene_id,),
        )
        if has_table(db, "molecular_directions")
        else []
    )
    return {
        "gene_id": gene_id,
        "symbol": symbol,
        "molecular_directions": directions,
        "exome_burden": burden,
        "brain_eqtl": eqtls,
        "csf_assays": assays,
        "csf_protein_qtl": sentinels,
        "risk_window_stats": risk_windows,
        "aligned_windows": aligned_windows,
        "credible_set_overlaps": overlaps,
        "sources": sources,
        "interpretation": {
            "burden": "Positive beta means a higher AD risk category in Holstege's ordinal model. Masks overlap.",
            "brain_eqtl": "One lead per tested gene and cell. SingleBrain provides fixed-effect beta, SE and P plus random-effects q. Fujita provides SAIGE-QTL beta, SE, P and gene-level ACAT P. Its cohort also contributes to SingleBrain.",
            "overlap": "Allele-exact GRCh38 overlap with a credible set. Evidence for a shared causal variant requires colocalisation.",
            "molecular_directions": "Same GRCh38 position and rsID; the Catalog-reported allele matches one of the two non-palindromic eQTL alleles. The Catalog row does not give a second allele. AD/proxy OR P ≤ 5e−8 and SingleBrain q ≤ 0.05. Expression refers to the AD risk-increasing allele. This joint association does not establish a drug direction.",
            "assays": "Exact match of assayed protein name to reviewed UniProt name. This is an assay lookup; target engagement requires validation.",
        },
    }


def region_evidence(db, accession, region, *, noncommercial=False):
    if not re.fullmatch(r"GCST\d{6,9}", accession):
        raise ValueError("Expected a GWAS Catalog study accession")
    studies = (
        records(
            db,
            """SELECT study_id,trait,first_author,pub_title,pmid,sumstats_url,sumstats_licence,
                       licence_note,licence_url FROM gc_studies WHERE study_id=? AND has_full_sumstats=1""",
            (accession,),
        )
        if "sumstats_licence" in columns(db, "gc_studies")
        else []
    )
    if not studies and has_table(db, "csf_assays"):
        studies = records(
            db,
            """SELECT study_id,trait,'Western et al.' first_author,'39528825' pmid,sumstats_url,
            CASE WHEN licence_url IN ('https://creativecommons.org/publicdomain/zero/1.0/',
                                      'http://creativecommons.org/publicdomain/zero/1.0/') THEN 'CC0' END sumstats_licence,
            licence_url FROM csf_assays WHERE study_id=?""",
            (accession,),
        )
    if not studies:
        raise ValueError(
            "No indexed-release candidate in the local study and CSF assay inventory"
        )
    study = studies[0]
    licence = study["sumstats_licence"] or "unspecified"
    if licence == "CC BY-NC-SA 4.0 (authors' release)":
        if not noncommercial:
            raise ValueError(
                "The authors release this study under CC BY-NC-SA 4.0. For noncommercial research pass --noncommercial."
            )
        study.update(
            licence_url="https://creativecommons.org/licenses/by-nc-sa/4.0/",
            terms_source="https://cncr.nl/research/summary_statistics/",
            use="Noncommercial research. Credit the authors and share adaptations on the same terms.",
        )
    elif licence != "CC0":
        raise ValueError(f"No regional release configured for these terms: {licence}")
    base = (study["sumstats_url"] or "").rstrip("/")
    if not re.fullmatch(
        r"https://ftp\.ebi\.ac\.uk/pub/databases/gwas/summary_statistics/GCST\d+-GCST\d+/"
        + accession,
        base,
    ):
        raise ValueError("This record has no supported Catalog archive location")
    return dict(
        study=study,
        citation=f"https://pubmed.ncbi.nlm.nih.gov/{study['pmid']}/",
        **fetch_window(base, accession, region),
    )


def command(argv, regional):
    ap = argparse.ArgumentParser(
        prog="alzh region" if regional else "alzh molecular", description=__doc__
    )
    ap.add_argument("--db", type=Path, default=ROOT / "build" / "alzmap.sqlite")
    if regional:
        ap.add_argument("accession")
        ap.add_argument("region", help="GRCh38 chromosome:start-end, 1-based inclusive")
        ap.add_argument(
            "--compare",
            metavar="GCST",
            help="align a second disease or molecular study to the first study’s effect allele",
        )
        ap.add_argument(
            "--coloc-prior-sd",
            type=float,
            nargs=2,
            metavar=("FIRST_SD", "SECOND_SD"),
            help="run regional single-causal-variant colocalisation with effect priors in each study's beta units",
        )
        ap.add_argument(
            "--shared-prior",
            type=float,
            default=1e-5,
            help="per-SNP prior for a shared causal variant when colocalising",
        )
        ap.add_argument(
            "--noncommercial",
            action="store_true",
            help="include audited CC BY-NC-SA releases for noncommercial research",
        )
    else:
        ap.add_argument("gene", help="gene symbol or stable Ensembl gene ID")
    args = ap.parse_args(argv)
    if regional and args.compare == args.accession:
        ap.error("Choose two distinct study accessions")
    if regional and args.coloc_prior_sd and not args.compare:
        ap.error("--coloc-prior-sd requires a second study with --compare")
    try:
        with closing(
            sqlite3.connect(args.db.resolve().as_uri() + "?mode=ro", uri=True)
        ) as db:
            result = (
                region_evidence(
                    db, args.accession, args.region, noncommercial=args.noncommercial
                )
                if regional
                else gene_evidence(db, args.gene)
            )
            if regional:
                second = (
                    region_evidence(
                        db, args.compare, args.region, noncommercial=args.noncommercial
                    )
                    if args.compare
                    else None
                )
                result["allele_aligned"] = align_locus(db, result, second)
                result["interpretation"] = (
                    "Exact non-palindromic allele matches on GRCh38. Shared variants and directions do not establish colocalisation, treatment direction or biomarker performance."
                )
                if second:
                    result["comparison"] = second
                    if args.coloc_prior_sd:
                        from alzh.colocalisation import coloc

                        c = coloc(
                            result,
                            second,
                            sd1=args.coloc_prior_sd[0],
                            sd2=args.coloc_prior_sd[1],
                            p12=args.shared_prior,
                        )
                        # The public CLI accepts arbitrary traits in either order.
                        for old, new in (
                            ("n_disease", "n_first"),
                            ("n_protein", "n_second"),
                            ("sd_disease", "sd_first"),
                            ("sd_protein", "sd_second"),
                        ):
                            c[new] = c.pop(old)
                        result["colocalisation"] = c
    except (ValueError, sqlite3.Error, requests.RequestException, OSError) as exc:
        ap.exit(1, f"{ap.prog}: {exc}\n")
    print(json.dumps(result, indent=2, allow_nan=False))
    return 0


def gene_main(argv=None):
    return command(argv, False)


def region_main(argv=None):
    return command(argv, True)
