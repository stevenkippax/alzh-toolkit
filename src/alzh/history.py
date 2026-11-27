"""Conservative dates for complete evidence rows and a searchable index of public events.

A paper may predate both a database's annotation of the paper and the contemporary
citation count. Keep the historical event separate from the observation of a whole row.
"""
from __future__ import annotations

import calendar
import datetime as dt
import re
import sqlite3

PREPRINT_DATE = "2025-10-23"
PREPRINT_URL = "https://www.medrxiv.org/content/10.1101/2025.10.20.25338060v1"

# These tables combine other audited input tables in build.derive.
DERIVED = {"loci", "locus_cs", "locus_genes", "gene_summary"}
METADATA = {"build_info", "sources", "fetches"}
INDEX_SOURCE = "alzh_resource_index"
INDEX_CHECKED = "2026-11-27"

# Whole rows copied unchanged from these legacy parts. Other rows include fields
# calculated or overwritten by the current build and take its observation date.
PART_ROWS = {
    "cells": {"cell_expression", "cell_types", "cell_de", "sc_datasets"},
    "literature": {"papers", "gene_papers", "gene_paper_counts"},
    "opentargets": {"genes", "gene_disease", "variants", "cs_variants", "l2g", "coloc"},
    "proteins": {"proteins"},
    "trials": {"trials", "trial_interventions", "drug_indications", "drug_targets"},
    "gwas_catalog": {"gc_studies"},
}


# Curator-written discovery notes. None of these records contains measurements.
CNCR = "https://cncr.nl/research/summary_statistics/"
RESOURCES = [
    ("pgc-alz-2026", "PGC-ALZ 2026 genome-wide association results", "AD risk variants",
     "Non-commercial research", "CC BY-NC-SA 4.0 with contributor conditions for use and attribution.",
     "https://doi.org/10.5281/zenodo.23556486", CNCR),
    ("wightman-2021", "Wightman et al. genome-wide association results", "AD risk variants",
     "Non-commercial research", "The authors list CC BY-NC-SA 4.0 and additional conditions on participant protection.",
     "https://www.ebi.ac.uk/gwas/studies/GCST013197", CNCR),
    ("jansen-2019", "Jansen et al. genome-wide association results", "AD risk variants",
     "Non-commercial research", "The authors list CC BY-NC-SA 4.0 and additional conditions on participant protection.",
     "https://www.ebi.ac.uk/gwas/studies/GCST007320", CNCR),
    ("sea-ad", "Seattle Alzheimer's Disease Brain Cell Atlas", "Human brain cells and disease stage",
     "Research under provider terms", "The Allen terms allow research use with attribution. Check each partner's terms for the selected file.",
     "https://brain-map.org/consortia/sea-ad/our-data", "https://alleninstitute.org/legal/terms-of-use"),
    ("fungen-xqtl", "ADSP FunGen xQTL Atlas", "Brain expression, splicing and protein QTLs",
     "Public download", "The complete NG00184 summary release is openly accessible with study-specific acknowledgements. A redistribution licence is unconfirmed.",
     "https://xqtl.niagads.org/", "https://dss.niagads.org/datasets/ng00184/"),
    ("ad-knowledge-portal", "AD Knowledge Portal", "AMP-AD studies, molecular profiles and target nominations",
     "Registration and study-specific access", "Browse the public catalogue. Individual-level records require an approved data-use certificate.",
     "https://adknowledgeportal.synapse.org/", "https://help.adknowledgeportal.org/apd/access-data"),
]


def iso_date(value: str) -> str:
    """Accept only complete, valid ISO calendar dates (Python also accepts week dates)."""
    if not isinstance(value, str):
        raise ValueError("an ISO date in YYYY-MM-DD format is required")
    try:
        canonical = dt.date.fromisoformat(value).isoformat()
    except ValueError as exc:
        raise ValueError("an ISO date in YYYY-MM-DD format is required") from exc
    if canonical != value:
        raise ValueError("an ISO date in YYYY-MM-DD format is required")
    return canonical


def publication_bound(value: str | None, precision: str | None = None) -> tuple[str, str] | None:
    """Latest plausible publication day, including legacy first-of-period placeholders."""
    if not isinstance(value, str):
        return None
    if re.fullmatch(r"[0-9]{4}", value):
        value, precision = value + "-01-01", "year"
    elif re.fullmatch(r"[0-9]{4}-[0-9]{2}", value):
        value, precision = value + "-01", "month"
    try:
        day = dt.date.fromisoformat(iso_date(value))
    except ValueError:
        return None
    # Europe PMC firstPublicationDate and PubMed sortpubdate can turn a
    # year-only or month-only citation into Jan 1 or the first of the month.
    if precision is None:
        if day.month == 1 and day.day == 1:
            precision = "year"
        elif day.day == 1:
            precision = "month"
        else:
            precision = "day"
    if precision == "year":
        return day.replace(month=12, day=31).isoformat(), "publication_year_upper_bound"
    if precision == "month":
        last = calendar.monthrange(day.year, day.month)[1]
        return day.replace(day=last).isoformat(), "publication_month_upper_bound"
    if precision == "day":
        return value, "source_publication_date"
    return None


def _ident(name: str) -> str:
    return '"' + name.replace('"', '""') + '"'


def _tables(db: sqlite3.Connection) -> dict[str, set[str]]:
    # table_list distinguishes virtual/shadow tables without relying on their names.
    names = [r[1] for r in db.execute("PRAGMA main.table_list")
             if r[2] == "table" and not r[1].startswith("sqlite_")]
    return {t: {col[1] for col in db.execute(f"PRAGMA main.table_xinfo({_ident(t)})")} for t in names}


def audit_licences(db: sqlite3.Connection) -> list[str]:
    """Fail closed on unregistered sources, missing provenance and link-only value rows."""
    classes = dict(db.execute("SELECT source_id,redistribution FROM sources"))
    errors = [f"{src}: unknown redistribution class {cl!r}" for src, cl in classes.items()
              if not src or cl not in {"open", "share-alike", "link-only"}]
    for table, columns in _tables(db).items():
        if table in METADATA:
            continue
        if "source_id" not in columns:
            errors.append(f"{table}: missing source_id")
            continue
        # Group once per table. Provenance/method links for restricted evidence belong
        # in sources and fetches; these tables expose values to downstream consumers.
        for src, in db.execute(f"SELECT DISTINCT source_id FROM {_ident(table)}"):
            if table in DERIVED and src == "derived":
                continue
            if classes.get(src) not in {"open", "share-alike"}:
                errors.append(f"{table}: values attributed to {src!r} ({classes.get(src, 'unregistered')})")
    return errors


def _index_resources(db: sqlite3.Connection) -> None:
    db.execute("""INSERT INTO sources (source_id,part,name,url,licence,redistribution,version,retrieved_at,notes)
        VALUES (?, 'history', 'alzh-toolkit research resource index',
        'https://github.com/stevenkippax/alzh-toolkit', 'Apache-2.0 (original metadata and references)',
        'open', ?, ?, 'Curator-written descriptions. Linked datasets retain their own terms.')""",
               (INDEX_SOURCE, INDEX_CHECKED, INDEX_CHECKED))
    db.execute("""CREATE TABLE research_resources(resource_id TEXT PRIMARY KEY, title TEXT, scope TEXT,
        access TEXT, terms TEXT, url TEXT, terms_url TEXT, checked_at TEXT, source_id TEXT,
        known_from TEXT, date_basis TEXT)""")
    db.executemany("INSERT INTO research_resources VALUES (?,?,?,?,?,?,?,?,?,?,?)",
                   [(*row, INDEX_CHECKED, INDEX_SOURCE, INDEX_CHECKED, "terms_checked") for row in RESOURCES])


def _date_snapshot_rows(db: sqlite3.Connection, tables: dict[str, set[str]]) -> None:
    # Adding constant defaults does not rewrite the large expression table. Raw values
    # with a source-supplied date retain it. For legacy mixed-version rows, the first
    # reliable bound on the exact combination of fields is the date we built that row.
    day = iso_date(db.execute("SELECT value FROM build_info WHERE key='built_at'").fetchone()[0][:10])
    table_days = {}
    if "fetches" in tables:
        for part, observed in db.execute("""SELECT s.part,MAX(MAX(substr(s.retrieved_at,1,10),
            COALESCE(f.last_fetch,substr(s.retrieved_at,1,10)))) FROM sources s
            LEFT JOIN (SELECT source_id,MAX(substr(fetched_at,1,10)) AS last_fetch
                FROM fetches GROUP BY source_id) f USING(source_id) GROUP BY s.part"""):
            if observed:
                confirmed = iso_date(observed)
                for t in PART_ROWS.get(part, ()):
                    table_days[t] = confirmed
    for table, cols in tables.items():
        if table in METADATA or "source_id" not in cols:
            continue
        q = _ident(table)
        if "known_from" not in cols:
            observed = table_days.get(table, day)
            db.execute(f"ALTER TABLE {q} ADD COLUMN known_from TEXT DEFAULT '{observed}'")
            basis = "part_source_observation" if table in table_days else "build_observation"
        else:
            basis = "source_record"
        if "date_basis" not in cols and "known_from_basis" not in cols:
            db.execute(f"ALTER TABLE {q} ADD COLUMN date_basis TEXT DEFAULT '{basis}'")


def install_history(db: sqlite3.Connection) -> None:
    """Install once into the new merged database, after derived rows and build_info exist."""
    _index_resources(db)
    tables = _tables(db)
    _date_snapshot_rows(db, tables)
    db.execute("""CREATE TABLE evidence_events(kind TEXT, record_id TEXT, known_from TEXT,
        date_basis TEXT, label TEXT, url TEXT, source_id TEXT, PRIMARY KEY(kind,record_id))""")

    def add(kind, basis, query):
        # NULL and partial dates cannot make a row eligible at an exact day.
        db.execute(f"""INSERT OR IGNORE INTO evidence_events
            SELECT ?,id,day,?,label,url,source_id FROM ({query})
            WHERE length(day)=10 AND day=DATE(day,'+0 days') AND id IS NOT NULL""", (kind, basis))

    def publications(kind, table, projection):
        if table not in tables:
            return
        precision = "pub_date_precision" if "pub_date_precision" in tables[table] else "NULL"
        cursor = db.execute(f"SELECT {projection}, source_id, {precision} FROM {_ident(table)}")

        def events():
            for key, raw_day, label, url, src, prec in cursor:
                result = publication_bound(raw_day, prec)
                if key and result:
                    day, basis = result
                    yield kind, key, day, basis, label, url, src

        db.executemany("INSERT OR IGNORE INTO evidence_events VALUES (?,?,?,?,?,?,?)", events())

    publications("paper", "papers", """pmid, pub_date, title,
        CASE WHEN pmid GLOB '[0-9]*' THEN 'https://pubmed.ncbi.nlm.nih.gov/'||pmid||'/'
        ELSE 'https://europepmc.org/articles/'||pmid END""")
    # Accessions are modern navigation links for the bibliographic event.
    publications("gwas", "gc_studies", """study_id,pub_date,coalesce(first_author||' · ','')||coalesce(trait,study_id),
        'https://www.ebi.ac.uk/gwas/studies/'||study_id""")
    publications("gwas", "gwas_studies", """study_id,pub_date,coalesce(first_author||' · ','')||coalesce(trait,study_id),
        CASE WHEN pmid IS NOT NULL THEN 'https://pubmed.ncbi.nlm.nih.gov/'||pmid||'/'
        ELSE 'https://platform.opentargets.org/study/'||study_id END""")
    if "last_update" in tables.get("trials", set()):
        add("trial_update", "last_registry_update_posted", """SELECT trial_id id, last_update day,
            title label, url, source_id FROM trials""")
    if "first_posted" in tables.get("trial_result_records", set()):
        add("trial_results", "results_first_posted", """SELECT trial_id id, first_posted day,
            trial_id||' · first results posted' label, url, source_id FROM trial_result_records""")
    if "release_date" in tables.get("encode_experiments", set()):
        add("encode", "experiment_release_date", """SELECT accession id, release_date day,
            accession||' · '||assay||' · '||region label,
            'https://www.encodeproject.org/experiments/'||accession||'/' url, source_id FROM encode_experiments""")
    for table in ("brain_eqtl", "exome_burden"):
        if table in tables:
            add("molecular_release", "versioned_data_deposit", f"""SELECT d.source_id id, max(d.known_from) day,
                s.name label, s.url, d.source_id FROM {table} d JOIN sources s USING(source_id) GROUP BY d.source_id""")
    if "published_at" in tables.get("sc_datasets", set()):
        add("cell_dataset", "dataset_publication_date", """SELECT dataset_id id, substr(published_at,1,10) day,
            dataset_id||' · dataset published' label, url, source_id FROM sc_datasets""")
    db.execute("INSERT INTO evidence_events VALUES (?,?,?,?,?,?,?)",
               ("preprint", "10.1101/2025.10.20.25338060", PREPRINT_DATE, "preprint_v1_posted",
                "EADB consensus GWAS · first public preprint", PREPRINT_URL, INDEX_SOURCE))
    db.execute("CREATE INDEX ix_events_date ON evidence_events(known_from,kind,record_id)")
    db.execute("CREATE INDEX ix_events_kind ON evidence_events(kind,known_from,record_id)")


def as_of_rows(db: sqlite3.Connection, cutoff: str, table: str, *, key: str | None = None,
               value: str | None = None, limit: int = 100, offset: int = 0) -> dict:
    """Return complete, version-dated rows of a named evidence table at a cutoff."""
    cutoff = iso_date(cutoff)
    if not 1 <= limit <= 1000 or offset < 0:
        raise ValueError("limit must be 1–1000 and offset must be non-negative")
    tables = _tables(db)
    if table in METADATA or not {"known_from", "source_id"} <= tables.get(table, set()):
        raise ValueError("a dated evidence table is required")
    if (key is None) != (value is None) or (key is not None and key not in tables[table]):
        raise ValueError("supply both an existing column name and an exact match value")
    q = _ident(table)
    where = f" FROM {q} WHERE known_from<=? AND length(known_from)=10 AND known_from=date(known_from,'+0 days')"
    args = [cutoff]
    if key:
        where += f" AND {_ident(key)}=?"
        args.append(value)
    total = db.execute("SELECT count(*)" + where, args).fetchone()[0]
    pk = sorted((r[5], _ident(r[1])) for r in db.execute(f"PRAGMA table_info({q})") if r[5])
    order = ",".join(col for _, col in pk) or "rowid"
    cursor = db.execute("SELECT *" + where + f" ORDER BY {order} LIMIT ? OFFSET ?", [*args, limit, offset])
    cols = [col[0] for col in cursor.description]
    return {"as_of": cutoff, "table": table, "total": total, "limit": limit, "offset": offset,
            "rows": [dict(zip(cols, row)) for row in cursor]}


def as_of(db: sqlite3.Connection, cutoff: str, *, kind: str | None = None, query: str | None = None,
          limit: int = 100, offset: int = 0) -> dict:
    """Search sourced events known by the end of an inclusive calendar day."""
    cutoff = iso_date(cutoff)
    if not 1 <= limit <= 1000 or offset < 0:
        raise ValueError("limit must be 1–1000 and offset must be non-negative")
    clauses, args = ["known_from<=?"], [cutoff]
    if kind:
        clauses.append("kind=?")
        args.append(kind)
    if query and query.strip():
        clauses.append("(instr(lower(label),lower(?))>0 OR instr(lower(record_id),lower(?))>0)")
        args.extend([query.strip()] * 2)
    where = " FROM evidence_events WHERE " + " AND ".join(clauses)
    total = db.execute("SELECT count(*)" + where, args).fetchone()[0]
    cursor = db.execute("SELECT *" + where + " ORDER BY known_from DESC,kind,record_id LIMIT ? OFFSET ?",
                        [*args, limit, offset])
    keys = [c[0] for c in cursor.description]
    return {"as_of": cutoff, "total": total, "offset": offset, "limit": limit,
            "events": [dict(zip(keys, row)) for row in cursor]}
