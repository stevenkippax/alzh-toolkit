"""UniProtKB/Swiss-Prot (CC BY 4.0): every reviewed human protein entry, with its recommended name,
length, function and subcellular location text (evidence codes removed) and its PDB structure
cross-references (wwPDB, CC0).

    alzh fetch proteins             # all reviewed human entries (~20,400), one streamed TSV
    alzh fetch proteins --limit 50  # entries for the first 50 universe genes, quick test

Columns beyond SCHEMA.md: entry_name (UniProt mnemonic, e.g. APOE_HUMAN), protein_name_full (the
complete UniProt names string: recommended name, alternative names, cleaved chains), subcellular_text
(the cleaned location comment, including isoform labels and notes), gene_id (Ensembl ID of the
universe gene with the same approved symbol; NULL if the protein's gene is not in scope).

Text cleaning: "{ECO:...}" evidence blocks are removed; "FUNCTION:" / "SUBCELLULAR LOCATION:" labels
are dropped; PubMed citations such as "(PubMed:14754908)" and qualifiers such as "(By similarity)"
are kept. subcellular is the list of distinct locations (the part before ";" topology terms, with
isoform labels and notes removed), e.g. ["Cell membrane", "Secreted"].

Licences are re-checked each run: UniProt's licence page must still name CC BY 4.0 and wwPDB's usage
policy must still name CC0 (PDB IDs here are UniProt cross-references, so rows carry source_id
"uniprot"; "pdb" is registered for attribution).
"""
from __future__ import annotations

import argparse
import csv
import io
import re

from alzh.common import Part, gene_universe

STREAM = "https://rest.uniprot.org/uniprotkb/stream"
FIELDS = "accession,id,gene_primary,protein_name,length,cc_function,cc_subcellular_location,xref_pdb,reviewed"
QUERY = "organism_id:9606 AND reviewed:true"
RELDATE = "https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/complete/reldate.txt"
UNIPROT_LICENCE = "https://rest.uniprot.org/help/license"
PDB_LICENCE = "https://www.wwpdb.org/about/usage-policies"
SRC, SRC_PDB = "uniprot", "pdb"

ECO = re.compile(r"\s*\{ECO:[^{}]*\}")
SPACES = re.compile(r"\s+")


def strip_eco(text: str) -> str:
    t = ECO.sub("", text or "")
    t = SPACES.sub(" ", t)
    t = re.sub(r"\s+([.;,])", r"\1", t)
    t = re.sub(r"\.(\s*\.)+", ".", t)
    return t.strip()


def blocks(text: str, label: str) -> list[str]:
    """Split a UniProt comment column into its blocks, dropping the 'LABEL:' prefixes."""
    parts = re.split(rf"(?:^|;\s*){re.escape(label)}:\s*", text or "")
    return [b.strip().rstrip(";").strip() for b in parts if b.strip().rstrip(";").strip()]


def function_text(raw: str) -> str | None:
    t = " ".join(strip_eco(b) for b in blocks(raw, "FUNCTION"))
    return t or None


def subcellular(raw: str) -> tuple[list[str], str | None]:
    locs: list[str] = []
    texts: list[str] = []
    for b in blocks(raw, "SUBCELLULAR LOCATION"):
        b = strip_eco(b)
        texts.append(b)
        loc_part = b.split("Note=", 1)[0]
        loc_part = re.sub(r"^\[[^\]]+\]:\s*", "", loc_part.strip())
        for entry in re.split(r"\.\s+|\.$", loc_part):
            name = entry.split(";", 1)[0].strip().rstrip(".").strip()
            if name and name not in locs:
                locs.append(name)
    return locs, (" ".join(texts) or None)


def recommended_name(full: str) -> str:
    """'Apolipoprotein E (Apo-E) [Cleaved into: ...]' -> 'Apolipoprotein E'."""
    m = re.match(r"(.+?)(?: \(| \[|$)", full or "")
    return (m.group(1) if m else full or "").strip()


def release(p: Part) -> str:
    txt = p.get(SRC, RELDATE, as_json=False).decode("utf-8", "replace")
    m = re.search(r"Swiss-Prot Release (\S+) of (\S+)", txt)
    return f"{m.group(1)} ({m.group(2)})" if m else "unknown"


def check_licence(p: Part, src: str, url: str, needle: str, **kw) -> str:
    try:
        body = p.get(src, url, as_json=False, **kw).decode("utf-8", "replace")
    except RuntimeError as e:
        print(f"[proteins] warning: could not re-verify licence at {url}: {str(e)[:120]}")
        return f"Licence NOT re-verified this run ({url} unreachable)."
    if needle not in body:
        raise ValueError(f"'{needle}' no longer found at {url}; re-verify the licence before publishing")
    return f"Licence re-verified this run at {url}."


def run(limit: int | None = None) -> None:
    p = Part("proteins")
    p.source(SRC, name="UniProtKB/Swiss-Prot (reviewed human entries)", url="https://www.uniprot.org",
             licence="CC BY 4.0", redistribution="open", version="pending")
    p.source(SRC_PDB, name="Protein Data Bank (wwPDB) identifiers, via UniProt cross-references",
             url="https://www.wwpdb.org", licence="CC0 1.0", redistribution="open", version="",
             notes="Only PDB entry IDs are stored (proteins.pdb_ids), taken from UniProt's PDB cross-references.")
    note_u = check_licence(p, SRC, UNIPROT_LICENCE, "CC BY 4.0", headers={"Accept": "application/json"})
    note_p = check_licence(p, SRC_PDB, PDB_LICENCE, "CC0")
    version = release(p)

    uni = gene_universe()
    by_symbol = {}
    for g in uni:
        if g.get("symbol"):
            by_symbol.setdefault(g["symbol"], g["gene_id"])
    query = QUERY
    if limit:
        syms = [g["symbol"] for g in uni if g.get("symbol")][:limit]
        query += " AND (" + " OR ".join(f"gene_exact:{s}" for s in syms) + ")"
    body = p.get(SRC, STREAM, params={"query": query, "format": "tsv", "fields": FIELDS},
                 as_json=False, timeout=900)
    reader = csv.reader(io.StringIO(body.decode("utf-8")), delimiter="\t", quoting=csv.QUOTE_NONE)
    header = next(reader)
    col = {h: i for i, h in enumerate(header)}
    need = ["Entry", "Entry Name", "Gene Names (primary)", "Protein names", "Length", "Function [CC]",
            "Subcellular location [CC]", "PDB", "Reviewed"]
    if any(n not in col for n in need):
        raise RuntimeError(f"UniProt TSV header changed: {header}")

    p.exec("""
    CREATE TABLE proteins (uniprot_id TEXT PRIMARY KEY, gene_symbol TEXT, protein_name TEXT, length INTEGER,
      function_text TEXT, subcellular TEXT, pdb_ids TEXT, n_pdb INTEGER, reviewed INTEGER,
      entry_name TEXT, protein_name_full TEXT, subcellular_text TEXT, gene_id TEXT, source_id TEXT)
    """)
    rows = []
    for r in reader:
        if not r or len(r) < len(header):
            continue
        v = {n: r[col[n]].strip() for n in need}
        pdb = [x for x in v["PDB"].split(";") if x.strip()]
        locs, loc_text = subcellular(v["Subcellular location [CC]"])
        sym = v["Gene Names (primary)"] or None
        full = v["Protein names"]
        rows.append({
            "uniprot_id": v["Entry"], "gene_symbol": sym, "protein_name": recommended_name(full),
            "length": int(v["Length"]) if v["Length"].isdigit() else None,
            "function_text": function_text(v["Function [CC]"]), "subcellular": locs, "pdb_ids": pdb,
            "n_pdb": len(pdb), "reviewed": v["Reviewed"] == "reviewed", "entry_name": v["Entry Name"],
            "protein_name_full": full or None, "subcellular_text": loc_text,
            "gene_id": by_symbol.get(sym) if sym else None, "source_id": SRC})
    p.insert("proteins", rows)
    n_in = sum(1 for x in rows if x["gene_id"])
    print(f"[proteins] UniProtKB/Swiss-Prot {version}: {len(rows)} reviewed human entries, "
          f"{sum(1 for x in rows if x['n_pdb'])} with PDB structures, {n_in} matched to universe genes")
    p.exec("UPDATE _sources SET version=?, notes=? WHERE source_id=?", (
        version, f"Query: {query}; fields: {FIELDS}. Evidence codes {{ECO:...}} removed. {note_u}", SRC))
    p.exec("UPDATE _sources SET version=?, notes=notes || ' ' || ? WHERE source_id=?",
           (f"as cross-referenced in UniProt {version}", note_p, SRC_PDB))
    p.close()


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--limit", type=int, help="only entries for the first N universe genes (by Open Targets score)")
    run(limit=ap.parse_args(argv).limit)


if __name__ == "__main__":
    main()
