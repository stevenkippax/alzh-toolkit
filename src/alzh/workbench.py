"""Export a stand-alone, downloadable research workbench from the same SQLite snapshot as the map."""

import argparse
import csv
import hashlib
import json
import shutil
import tempfile
from collections import defaultdict
from contextlib import closing
from pathlib import Path

from alzh import research
from alzh.common import ROOT

WEB = Path(__file__).with_name("web")


def export(db, out, map_base="https://map.alzh.ai/"):
    out = Path(out)
    data = out / "data"
    data.mkdir(parents=True, exist_ok=True)
    files = {}

    def write(name, obj):
        raw = json.dumps(
            obj, ensure_ascii=False, separators=(",", ":"), allow_nan=False
        ).encode()
        path = data / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(raw)
        files[name] = {"bytes": len(raw), "sha256": hashlib.sha256(raw).hexdigest()}

    def table(name, order):
        return (
            research.rows(db, f'SELECT * FROM "{name}" ORDER BY {order}')
            if research.has(db, name)
            else []
        )

    info = dict(db.execute("SELECT key,value FROM build_info"))
    catalogue = research.targets(db)
    loci = research.opportunities(db)
    write("targets.json", catalogue)
    awards = table("nih_awards", "appl_id")
    mentions = table("nih_gene_mentions", "gene_id,appl_id")
    refs = defaultdict(list)
    for r in mentions:
        refs[r["gene_id"]].append(r["appl_id"])
    for l in loci:
        l["nih_title_matches"] = len(refs[l["gene_id"]]) if awards else None
    write("funding.json", {"awards": awards, "gene_mentions": mentions})
    write("loci.json", loci)
    write("sources.json", table("sources", "source_id"))
    write("resources.json", table("research_resources", "title"))
    write(
        "atlas.json",
        {
            "collections": table("atlas_collections", "collection_id"),
            "coverage": table("atlas_study_coverage", "study_id"),
        },
    )
    papers = table("paper_tables", "table_id")
    paper_rows = defaultdict(list)
    for row in table("paper_table_rows", "table_id,row_index"):
        row["cells"] = json.loads(row.pop("cells_json"))
        row["inherited"] = json.loads(row.pop("inherited_json", "[]"))
        paper_rows[row["table_id"]].append(row)
    write("paper-tables.json", {"tables": papers, "rows": paper_rows})

    experiments = table("encode_experiments", "region,assay,accession")
    overlaps = table("regulatory_overlaps", "score DESC, variant_id, gene_id")
    write("experiments.json", experiments)
    write("enhancers.json", overlaps)
    events = table("evidence_events", "known_from DESC,kind,record_id")
    write("history.json", events)
    trials = table("trial_result_records", "first_posted DESC,trial_id")
    write("trials.json", trials)
    for trial in trials:
        trial_id = trial["trial_id"]
        write(f"trial/{trial_id}.json", research.result_record(db, trial_id))
    from alzh.benchmark import replication_benchmark

    benchmark = (
        replication_benchmark(db)
        if db.execute(
            "SELECT 1 FROM gwas_studies WHERE study_id='GCST90704646'"
        ).fetchone()
        else None
    )
    write("benchmark.json", benchmark)
    mpra_report = Path(__file__).with_name("data") / "benchmarks" / "microglia-mpra.json"
    write("microglia-mpra.json", json.loads(mpra_report.read_text()))
    write("regional-coloc.json", table("regional_colocalisation", "analysis_id,p12"))
    write("safety-labels.json", table("drug_label_safety", "drug_id"))
    assays = table("csf_assays", "study_id")
    write("assays.json", assays)
    groups = defaultdict(dict)

    def append(gene, name, row):
        if gene:
            groups[gene[-2:]].setdefault(gene, {}).setdefault(name, []).append(row)

    if research.has(db, "csf_assay_targets"):
        for row in research.rows(
            db,
            "SELECT a.*,m.gene_id,m.uniprot_id FROM csf_assay_targets m JOIN csf_assays a USING(study_id) ORDER BY m.gene_id,a.study_id",
        ):
            append(row["gene_id"], "csf_assays", row)
    symbols = dict(db.execute("SELECT symbol,gene_id FROM genes"))
    for name in ["csf_protein_qtl", "risk_window_stats"]:
        if research.has(db, name):
            for row in research.rows(
                db, f"SELECT * FROM {name} ORDER BY gene_symbol,pos,study_id"
            ):
                append(symbols.get(row["gene_symbol"]), name, row)
    if research.has(db, "drug_label_safety"):
        for row in research.rows(
            db,
            "SELECT DISTINCT s.*,dt.gene_id FROM drug_label_safety s JOIN drug_targets dt USING(drug_id) ORDER BY s.brand,s.set_id",
        ):
            append(row["gene_id"], "drug_label_safety", row)
    for name in [
        "exome_burden",
        "brain_eqtl",
        "gene_constraint",
        "molecular_directions",
    ]:
        if not research.has(db, name):
            continue
        for row in research.rows(
            db, f"SELECT * FROM {name} ORDER BY gene_id,source_id"
        ):
            gid = row["gene_id"]
            append(gid, name, row)
    molecular_names = {
        r["gene_id"]: {
            "gene_id": r["gene_id"],
            "symbol": r["symbol"],
            "name": r["name"],
        }
        for r in catalogue
    }
    for name in ("gene_constraint", "exome_burden"):
        if research.has(db, name):
            for gid, sym in db.execute(f"SELECT DISTINCT gene_id,symbol FROM {name}"):
                molecular_names.setdefault(
                    gid, {"gene_id": gid, "symbol": sym, "name": gid}
                )
    for grp in groups.values():
        for gid in grp:
            molecular_names.setdefault(
                gid, {"gene_id": gid, "symbol": gid, "name": gid}
            )
    write("molecular-index.json", list(molecular_names.values()))
    for suffix, genes in groups.items():
        write(f"molecular/{suffix}.json", genes)
    with (data / "loci.tsv").open("w", encoding="utf8", newline="") as f:
        if loci:
            writer = csv.DictWriter(f, fieldnames=loci[0], delimiter="\t")
            writer.writeheader()
            writer.writerows(loci)
    raw = (data / "loci.tsv").read_bytes()
    files["loci.tsv"] = {"bytes": len(raw), "sha256": hashlib.sha256(raw).hexdigest()}
    # Examples are package data so an installed wheel and the checkout generate the same pages.
    slate_path = Path(__file__).with_name("data") / "forecasts" / "2026-11-27.json"
    write(
        "forecast.json",
        json.loads(slate_path.read_text()) if slate_path.exists() else None,
    )
    if research.has(db, "trial_result_analyses"):
        from alzh.forecast import endpoint_benchmark

        write("trial-backtest.json", endpoint_benchmark(db, "2020-12-31"))
    else:
        write("trial-backtest.json", None)
    from alzh import case_pages

    case_pages.render(out, write, files)
    manifest = {
        "schema_version": 1,
        "built_at": info.get("built_at"),
        "map_base": map_base,
        "counts": {
            "targets": len(catalogue),
            "loci": len(loci),
            "registry_results": len(trials),
            "experiments": len(experiments),
            "overlaps": len(overlaps),
            "dated_events": len(events),
            "csf_assays": len(assays),
            "nih_awards": len(awards),
        },
        "files": files,
    }
    (data / "manifest.json").write_text(json.dumps(manifest, indent=2))
    for asset in WEB.iterdir():
        if asset.is_file():
            shutil.copy(asset, out / asset.name)
    index = out / "index.html"
    index.write_text(index.read_text().replace("<!-- research questions -->", case_pages.overview()))
    return manifest


def main(argv=None):
    ap = argparse.ArgumentParser(prog="alzh workbench", description=__doc__)
    ap.add_argument("--db", type=Path, default=ROOT / "build/alzmap.sqlite")
    ap.add_argument("--out", type=Path, default=ROOT / "build/workbench")
    a = ap.parse_args(argv)
    dest = a.out.resolve()
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and (
        not dest.is_dir()
        or (any(dest.iterdir()) and not (dest / "data/manifest.json").is_file())
    ):
        ap.error(f"Choose an empty directory or an existing workbench: {dest}")
    with tempfile.TemporaryDirectory(dir=dest.parent, prefix=".alzh-workbench-") as tmp:
        staging = Path(tmp)
        fresh = staging / "site"
        with closing(research.read_db(a.db)) as db:
            manifest = export(db, fresh)
        previous = staging / "previous"
        if dest.exists():
            dest.rename(previous)
        try:
            fresh.rename(dest)
        except OSError:
            if previous.exists():
                previous.rename(dest)
            raise
    print(json.dumps(manifest["counts"]))
    return 0
