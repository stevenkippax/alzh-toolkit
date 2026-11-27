"""Serve the workbench, fixed research queries and Streamable HTTP MCP from one SQLite snapshot."""

import argparse
from contextlib import closing
from pathlib import Path

import uvicorn
from starlette.concurrency import run_in_threadpool
from starlette.responses import JSONResponse
from starlette.staticfiles import StaticFiles

from alzh import research
from alzh.common import ROOT


class UnavailableInSnapshot(RuntimeError):
    """A valid query needs evidence that this database does not contain."""


def make_app(db_path, site=None, host="127.0.0.1"):
    if str(db_path) == "latest" or str(db_path).startswith("sha256:"):
        from alzh.snapshot import resolve

        db_path = resolve(str(db_path))["path"]
    try:
        from mcp.server.mcpserver import MCPServer
    except ImportError:
        from mcp.server.fastmcp import FastMCP

        server = FastMCP(
            "Alzheimer's research workbench",
            host=host,
            stateless_http=True,
            json_response=True,
        )
        app = server.streamable_http_app()
    else:
        server = MCPServer("Alzheimer's research workbench")
        app = server.streamable_http_app(
            stateless_http=True, json_response=True, host=host
        )
    from alzh.benchmark import replication_benchmark
    from alzh.history import as_of, as_of_rows
    from alzh.molecular import gene_evidence

    from alzh.sources.target_safety import card

    requirements = {
        as_of: (("evidence_events",), "alzh build"),
        as_of_rows: (("evidence_events",), "alzh build"),
        gene_evidence: (("exome_burden", "brain_eqtl"), "alzh fetch molecular && alzh build"),
        research.regulatory: (("regulatory_overlaps",), "alzh fetch encode && alzh build"),
        research.result_record: (("trial_result_records", "trial_result_measures", "trial_result_analyses",
                                  "trial_result_values"), "alzh fetch trial_results && alzh build"),
        card: (("gene_constraint",), "alzh fetch target_safety && alzh build"),
    }

    def run(fn, *args, **kwargs):
        with closing(research.read_db(db_path)) as db:
            if fn in requirements:
                tables, command = requirements[fn]
                missing = [name for name in tables if not research.has(db, name)]
                if missing:
                    raise UnavailableInSnapshot(
                        f"This snapshot lacks {', '.join(missing)}. Select a newer snapshot or run {command}."
                    )
            return fn(db, *args, **kwargs)

    @server.tool()
    def research_case(case: str) -> dict:
        """Read a replicated cohort finding, clinical benchmark or RNA case (trem2, clinical, rna)."""
        from alzh.evidence import case_record
        return case_record(case)

    @server.tool()
    def dated_evidence(
        as_of_date: str,
        query: str = "",
        kind: str = "",
        limit: int = 50,
        offset: int = 0,
    ) -> dict:
        """Search public events known on an inclusive YYYY-MM-DD date."""
        return run(
            as_of, as_of_date, query=query, kind=kind, limit=limit, offset=offset
        )

    @server.tool()
    def dated_rows(
        as_of_date: str,
        table: str,
        key: str,
        value: str,
        limit: int = 50,
        offset: int = 0,
    ) -> dict:
        """Read version-dated evidence rows such as exome_burden by gene_id."""
        return run(
            as_of_rows,
            as_of_date,
            table,
            key=key,
            value=value,
            limit=limit,
            offset=offset,
        )

    @server.tool()
    def compare_targets(genes: list[str]) -> dict:
        """Compare up to twelve genes on genetics, QTLs, publications and clinical coverage."""
        return {
            "genes": run(research.targets, genes),
            "sources": run(
                research.source_notes,
                ["opentargets", "europepmc", "chembl_ot", "ctgov"],
            ),
        }

    @server.tool()
    def molecular_evidence(gene: str) -> dict:
        """Gene-specific exome burden, cell eQTLs and CSF assays with source metadata."""
        return run(gene_evidence, gene)

    @server.tool()
    def enhancer_links(gene_or_variant: str) -> list[dict]:
        """Rush cortex enhancer predictions overlapping a credible-set SNV."""
        return run(research.regulatory, gene_or_variant)

    @server.tool()
    def trial_results(trial_id: str) -> dict:
        """Posted endpoint values, groups, comparisons, and their revision date."""
        value = run(research.result_record, trial_id)
        if value is None:
            raise LookupError("No posted trial results for this identifier")
        return value

    @server.tool()
    def target_gaps() -> list[dict]:
        """Supported loci with counts of recorded drugs and intervention-matched trials."""
        return run(research.opportunities)

    @server.tool()
    def locus_benchmark(cutoff: str = "2025-10-22") -> dict:
        """Retrospective locus recurrence with cohort-overlap sensitivity and per-locus evidence."""
        return run(replication_benchmark, cutoff=cutoff)

    @server.tool()
    def target_safety(gene: str) -> dict:
        """Population loss-of-function constraint and selected US product label warnings."""
        return run(card, gene)

    def route(path, fn):
        async def endpoint(request):
            args = dict(request.path_params)
            q = request.query_params
            try:
                if fn is dated_evidence or fn is dated_rows:
                    args.update(
                        as_of_date=q["as_of"],
                        limit=int(q.get("limit", 50)),
                        offset=int(q.get("offset", 0)),
                    )
                    if fn is dated_rows:
                        args.update(table=q["table"], key=q["key"], value=q["value"])
                    else:
                        args.update(query=q.get("query", ""), kind=q.get("kind", ""))
                elif fn is compare_targets:
                    args["genes"] = q["genes"].split(",")
                elif fn is locus_benchmark:
                    args["cutoff"] = q.get("cutoff", "2025-10-22")
                result = await run_in_threadpool(fn, **args)
                return JSONResponse(result)
            except UnavailableInSnapshot as exc:
                return JSONResponse({"error": str(exc), "status": "unavailable_in_snapshot"}, status_code=409)
            except (KeyError, ValueError) as exc:
                return JSONResponse({"error": str(exc)}, status_code=400)
            except LookupError as exc:
                return JSONResponse({"error": str(exc)}, status_code=404)

        app.router.add_route("/v1/" + path, endpoint, methods=["GET"])

    for path, fn in [
        ("as-of", dated_evidence),
        ("rows", dated_rows),
        ("compare", compare_targets),
        ("molecular/{gene}", molecular_evidence),
        ("regulatory/{gene_or_variant}", enhancer_links),
        ("trials/{trial_id}", trial_results),
        ("opportunities", target_gaps),
        ("safety/{gene}", target_safety),
        ("benchmark", locus_benchmark),
    ]:
        route(path, fn)
    if site:
        app.mount("/", StaticFiles(directory=site, html=True))
    return app


def main(argv=None):
    ap = argparse.ArgumentParser(prog="alzh serve", description=__doc__)
    ap.add_argument("--db", default=ROOT / "build/alzmap.sqlite")
    ap.add_argument(
        "--site", type=Path, help="serve the exported site from this directory"
    )
    ap.add_argument("--host", default="127.0.0.1")
    ap.add_argument("--port", type=int, default=8790)
    a = ap.parse_args(argv)
    if not Path(a.db).is_file() and not (
        str(a.db).startswith("sha256:") or a.db == "latest"
    ):
        ap.error("database missing; run alzh build or provide --db")
    uvicorn.run(make_app(a.db, a.site, a.host), host=a.host, port=a.port)
    return 0
