"""Command line for alzh-toolkit.

    alzh sources                         list the source modules
    alzh fetch opentargets [--limit N]   run one source module (extra flags go to the module)
    alzh fetch all                       run every source module in order
    alzh build                           merge parts into build/alzmap.sqlite and derive loci
    alzh check                           run the positive controls (non-zero exit on failure)
    alzh mcp [--db PATH]                 serve the database to AI agents over MCP (stdio)

cache/ and build/ live in --home, $ALZH_HOME, or the current directory.
"""
from __future__ import annotations

import argparse
import importlib
import os
import runpy
import sys

from alzh import SOURCES, __version__


def main(argv: list[str] | None = None) -> int:
    argv = list(sys.argv[1:] if argv is None else argv)
    ap = argparse.ArgumentParser(prog="alzh", description="Build an open Alzheimer's evidence database from public sources.",
                                 epilog="cache/ and build/ live in --home, $ALZH_HOME, or the current directory.")
    ap.add_argument("--home", help="working directory for cache/ and build/")
    ap.add_argument("--version", action="version", version=f"alzh-toolkit {__version__}")
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("sources", help="list the source modules")
    f = sub.add_parser("fetch", help="run a source module, or 'all'", add_help=False)
    f.add_argument("source", choices=[*SOURCES, "all"])
    sub.add_parser("build", help="merge parts and derive loci, summaries and search")
    sub.add_parser("check", help="run the positive controls")
    sub.add_parser("mcp", help="serve the database over MCP (stdio)", add_help=False)
    a, rest = ap.parse_known_args(argv)

    # ROOT is read when alzh.common is first imported, so set it before importing any module.
    if a.home:
        os.environ["ALZH_HOME"] = os.path.abspath(os.path.expanduser(a.home))

    if a.cmd == "sources":
        for name, what in SOURCES.items():
            print(f"{name:<13} {what}")
        return 0
    if a.cmd == "fetch":
        names = list(SOURCES) if a.source == "all" else [a.source]
        if a.source == "all" and rest:
            ap.error("extra flags are per module; run modules one at a time to pass them")
        for name in names:
            print(f"[alzh] fetch {name}", flush=True)
            sys.argv[0] = f"alzh fetch {name}"  # so the module's --help shows the real command
            importlib.import_module(f"alzh.sources.{name}").main(rest)
        return 0
    if rest and a.cmd in ("build", "check"):
        ap.error(f"unrecognised arguments: {' '.join(rest)}")
    if a.cmd == "build":
        from alzh import build
        build.main()
        return 0
    if a.cmd == "check":
        from alzh import check
        return check.main()
    if a.cmd == "mcp":
        sys.argv = ["alzh-mcp", *rest]
        runpy.run_module("alzh.mcp_server", run_name="__main__")
        return 0
    return 2


if __name__ == "__main__":
    sys.exit(main())
