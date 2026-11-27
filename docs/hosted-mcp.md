# Research MCP over HTTP

The map generator packages a public Streamable HTTP endpoint at `/api/mcp/` alongside the static workbench. A deployment of this version can be added to a compatible client with the following command.

```sh
claude mcp add --transport http alzh-research https://map.alzh.ai/api/mcp/
```

The endpoint reads its deployment's bundled research JSON. Requests need no account or API key. All seven tools return structured data and a text representation. Record URLs identify their upstream sources. Artifact URLs identify the map's complete public extracts.

| Tool | Example arguments | Result |
| --- | --- | --- |
| `compare_targets` | `{"genes":["APP","TREM2"]}` | Target evidence for up to eight symbols or Ensembl gene IDs, with explicit missing queries |
| `regional_colocalisation` | `{"analysis_id":"main"}` | Priors, H0–H4, shared-variant count, allele filtering and overlap diagnostics for the chromosome 11 MS4A region and CSF TREM2. Includes the sensitivity runs and alternative aptamers. |
| `locus_benchmark` | `{}` | EADB retrospective locus recurrence, cutoff, named-cohort sensitivity and ranking statistics |
| `trial_primary_results` | `{"nct_id":"NCT02484547"}` | Up to two posted primary measures per page, registry arm IDs, estimates, confidence intervals and reported p values. Missing values stay missing. The complete record includes all groups, analyses, secondary endpoints and safety results. |
| `snapshot_provenance` | `{"source_id":"ctgov_results"}` | Build date, counts, SHA-256 of the workbench manifest and source-specific release, licence and retrieval information |
| `dated_evidence` | `{"as_of":"2020-01-01","kind":"paper","limit":10}` | Recorded events through the inclusive date, sorted newest first with each event's dating basis |

Use `next_offset` to read the next outer page. For groups, values or analyses omitted from a primary measure, follow the trial artifact and verify its SHA-256. Reported group order and effect direction depend on the registry record. P values alone do not establish clinical benefit. Trial lookups are limited to studies with results in the snapshot. The EADB benchmark measures later positional recurrence and the CSF analysis compares genetic signals under the listed model assumptions.

The public toolkit ships the function source and pinned JavaScript dependencies in `src/alzh/hosted_mcp`. The map generator copies `mcp.mjs` into `api/`, the package and lockfile into the generated site root, and supplies the Vercel `includeFiles` setting for the static data it uses. The function reads local artifacts, accepts a 16 KiB request body, and sets `Cache-Control: no-store`. CLI clients can omit `Origin`. A browser may use the official map origin or the current Vercel deployment origin.

To check a generated full site without a deployment, install its pinned dependencies in a separate staging copy. From the toolkit checkout, run `node tests/hosted-mcp-smoke.mjs /path/to/staged-site`. The harness binds a temporary loopback listener, runs the official MCP client with both the legacy handshake and the July 2026 protocol, and checks all seven tools against the research snapshot.

The `research_case` tool takes `trem2`, `clinical` or `rna`. It returns the finding, its limits, cited sources and direct TSV and JSON downloads.
