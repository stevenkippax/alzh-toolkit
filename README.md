# alzh-toolkit

Explore the genetics, molecular biology and clinical trial evidence for Alzheimer’s disease in a reproducible SQLite database. Start with a gene, follow the evidence back to a study, or test whether a rule worked on later results. The public map uses this toolkit. [Explore map.alzh.ai](https://map.alzh.ai)

## Reproduce a research finding

These analyses run from the installed release without an account or a database download.

### Test amyloid PET timing in a held-out trial

Compare the trial average with final PET reduction and a week-52 timing term. The fitter uses five development trials, then scores its frozen prediction against phase 2 TRAILBLAZER-ALZ. [Research page](https://map.alzh.ai/research/amyloid-timing/) · [Locked analysis plan](src/alzh/data/amyloid-timing/protocol.md) · [Evidence packet](https://github.com/stevenkippax/alzh-toolkit/releases/tag/v0.7.0)

```sh
uvx --from git+https://github.com/stevenkippax/alzh-toolkit@v0.7.0 alzh evidence amyloid-timing fit --out ./amyloid-results
uvx --from git+https://github.com/stevenkippax/alzh-toolkit@v0.7.0 alzh evidence amyloid-timing score --out ./amyloid-results
```

### Compare 12 randomized intervention trials

Start with lecanemab in Clarity AD and gantenerumab in GRADUATE I and II. Explore trial arms, clinical and biological outcomes, and adverse events with original denominators and source locators. [Search trial evidence](https://map.alzh.ai/research/interventions/) · [Methods and column definitions](src/alzh/data/interventions/methods.md)

```sh
uvx --from git+https://github.com/stevenkippax/alzh-toolkit@v0.6.0 alzh evidence interventions --out ./intervention-evidence
```

### MS4A–TREM2 replication pilot

The pilot joins human genetics and the randomized INVOKE-2 result, then specifies what would change the next human microglia experiment. Replay the archived discovery result with `alzh evidence ms4a-trem2 discovery`. Run the independent regional comparison with `alzh evidence ms4a-trem2 run cohort.json`. [Research page](https://map.alzh.ai/research/cases/trem2-replication/#next-experiment) · [Protocol and cohort file formats](src/alzh/data/ms4a-pilot/protocol.md)

```sh
uvx --from git+https://github.com/stevenkippax/alzh-toolkit@v0.5.0 alzh evidence ms4a-trem2 discovery
```

| New in 0.4.0 | Browser | Command |
| --- | --- | --- |
| Which of 120 additional trials tested clinical benefit, and what did they find? | [Search trials and read decisions](https://map.alzh.ai/research/followup/#trials) | `alzh evidence followup trials` |
| Does miR-132-3p differ between early and late pathology in GSE48552? | [View the 12 donors and download counts](https://map.alzh.ai/research/followup/#rna) | `alzh evidence followup stage` |
| Which MS4A markers recur in other ancestry groups? | [Compare Wang and CABLE results](https://map.alzh.ai/research/followup/#trem2) | `alzh evidence followup trem2` |

Reproduce the follow-up with Python 3.12+ and uv using `uvx --from git+https://github.com/stevenkippax/alzh-toolkit@v0.4.0 alzh evidence followup trials`. [Methods and raw-read recount](docs/open-data-followup.md) · [Download the evidence packet](https://github.com/stevenkippax/alzh-toolkit/releases/tag/v0.4.0)

### Earlier evidence cases

| Question | Browser | Command |
| --- | --- | --- |
| Does MS4A predict CSF sTREM2 in independent cohorts? | [Cohort estimates and overlap](https://map.alzh.ai/research/cases/trem2-replication/) | `alzh evidence trem2` |
| Does a mechanism-based model beat the historical trial success rate? | [Scores and published endpoints](https://map.alzh.ai/research/cases/trial-outcomes/) | `alzh evidence clinical` |
| Does lower miR-132-3p recur in an external brain series? | [Raw-read analysis and donor counts](https://map.alzh.ai/research/cases/brain-rna/) | `alzh evidence rna` |

For a one-command replay with Python 3.12+ and uv, run `uvx --from git+https://github.com/stevenkippax/alzh-toolkit@v0.3.1 alzh evidence trem2`. Add `--format json` or `--format tsv` to export the evidence. To recount the 29 sequencing libraries, run `alzh evidence rna --recount ./rna-recount`. A C++17 compiler and zlib are required for the FASTQ step. The run verifies each archive input and stages one library at a time. [Methods, comparator resources and limitations](docs/evidence-releases.md)


## Start with the published snapshot

Python 3.12 or later and uv are required. The snapshot command retrieves the current database from the map, verifies its uncompressed SHA-256 and prints the local path. Pinning keeps that version available for offline use.

```bash
git clone https://github.com/stevenkippax/alzh-toolkit
cd alzh-toolkit
uv sync
uv run alzh snapshot latest --pin
uv run alzh compare APP TREM2 --db latest
```

The release manifest records the build date, counts and database checksum. Each workbench export has its own digest so a result can be cited against a specific file. [Live build manifest](https://map.alzh.ai/api/index.json) · [Open the research workbench](https://map.alzh.ai/research/) · [Snapshot and research-data guide](docs/snapshots-and-research-data.md)

## Build and run the research workbench

```bash
uv run alzh fetch all
uv run alzh build
uv run alzh check
uv run alzh workbench
uv run alzh serve --site build/workbench
```

The local site opens at `http://127.0.0.1:8790/`. The same process provides a read-only JSON API under `/v1/` and Streamable HTTP MCP at `/mcp`. For example, `curl 'http://127.0.0.1:8790/v1/compare?genes=APP,TREM2'` returns target evidence. A static web server can serve the exported workbench files on their own. The export records file hashes for its research data. Publishing the static site on Vercel makes its precomputed data available as files. Self-host `alzh serve` for live parameterized requests.

`alzh sources` lists all source modules. `alzh fetch all` runs them in dependency order, starting with Open Targets. To refresh one source use, for example, `uv run alzh fetch trial_results`, then rebuild and run the checks. By default, data live under `cache/` and `build/` in the current directory. Set `ALZH_HOME` or pass `alzh --home DIRECTORY` to use another working directory. Allow several gigabytes of disk for source caches, database parts, the merged database and static exports. Runtime depends on upstream API rate limits.

| Research question | Command after building |
|---|---|
| How do BIN1, TREM2 and SORL1 compare? | `alzh compare BIN1 TREM2 SORL1` |
| Which brain-cell expression effects align to a reported risk allele? | `alzh molecular BIN1` |
| How strong is the evidence for a shared signal for AD risk and CSF TREM2 at MS4A? | `alzh as-of 2026-11-27 --table regional_colocalisation --key gene_symbol --value TREM2` |
| Which paper-table rows mention ABCA1? | `alzh tables ABCA1` |
| What does a study report at an APOE-region position? | `alzh region GCST90704646 19:44908684-44908684` |
| Which credible-set variants overlap predicted enhancer–gene links? | `alzh regulatory BIN1` |
| How constrained is APP and which drug labels link to it? | `alzh safety APP` |
| Which earlier risk regions recur in EADB? | `alzh benchmark` |
| Do nominated microglial eQTLs enrich for positive measured reporter effects? | `alzh mpra-benchmark` |
| Which GWAS publication events were known by a cutoff? | `alzh as-of 2025-10-22 --kind gwas` |
| What did the simufilam trial report for its co-primary endpoints? | `alzh result NCT04994483` |
| Which primary two-group ADAS comparisons reported a p-value of 0.05 or higher? | `alzh forecast search-results ADAS --relation at_or_above_0.05` |
| Which supported loci lack a mapped drug for the leading candidate gene? | `alzh opportunities` |

Header labels, sample sizes, outcome definitions and missing data matter to these comparisons. Study-level colocalisation measures evidence for a shared association signal under stated assumptions. A genetic association alone cannot establish target engagement or the effect of a drug. The timeline distinguishes study publication events from the earliest date supported for a particular row version. [Molecular methods](docs/molecular.md) · [Historical benchmark](docs/history-and-benchmarks.md) · [Published tables](docs/published-tables.md) · [Target safety](docs/target-safety.md)

## Forecasts

`alzh forecast example` exports the three-question reference slate. Each probability is fixed at 0.5 as a baseline. Researchers can seal a competing entry on the same questions, check the committed bytes and score sourced outcomes using Brier score and log loss. Registry posting dates resolve automatically when checked. Clinical endpoints require adjudication against the prespecified population, statistical criteria and evidence window. A verifiable prospective record needs an independent public timestamp before readout. The historical trial backtest scores a pattern of reported p-values. [Trial results and scoring rules](docs/trial-forecasting.md)

## What a build contains

Counts from the 27 November 2026 workbench snapshot.

| | |
|---|---|
| Genes with Alzheimer's evidence (Open Targets) | 13,012 |
| Fine-mapped GWAS signals (credible sets) | 2,059 from 307 studies |
| Loci, well supported (2+ first-author groups) | 74, plus 469 single-study signals |
| Variants in credible sets | 26,799 |
| QTL colocalisations | 101,326 |
| Brain single-cell datasets / cell types | 91 / 203 |
| Drugs and candidates / Alzheimer's trials | 568 / 4,356 |
| GWAS Catalog studies / associations | 639 / 11,745 |
| Papers linked to genes | 15,043 |
| Trials with posted numerical results / statistical comparisons | 783 / 5,398 |
| Rare-variant burden tests / lead brain-cell expression associations | 31,204 / 173,364 |
| CSF protein assays / regional TREM2 colocalisation settings and alternative assays | 7,008 / 9 |
| Rush brain experiments / predicted enhancer–gene overlaps with credible-set variants | 664 / 1,783 |
| NIH Alzheimer’s Disease category awards, FY2025 | 4,256 |

Table contracts are in [SCHEMA.md](SCHEMA.md).

## Sources and provenance

| Evidence | Modules and sources |
|---|---|
| Genetics, genes and drug mechanisms | `opentargets`, `gwas_catalog` and `trials` combine Open Targets, GWAS Catalog, ChEMBL and ClinicalTrials.gov |
| Rare variants, cell-specific expression and CSF proteins | `molecular`, `molecular_windows` and `colocalisation` use the Holstege, SingleBrain, Fujita, Western and EADB sources for specified comparisons |
| Brain cells, candidate enhancers and study discovery | `cells`, `encode` and `discovery` cover CELLxGENE, ENCODE and cross-archive Alzheimer’s and Parkinson’s study metadata |
| Clinical outcomes and safety | `trial_results` exposes posted registry measurements, statistical analyses and adverse-event counts. `target_safety` links gnomAD constraint to selected FDA product labels through ChEMBL targets |
| Proteins, publications and funding | `proteins`, `literature`, `paper_tables` and `funding` provide UniProt records, literature citations, licensed published tables and NIH RePORTER awards |

Source records describe the provider, release, retrieval date and reuse terms. Response receipts record their checksums. Derived rows also depend on the version of the toolkit and its stated transformations. `alzh check` tests source references, licence rules and positive controls including APOE, BIN1, lecanemab and TREM2. Preserve attribution and any share-alike requirements when redistributing data. The full snapshot references resources whose terms limit redistribution. Separate, opt-in readers support eligible non-commercial research datasets. [Data licences](DATA_LICENCES.md) · [Cross-archive discovery methods](docs/study-discovery.md)

### How loci are defined

Genome-wide significant credible sets (p < 5×10⁻⁸) from overall Alzheimer's risk studies (clinical, proxy or family
history) with at least 1,000 cases or 10,000 samples are clustered within 500 kb. Pleiotropy, polygenic-score, MTAG,
interaction, subgroup and biomarker analyses stay in the database but do not define loci (`gwas_studies.role`). A locus is **well supported** when two or more study groups (grouped by first
author; FinnGen counts once) reach genome-wide significance there. One large 2025 multi-ancestry study on its own adds
400+ unconfirmed signals, including a p = 10⁻¹¹⁶ hit at the chromosome 1 centromere, which is why one study is not enough.

## For AI agents (MCP)

The map generator also packages a no-key Streamable HTTP endpoint at `/api/mcp/` for querying targets, regional colocalisation, retrospective recurrence, registry results, dated events and source provenance. [Hosted MCP and tool examples](docs/hosted-mcp.md)

```bash
claude mcp add alzh-map -- uv run --directory /path/to/alzh-toolkit alzh mcp --db /path/to/build/alzmap.sqlite
```

Tools: search, get_gene, get_locus, get_variant, get_drug, list_loci, describe_schema, sources, and read-only SQL.
The database is opened read-only. `src/alzh/mcp_server.py` also runs on its own with only the `mcp` package.

## Licences

- **Code:** Apache License 2.0 ([LICENSE](LICENSE)).
- **Data:** a build keeps each upstream source's licence. See [DATA_LICENCES.md](DATA_LICENCES.md) before reusing or
  republishing a database you build.

This is a research resource, not medical advice. Locus-to-gene scores are model predictions, not proof of causality,
and pooled single-cell expression describes; it does not test.
