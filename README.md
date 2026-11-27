# alzh-toolkit

Build an open Alzheimer's disease evidence database from public sources, in one command per source.

It joins GWAS credible sets and loci, locus-to-gene scores, molecular-QTL colocalisation, brain cell-type expression,
proteins and structures, drugs and clinical trials, catalogued GWAS associations and papers into one SQLite file.
Every value keeps its source, its licence, and the SHA-256 of the HTTP response it came from.

It is the data layer behind the open Alzheimer's map at **[map.alzh.ai](https://map.alzh.ai)**.

## Quick start

```bash
git clone https://github.com/stevenkippax/alzh-toolkit && cd alzh-toolkit
uv sync
uv run alzh fetch opentargets --limit 5   # quick test: 5 GWAS studies
uv run alzh fetch all                     # every source, in order
uv run alzh build                         # merge into build/alzmap.sqlite, derive loci and search
uv run alzh check                         # positive controls; non-zero exit if any fail
```

`cache/` (HTTP responses) and `build/` (parts and the merged database) are written to `--home`, `$ALZH_HOME`, or the
current directory. A full run needs about 3 GB of disk. The cache is reproducible public data and safe to delete.
The GWAS Catalog step is the slowest because its API is rate-limited; the toolkit paces itself and resumes from cache.

## What a build contains

Counts from the 27 Nov 2026 build:

| | |
|---|---|
| Genes with Alzheimer's evidence (Open Targets) | 13,012 |
| Fine-mapped GWAS signals (credible sets) | 2,059 from 307 studies |
| Loci, well supported (2+ independent study groups) | 74, plus 469 single-study signals |
| Variants in credible sets | 26,799 |
| QTL colocalisations | 101,326 |
| Brain single-cell datasets / cell types | 91 / 203 |
| Drugs and candidates / Alzheimer's trials | 568 / 4,356 |
| GWAS Catalog studies / associations | 639 / 11,745 |
| Papers linked to genes | 15,043 |

Table contracts are in [SCHEMA.md](SCHEMA.md).

## Sources

| Module | Source |
|---|---|
| `opentargets` | Open Targets Platform: gene scores, GWAS credible sets, variants, locus-to-gene, QTL colocalisation |
| `trials` | ClinicalTrials.gov, with drugs and mechanisms from ChEMBL via Open Targets |
| `cells` | CZ CELLxGENE: brain cell-type expression and Alzheimer's vs. control effect sizes |
| `proteins` | UniProt reviewed human proteins, with PDB structure counts |
| `gwas_catalog` | NHGRI-EBI GWAS Catalog: Alzheimer's, family-history and biomarker studies, with per-study licences |
| `literature` | Europe PMC papers linked to genes through Open Targets' disambiguated text mining |

`alzh fetch opentargets` must run first: it writes `build/gene_universe.tsv`, which the other modules read.

## Rules the code enforces

- **Open data only.** Nothing needs a login, an application or a data-use agreement.
- **Licence first.** Each source is registered as `open` (values republished with attribution), `share-alike`
  (CC BY-SA, kept identifiable), or `link-only` (identifiers and links only). Non-commercial and no-redistribution
  sources are link-only: for example the Jansen 2019 and Wightman 2021 summary statistics (CC BY-NC-SA) are
  flagged and linked, never copied.
- **Provenance.** Every data table has a `source_id`; a part without one is refused. Every response is logged with
  its SHA-256 in the `fetches` table.
- **Controls.** `alzh check` reruns known biology before anything is published: APOE is the strongest locus, BIN1's
  lead variant is rs6733839, lecanemab targets APP, TREM2 is highest in microglia, and licence flags are present.

### How loci are defined

Genome-wide significant credible sets (p < 5×10⁻⁸) from overall Alzheimer's risk studies (clinical, proxy or family
history) with at least 1,000 cases or 10,000 samples are clustered within 500 kb. Pleiotropy, polygenic-score, MTAG,
interaction, subgroup and biomarker analyses stay in the database but do not define loci (`gwas_studies.role`). A locus is **well supported** when two or more independent study groups (grouped by first
author; FinnGen counts once) reach genome-wide significance there. One large 2025 multi-ancestry study on its own adds
400+ unconfirmed signals, including a p = 10⁻¹¹⁶ hit at the chromosome 1 centromere, which is why one study is not enough.

## For AI agents (MCP)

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
