# Finding Alzheimer and Parkinson brain studies across archives

The study discovery index follows public repository identifiers from Arc's scBaseCount metadata through the European Nucleotide Archive (ENA), GEO and Europe PMC to CELLxGENE Discover. It helps researchers find studies to inspect for a subsequent meta-analysis.

```sh
uv run --with duckdb alzh fetch discovery
uv run alzh build
uv run alzh as-of 2026-11-27 --table atlas_study_coverage --key study_id --value PRJNA615180
```

The fetch also accepts a locally installed DuckDB executable. The Arc input is the approximately 3.2 MB human experiment metadata object in the 2026-01-12 GeneFull_Ex50pAS release. The importer records its GCS generation and checksum and reads the columns for experiment accession, collection ID, disease ontology and tissue. Its persistent output contains study-level metadata and counts. [Arc release documentation](https://github.com/ArcInstitute/arc-virtual-cell-atlas/tree/main/scBaseCount) · [Atlas data licence](https://arcinstitute.org/tools/virtualcellatlas)

**Selection.** Include the exact disease ontology identifiers MONDO:0004975 (Alzheimer disease) or MONDO:0005180 (Parkinson disease) and brain-region labels. Exclude labels for organoids, cultured cells, transplanted tissue and peripheral cortex. The CELLxGENE comparison selects human datasets with a qualifying tissue classified as tissue material and a qualifying disease annotation. A dataset-level annotation can span multiple disease groups or tissues. The screen omits study subtypes or tissues recorded only under different identifiers or names. Arc disease annotations are machine-curated. Use the source study to establish the inclusion criteria for research.

**Linkage.** ENA maps qualifying sequencing experiments to BioProjects and supplies its explicit GEO and publication cross-references. Europe PMC converts publication identifiers to DOI. An explicit collection identifier in scBaseCount provides the strongest link. A shared publication connects study and collection at the paper level, where the populations and samples may still differ. `no_identifier_match` means the selected release lacks a matching identifier under these rules. Archive cross-references are incomplete. [ENA](https://www.ebi.ac.uk/ena/browser/) · [Europe PMC](https://europepmc.org/) · [CELLxGENE Discover](https://cellxgene.cziscience.com/collections)

**27 November 2026 build.** The index covers 40 distinct archive studies and 11 distinct CELLxGENE collections. One archive project contributes to both diseases. Study/disease membership counts and covered experiments are as follows.

| Disease | Archive study records | Experiment memberships | Explicit collection link | Shared publication only | No identifier match |
|---|---:|---:|---:|---:|---:|
| Alzheimer disease | 28 | 234 | 1 | 2 | 25 |
| Parkinson disease | 13 | 65 | 0 | 0 | 13 |

GSE129308 has an explicit collection identifier. GSE267301 and GSE147528 have publication-level matches. Thirty-six study/disease records have at least one explicit GEO link. These counts locate potential sources. Comparisons of cell-state abundance or disease-stage effects still need separately harmonised tissue, assay and donor information, independent cohorts and appropriately grouped statistical analyses. [GSE129308](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE129308) · [GSE267301](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE267301) · [GSE147528](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE147528)
