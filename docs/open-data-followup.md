# Open-data follow-up

Version 0.4.0 adds three analyses to the published evidence cases. The commands below replay the packaged data with no database download. [Search the live trial screen, RNA recount and TREM2 results](https://map.alzh.ai/research/followup/) · [Download the versioned evidence ZIP](https://github.com/stevenkippax/alzh-toolkit/releases/download/v0.4.0/alzh-open-data-v0.4.0.zip)

```sh
uv run --frozen alzh evidence followup trials
uv run --frozen alzh evidence followup trials --format tsv > all-120-trials.tsv
uv run --frozen alzh evidence followup trials --format json > registration-time-replay.json
uv run --frozen alzh evidence followup trem2 --format json
uv run --frozen alzh evidence followup trem2 --format tsv > wang-selected-region.tsv
uv run --frozen alzh evidence followup stage --format json > stage.json
uv run --frozen alzh evidence followup stage --format tsv > all-stage-mirnas.tsv
```

**Trial curation.** Screen every previously unreviewed NCT in the 144-trial results-posted queue. The 120-row TSV stores registry identifiers, source versions, primary endpoints, arms, design reasons and outcome evidence. The core design requires a randomized drug versus placebo in an AD or AD-risk population and primary clinical cognition, daily function, incidence or global progression. Joint co-primaries must both meet their rule. An external programme stop without an interpretable comparison remains unresolved. A mixed-arm trial has separate treatment decisions. The scoring function uses only the historical 35 papers published before registration and excludes the entire test molecule. Mechanism classes and outcome curation are retrospective. The assessment is single-reviewer. [Published benchmark](https://map.alzh.ai/research/cases/trial-outcomes/) · [Registry API](https://clinicaltrials.gov/data-api/about-api)

**TREM2.** The source audit is in `src/alzh/data/followup/trem2-search.tsv`. The Wang extract uses GRCh38 chr11:60,004,475–60,504,475. To reconstruct the extract, download supplementary workbook 2 and run `python examples/extract_wang_trem2.py workbook.xlsx wang-selected-ms4a.tsv` with openpyxl. Its SHA-256 is `9244d67254af9c04844a272e27589720e88846d14c498d495baf623980b8ee2f`. Supplementary Table S5 selected on European significance. CABLE contributes an independent marker test at rs7232. No unfiltered external CSF TREM2 file was identified for this window. [Wang source workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC10763080.1/13024_2023_687_MOESM2_ESM.xlsx) · [CABLE original publication](https://pubmed.ncbi.nlm.nih.gov/31204042/)

**GSE48552.** The 12 prefrontal libraries comprise six Braak 0/I and six V/VI donors. The study originally reported miR-132-3p loss at late stages. For a fresh recount, run the command below with a C++17 compiler and zlib available. It downloads one archived FASTQ at a time, about 5.57 GB transferred in total. Add `--fastq-dir PATH` to reuse the original accession-named FASTQs. Each run must match its ENA size, MD5 and read total. Use `--author-matrix FILE` with the deposited raw count matrix to check processing differences. [GEO deposit](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE48552) · [Author matrix](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE48nnn/GSE48552/suppl/GSE48552_raw_counts.txt.gz) · [Primary paper](https://pubmed.ncbi.nlm.nih.gov/24014289/)

```sh
uv run --frozen alzh evidence followup stage --recount recounted --format json > stage.json
```

Quantification accepts unambiguous exact canonical human miRBase v23.1 inserts after the observed portion of the TruSeq adapter (at least eight bases) matches exactly. CPM uses assigned reads, with 0.5 added to the numerator and 1 to library size before the log₂ transformation. All-read depth is a separate sensitivity. Filter before testing at one assigned CPM in at least six donors. The outcome is the median group difference. The P value comes from the two-sided donor-label rank permutation and q from Benjamini–Hochberg across eligible features. These counts omit isomiRs, ambiguous mature sequences and inserts that fail the exact matching rule.

For an independent exact target count from every FASTQ, run the following command with NumPy, SciPy, statsmodels and matplotlib installed. It also checks all 924 donor allocations, the full set of q values and an age- and sex-adjusted HC3 regression. The bundled audit records and donor figure are in `src/alzh/data/followup/stage/`.

```sh
python examples/check_stage_mirna.py --fastq-dir reads --analysis stage.json --reference src/alzh/data/validation/human-mature.tsv --out audit
```

## Download and verify the release

The public explorer links to the trial and RNA tables at stable URLs. Full analysis objects, the GSE48552 per-library reads and QC, the public registry protocol snapshot and the TREM2 source audit appear in the research data manifest with SHA-256 digests. The offline evidence packet contains these same files and a blank second-review worksheet. [Research data manifest](https://map.alzh.ai/research/data/manifest.json) · [Full results](open-data-results.md)

After checking out tag `v0.4.0`, rebuild the offline packet with `uv run --frozen python examples/package_open_data.py alzh-open-data-v0.4.0.zip`. Unzip the packet and run `shasum -a 256 -c SHA256SUMS` inside it. The GSE48552 FASTQs are available from the accessions in the run manifest. The toolkit includes the complete derived counts needed for an offline replay.
