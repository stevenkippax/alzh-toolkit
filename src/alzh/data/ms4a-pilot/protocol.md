# MS4A–TREM2 regional replication protocol

Protocol `ms4a-trem2-v1`. Specified on 27 November 2026 before receipt of a new independent regional CSF dataset.

The test asks whether an Alzheimer’s disease association and a cerebrospinal fluid (CSF) soluble TREM2 association share a signal around rs1582763. The interval is GRCh38 chr11:60,004,475–60,504,475 inclusive. The primary direction is the effect of the A allele at rs1582763 on risk and CSF soluble TREM2. The resulting decision concerns a human microglia experiment.

## Reproduce the public discovery result

```sh
alzh evidence ms4a-trem2 discovery --out discovery.json
```

The installed toolkit includes checksum-verified, CC0 GWAS Catalog slices of the EADB Alzheimer’s disease and proxy-dementia consensus and the Western et al. CSF sTREM2 primary aptamer X5635.66. It preserves every returned variant in the declared interval and the original range receipt checksums. The main single-causal-variant replay uses 1,300 shared non-palindromic SNPs. It reproduces posterior H4 of approximately 0.980474. ADNI and GR@ACE appear in both source releases. Individual overlap is unknown. This is a discovery replay. The independent regional result remains open. [EADB](https://www.ebi.ac.uk/gwas/studies/GCST90704646) · [Western CSF assay](https://www.ebi.ac.uk/gwas/studies/GCST90426419) · [Discovery method](https://doi.org/10.1371/journal.pgen.1004383)

## Run an independent comparison

```sh
alzh evidence ms4a-trem2 run cohort.json --audit aligned.tsv --out replication.json
```

Copy `independent-manifest.example.json` and fill in the release identifiers, region, trait-specific sample size, ancestry, CSF assay and overlap evidence. Use both unfiltered regional files as they were before any association P-value selection. For the disease trait, give log-odds betas and the study’s effective sample size, recording how it was obtained with the source. For CSF, use betas in observed phenotype standard deviations and the corresponding sample size. Record the assay and transformation. Obtain evidence for independence of the new CSF cohort from both the original Western CSF cohort and the disease GWAS. Unknown or confirmed overlap keeps the experiment on hold.

Both summary files are ordinary or gzip-compressed TSV with these exact columns. Additional columns are permitted.

```text
chromosome    base_pair_location    effect_allele    other_allele    beta    standard_error    effect_allele_frequency
```

Use forward-strand, one-based GRCh38 coordinates and signed beta for the stated effect allele. Preserve weak and null rows. The runner matches on coordinate and the two forward-strand bases. It excludes non-SNPs, A/T and C/G variants, duplicate identities, unusable estimates and MAF below 0.01. Betas and frequencies are aligned to the alphabetically first base. An aligned effect-allele frequency difference above 0.15 excludes the pair. The audit TSV records every retained signed beta, standard error and aligned frequency.

For the multiple-signal analysis, supply one signed dosage-correlation matrix per trait, calculated on each study's ancestry stratum or a well-matched reference. Use a header line, a leading ID column and identical ordered row and column IDs. Each ID is `chromosome:position:counted_allele:other_allele`, for example `11:60254475:A:G`. The runner reorders the matrices to the aligned statistics and flips correlations when the counted allele differs. Use signed Pearson correlations, with sufficient precision and a unit diagonal. The matrix can be gzipped. Report the panel, ancestry and sample set in the manifest. For example, the first two columns of a valid header are `variant_id` and `11:60254475:A:G`. The audit marks each variant retained in both matrices.

Omit **both** `ld` objects to run the provisional single-signal screen with per-SNP priors `p1 = p2 = 10⁻⁴`, `p12 = 10⁻⁶, 10⁻⁵, 5×10⁻⁵` and effect-prior SDs 0.20 and 0.15. The multiple-signal analysis fits SuSiE and compares every returned signal pair with `coloc.susie` over the same shared-prior grid. It uses `L=5`, 95% credible sets, minimum within-set absolute correlation 0.5 and fixed residual variance for summary-statistic fitting. The report includes versions, input hashes, alignment counts, credible sets, all five posterior hypotheses for each comparison and an LD consistency diagnostic. Review the LD and cohort provenance before interpreting decisions. [Multiple-signal method](https://doi.org/10.1371/journal.pgen.1009440) · [SuSiE-RSS and LD diagnostics](https://doi.org/10.1371/journal.pgen.1010299)

The LD path requires R and the CRAN packages `coloc`, `susieR` and `jsonlite` on the active R library path. The controls were verified with R 4.6.1, coloc 5.2.3, susieR 0.14.2 and jsonlite 2.0.0. The discovery replay and provisional screen use the installed Python toolkit alone. To exercise the complete workflow before receiving a cohort, run the two deterministic controls.

```sh
alzh evidence ms4a-trem2 demo shared --out shared-control.json
alzh evidence ms4a-trem2 demo distinct --out distinct-control.json
```

Both controls use generated inputs, including reversed effect alleles and signed LD, and are labelled synthetic in the JSON. They validate calculation and decision logic.

## Decision for the next experiment

Advance requires documented independent CSF data and matched, single-ancestry trait statistics and LD. After LD alignment, require rs1582763, at least 100 shared usable variants, at least 80% retention of each eligible panel, converged fits, an LD consistency estimate at or below 0.10 in each trait and a maximum absolute regional Z of at least 4 in each. These are prespecified feasibility and decision thresholds for this pilot.

| Result | Next experiment |
| --- | --- |
| A credible set in each trait includes rs1582763. The same pair has H4 ≥ 0.80 at all three priors. The A-allele 95% intervals support lower AD risk and higher CSF sTREM2. | Compare the supported MS4A candidate perturbation with direct TREM2 agonism in human iPSC-derived microglia. Prespecify amyloid-β uptake per viable cell as the functional readout, alongside soluble and surface TREM2. Include a TREM2-dependence control and independent donor lines. Interpret a shedding-only effect as a reason to keep the intervention hypothesis open. |
| Every measured CSF signal paired to a sentinel-containing AD set has H3 ≥ 0.80 at all three priors, with the data checks above. | Prioritise resolving the local MS4A effector gene and mechanism before the direct comparison. |
| The independent CSF A-allele interval is wholly below zero after the data checks. | Review assay, allele orientation and cohort differences before the intervention comparison. |
| Required data are missing or the posterior or direction falls short of the thresholds. | Hold the experiment decision and show the specific missing measurement or unresolved comparison. |

INVOKE-2 provides a human test of direct agonism in early symptomatic Alzheimer’s. AL002 engaged TREM2 and changed CSF biomarkers. The trial missed its primary CDR-SB endpoint. Keep the randomized clinical estimate and the proposed cell experiment linked to their respective population, intervention and measurement. [Primary INVOKE-2 publication](https://pubmed.ncbi.nlm.nih.gov/41787076/) · [Registered outcomes](https://clinicaltrials.gov/study/NCT04592874?tab=results)
