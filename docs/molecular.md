# Molecular evidence by gene and locus

`alzh molecular TREM2` retrieves rare-variant burden tests, brain-cell expression associations, CSF protein assays and measurements from the local build. The JSON includes the original study identifiers, effect alleles, estimates, uncertainty, provenance and source terms. Ensembl IDs work too.

```sh
alzh fetch molecular
alzh fetch molecular_windows
alzh build
alzh molecular BIN1
alzh region GCST90704646 6:41238996-41238996 --compare GCST90426419
```

## Follow one allele

At GRCh38 chr11 position 60,254,475, the A allele of rs1582763 has a negative EADB disease-association beta (−0.09778, P = 2.64 × 10⁻⁵¹) and a positive Western CSF TREM2 aptamer beta (+0.3721, P = 1.86 × 10⁻⁵⁸). The variant lies in the MS4A region on chromosome 11. TREM2 is the assayed protein and its gene lies on chromosome 6. Those two measurements can support follow-up work on why CSF TREM2 varies. Demonstrating that protein abundance mediates disease risk requires further evidence. [EADB study](https://www.ebi.ac.uk/gwas/studies/GCST90704646) · [Western TREM2 assay](https://www.ebi.ac.uk/gwas/studies/GCST90426419)

## What the tables measure

- `exome_burden` contains the Holstege rare-variant mask, ordinal-regression beta, SE, P and cumulative minor allele count. Four nested masks can reuse variants. Positive beta associates a higher burden with a higher risk category in the authors’ model. [Holstege et al.](https://zenodo.org/records/6818051)
- `brain_eqtl` retains each reported lead per gene in seven broad cell classes, including weak associations. SingleBrain contributes fixed-effects beta, SE and P, plus the authors’ random-effects q-value. Fujita contributes its own beta, SE, P and gene-level ACAT P. Its cohort also contributed to SingleBrain. The genomic assembly is GRCh38. [SingleBrain](https://zenodo.org/records/14908182) · [Fujita SAIGE-QTL](https://zenodo.org/records/15860973)
- `csf_assays` lists Western study accessions. `csf_assay_targets` maps names to reviewed UniProt proteins when an exact assay name, with its analyte suffix removed, maps to one gene. Other assays remain searchable by name or accession. Each of the two `csf_protein_qtl` rows is a measured association in the named TREM2 assay. `risk_window_stats` holds four matched disease-risk measurements. [Western et al.](https://doi.org/10.1038/s41588-024-01972-8)
- `molecular_directions` joins single-variant risk or proxy associations (odds ratio, P ≤ 5 × 10⁻⁸) to SingleBrain lead eQTLs (q ≤ 0.05). A match requires the same rsID, chromosome, position and a reported allele matching one of the two non-palindromic SNP alleles. The expression beta is oriented to the risk-increasing allele. The original odds ratio is paired with `ad_reported_effect_allele`. `ad_risk_or` is oriented to the risk-increasing allele. The curated record supplies one allele. For indexed study comparisons, `alzh region --compare` requires both alleles to match. This is a shared-variant observation. It does not settle which variant is causal or how to intervene.

## Reuse and reproducibility

The Zenodo releases carry CC BY 4.0. Fetch checks the current record licence and published file size and checksum. Catalogue metadata and each study’s summary-statistics terms are recorded separately. The local build includes the six CC0 example measurements. To inspect the indexed Jansen release for noncommercial research, use the explicit option below. The response cites its authors and preserves their CC BY-NC-SA terms. [Authors’ terms](https://cncr.nl/research/summary_statistics/)

```sh
alzh region GCST007320 19:44908684-44908684 --noncommercial
```

Regional queries require a release with a harmonised GRCh38 GWAS-SSF file, metadata and a tabix index. The reader checks the coordinate system and exact HTTP ranges, reads up to one million bases per query, and returns byte counts, archive validators and SHA-256 receipts. Comparisons match both alleles at the same position and omit palindromic SNPs. Missing rows mean no matching observation in that release. A stored P of zero preserves the source’s numeric representation.

## Regional colocalisation at MS4A and CSF TREM2

```sh
alzh fetch colocalisation
alzh build
alzh region GCST90704646 11:60004475-60504475 --compare GCST90426419 --coloc-prior-sd 0.2 0.15
```

Across this 500,001-base window, EADB returned 3,650 variants and Western returned 1,370. The analysis used all 1,300 distinct shared SNPs with matching non-palindromic allele pairs and usable beta and standard error. Both studies' strongest eligible SNPs appeared in the matched set. Another 1,653 eligible EADB SNPs and 17 eligible CSF SNPs appeared in one study only. Inspect `diagnostics` for the variant counts, exclusions and lead identifiers.

| Regional hypothesis | Posterior under the main priors |
|---|---:|
| H0 · neither trait associated | 4.14 × 10⁻¹⁰⁰ |
| H1 · only AD associated | 2.40 × 10⁻⁵⁶ |
| H2 · only CSF TREM2 associated | 3.54 × 10⁻⁴⁶ |
| H3 · two distinct causal variants | 0.0195 |
| H4 · one shared causal variant | 0.9805 |

The model compares five regional hypotheses under a maximum of one causal variant per trait. For a variant with estimate b, sampling variance V and prior variance W, let r = W/(V+W). Its log approximate Bayes factor is ½[log(1−r) + r b²/V]. H3 sums the evidence across distinct variant pairs, while H4 sums it across matching pairs. The main per-SNP priors for the first trait, second trait and their shared association are 10⁻⁴, 10⁻⁴ and 10⁻⁵. Prior SDs are 0.20 for disease effects and 0.15 for the z-scored aptamer outcome. Western et al. standardised log-transformed concentrations within proteomics run. [Giambartolomei et al.](https://doi.org/10.1371/journal.pgen.1004383) · [Western et al. methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC11831731/) · [Reference R implementation](https://github.com/chr1swallace/coloc/blob/27776b1bb14e19d1542798ac7477fa378fc2fc0d/R/claudia.R)

Across seven settings, H4 ranged from **0.8339 to 0.9960**. Reducing the shared-variant prior to 10⁻⁶ produced the low end. The prepared settings also vary effect priors and window radius. The primary result agrees with the authors’ R implementation to numerical precision on the same 1,300 variants. This is a retrospective example from an established locus. Multiple signals, unmatched variants and participant overlap could change the inference. Both accessions name ADNI and GR@ACE among contributing cohorts. The amount of participant overlap is unknown. A shared signal does not establish that changing CSF TREM2 changes disease risk.

Two other TREM2 aptamers from the same Western cohort support a shared signal with the main settings. H4 was 0.999345 for X16300.4 (1,300 shared SNPs) and 0.999914 for X11851.21 (1,330). Both assays had rs1582763 as their strongest eligible variant, while the primary assay’s strongest eligible variant was rs72918674. These results assess agreement across measurement probes in overlapping participants. [X16300.4](https://www.ebi.ac.uk/gwas/studies/GCST90422809) · [X11851.21](https://www.ebi.ac.uk/gwas/studies/GCST90421623)

## Benchmarking microglial variant nominations against reporter assays

Run `alzh mpra-benchmark` to test whether significant lead eQTLs from human brain microglia are more likely than other assayed variants to change reporter activity. This retrospective comparison uses experimental outcomes from Lee, Ravi and colleagues. It requires the molecular database and two small outcome files fetched from the authors’ repository at a pinned revision. The bundled result contains aggregate calculations, file hashes and a fingerprint of the nominations. [Assay paper](https://doi.org/10.1101/2025.10.13.25337902) · [Outcome repository revision](https://github.com/RajLabMSSM/AD_MPRA/tree/01240c70306f4ded8eae4e3c36689ac6437d4923) · [SingleBrain](https://zenodo.org/records/14908182)

The rule nominates SingleBrain microglial lead SNPs with q ≤ 0.05. A match requires the same rsID, chromosome, position and pair of alleles. The endpoint is an allelic reporter FDR below 0.05 among the authors’ active sequences. Controls lacking an rsID, non-SNPs and records marked for removal are excluded. Other active measured SNPs provide the baseline. The assay library itself was selected using genetics and QTL evidence, so its hit rate cannot be generalised to the genome.

| Assay and eligible variants | Positive among microglial nominees | Positive among other assayed SNPs | Ratio of positive fractions |
|---|---:|---:|---:|
| iPSC-derived microglia, all active SNPs | 29 / 156 | 1,974 / 9,000 | 0.85 |
| HMC3, all active SNPs | 36 / 99 | 1,141 / 3,687 | 1.18 |
| iPSC-derived microglia, active in both models | 16 / 60 | 591 / 2,668 | 1.20 |
| HMC3, active in both models | 23 / 60 | 866 / 2,668 | 1.18 |

Which variants count as measurable changes the iPSC result. Only 60 nominated SNPs were active in both cell models. The output also evaluates an astrocyte lead-eQTL comparator and omits each chromosome in turn to check sensitivity to large loci. The chromosome range is descriptive. These measurements test reporter activity within a preselected panel. They do not measure AD causality or drug efficacy. [Aggregate output](../src/alzh/data/benchmarks/microglia-mpra.json)
