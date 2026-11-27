# Alzheimer’s research follow-up · 27 November 2026

## Brain sequencing

In GSE48552, all six prefrontal-cortex donors at Braak stage V/VI had lower normalized miR-132-3p than all six at stage 0/I. The median difference was **−2.249 log₂ counts per million**, about 79% lower on the assigned-read scale. The two-sided donor permutation P was **0.00216** (2 of 924 allocations). The target had been chosen in advance for this recount because the original investigators had reported it. This is a reproduction of a pathology-stage association in postmortem tissue. Cell composition, other differences between donors, and the small sample limit its interpretation. [GEO study and count matrices](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE48552) · [Original study, Lau et al.](https://pubmed.ncbi.nlm.nih.gov/24014289/)

| Check | Result |
|---|---|
| Source reads | All 12 FASTQs verified against ENA sizes and MD5s. Counted all 165,932,186 reads. An exact canonical mature reference assigned 28,430,726 (17.1%). |
| Independent count | A second implementation searched complete 36-base read lines for the target sequence and adapter. It matched the primary counter in every library, including all 41,812 target reads. |
| Normalization | Normalizing to all archive reads gave −1.591 log₂ CPM, P=0.00216. The authors’ original count matrix gave −2.173, P=0.00216. |
| Donor sensitivity | All 12 leave-one-donor-out median differences ranged from −2.279 to −2.218. The age- and sex-adjusted mean difference was −2.095 (HC3 95% t interval −3.132 to −1.059). |
| Complete screen | 573 miRNAs had at least one CPM in at least six donors. 193 passed Benjamini–Hochberg q≤0.05. The prespecified miR-132-3p had q=0.01394. Median within-donor Spearman agreement with the deposited matrix was 0.895 across features positive in both pipelines. |

Each point in the figure is one donor. The three studies have different tissues, library protocols and case definitions. Their separate results are more informative than a pooled estimate. [Archive run records](https://www.ebi.ac.uk/ena/browser/view/PRJNA210613)

| Study | Comparison | Donors | miR-132-3p median difference, log₂ CPM | Two-sided P |
|---|---|---:|---:|---:|
| GSE309036 | AD versus control, superior temporal isocortex | 10 / 9 | −1.129 | 0.00210 |
| GSE153284 | AD versus control, prefrontal cortex | 6 / 4 | −0.923 | 0.0667 |
| GSE48552 | Braak V/VI versus 0/I, prefrontal cortex | 6 / 6 | −2.249 | 0.00216 |

The study packet supplies all per-library QC and counts, donor values, the 573-feature table, and the code and figure. [Published two-study analysis](https://map.alzh.ai/research/cases/brain-rna/)

## Trial outcomes

Every one of the **120 previously unscreened registry records** now has a design decision and reason. Together with the 24 records already reviewed in the frozen 144-record queue, all 144 have passed this first screening stage. These numbers describe that results-posted registry collection. The separate historical paper panel contains 35 trials. [Published benchmark and original screening queue](https://map.alzh.ai/research/cases/trial-outcomes/)

Thirty of the 120 fit the placebo-controlled drug question with a primary clinical cognition, function, incidence or progression measure. **One met, 19 missed, eight stopped without a resolvable primary efficacy decision, one had treatment-specific results, and one was indeterminate.** The 90 other designs covered safety or extensions (28), symptom treatment (19), diagnostic studies (15), comparators (10), other populations (7), biomarker endpoints (5), non-drug interventions (5) and broad prevention (1). The table retains their endpoints and reasons. A second independent reviewer can use the blank worksheet before opening the decisions. [ClinicalTrials.gov records](https://clinicaltrials.gov/data-api/about-api)

The distinctions change the labels a model would learn. Galantamine improved the designated MMSE efficacy endpoint in one trial. In a separate Japanese study, both doses improved cognition but missed the required clinical global outcome. TEAM-AD also gave different answers by treatment arm. Coding every nominally significant result as success would misclassify these trials. [Galantamine efficacy trial](https://pubmed.ncbi.nlm.nih.gov/24591834/) · [GAL-JPN-5 regulatory summary, section 2.5.4.5](https://www.pmda.go.jp/drugs/2011/P201100024/80015500_23000AMX00426_G101_1.pdf) · [TEAM-AD](https://pubmed.ncbi.nlm.nih.gov/24381967/)

| Registration-time test | Trials | Met | Mechanism Brier | Historical base-rate Brier |
|---|---:|---:|---:|---:|
| Original later registrations | 14 | 4 | 0.2224 | 0.2106 |
| Additional later registrations | 9 | 0 | 0.0430 | 0.0507 |
| Combined, same test period | 23 | 4 | **0.1522** | **0.1480** |

Lower Brier scores are better. The historical base rate still wins overall. Dates, available labels, mechanism shrinkage and whole-drug exclusion were held to the original rules. None of the new outcomes entered training. Of the 20 core trials with a binary decision, 19 involved one scorable drug and nine met the original test-period cutoff of 1 January 2014. DIAN-TU tested two agents. The nine new later trials all missed, so AUROC for that subset is undefined. This retrospective, single-reviewer evaluation does not establish calibration for future trials. [Published method](https://github.com/stevenkippax/alzh-toolkit/blob/v0.3.1/src/alzh/clinical_validation.py)

## Public CSF TREM2 evidence

**rs1582763.** In Wang et al.’s 250-person non-European ancestry group, each A allele was associated with higher CSF sTREM2, β **+0.357**, SE **0.099**, approximate 95% CI **+0.163 to +0.550**, published **P=0.000373**. Western et al.’s discovery group comprised Europeans. Wang drew its ancestry groups from several of the same recruitment networks. The papers identify the strata, while cross-paper individual deduplication cannot be checked publicly. Wang Table S5 yielded **488** rows in the target window and **436** with non-European estimates. All were selected for P<5×10⁻⁸ in Europeans. The packet preserves that selection alongside the estimates. [Wang source workbook, Tables S5 and S6](https://pmc-oa-opendata.s3.amazonaws.com/PMC10763080.1/13024_2023_687_MOESM2_ESM.xlsx) · [Western study](https://doi.org/10.1038/s41588-024-01972-8)

**rs7232.** Hou et al. reported a separate CABLE validation in **377 Han Chinese participants**, P **0.0106**. At this same marker, Wang’s non-European group gave β −0.021, SE 0.082, P **0.795**. This distinction matters when describing how consistently the locus transfers between cohorts. The primary CABLE report gives 0.0106. A later ADNI paper cites it as 0.00106. The result table follows the original authors and leaves the unverified CABLE allele coding and effect size blank. [Hou et al.](https://pubmed.ncbi.nlm.nih.gov/31204042/) · [CABLE replication sample size](https://www.ebi.ac.uk/gwas/rest/api/v2/studies/GCST009476) · [Wang source workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC10763080.1/13024_2023_687_MOESM2_ESM.xlsx)

**Independent regional colocalisation remains unresolved.** Testing whether AD risk and CSF sTREM2 share a causal signal requires regional estimates that also include weak variants. In the Amsterdam mass-spectrometry workbook TREM2 was measured, but its six genome-wide hits have no listed positions, and the authors’ PMID still returned zero GWAS Catalog study records. In a Japanese public matrix, all 1,128 assay IDs matched the platform and none measured TREM2. The ADNI Catalog deposit at GCST009246 contains only P<0.05 rows, omits effect alleles, and reuses an original discovery cohort. Western’s orthogonal Amsterdam Olink index-pair table also lacks TREM2. There is no new external H4 estimate. The packet documents 13 source checks, including BioFINDER, ACE, the WashU browser and both Wang Catalog accessions. [Amsterdam mass spectrometry](https://doi.org/10.1186/s44477-026-00048-7) · [Sasayama CSF protein matrix](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE83710) · [ADNI deposit](https://www.ebi.ac.uk/gwas/studies/GCST009246) · [Published replication case](https://map.alzh.ai/research/cases/trem2-replication/)
