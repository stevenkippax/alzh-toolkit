# Historical evidence and the EADB benchmark

## Which date belongs to a fact?

A source can publish a paper on one date, annotate it on another and update its citation count years later. The snapshot records two complementary histories.

- `evidence_events` indexes bibliographic publication, preprint posting, registry results posting, the most recent registry update, and source releases where a date exists. The references lead to the current source. A study accession beside an older paper is a navigation aid.
- Every evidence table has a `known_from` date for its complete row. Use this for numerical features, revised trial endpoint estimates, molecular measurements and derived data. Older source parts use the latest recorded observation of their inputs. Rows modified by an undated build calculation use the build date. Source modules can supply more precise release or revision dates. Undated evidence is ineligible for an exact cutoff.

The event index is a retrospective selection from sources present in this release. A source's publication date can be later than its first public preprint. A search of earlier events does not reconstruct the complete catalogue that a researcher browsing on that day would have seen. An exact historical replay needs original releases or a contemporaneously archived snapshot.

Some publication indexes turn a year-only citation into 1 January or a month-only citation into the first of the month. For example, the primary citation for PMID 8534418 supplies only 1995. For day-level filtering the toolkit uses the last possible day of a year or month where the stored precision is unknown and the date could be such a placeholder. This can delay a genuine first-day publication in legacy data. A source with explicit day precision keeps its exact date. The event's date basis identifies any conservative upper bound; the source's original date remains in the bibliography. [Example source citation](https://pubmed.ncbi.nlm.nih.gov/8534418/)

```sh
alzh as-of 2024-01-01 --kind paper --query microglia --limit 10
alzh as-of 2026-11-27 --table brain_eqtl --key gene_id --value ENSG00000095970 --limit 5
alzh benchmark --cutoff 2025-10-22 > eadb-recurrence.json
```

## Can earlier locus support rank later EADB signals?

The retrospective comparison uses the **22 October 2025** cutoff. The three EADB analyses first appeared together in a preprint on 23 October 2025. The later paper appeared in June 2026. A cutoff in June would put the published answer inside the evaluation window. [First preprint](https://www.medrxiv.org/content/10.1101/2025.10.20.25338060v1) · [Peer-reviewed study](https://doi.org/10.1038/s41588-026-02583-1)

1. Select genome-wide significant credible sets from primary AD risk studies that meet the toolkit's sample-size criteria. Include studies whose conservative publication-date bound falls on or before the cutoff. Exclude the three held-out accessions and either PubMed ID for that work from the candidate set.
2. Within each GRCh38 chromosome, cluster consecutive lead positions up to 500,000 bases apart. A chain of neighbouring leads can form a region wider than 500,000 bases. Group-count support uses distinct first-author labels. Reanalyses under one label count once.
3. Match an earlier cluster if a significant lead from any held-out analysis falls in its interval or within 500,000 bases of an edge. These are positional matches. They do not establish a shared causal allele. The same holdout lead can match multiple candidate regions near a boundary.
4. Evaluate on the same candidate regions for the two-group threshold, the first-author-group count and the strongest association p-value. Higher values rank higher for group count and negative log p. AUROC awards half credit to ties. Average precision accumulates precision at each tied score weighted by the increase in recall.
5. For the cohort sensitivity analysis, remove earlier studies that list a named cohort shared with any held-out analysis and recluster. Exclude generic terms such as “Other” from name matching. This sensitivity retains studies with missing metadata. Different names can still refer to the same people.

On the 27 November 2026 map, the date split yielded 937 earlier signals across 71 studies and 518 candidate loci. Of the 51 loci from two or more groups, 47 matched. Of the 467 single-group loci, 23 matched. The corresponding numbers after the named-cohort exclusion were 17 of 17 and 15 of 41. Eighteen earlier studies had a named overlap. Twenty-five earlier studies lacked named cohort metadata.

| Ranking on the 518 candidates | AUROC | Average precision |
|---|---:|---:|
| Distinct first-author groups | 0.833 | 0.705 |
| At least two groups | 0.831 | 0.663 |
| Strongest association p-value | 0.573 | 0.217 |

The matched fraction across candidates was 0.135. Of the 90 held-out clusters, 24 had no candidate nearby. One research group supplied 436 of the 467 single-group regions. Differences in power, ancestry, phenotype and linkage disequilibrium affect recurrence. Membership of an author group does not demonstrate participant independence. The experiment uses a contemporary Open Targets release to reconstruct historic study signals and labels, and the rule was chosen with knowledge of the literature. Prospective scoring requires an independently timestamped forecast issued before an outcome is public.

The JSON contains each interval, previous studies, contributing groups, strongest signal, held-out signal IDs and sensitivity exclusions so results can be recomputed from individual records.
