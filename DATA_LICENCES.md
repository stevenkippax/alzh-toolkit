# Data licences

This repository contains code and selected evidence releases. The database you build from it keeps the terms of each upstream source.
The `sources` table in every build records the licence, version and retrieval date of each one, and every row
carries the `source_id` it came from. Check the current terms on each source's site before you republish.

| source_id | Source | Licence (as recorded at build time) | Class |
|---|---|---|---|
| `opentargets`, `opentargets_epmc`, `ot_clinical` | [Open Targets Platform](https://platform.opentargets.org) | CC0 1.0 (some upstream sources keep their own terms) | open |
| `chembl_ot` | [ChEMBL](https://www.ebi.ac.uk/chembl/) via Open Targets | CC BY-SA 3.0 | share-alike |
| `ctgov` | [ClinicalTrials.gov API v2](https://clinicaltrials.gov/data-api/api) | ClinicalTrials.gov Terms and Conditions: NLM data, free reuse with attribution; some records may carry third-party copyright | open |
| `cellxgene_wmg`, `cellxgene_de`, `cellxgene_curation` | [CZ CELLxGENE Discover](https://cellxgene.cziscience.com) | CC BY 4.0; attribute the original data contributors | open |
| `uniprot` | [UniProtKB/Swiss-Prot](https://www.uniprot.org) | CC BY 4.0 | open |
| `pdb` | [wwPDB](https://www.wwpdb.org) identifiers, via UniProt | CC0 1.0 | open |
| `gwas_catalog`, `gwas_catalog_ftp` | [NHGRI-EBI GWAS Catalog](https://www.ebi.ac.uk/gwas/) | EMBL-EBI Terms of Use for curated associations and study metadata; summary statistics CC0 1.0 unless the study states otherwise (recorded per study in `gc_studies.licence_note` and `sumstats_licence`) | open |
| `cncr_ctg` | [CNCR/CTG summary statistics page](https://cncr.nl/research/summary_statistics/) | CC BY-NC-SA 4.0; read only to flag non-commercial studies, no values stored | link-only |
| `europepmc` | [Europe PMC](https://europepmc.org) | Bibliographic metadata only; abstracts and full text are not stored | open |
| `pubmed` | [NCBI PubMed E-utilities](https://www.ncbi.nlm.nih.gov/books/NBK25501/) | NLM citation data; abstracts not stored | open |

## Practical consequences

- Tables derived from ChEMBL (drug names, mechanisms, drug-target links) are share-alike: if you republish them,
  use CC BY-SA terms for that part.
- Three Alzheimer's GWAS whose authors release summary statistics under CC BY-NC-SA (Jansen 2019, Wightman 2021,
  two studies) are flagged `link-only`. Their GWAS Catalog curated top associations are included under the EMBL-EBI
  terms; their genome-wide summary statistics are never downloaded.
- Kunkle 2019's README restricts some research uses (intelligence, education, income, addictions) and asks that IGAP
  be cited; this is recorded in `gc_studies.sumstats_licence`.
- Cite the original sources, not only this toolkit.

## Added research sources

| Source | Data in the downloadable snapshot | Attribution or terms |
|---|---|---|
| Holstege, SingleBrain and Fujita | Exome burden estimates and top cell-type eQTL records from versioned deposits | CC BY 4.0, with deposit DOI and creators in the source record. [Holstege](https://zenodo.org/records/6818051), [SingleBrain](https://zenodo.org/records/14908182), [Fujita](https://zenodo.org/records/15860973) |
| EADB and Western CSF | GWAS Catalog assay metadata and selected records from explicitly CC0 harmonised files | Source accession, version, terms and range receipts. [EADB](https://www.ebi.ac.uk/gwas/studies/GCST90704646), [Western](https://www.ebi.ac.uk/gwas/publications/39528825) |
| ENCODE and the Guigó lab | Released Rush experiment annotations and SNV overlaps with predicted enhancer–gene links | Cite ENCODE, originating labs and file ENCFF352RWS. [Data use](https://www.encodeproject.org/help/faq/), [annotation](https://www.encodeproject.org/annotations/ENCSR211YDO/) |
| ClinicalTrials.gov | Posted outcome definitions, arm measurements, statistical comparisons and adverse-event denominators | Attribute the registry and original submitter. [Registry terms](https://clinicaltrials.gov/about-site/terms-conditions) |
| gnomAD / openFDA | Representative-transcript constraint and selected product-label metadata | Attribute the gnomAD release and original product label. [gnomAD terms](https://gnomad.broadinstitute.org/terms), [openFDA terms](https://open.fda.gov/terms/) |
| NIH RePORTER | Public awards in RCDC category 40, titles, fiscal year and NIH project links | Cite NIH RePORTER. Gene symbols in titles are toolkit-generated annotations. [RePORTER API](https://api.reporter.nih.gov/) |

The research-only commands retain PGC-ALZ or CNCR terms and attribution in their outputs. Their values live outside the redistributable build. The audit checks row source classes in the assembled database. Provider-specific fetchers also check the terms of individual datasets before including their values.

The publication-table importer checks a CC BY 4.0 permission in each article’s JATS metadata and keeps author names, citations, table headers, spans and footnotes. The discovery importer uses study metadata and repository accessions from scBaseCount, ENA, Europe PMC and CELLxGENE. The regional colocalisation stores study accessions, the queried window, shared SNP counts, model assumptions and all five posterior probabilities. [Study discovery](docs/study-discovery.md) · [Published table sources](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC9005347/fullTextXML)

## Evidence releases

The 0.3.0 evidence packets are distributed separately from the core SQLite snapshot. Source studies retain their own terms. The project's arithmetic, trial adjudications, read counts and comparison tables may be reused under CC BY 4.0 with attribution to alzh.ai and the named underlying studies.

- CSF TREM2. The Gothenburg estimates are factual entries transcribed from Deming et al., Figure 2A. The article and figure are linked at source. Vanderbilt and BioFINDER publish their tables under CC BY 4.0. Their case records include effect alleles, table locators, source URLs and checksums. Western and EADB statistics use the GWAS Catalog releases listed in the case.
- Clinical efficacy. Curated binary decisions and original explanatory notes cite the primary study publication for each trial. NCT identifiers and registry facts link to ClinicalTrials.gov. Publishers retain rights to their articles.
- Small RNA. ENA and GEO provide the public reads for GSE309036 and GSE153284. The source papers and deposited files retain their original terms. The reference is the human mature subset of miRBase 23.1 (September 2026), converted from RNA to DNA alphabet and sorted by feature name. The full mature.fa had SHA-256 `52d69eeb3c23c5ed0f66c8c9f24e1ad2cd94cc34e72e4fc376c0dd438d2779ff`. [miRBase public-domain terms](https://www.mirbase.org/download/LICENSE)

## Open-data follow-up

The 120 design and outcome decisions and the GSE48552 count outputs are project analyses. Credit the trial investigators and ClinicalTrials.gov for the registered trial designs, the cited primary outcome sources for adjudication, and Lau et al. for GSE48552. The repository contains derived per-library counts and links to the public FASTQs. Wang et al. published their TREM2 supplementary workbook under the article’s CC BY 4.0 terms. The regional extract retains the authors’ European significance filter and original workbook row numbers. Cite Hou et al. for the CABLE replication value and Liu and Yu for the separately reported ADNI comparison. Their source records retain their respective terms. [Registry](https://clinicaltrials.gov/data-api/about-api) · [GSE48552](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE48552) · [Wang study and license](https://doi.org/10.1186/s13024-023-00687-4) · [Hou study](https://doi.org/10.1016/j.neurobiolaging.2019.05.008) · [Liu and Yu study](https://doi.org/10.3389/fnagi.2019.00297)

## Twelve-trial intervention release

The intervention package contains a factual projection of selected aggregate ClinicalTrials.gov measurements and safety counts, plus factual transcriptions from the cited primary trial publications. Each export carries source links, exact locators and the pinned API release receipt. Credit the U.S. National Library of Medicine, ClinicalTrials.gov and the original submitters and authors. Source material retains its terms. The original annotations may be reused under CC BY 4.0 with attribution to alzh.ai. [Source and replay notes](src/alzh/data/interventions/methods.md) · [ClinicalTrials.gov terms](https://clinicaltrials.gov/about-site/terms-conditions)

## Amyloid PET timing analysis

The timing packet contains factual aggregate trial estimates, a few approximate readings from published PET plots, and the project’s analyses. Credit the cited trial authors, ClinicalTrials.gov and the U.S. National Library of Medicine, the FDA and the National Academies slide archive. The figures and source records remain at their original providers. The packet records the original locators and the documented transformations. [Source rows and calibration](src/alzh/data/amyloid-timing/inputs/)
