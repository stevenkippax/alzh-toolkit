# Data licences

This repository contains code only. The database you build from it keeps the terms of each upstream source.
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
