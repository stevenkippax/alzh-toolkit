# Target safety evidence

```sh
alzh fetch target_safety
alzh build
alzh safety APP
```

The human constraint layer covers Ensembl genes with a MANE Select transcript or an Ensembl canonical transcript in the gnomAD v4.1.1 exome constraint release. The fetch streams the 548 MiB source file through a gzip reader, checks its release digest and stores one representative transcript per gene. It retains missing measurements and source quality flags. MANE Select takes precedence. Ties use canonical status followed by transcript ID. The database exposes the actual chosen transcript, observed and expected predicted loss-of-function counts, their ratio, its upper confidence bound (LOEUF), and pLI. Lower LOEUF indicates a stronger depletion of predicted gene-disrupting variants. The value depends on statistical power and reflects population selection across the lifespan. It does not estimate clinical risk from a dose, a tissue-specific intervention or a drug. [gnomAD release and interpretation](https://gnomad.broadinstitute.org/news/2026-03-gnomad-v4-1-1/) · [Public data terms](https://gnomad.broadinstitute.org/policies)

The product label layer covers four prespecified Alzheimer treatment brands, Kisunla, Leqembi, Aricept and Exelon. It matches the brand and active substance, retains each FDA structured product label set identifier, and links products to genes through the database's ChEMBL mechanisms. A returned label indicates whether it has a boxed warning and whether that specific section mentions amyloid-related imaging abnormalities (ARIA). Each link opens the source label. Warnings concern the product as administered. An empty list indicates that no target match was found among these four brands. [openFDA label API](https://open.fda.gov/apis/drug/label/) · [openFDA terms](https://open.fda.gov/terms/)
