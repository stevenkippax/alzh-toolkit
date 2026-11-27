# Search the published tables

```sh
alzh fetch paper_tables
alzh build
alzh tables
alzh tables ABCA1
alzh tables --table PMC9729101/Tab1
```

This collection contains five main-text tables from two Alzheimer genetics studies. Searching ABCA1 reaches the common variant rs1800978 in Bellenguez Table 2 and the gene-level rare-variant tests in Holstege. Each hit includes its source table, original row number, headers, cells and footnotes. The two analyses measure different quantities. Interpret an estimate using its own column heading, analysis stage, allele or burden mask, and confidence interval. [Bellenguez et al., Table 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC9005347/#Tab2) · [Holstege et al., Table 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC9729101/#Tab1)

The relational tables are `paper_tables` and `paper_table_rows`. Cell columns start at one. A cell spanning multiple rows can appear in `continued_cells` in search results, with its originating row and column. The catalog stores the table's JATS XML, including superscripts, spans, units, cross-references and editorial footnotes. It also retains the DOI, credited authors, article publication date, XML observation date, article-specific CC BY 4.0 licence and response digest. The source adapters try Europe PMC and then the NCBI PMC JATS service. Only the extracted tables and their attribution are stored. [Europe PMC full-text API](https://europepmc.org/RestfulWebService) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)
