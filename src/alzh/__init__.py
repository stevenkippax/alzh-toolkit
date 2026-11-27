"""alzh-toolkit: build an open, provenance-tracked Alzheimer's disease evidence database from public sources."""

__version__ = "0.7.0"

# Source modules in the order a full build runs them: opentargets writes the gene universe the others read.
SOURCES = {
    "opentargets": "Open Targets Platform: gene scores, GWAS credible sets, variants, locus-to-gene, QTL colocalisation (CC0)",
    "trials": "ClinicalTrials.gov Alzheimer's trials, with drugs and mechanisms from ChEMBL via Open Targets",
    "cells": "CZ CELLxGENE: brain cell-type expression and Alzheimer's vs. control effect sizes (CC BY 4.0)",
    "proteins": "UniProt reviewed human proteins with PDB structure counts (CC BY 4.0 / CC0)",
    "gwas_catalog": "NHGRI-EBI GWAS Catalog: Alzheimer's, family-history and biomarker studies, per-study licences",
    "encode": "ENCODE Rush brain experiments and credible-set SNVs in predicted enhancer–gene links",
    "molecular": "Rare-variant burden, brain cell eQTLs and CSF protein assays",
    "molecular_windows": "Measured CSF protein and Alzheimer’s risk associations at selected loci",
    "colocalisation": "Regional Bayesian comparison of AD risk and the CSF TREM2 assay with sensitivity analysis",
    "discovery": "Cross-study discovery across human Alzheimer’s and Parkinson’s brain cell catalogues",
    "paper_tables": "Article-licensed data tables and original row structure from Alzheimer’s genetics papers",
    "funding": "NIH RePORTER Alzheimer’s Disease awards and explicit gene mentions",
    "target_safety": "gnomAD constraint and selected FDA Alzheimer’s drug labels",
    "trial_results": "ClinicalTrials.gov posted outcome measures, group values and statistical comparisons",
    "literature": "Europe PMC papers linked to genes through Open Targets' disambiguated text mining",
}
