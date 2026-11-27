"""alzh-toolkit: build an open, provenance-tracked Alzheimer's disease evidence database from public sources."""

__version__ = "0.1.0"

# Source modules in the order a full build runs them: opentargets writes the gene universe the others read.
SOURCES = {
    "opentargets": "Open Targets Platform: gene scores, GWAS credible sets, variants, locus-to-gene, QTL colocalisation (CC0)",
    "trials": "ClinicalTrials.gov Alzheimer's trials, with drugs and mechanisms from ChEMBL via Open Targets",
    "cells": "CZ CELLxGENE: brain cell-type expression and Alzheimer's vs. control effect sizes (CC BY 4.0)",
    "proteins": "UniProt reviewed human proteins with PDB structure counts (CC BY 4.0 / CC0)",
    "gwas_catalog": "NHGRI-EBI GWAS Catalog: Alzheimer's, family-history and biomarker studies, per-study licences",
    "literature": "Europe PMC papers linked to genes through Open Targets' disambiguated text mining",
}
