# Analysis choices, set before viewing new result tables

## Trial screening

The denominator is the 120 NCTs marked unreviewed in alzh-toolkit 0.3.0's 144-record queue. Review the registered population, randomization, intervention, comparator and primary outcomes for each. The core replay is a randomized pharmacologic placebo-controlled prevention or treatment study in AD or an AD-risk population with a primary clinical incidence, cognition, function or global progression endpoint. Keep separate a priori strata for AD neuropsychiatric/sleep symptom management, other populations, active comparator/extension, diagnostic/biomarker, safety and non-drug studies. Supplements used as pharmacologic interventions can qualify. Screen design separately from whether any outcome can be resolved. A negative registry P without identified endpoint, population, comparator, direction and prespecified decision rule is insufficient. Early stop without an evaluable efficacy comparison is its own outcome. Record any direct primary-source decision and its provenance. The published 35-trial benchmark stays reproducible. Any extended comparison applies its existing drug-held-out registration-time model unchanged and reports its selected coverage.

## Sequencing

GSE48552 prefrontal cortex, six early/control (Braak 0/I) and six late (V/VI). Freeze miR-132-3p as the primary feature. Process all 12 archived FASTQs, check ENA checksums and read totals, remove the documented TruSeq small RNA 3-prime adapter and count unambiguous exact canonical mature human miRBase v23.1 inserts. No UMIs for this kit. Compare median log2 CPM late minus early by exact two-sided donor permutation on midranks as in the previous release. Apply the same expression filter and Benjamini–Hochberg across all eligible features, report total-read normalization, donor omissions, covariate sensitivity and agreement with GEO count tables. This study reported the primary direction in its original publication. It contributes evidence on pathology stage and pipeline reproducibility, not blinded discovery.

## CSF TREM2

Seek unfiltered single-cohort summary statistics spanning GRCh38 chr11:60,004,475–60,504,475 for CSF TREM2. Record assay, recruitment, genome build, allele, beta and uncertainty. Distinguish external cohorts, data shared with Western, and cohorts in which separation is unknown. A detection in plasma, a top-variants table, and pooled data reusing discovery participants cannot establish independent regional colocalisation. Retain useful partial quantitative results with these limits.
