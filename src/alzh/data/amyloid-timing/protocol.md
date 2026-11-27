# Amyloid PET timing and clinical benefit
Local analysis plan locked before numeric extraction for this analysis and before fitting or scoring. The studies and their publications are already public. This is a retrospective held-out test.

## Cohorts

Screen the 12 randomized trials in alzh-toolkit v0.6.0. Include placebo-controlled anti-amyloid monoclonal antibody trials in early symptomatic Alzheimer’s that report CDR-SB at the end of their randomized efficacy comparison and a treatment–placebo brain amyloid PET contrast in centiloids at the same endpoint and at week 52 or a pair of measured visits that bracket it. Keep one active regimen per trial. For EMERGE and ENGAGE use the protocol high-dose regimen. Omit the whole donanemab programme from development. The five expected development trials are Clarity AD, GRADUATE I, GRADUATE II, EMERGE and ENGAGE. Keep paired trials together when holding out a drug.
 
Use phase 2 TRAILBLAZER-ALZ (NCT03367403) as the one holdout, outside the 12-trial source set and a different drug from all development trials. Use its full eligible population and randomized placebo through week 76, with the secondary CDR-SB outcome. Use public PET data to generate the predictions. Save the fitted predictions before entering the holdout clinical contrast. If a source cannot supply the required measurements, report the gap and do not substitute a different holdout after fitting.

## Measures and models

Define benefit as placebo minus active change in CDR-SB points. Positive values mean less worsening with active treatment. Use the reported contrast rather than subtracting rounded means. Use the actual clinical follow-up, with 18 months recorded as 78 weeks. Define PET reduction as placebo minus active change, in centiloids (CL). Use the journal’s exact numeric means/contrasts for a visit when available. For untabulated values read the published graph from independently calibrated axes and record the extraction and precision. Use a published dual axis for SUVR-to-CL calibration when needed. Keep tabulated and figure-derived measurements identifiable. Interpolate linearly only between observed visits that bracket week 52. Never extrapolate an early result from endpoint alone.

- Mean baseline. Predict the development mean CDR-SB benefit.
- Final PET. Fit CDR-SB benefit using final PET reduction divided by 20 CL.
- Final PET plus timing. Add early excess reduction, defined as (week-52 reduction minus final reduction × 52 / clinical follow-up in weeks) divided by 20 CL. A larger value indicates more reduction by week 52 relative to a straight line reaching the same final reduction.
- Week-52 PET only, an exploratory benchmark that uses no final PET measurement.

Fit linear ridge models with an unpenalized intercept. Minimize the sum of squared residuals plus the squared slopes (ridge penalty 1 in the fixed 20 CL scale). Use equal weight per trial. Report leave-one-drug-out mean absolute error, averaging the three drug-level errors equally, then fit to all development trials and report absolute error on the locked holdout. Report the holdout trial’s observed 95% confidence interval separately from model estimates. To call timing an improvement in this sample, require a positive fitted timing slope and at least 0.05 CDR-SB points lower mean absolute error than final PET alone both in leave-one-drug-out validation and on the holdout. Use the same error requirement for a claim that final PET beats the mean. These are exploratory comparison thresholds, not minimal clinically important differences.

Report two fixed sensitivities. Scale CDR-SB contrasts to a common 78 weeks by multiplying the contrast by 78 divided by follow-up, and perturb any figure-derived PET contrast by ±2 CL in both directions, repeating the fit and held-out check. Also show the prediction range from fitting after leaving out each development drug. Avoid significance tests based on treating five trials or nested dose arms as independent patient samples.

The analysis compares published between-arm effects. Baseline severity, amyloid/tau inclusion, drug properties, attrition, dosing and PET substudy membership may differ. Final PET includes information near the clinical endpoint, so it is a retrospective comparison. A trial-level pattern and one held-out trial cannot establish a patient-level surrogate or causal mediation.
