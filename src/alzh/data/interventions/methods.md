# Alzheimer’s intervention evidence, release 1.0.0

A curated set of 12 randomized trials starts with Clarity AD and GRADUATE I and II. The set deliberately includes discordant results, prevention and symptomatic trials, a futility stop, and a small study with safety as its primary outcome. Inclusion requires a public primary result and recoverable arm-level data. Use the set to examine how a drug’s biology, clinical outcomes and harms align within each trial. The set is selected for those contrasts and cannot estimate class success rates, validate a surrogate endpoint, or support comparative treatment efficacy.

## Replay

With alzh-toolkit 0.6.0 installed, run:

```sh
alzh evidence interventions --out ./intervention-evidence
cd ./intervention-evidence
shasum -a 256 -c SHA256SUMS
```

Use `alzh evidence interventions --trial NCT03443973` for one trial, or omit both options to print the complete JSON. The command reads the packaged inputs and normalizes the arm mapping, selected outcomes and harms. It requires no database or network connection. It reproduces the public evidence extraction, using published estimates and denominators. Refitting any clinical model requires participant data and its statistical analysis plan.

`source-receipts.json` records API URLs, captured time, ClinicalTrials.gov processing time, record dates and SHA-256 of the original API bytes. Download the listed records as `NCT….json` and pass their directory as `--registry-dir` to reproject from the exact inputs, when available. If a current record has changed, the command rejects it and the bundled factual projection remains available to replay the pinned release. `registry-facts.json` preserves selected numeric fields, group IDs and outcome order. `trials.json` records outcome selectors and editorial annotations. `paper-facts.json` preserves factual numeric transcriptions with locators. The public package carries no full registry records, PDFs or individual-level data.

## Table fields

- **trials.tsv** has the trial ID, mechanism, disease stage, primary visit, trial-level randomized total and decision. The primary result reflects the trial’s specified clinical comparison and testing procedure, where the trial had a clinical primary endpoint. For APECS, “missed” means no benefit on the primary measure. The higher dose worsened that measure. Sargramostim had a safety primary endpoint.
- **arms.tsv** gives planned dosing and the source’s participant-flow population. ClinicalTrials.gov flow reports starters. The Clarity AD counts come from the paper’s randomization figure. Treatment interruptions and achieved dose should be evaluated separately. Unmatched totals are described in the trial’s population note.
- **measurements.tsv** gives arm values and the analysis N reported by the source. In some models this is the size of the analysis set. In others it is the number of assessments at the target visit. Each row includes a population label, metric, unit, uncertainty when reported and source locator. Most efficacy values are changes from baseline. Sargramostim’s registry tables contain raw observed scores with a baseline imbalance.
- **contrasts.tsv** keeps the active minus placebo estimate as reported. `ci_level` is the reported confidence level, including the 97.51% intervals in APECS and 90% in MINDFuL. Contrast estimates may differ from subtracting rounded arm values. Some journal tables report only “NS”. Some registry comparisons provide arm estimates without a contrast. Blank fields indicate omitted or unavailable values.
- **harms.tsv** uses participants affected and the exact reported denominator for each event, group and window. ARIA-E is amyloid-related imaging abnormality with edema or effusion. Protocol MRI and reported adverse-event tallies use different ascertainment and denominators. Rates on the page are descriptive and calculated from the respective counts. All-cause deaths have their own denominators and can have a different observation window from serious adverse events.

## Source adjudication

- Clarity AD provides the treatment and placebo facts through the paper’s Figure 1, Table 2 and Table 3. The pinned registry version did not have posted results. GRADUATE includes the global double-blind cohorts, using paper enrolment and registry efficacy and safety results. The registry’s GRADUATE II placebo flow counts dosed participants.
- TRAILBLAZER-ALZ 2 shows both reported primary iADRS populations. The intermediate-tau subset is within the combined group. Participants who reached amyloid stopping criteria and moved to blinded placebo remain in the donanemab-assigned group.
- EMERGE and ENGAGE keep separate trials and dose groups. Aria uses the paper’s MRI-evaluable numbers. ENGAGE’s Table 2 supplies the contrasts. The registry lists a low-dose CDR-SB point estimate of +0.110. The paper gives −0.18, with +0.11 the upper interval limit. The registry also labels the high-dose contrast as a comparison with a late start group. The published comparison is high dose versus placebo.
- INVOKE-2 uses the registry week-96 values and three published primary comparisons, with registry P values. The clinical trial paper describes the central target engagement via sTREM2 and the CSF osteopontin response. The registry’s clinical analysis Ns describe a model population. Its dose-arm safety Ns come from the registry safety module.
- Sargramostim’s small trial reports outcomes from 40 treated participants. Registry safety surveillance starts at consent and uses 44 people. Show arm-level scores and the paper’s exploratory MMSE changes as separate outcomes. REVERSE-SD uses the primary paper’s mixed model, distinct from the registry’s complete-case memory results. MINDFuL’s primary contrast uses the full modified intention-to-treat population and is supplemented with the paper because the registry gives only arm values.

## External check

A reviewer can independently transcribe the Clarity AD and GRADUATE I and II primary CDR-SB, PET and MRI ARIA-E facts, with the comparator, source population, visit, unit, confidence level and safety denominator. Compare their frozen transcription against these outputs, then adjudicate disagreements by source and record any amendments. Reproducing a new trial’s treatment contrast requires permission to use randomized arm data in a distinct cohort. If a partner can share placebo data only, the transferable check is the control trajectory, missingness and endpoint observation over the matched follow-up.

Credit ClinicalTrials.gov, the U.S. National Library of Medicine and the named study authors and submitters for source facts. The release adapts numeric facts and includes original annotations. Source material retains its own terms. [ClinicalTrials.gov terms and conditions](https://clinicaltrials.gov/about-site/terms-conditions).
