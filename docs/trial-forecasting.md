# Trial results and forecast scoring

Fetch the Alzheimer Disease condition search for records with registry results. The API response, its release, retrieval date and digest are recorded. Each measure keeps its source arm IDs, population, units, time frame, denominators and strata. Analyses retain the reported p-value operators, effect estimates and confidence limits. A study can have multiple primary measures, and a measure can have multiple analyses. Group IDs belong to each outcome measure. Adverse events have their own arm IDs and time frames. The safety tables keep participant counts and numbers of events separate, including the denominator for each. Missing values stay missing. Look at the method, arms, ordering and scale before interpreting an estimate.

```sh
alzh fetch trial_results
alzh build
alzh forecast results NCT04994483
alzh forecast search-results ADAS --relation at_or_above_0.05 --limit 10
alzh forecast backtest --cutoff 2020-12-31
```

The Simufilam study, NCT04994483, reported a primary ADAS-Cog12 mean difference of −0.39 (95% CI −1.37 to 0.59, p = 0.4308). Other measures, including the companion ADCS-ADL endpoint, are separately retrievable. A missing test stays missing. A nominal p-value alone cannot establish efficacy or a trial-level verdict. [Registry results](https://clinicaltrials.gov/study/NCT04994483?tab=results)

The backtest uses every Phase 3 record in this search with an interpretable p-value from exactly one two-group superiority test for each primary measure. Its binary label is whether all those p-values fall below 0.05. The training prevalence gets one pseudo-observation per class. Training requires the last public revision to precede or equal cutoff. Held-out studies must have posted results for the first time after cutoff. The report includes denominators, every included study ID, calibration bins, Brier score and natural-log loss. The cohort is selected for reporting completeness. Its labels describe statistical reporting, and do not capture direction, multiplicity or missing studies.

## Enter a forecast

The distributed neutral reference contains three real questions and their adjudication rules. The probability is 0.5 in each case. Anyone can enter a model on the identical questions.

```sh
alzh forecast example > reference.json
jq '.slate' reference.json > entry.json
# Edit the forecaster, method and probabilities in entry.json.
alzh forecast seal entry.json entry.sealed.json
alzh forecast verify entry.sealed.json
alzh forecast canonical entry.sealed.json > entry.canonical.json
shasum -a 256 entry.canonical.json
alzh forecast resolve reference.json registry-observations.json
alzh forecast score reference.json registry-observations.json --compare entry.sealed.json
```

The seal commits to the SHA-256 of UTF-8 JSON with sorted object keys, no extra whitespace and no ASCII escaping. The entry includes its own calendar cutoff. A local seal checks integrity. To document that a forecast predates readout, independently publish the digest with a verifiable timestamp before the first public disclosure and retain the receipt. The canonical file can be fed directly to an independent timestamping tool such as OpenTimestamps. Verification with `--sha256 DIGEST` uses the independently obtained digest. New or modified entries after disclosure are ineligible for a prospective claim.

`resolve` checks first registry posting dates against prespecified deadlines. A missing posting remains pending while the deadline is open. Endpoint judgments require review of the linked protocol, primary population and multiplicity handling. Record a sourced decision with `adjudicate SEALED QUESTION_ID {0,1,void} OUTPUT --known-from DATE --source-url URL --reason TEXT`. A binary label requires public evidence dated by the deadline. Once the deadline passes, mark an inconclusive endpoint void. Use one set of nonoverlapping resolution files per scoring run. A repeated resolution, a cutoff change or a changed question invalidates the comparison. Pending and void questions stay out of probability scores and remain visible in coverage.

Data are from ClinicalTrials.gov, processed on the date in the source manifest. The toolkit normalizes the registry's outcome results and derives a nominal p-value comparison. Registry values may change with later versions. [ClinicalTrials.gov terms](https://clinicaltrials.gov/about-site/terms-conditions)

## Weekly registry check

The included GitHub Actions workflow verifies each packaged slate, refreshes the registry posting outcome and saves observations and scores as run artifacts. It can also run on demand. GitHub begins scheduling after the workflow reaches an enabled default branch. Clinical endpoint questions require a dated adjudication matching the prespecified rule. The operation leaves source history and frozen probabilities intact.

To compare your model, use the example’s questions, deadlines and cutoff, change the forecaster, method and probabilities, then seal that entry. Record an independent public timestamp before results become known. Pass its sealed JSON to `alzh forecast score REFERENCE.json OBSERVATIONS.json --compare YOUR_ENTRY.json`. Scores cover the same resolved questions. Pending and void outcomes are preserved.
