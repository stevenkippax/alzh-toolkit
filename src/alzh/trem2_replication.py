"""Audit the external MS4A–CSF sTREM2 comparisons at the authors' reported alleles."""

import math


def analyse(inputs):
    primary = inputs["gothenburg"]
    # Reconstruct SE from the full width, since the published intervals are rounded.
    weights = [((r["ci_high"] - r["ci_low"]) / 3.92) ** -2 for r in primary]
    beta = sum(r["beta"] * w for r, w in zip(primary, weights)) / sum(weights)
    se = sum(weights) ** -0.5
    return {
        "question": "Does the MS4A association with CSF sTREM2 recur outside the discovery cohorts?",
        "cohorts": primary,
        "combined": {
            "cohorts": len(primary),
            "n": sum(r["n"] for r in primary),
            "beta": beta,
            "se": se,
            "ci_low": beta - 1.96 * se,
            "ci_high": beta + 1.96 * se,
            "two_sided_p": math.erfc(abs(beta / se) / math.sqrt(2)),
            "method": "Inverse-variance fixed effect, with approximate SEs recovered from rounded 95% intervals. Assumes disjoint samples and a comparable effect scale in the two Gothenburg cohorts.",
        },
        "vanderbilt": inputs["vanderbilt"],
        "biofinder": inputs["biofinder"],
        "comparison": inputs["comparison"],
        "sources": inputs["sources"],
        "interpretation": "The same allele points towards higher soluble TREM2 in both Gothenburg cohorts. Vanderbilt independently supports the regional protein association using an antibody assay. External cohorts reported selected variants, which cannot establish the regional shared-causal-variant posterior or the direction of a treatment effect.",
    }
