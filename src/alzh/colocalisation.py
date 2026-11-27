"""Single-causal-variant regional colocalisation with Wakefield approximate Bayes factors."""

from __future__ import annotations

import math
from collections import Counter

from alzh.molecular import variant_key

METHOD = "https://doi.org/10.1371/journal.pgen.1004383"
REFERENCE = "https://github.com/chr1swallace/coloc/blob/27776b1bb14e19d1542798ac7477fa378fc2fc0d/R/claudia.R"
HYPOTHESES = [
    "Neither trait",
    "First trait only",
    "Second trait only",
    "Distinct variants",
    "Shared variant",
]
LIMITS = (
    "The model allows at most one causal variant for each trait in the selected window. "
    "Posteriors are conditional on retained, shared, non-palindromic SNPs and the stated priors. "
    "Study overlap can correlate estimation errors. A shared signal does not establish mediation."
)


def logadd(x, y):
    if x < y:
        x, y = y, x
    return x if y == -math.inf else x + math.log1p(math.exp(y - x))


def logsum(values):
    total = -math.inf
    for value in values:
        total = logadd(total, value)
    return total


def log_abf(beta, se, sd):
    ratio = (sd / se) ** 2
    return 0.5 * (-math.log1p(ratio) + ratio / (1 + ratio) * (beta / se) ** 2)


def posterior(first, second, p1, p2, p12):
    """Compute H3 over different variant pairs without subtracting nearly equal sums."""
    if not (0 < p1 < 1 and 0 < p2 < 1 and 0 < p12 <= min(p1, p2)):
        raise ValueError("Invalid per-SNP priors")
    if len(first) != len(second) or len(first) < 2:
        raise ValueError("At least two aligned SNPs are needed for H3")
    prefix = [-math.inf]
    for z in second:
        prefix.append(logadd(prefix[-1], z))
    suffix = -math.inf
    separate = -math.inf
    for i in reversed(range(len(first))):
        separate = logadd(separate, first[i] + logadd(prefix[i], suffix))
        suffix = logadd(suffix, second[i])
    both = logsum(a + b for a, b in zip(first, second))
    weights = [
        0,
        math.log(p1) + logsum(first),
        math.log(p2) + logsum(second),
        math.log(p1) + math.log(p2) + separate,
        math.log(p12) + both,
    ]
    denom = logsum(weights)
    return [math.exp(w - denom) for w in weights], both


def usable(rows):
    variants = {}
    duplicates = set()
    exclusions = Counter()
    for row in rows:
        key = variant_key(
            row["chromosome"],
            row["base_pair_location"],
            row["effect_allele"],
            row["other_allele"],
        )
        if key is None:
            exclusions["non_snv_or_palindromic"] += 1
            continue
        if key in variants or key in duplicates:
            exclusions["duplicate_key"] += 2 if key in variants else 1
            duplicates.add(key)
            variants.pop(key, None)
            continue
        try:
            # Never substitute P values or an odds ratio for a signed beta.
            beta, se = float(row["beta"]), float(row["standard_error"])
            if not math.isfinite(beta) or not math.isfinite(se) or se <= 0:
                raise ValueError
        except (KeyError, TypeError, ValueError):
            exclusions["missing_or_invalid_beta_se"] += 1
            continue
        variants[key] = (
            beta,
            se,
            row.get("rsid") or row.get("rs_id") or row.get("variant_id"),
        )
    return variants, dict(exclusions)


def coloc(first, second, *, sd1, sd2, p1=1e-4, p2=1e-4, p12=1e-5):
    if not all(math.isfinite(x) and x > 0 for x in (sd1, sd2)):
        raise ValueError(
            "Each effect prior SD must be finite and positive in that study's beta units"
        )
    if (first["assembly"], first["region"]) != (
        second["assembly"],
        second["region"],
    ) or first["assembly"] != "GRCh38":
        raise ValueError("The two studies must use the same GRCh38 interval")
    a, excluded1 = usable(first["rows"])
    b, excluded2 = usable(second["rows"])
    keys = sorted(a.keys() & b.keys())
    if len(keys) < 2:
        raise ValueError("Too few matched variants for regional colocalisation")
    if max(p1, p2) * len(keys) >= 1:
        raise ValueError(
            "Region contains too many SNPs for the supplied per-SNP priors; subdivide or specify smaller priors"
        )
    l1 = [log_abf(a[key][0], a[key][1], sd1) for key in keys]
    l2 = [log_abf(b[key][0], b[key][1], sd2) for key in keys]
    probs, both = posterior(l1, l2, p1, p2, p12)
    top = max(range(len(keys)), key=lambda i: l1[i] + l2[i])
    key = keys[top]

    def strongest(records):
        lead = max(records, key=lambda k: abs(records[k][0] / records[k][1]))
        return {
            "rsid": records[lead][2],
            "position": lead[1],
            "retained_in_both": lead in a and lead in b,
        }

    return dict(
        region=first["region"],
        n_disease=len(first["rows"]),
        n_protein=len(second["rows"]),
        n_shared=len(keys),
        p1=p1,
        p2=p2,
        p12=p12,
        sd_disease=sd1,
        sd_protein=sd2,
        **{f"h{i}": v for i, v in enumerate(probs)},
        diagnostics={
            "first_usable": len(a),
            "second_usable": len(b),
            "first_excluded": excluded1,
            "second_excluded": excluded2,
            "first_only": len(a) - len(keys),
            "second_only": len(b) - len(keys),
            "first_lead": strongest(a),
            "second_lead": strongest(b),
            "top_shared_variant": a[key][2],
            "top_shared_position": key[1],
            "snp_pp_conditional_h4": math.exp(l1[top] + l2[top] - both),
            "hypotheses": HYPOTHESES,
            "method": METHOD,
            "implementation_reference": REFERENCE,
            "interpretation": LIMITS,
        },
    )
