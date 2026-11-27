"""Replay an aggregate-data PET timing analysis with a held-out trial."""

import argparse
import csv
from hashlib import sha256
from io import StringIO
from itertools import product
import json
from pathlib import Path
from statistics import mean

ROOT = Path(__file__).resolve().parent / "data" / "amyloid-timing"
INPUTS = ROOT / "inputs"
HOLDOUT = "NCT03367403"
FEATURES = {
    "mean": (),
    "final_pet": ("final_cl",),
    "final_plus_timing": ("final_cl", "early_excess_cl"),
    "week52_pet": ("week52_cl",),
}
SCALE = 20.0
MARGIN = 0.05


def rows(name):
    with (INPUTS / name).open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def load():
    trials = {r["nct_id"]: r for r in rows("trials.tsv")}
    dev = [nct for nct, t in trials.items() if t["role"] == "development"]
    hold = [nct for nct, t in trials.items() if t["role"] == "holdout"]
    if len(dev) != 5 or hold != [HOLDOUT] or not set(dev).isdisjoint(hold):
        raise ValueError("Trial roles differ from the locked plan")
    if any(trials[n]["drug"] == trials[HOLDOUT]["drug"] for n in dev):
        raise ValueError("A held-out drug occurs in development")
    figures = {
        (r["nct_id"], int(r["visit_week"])): r for r in rows("figure-readings.tsv")
    }
    pet = {}
    for r in rows("pet.tsv"):
        key = (r["nct_id"], int(r["visit_week"]))
        if key in pet:
            raise ValueError(f"Duplicate PET estimate for {key}")
        mode = r["method"]
        if mode == "figure":
            c = figures[key]
            per_pixel = (float(c["axis_cl2"]) - float(c["axis_cl1"])) / (
                float(c["axis_y2"]) - float(c["axis_y1"])
            )
            contrast = (float(c["placebo_y"]) - float(c["active_y"])) * per_pixel
            pet[key] = round(contrast * 2) / 2
        elif mode == "published_contrast":
            pet[key] = -float(r["reported_active_minus_placebo_cl"])
        elif mode == "published_arm_means":
            pet[key] = float(r["placebo_change_cl"]) - float(r["active_change_cl"])
        else:
            raise ValueError(f"Unknown PET extraction method {mode!r}")
    cdr = {
        r["nct_id"]: -float(r["active_minus_placebo_points"])
        for r in rows("development-cdr.tsv")
    }
    if set(dev) != cdr.keys():
        raise ValueError("Fitting data must contain only the five development trials")
    return trials, dev, pet, cdr, tuple(figures)


def trial_features(nct, week, pet):
    measures = {w: value for (trial, w), value in pet.items() if trial == nct}
    final = measures[week]
    if 52 in measures:
        early, basis = measures[52], "measured"
    else:
        left = max(w for w in measures if w < 52)
        right = min(w for w in measures if w > 52)
        early = measures[left] + (measures[right] - measures[left]) * (52 - left) / (
            right - left
        )
        basis = f"interpolated between weeks {left} and {right}"
    return {
        "final_cl": final,
        "week52_cl": early,
        "week52_basis": basis,
        "early_excess_cl": early - final * 52 / week,
    }


def ridge(xs, ys):
    """Unpenalized intercept, one or two slopes, and fixed L2 penalty 1."""
    y_bar = mean(ys)
    x_bar = [mean(col) for col in zip(*xs)]
    if not x_bar:
        return y_bar, []
    columns = [[v - center for v in col] for col, center in zip(zip(*xs), x_bar)]
    rhs = [sum(x * (y - y_bar) for x, y in zip(col, ys)) for col in columns]
    diag = [1 + sum(x * x for x in col) for col in columns]
    if len(diag) == 1:
        slopes = [rhs[0] / diag[0]]
    else:
        off = sum(x * z for x, z in zip(*columns))
        det = diag[0] * diag[1] - off * off
        slopes = [
            (diag[1] * rhs[0] - off * rhs[1]) / det,
            (diag[0] * rhs[1] - off * rhs[0]) / det,
        ]
    return y_bar - sum(a * b for a, b in zip(x_bar, slopes)), slopes


def models(trials, dev, pet, cdr):
    inputs = {
        n: trial_features(n, int(t["endpoint_week"]), pet) for n, t in trials.items()
    }
    drugs = sorted({trials[n]["drug"] for n in dev})
    fitted = {}
    for name, feature_names in FEATURES.items():
        x = {n: [f[k] / SCALE for k in feature_names] for n, f in inputs.items()}

        def fit(subset):
            return ridge([x[n] for n in subset], [cdr[n] for n in subset])

        def predict(n, coefficients):
            intercept, slopes = coefficients
            return intercept + sum(a * b for a, b in zip(x[n], slopes))

        full = fit(dev)
        blocks = []
        for d in drugs:
            group = [n for n in dev if trials[n]["drug"] == d]
            fold = fit([n for n in dev if n not in group])
            estimates = [
                {"nct_id": n, "prediction": predict(n, fold), "observed": cdr[n]}
                for n in group
            ]
            blocks.append(
                {
                    "drug": d,
                    "trials": estimates,
                    "mae": mean(
                        abs(e["prediction"] - e["observed"]) for e in estimates
                    ),
                    "external_prediction": predict(HOLDOUT, fold),
                }
            )
        fold_predictions = [b["external_prediction"] for b in blocks]
        fitted[name] = {
            "intercept": full[0],
            "slopes_points_per_20_cl": dict(zip(feature_names, full[1])),
            "blocked_mae": mean(b["mae"] for b in blocks),
            "folds": blocks,
            "holdout_prediction": predict(HOLDOUT, full),
            "holdout_range_if_omitting_one_development_drug": [
                min(fold_predictions),
                max(fold_predictions),
            ],
        }
    return inputs, fitted


def fit_report(data):
    trials, dev, pet, cdr, _ = data
    inputs, fitted = models(trials, dev, pet, cdr)
    standardized = {n: cdr[n] * 78 / int(trials[n]["endpoint_week"]) for n in dev}
    _, scaled = models(trials, dev, pet, standardized)
    names = [
        "protocol.md",
        "inputs/trials.tsv",
        "inputs/pet.tsv",
        "inputs/figure-readings.tsv",
        "inputs/development-cdr.tsv",
    ]
    hashes = {name: sha256((ROOT / name).read_bytes()).hexdigest() for name in names}
    if hashes["protocol.md"] != (ROOT / "protocol.sha256").read_text().split()[0]:
        raise ValueError("The locked protocol changed")
    support = {}
    for label in ("final_cl", "week52_cl", "early_excess_cl"):
        training = [inputs[n][label] for n in dev]
        external = inputs[HOLDOUT][label]
        support[label] = {
            "development_min": min(training),
            "development_max": max(training),
            "holdout": external,
            "extrapolation": not min(training) <= external <= max(training),
        }
    return {
        "holdout": HOLDOUT,
        "protocol_locked_at": (ROOT / "protocol-locked-at.txt").read_text().strip(),
        "input_sha256": hashes,
        "feature_scale_cl": SCALE,
        "slope_l2_penalty": 1,
        "features": [
            dict(**t, **inputs[n], development_cdr_benefit=cdr.get(n))
            for n, t in trials.items()
        ],
        "support": support,
        "models": fitted,
        "cdr_scaled_to_78_weeks": scaled,
    }


def errors(fitted, observed):
    return {
        name: {
            "blocked_mae": m["blocked_mae"],
            "prediction": m["holdout_prediction"],
            "absolute_holdout_error": abs(m["holdout_prediction"] - observed),
        }
        for name, m in fitted.items()
    }


def comparison(error, fitted):
    result = {}
    for name, baseline in (("final_pet", "mean"), ("final_plus_timing", "final_pet")):
        dev = error[baseline]["blocked_mae"] - error[name]["blocked_mae"]
        hold = (
            error[baseline]["absolute_holdout_error"]
            - error[name]["absolute_holdout_error"]
        )
        positive = name != "final_plus_timing" or (
            fitted[name]["slopes_points_per_20_cl"]["early_excess_cl"] > 0
        )
        result[name] = {
            "baseline": baseline,
            "blocked_mae_improvement": dev,
            "holdout_error_improvement": hold,
            "passes": positive and dev >= MARGIN and hold >= MARGIN,
        }
    return result


def score_report(data, fixed):
    (clinical,) = rows("holdout-cdr.tsv")
    if clinical["nct_id"] != HOLDOUT:
        raise ValueError("Unexpected holdout outcome")
    actual = -float(clinical["active_minus_placebo_points"])
    trials, dev, pet, cdr, figures = data
    nominal = errors(fixed["models"], actual)
    sensitivity = {name: [] for name in FEATURES}
    comparisons = []
    for shifts in product((-2.0, 2.0), repeat=len(figures)):
        shifted = {
            **pet,
            **{key: pet[key] + shift for key, shift in zip(figures, shifts)},
        }
        _, fitted = models(trials, dev, shifted, cdr)
        scored = errors(fitted, actual)
        comparisons.append(comparison(scored, fitted))
        for name, row in scored.items():
            sensitivity[name].append(row)
    return {
        "holdout": {
            **clinical,
            "benefit_points": actual,
            "benefit_lower95": -float(clinical["upper95"]),
            "benefit_upper95": -float(clinical["lower95"]),
        },
        "models": nominal,
        "comparison_margin_points": MARGIN,
        "comparison": comparison(nominal, fixed["models"]),
        "cdr_scaled_to_78_weeks": errors(
            fixed["cdr_scaled_to_78_weeks"],
            actual * 78 / int(trials[HOLDOUT]["endpoint_week"]),
        ),
        "figure_sensitivity": {
            "scenarios": len(comparisons),
            "shift_cl_per_figure": 2,
            "ranges": {
                name: {
                    key: [min(r[key] for r in rs), max(r[key] for r in rs)]
                    for key in rs[0]
                }
                for name, rs in sensitivity.items()
            },
            "scenarios_passing_comparison": {
                name: sum(r[name]["passes"] for r in comparisons)
                for name in comparisons[0]
            },
        },
    }


def encode(data):
    return (
        json.dumps(data, ensure_ascii=False, indent=2, allow_nan=False) + "\n"
    ).encode()


def encode_tsv(data):
    out = StringIO()
    writer = csv.DictWriter(
        out, fieldnames=data[0], delimiter="\t", lineterminator="\n"
    )
    writer.writeheader()
    writer.writerows(data)
    return out.getvalue().encode()


def scored(data, fit):
    prediction_hash = sha256(encode(fit)).hexdigest()
    if prediction_hash != (ROOT / "predictions.sha256").read_text().split()[0]:
        raise ValueError("The prediction does not match the archived analysis")
    return {**score_report(data, fit), "prediction_sha256": prediction_hash}


def bundle():
    """Read pinned inputs and regenerate the released predictions and scores."""
    data = load()
    fit = fit_report(data)
    score = scored(data, fit)
    assets = {
        path.relative_to(ROOT).as_posix(): path.read_bytes()
        for path in sorted(ROOT.rglob("*"))
        if path.is_file()
    }
    assets.update(
        {
            "predictions.json": encode(fit),
            "heldout-score.json": encode(score),
            "trial-features.tsv": encode_tsv(fit["features"]),
            "models.tsv": encode_tsv(
                [dict(model=n, **m) for n, m in score["models"].items()]
            ),
        }
    )
    assets["SHA256SUMS.txt"] = "".join(
        f"{sha256(raw).hexdigest()}  {name}\n" for name, raw in sorted(assets.items())
    ).encode()
    return fit, score, assets


def main(argv=None):
    cli = argparse.ArgumentParser(
        prog="alzh evidence amyloid-timing", description=__doc__
    )
    cli.add_argument("step", choices=("fit", "score"))
    cli.add_argument("--out", default=Path("amyloid-results"), type=Path)
    args = cli.parse_args(argv)
    data = load()
    fit = fit_report(data)
    args.out.mkdir(parents=True, exist_ok=True)
    lock = args.out / "predictions-before-clinical-scoring.json"
    if args.step == "fit":
        lock.write_bytes(encode(fit))
        (args.out / "trial-features.tsv").write_bytes(encode_tsv(fit["features"]))
        for n, m in fit["models"].items():
            print(f"{n}: {m['holdout_prediction']:.4f} CDR-SB points")
    else:
        if lock.read_bytes() != encode(fit):
            raise SystemExit("Predictions differ from the locked inputs and methods")
        score = scored(data, fit)
        (args.out / "heldout-score.json").write_bytes(encode(score))
        (args.out / "model-results.tsv").write_bytes(
            encode_tsv([dict(model=n, **m) for n, m in score["models"].items()])
        )
        for n, m in score["models"].items():
            print(
                f"{n}: blocked MAE {m['blocked_mae']:.4f}, holdout error {m['absolute_holdout_error']:.4f}"
            )


if __name__ == "__main__":
    main()
