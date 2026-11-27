"""Replay and test the prespecified MS4A–CSF sTREM2 regional comparison."""

import argparse
from collections import Counter, defaultdict
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path
import random
import subprocess
import tempfile

from alzh.colocalisation import coloc, log_abf, posterior
from alzh.molecular import variant_key
from alzh.sources.colocalisation import FULL_REGION, SETTINGS

DATA = Path(__file__).with_name("data") / "ms4a-pilot"
ANCHOR = "11:60254475:A:G"
START, END = 60004475, 60504475
PROTOCOL = "ms4a-trem2-v1"
PRIORS = (1e-6, 1e-5, 5e-5)
MIN_VARIANTS = 100
MIN_COVERAGE = 0.80
MAX_FREQ_DIFF = 0.15
MAX_LD_MISMATCH = 0.10
POSTERIOR_THRESHOLD = 0.80
FIELDS = (
    "chromosome",
    "base_pair_location",
    "effect_allele",
    "other_allele",
    "beta",
    "standard_error",
    "effect_allele_frequency",
)


def read_rows(path, required=FIELDS):
    opener = gzip.open if path.suffix == ".gz" else Path.open
    with opener(
        path, "rt" if path.suffix == ".gz" else "r", encoding="utf-8", newline=""
    ) as stream:
        table = csv.DictReader(stream, delimiter="\t")
        headers = table.fieldnames or []
        if len(headers) != len(set(headers)) or not set(required).issubset(headers):
            raise ValueError(
                f"{path.name} must have distinct headers including {', '.join(required)}"
            )
        rows = list(table)
    if any(None in row or any(row[key] is None for key in required) for row in rows):
        raise ValueError(f"{path.name} contains a ragged variant row")
    return rows


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def read_asset(name):
    return json.loads((DATA / name).read_text(encoding="utf-8"))


def discovery():
    """Replay the public retrospective calculation from the two archived regional slices."""
    provenance = read_asset("discovery-sources.json")
    windows = []
    for source in provenance["inputs"]:
        path = DATA / source["file"]
        if digest(path) != source["sha256"]:
            raise ValueError(f"Discovery slice checksum mismatch for {path.name}")
        windows.append(read_rows(path))
    results = []
    for name, radius, p12, sd1, sd2 in SETTINGS:
        lower, upper = 60254475 - radius, 60254475 + radius
        pair = [
            {
                "assembly": "GRCh38",
                "region": f"11:{lower}-{upper}",
                "rows": [
                    r for r in rows if lower <= int(r["base_pair_location"]) <= upper
                ],
            }
            for rows in windows
        ]
        results.append({"setting": name, **coloc(*pair, sd1=sd1, sd2=sd2, p12=p12)})
    return {
        "protocol": PROTOCOL,
        "status": "discovery_replay",
        "decision": "hold_for_independent_regional_data",
        "region": FULL_REGION,
        "provenance": provenance,
        "analyses": results,
    }


def harmonize(rows):
    """Use the alphabetically first forward-strand allele for signed betas and frequencies."""
    unique = {}
    seen = set()
    excluded = Counter()
    for row in rows:
        chrom = row["chromosome"].removeprefix("chr")
        try:
            pos = int(row["base_pair_location"])
        except ValueError:
            excluded["invalid_position"] += 1
            continue
        if chrom != "11" or not START <= pos <= END:
            excluded["outside_region"] += 1
            continue
        ea, oa = row["effect_allele"].upper(), row["other_allele"].upper()
        key = variant_key(chrom, pos, ea, oa)
        if key is None:
            excluded["non_snv_or_palindromic"] += 1
            continue
        ident = f"{chrom}:{pos}:{key[2][0]}:{key[2][1]}"
        if ident in seen:
            excluded["duplicate_identity"] += 1 + int(ident in unique)
            unique.pop(ident, None)
            continue
        seen.add(ident)
        try:
            beta, se, freq = (float(row[k]) for k in FIELDS[4:])
            if (
                not all(map(math.isfinite, (beta, se, freq)))
                or se <= 0
                or not 0 < freq < 1
            ):
                raise ValueError
        except ValueError:
            excluded["invalid_effect_or_frequency"] += 1
            continue
        if min(freq, 1 - freq) < 0.01:
            excluded["minor_allele_frequency_below_0.01"] += 1
            continue
        flip = ea != key[2][0]
        unique[ident] = (-beta if flip else beta, se, 1 - freq if flip else freq)
    return unique, dict(excluded)


def align(disease, csf):
    first, ex1 = harmonize(disease)
    second, ex2 = harmonize(csf)
    overlap = sorted(
        first.keys() & second.keys(), key=lambda key: (int(key.split(":")[1]), key)
    )
    aligned = [
        (key, *first[key], *second[key])
        for key in overlap
        if abs(first[key][2] - second[key][2]) <= MAX_FREQ_DIFF
    ]
    return aligned, {
        "usable_disease": len(first),
        "usable_csf": len(second),
        "n_aligned": len(aligned),
        "excluded_disease": ex1,
        "excluded_csf": ex2,
        "discordant_frequency_pairs": len(overlap) - len(aligned),
        "disease_coverage": len(aligned) / len(first) if first else 0,
        "csf_coverage": len(aligned) / len(second) if second else 0,
    }


def screen(aligned):
    if len(aligned) < 2:
        return []
    disease = [log_abf(b, se, 0.20) for _, b, se, *_ in aligned]
    csf = [log_abf(b, se, 0.15) for _, _, _, _, b, se, _ in aligned]
    return [
        {
            "p12": p,
            **{
                f"h{i}": q
                for i, q in enumerate(posterior(disease, csf, 1e-4, 1e-4, p)[0])
            },
        }
        for p in PRIORS
    ]


def fit_signals(aligned, config, root, rscript):
    if not all(config[t].get("ld") for t in ("disease", "csf")) or len(aligned) < 2:
        return None
    paths = [root / config[t]["ld"]["file"] for t in ("disease", "csf")]
    samples = [str(config[t]["n"]) for t in ("disease", "csf")]
    with tempfile.TemporaryDirectory(prefix="alzh-ms4a-") as folder:
        staged = Path(folder) / "aligned.tsv"
        write_aligned(staged, aligned)
        command = [
            rscript,
            "--vanilla",
            str(DATA / "fit.R"),
            str(staged),
            *map(str, paths),
            *samples,
            ANCHOR,
            ",".join(str(p) for p in PRIORS),
        ]
        proc = subprocess.run(command, capture_output=True, text=True, timeout=900)
    if proc.returncode:
        raise ValueError("LD analysis failed. " + proc.stderr.strip())
    return json.loads(proc.stdout)


def write_aligned(path, rows, ld_variants=None):
    with path.open("w", encoding="utf-8", newline="") as stream:
        table = csv.writer(stream, delimiter="\t", lineterminator="\n")
        fields = (
            "variant_id",
            "beta_disease",
            "se_disease",
            "eaf_disease",
            "beta_csf",
            "se_csf",
            "eaf_csf",
        )
        if ld_variants is None:
            table.writerow(fields)
            table.writerows(rows)
        else:
            table.writerow((*fields, "in_both_ld"))
            table.writerows((*row, int(row[0] in ld_variants)) for row in rows)


def interval(beta, se, frequency):
    return {
        "beta": beta,
        "se": se,
        "eaf": frequency,
        "ci95": [beta - 1.96 * se, beta + 1.96 * se],
    }


def decision(config, alignment, anchor, fitted):
    blockers = []
    overlap = config.get("overlap", {})
    if (
        any(
            overlap.get(k) != "none_confirmed"
            for k in ("csf_vs_discovery", "csf_vs_disease")
        )
        or not overlap.get("evidence", "").strip()
    ):
        blockers.append(
            "Confirm CSF cohort independence from Western discovery and the AD GWAS."
        )
    traits = [config[t] for t in ("disease", "csf")]
    for kind, trait in zip(("disease", "csf"), traits):
        if trait.get("ascertainment") != "all_qc_variants":
            blockers.append(f"Provide all QC-passing regional variants for {kind}.")
        ld = trait.get("ld") or {}
        if not ld.get("source", "").strip() or ld.get("ancestry") != trait.get(
            "ancestry"
        ):
            blockers.append(f"Document ancestry-matched signed LD for {kind}.")
    if not all(
        t.get("single_ancestry") is True and t.get("ancestry", "").strip()
        for t in traits
    ) or traits[0].get("ancestry") != traits[1].get("ancestry"):
        blockers.append("Provide comparable ancestry-specific summary statistics.")
    if traits[0].get("beta_units") != "log_odds" or traits[1].get("beta_units") != "sd":
        blockers.append(
            "Use log-odds disease effects and standard-deviation CSF effects."
        )
    if (
        not all(t.get("source", "").strip() for t in traits)
        or not traits[1].get("assay", "").strip()
    ):
        blockers.append("Document both source releases and the CSF assay.")
    variant_count = alignment["n_aligned"]
    if fitted is not None:
        variant_count = fitted["n_shared"]
    coverages = [
        variant_count / max(1, alignment["usable_" + name])
        for name in ("disease", "csf")
    ]
    if variant_count < MIN_VARIANTS or min(coverages) < MIN_COVERAGE or anchor is None:
        blockers.append(
            "Retain the A/G sentinel, at least 100 shared variants and 80% of each eligible panel."
        )
    if fitted is None:
        blockers.append(
            "Supply LD for both traits to resolve multiple regional signals."
        )
    elif not fitted["anchor_retained"] or not fitted["fits_converged"]:
        blockers.append("Resolve missing sentinel LD or nonconverging fine-maps.")
    elif max(fitted["ld_mismatch"]) > MAX_LD_MISMATCH or min(fitted["max_abs_z"]) < 4:
        blockers.append(
            "Review summary-statistic/LD consistency and regional signal strength."
        )
    if blockers:
        return {"action": "hold", "reasons": blockers}
    pairs = defaultdict(list)
    for pair in fitted["pairs"]:
        pairs[pair["disease_signal"], pair["csf_signal"]].append(pair)
    anchored = [
        rows
        for rows in pairs.values()
        if len(rows) == len(PRIORS) and all(row["disease_anchor"] for row in rows)
    ]
    strong_shared = any(
        all(row["csf_anchor"] and row["h4"] >= POSTERIOR_THRESHOLD for row in rows)
        for rows in anchored
    )
    concordant = anchor["disease"]["ci95"][1] < 0 < anchor["csf"]["ci95"][0]
    if strong_shared and concordant:
        return {
            "action": "prioritize_ms4a_vs_direct_agonism",
            "reasons": [
                "One sentinel-containing pair supports a shared signal across all priors, with concordant A-allele directions."
            ],
        }
    disease_sets = {rows[0]["disease_signal"] for rows in anchored}
    csf_sets = {rows[0]["csf_signal"] for rows in anchored}
    if (
        disease_sets
        and len(disease_sets) == fitted["disease_anchor_sets"]
        and len(csf_sets) == fitted["csf_sets"]
        and len(anchored) == len(disease_sets) * len(csf_sets)
        and all(row["h3"] >= POSTERIOR_THRESHOLD for rows in anchored for row in rows)
    ):
        return {
            "action": "deprioritize_shared_signal",
            "reasons": [
                "Every relevant, evaluated CSF signal supports a distinct variant across all priors."
            ],
        }
    if anchor["csf"]["ci95"][1] < 0:
        return {
            "action": "review_csf_assay_and_direction",
            "reasons": [
                "The independent cohort supports a lower CSF sTREM2 level per A allele."
            ],
        }
    return {
        "action": "hold",
        "reasons": [
            "No credible signal pair met the prespecified decision thresholds."
        ],
    }


def run(config, root, rscript="Rscript", audit=None):
    if (config.get("protocol"), config.get("assembly"), config.get("region")) != (
        PROTOCOL,
        "GRCh38",
        FULL_REGION,
    ) or config.get("forward_strand") is not True:
        raise ValueError(
            f"Manifest must declare {PROTOCOL}, forward-strand GRCh38, {FULL_REGION}"
        )
    mode = config.get("mode")
    if mode not in ("external", "synthetic"):
        raise ValueError("Manifest mode must be external or synthetic")
    traits = [config[name] for name in ("disease", "csf")]
    for trait in traits:
        if type(trait.get("n")) is not int or trait["n"] < 3:
            raise ValueError(
                "Each trait requires an integer sample size (effective N for disease)."
            )
    input_paths = [root / t["file"] for t in traits]
    aligned, metrics = align(*(read_rows(path) for path in input_paths))
    hit = next((row for row in aligned if row[0] == ANCHOR), None)
    anchor = (
        {"disease": interval(*hit[1:4]), "csf": interval(*hit[4:7])} if hit else None
    )
    fitted = fit_signals(aligned, config, root, rscript)
    result = decision(config, metrics, anchor, fitted)
    inputs = dict(zip(("disease", "csf"), ({"sha256": digest(p)} for p in input_paths)))
    for key in inputs:
        item = config[key]
        inputs[key]["metadata"] = item
        if item.get("ld"):
            inputs[key]["ld_sha256"] = digest(root / item["ld"]["file"])
    if audit:
        variants = set(fitted["retained_variants"]) if fitted is not None else None
        write_aligned(audit, aligned, variants)
    return {
        "protocol": PROTOCOL,
        "mode": mode,
        "region": FULL_REGION,
        "inputs": inputs,
        "overlap": config.get("overlap", {}),
        "alignment": metrics,
        "rs1582763_A": anchor,
        "single_signal_screen": screen(aligned),
        "multi_signal": fitted,
        "decision": (
            result
            if mode == "external"
            else {"action": "validation_control", "control_decision": result}
        ),
    }


def demo_inputs(root, scenario):
    """Write labeled simulated inputs that test both causal and distinct-variant branches."""
    positions = [60254475 + (i - 60) * 100 for i in range(120)]
    corr = 0.65
    config = {
        "protocol": PROTOCOL,
        "mode": "synthetic",
        "region": FULL_REGION,
        "assembly": "GRCh38",
        "forward_strand": True,
        "overlap": {
            "csf_vs_discovery": "none_confirmed",
            "csf_vs_disease": "none_confirmed",
            "evidence": "Artificial traits with separate seeded errors.",
        },
    }
    for name, lead, signed_z, extra, seed in (
        ("disease", 60, -15, 16, 494),
        ("csf", 60 if scenario == "shared" else 91, 14, 33, 136),
    ):
        rng = random.Random(seed)
        data_file = name + ".tsv"
        ld_file = name + "-ld.tsv"
        config[name] = {
            "file": data_file,
            "source": "Deterministic synthetic control",
            "n": 5000,
            "single_ancestry": True,
            "ancestry": "simulated",
            "ascertainment": "all_qc_variants",
            "beta_units": "log_odds" if name == "disease" else "sd",
            "assay": "simulated",
            "ld": {
                "file": ld_file,
                "source": "Synthetic AR(1)",
                "ancestry": "simulated",
            },
        }
        error = 0.0
        with (root / data_file).open("w", newline="", encoding="utf-8") as stream:
            writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
            writer.writerow(FIELDS)
            for i, pos in enumerate(positions):
                error = corr * error + math.sqrt(1 - corr**2) * rng.gauss(0, 0.55)
                z = (
                    signed_z * corr ** abs(i - lead)
                    + 8 * corr ** abs(i - extra)
                    + error
                )
                sign = -1 if (i % 3 == 0 and name == "csf") else 1
                alleles = ("A", "G") if sign > 0 else ("G", "A")
                writer.writerow(
                    (
                        "11",
                        pos,
                        *alleles,
                        z * 0.02 * sign,
                        "0.02",
                        "0.36" if sign > 0 else "0.64",
                    )
                )
        with (root / ld_file).open("w", newline="", encoding="utf-8") as stream:
            writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
            signs = [
                -1 if (i % 4 == 0 and name == "csf") else 1
                for i in range(len(positions))
            ]
            ids = [
                f"11:{pos}:{'A:G' if sign > 0 else 'G:A'}"
                for pos, sign in zip(positions, signs)
            ]
            writer.writerow(("variant_id", *ids))
            for i, (ident, sign) in enumerate(zip(ids, signs)):
                writer.writerow(
                    (
                        ident,
                        *(
                            sign * other * corr ** abs(i - j)
                            for j, other in enumerate(signs)
                        ),
                    )
                )
    return config


def main(argv=None):
    parser = argparse.ArgumentParser(
        prog="alzh evidence ms4a-trem2", description=__doc__
    )
    actions = parser.add_subparsers(dest="command", required=True)
    replay = actions.add_parser(
        "discovery", help="replay the archived public discovery comparison offline"
    )
    external = actions.add_parser(
        "run", help="analyse independent regional summary statistics and signed LD"
    )
    external.add_argument("manifest", type=Path)
    external.add_argument(
        "--audit", type=Path, help="save a TSV of the aligned effect and frequency rows"
    )
    demo = actions.add_parser(
        "demo", help="run an explicitly synthetic multiple-signal control"
    )
    demo.add_argument("scenario", choices=("shared", "distinct"))
    for command in (external, demo):
        command.add_argument(
            "--rscript", default="Rscript", help="R executable used for LD analysis"
        )
    for command in (replay, external, demo):
        command.add_argument(
            "--out", type=Path, help="write the JSON report to this path"
        )
    args = parser.parse_args(argv)
    try:
        if args.command == "discovery":
            report = discovery()
        elif args.command == "demo":
            with tempfile.TemporaryDirectory(prefix="alzh-ms4a-demo-") as folder:
                root = Path(folder)
                report = run(demo_inputs(root, args.scenario), root, args.rscript)
        else:
            config = json.loads(args.manifest.read_text(encoding="utf-8"))
            report = run(config, args.manifest.parent, args.rscript, args.audit)
    except (
        ValueError,
        OSError,
        KeyError,
        TypeError,
        subprocess.TimeoutExpired,
    ) as error:
        parser.error(str(error))
    content = json.dumps(report, indent=2, ensure_ascii=False, allow_nan=False) + "\n"
    if args.out:
        args.out.write_text(content, encoding="utf-8")
    else:
        print(content, end="")
    return 0
