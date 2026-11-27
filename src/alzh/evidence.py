"""Read and reproduce the small evidence packets distributed with alzh-toolkit."""

import argparse
import csv
import io
import json
import sys
from pathlib import Path

from alzh import clinical_validation, raw_mirna, trem2_replication

RELEASE = {
    "version": "0.3.0",
    "date": "2026-11-27",
    "source": "https://github.com/stevenkippax/alzh-toolkit/tree/v0.3.0",
}
DATA = Path(__file__).with_name("data") / "validation"
CASES = {
    "trem2": "Does the MS4A–TREM2 signal replicate?",
    "clinical": "Do drug mechanisms predict clinical benefit?",
    "rna": "Does lower miR-132-3p recur in a second brain cohort?",
}
SLUGS = {"trem2": "trem2-replication", "clinical": "trial-outcomes", "rna": "brain-rna"}
FILES = {
    "trem2": {"trem2-input.json": "Cohort estimates and source checksums"},
    "clinical": {
        "trial-endpoints.json": "All trial decisions and primary papers",
        "trial-crosscheck.tsv": "Registry checks on seven trials",
        "trial-screen.tsv": "Phase 3 registry screening queue",
    },
    "rna": {
        "rna-runs.tsv": "Run accessions and archive checksums",
        "rna-donors.png": "Donor-level miR-132-3p figure (PNG)",
        "rna-covariate-sensitivity.json": "Age, sex and RNA integrity sensitivity",
        "rna-qc.tsv": "Read and molecule counts by library",
        "rna-counts.tsv.gz": "All recounted miRNAs by library",
        "rna-author-audit.json": "Agreement with the deposited matrix",
        "human-mature.tsv": "Human mature reference sequences",
    },
}


def _analysis(case):
    if case == "trem2":
        return trem2_replication.analyse(
            json.loads((DATA / "trem2-input.json").read_text())
        )
    if case == "clinical":
        data = clinical_validation.analyse()
        with (DATA / "trial-screen.tsv").open() as f:
            screen = list(csv.DictReader(f, delimiter="\t"))
        data["registry_coverage"] = {
            "all_phase3_records_with_results": len(screen),
            "panel_members": sum(r["label_status"] == "paper reviewed" for r in screen),
            "with_classifiable_primary_p": sum(
                int(r["interpretable_primary_p_values"]) > 0 for r in screen
            ),
        }
        return data
    if case == "rna":
        result = raw_mirna.analyse()
        result["covariate_sensitivity"] = json.loads(
            (DATA / "rna-covariate-sensitivity.json").read_text()
        )
        return result
    raise ValueError(f"Unknown evidence case {case}")


def report(case):
    return {"release": RELEASE, **_analysis(case)}


def summary(case, obj):
    if case == "trem2":
        c = obj["combined"]
        return f"The A allele of rs1582763 was associated with higher CSF sTREM2 in both Gothenburg cohorts. Combined β {c['beta']:+.3f} (approximate 95% CI {c['ci_low']:+.3f} to {c['ci_high']:+.3f}, n={c['n']}). Full regional colocalisation remains unresolved in external cohorts."
    if case == "clinical":
        m = obj["metrics"]
        return f"The mechanism model scored {m['p']['brier']:.3f} on {obj['holdout']} later trial registrations. The historical base rate scored {m['base_rate']['brier']:.3f}. Lower Brier scores are better."
    first, external = (study["results"][0] for study in obj["studies"])
    return (
        f"MiR-132-3p was lower in AD temporal cortex ({first['log2_cpm_difference']:+.2f} log₂ CPM, "
        f"P = {first['p']:.4f}). The external prefrontal cohort pointed in the same direction "
        f"({external['log2_cpm_difference']:+.2f}, P = {external['p']:.3f})."
    )


def case_record(case, obj=None):
    obj = report(case) if obj is None else obj
    base = "https://map.alzh.ai/research/"
    return {
        "case": case,
        "release": RELEASE,
        "question": CASES[case],
        "finding": summary(case, obj),
        "limits": obj.get("scope") or obj["interpretation"],
        "url": base + "cases/" + SLUGS[case] + "/",
        "json": base + "data/validation/" + case + ".json",
        "tsv": base + "data/validation/" + case + ".tsv",
        "sources": obj["sources"],
    }


def table_rows(case, data):
    if case == "trem2":
        sources = {s["id"]: s["url"] for s in data["sources"]}
        return [
            {
                "cohort": r["cohort"],
                "variant": r["rsid"],
                "effect_allele": r["effect_allele"],
                "other_allele": r["other_allele"],
                "external_csf_beta": r["beta"],
                "ci_low": r.get("ci_low", ""),
                "ci_high": r.get("ci_high", ""),
                "se": r.get("se", ""),
                "association_p": r.get("p", ""),
                "cohort_n": r.get("n", ""),
                "association_obs_ct": r.get("association_row_obs_ct", ""),
                "assay_inventory_n": r.get("assay_inventory_n", ""),
                "western_csf_beta": r.get(
                    "western_beta",
                    data["comparison"]["western_beta"]
                    if r["rsid"] == "rs1582763"
                    else "",
                ),
                "eadb_ad_risk_beta": r.get(
                    "eadb_beta",
                    data["comparison"]["eadb_beta"] if r["rsid"] == "rs1582763" else "",
                ),
                "source": sources[r["source"]],
                "locator": r["locator"],
            }
            for r in [*data["cohorts"], *data["vanderbilt"], data["biofinder"]]
        ]
    if case == "clinical":
        return [
            {
                "trial": r["trial"],
                "drug": r["drug"],
                "mechanism": r["mechanism"],
                "first_registered": r["registered"],
                "label_publication": r["publication"],
                "clinical_endpoint": r["clinical_endpoint"],
                "endpoint_met": r["outcome"],
                "model_probability": r["p"],
                "historical_base_rate": r["base_rate"],
                "training_drugs": r["training_drugs"],
                "same_class_drugs": r["same_class_drugs"],
                "source": r["source"],
            }
            for r in data["predictions"]
        ]
    return [
        {
            "study": s["study"],
            "region": s["region"],
            "AD": s["cases"],
            "control": s["controls"],
            "miRNA": r["mirna"],
            "log2_CPM_difference": r["log2_cpm_difference"],
            "permutation_p": r["p"],
            "leave_one_out_min": r["leave_one_donor_out"][0],
            "leave_one_out_max": r["leave_one_donor_out"][1],
            "raw_read_depth_sensitivity": r["read_depth_sensitivity"],
        }
        for s in data["studies"]
        for r in s["results"]
    ]


def tsv(rows):
    f = io.StringIO()
    w = csv.DictWriter(f, fieldnames=rows[0], delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
    return f.getvalue()


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    if argv and argv[0] == "followup":
        from alzh.followup import main as followup_main

        return followup_main(argv[1:])
    if argv and argv[0] == "ms4a-trem2":
        from alzh.ms4a_pilot import main as pilot_main

        return pilot_main(argv[1:])
    if argv and argv[0] == "interventions":
        from alzh.interventions import main as interventions_main

        return interventions_main(argv[1:])
    if argv and argv[0] == "amyloid-timing":
        from alzh.amyloid_timing import main as timing_main

        return timing_main(argv[1:])
    p = argparse.ArgumentParser(
        prog="alzh evidence",
        description=__doc__,
        epilog="Use alzh evidence amyloid-timing --help for the held-out PET analysis, "
        "alzh evidence interventions --help for the 12-trial release, "
        "alzh evidence ms4a-trem2 --help for the regional pilot, "
        "or alzh evidence followup --help for the trial screen, ancestry results and GSE48552.",
    )
    p.add_argument(
        "case", choices=CASES, nargs="?", help="evidence question to reproduce"
    )
    p.add_argument("--format", choices=("text", "json", "tsv"), default="text")
    p.add_argument(
        "--recount",
        metavar="OUT",
        type=Path,
        help="recount all 29 public FASTQs into OUT (about 6 GB of downloads)",
    )
    p.add_argument(
        "--fastq-dir",
        type=Path,
        help="use existing accession.fastq.gz files for --recount",
    )
    p.add_argument(
        "--screen-db",
        type=Path,
        help="rebuild the unlabelled phase 3 screening queue from a map snapshot",
    )
    p.add_argument(
        "--score",
        metavar="TSV",
        type=Path,
        help="score your own trial and probability columns on the complete held-out set",
    )
    p.add_argument(
        "--mirna", help="look up any mature miRNA in the two cohort-wide screens"
    )
    p.add_argument(
        "--author-matrix",
        type=Path,
        help="recompute agreement from the original GSE309036 mature-count TSV.gz",
    )
    a = p.parse_args(argv)
    if a.author_matrix and a.case != "rna":
        p.error("--author-matrix requires the rna case")
    if a.score and (a.case != "clinical" or a.screen_db):
        p.error("--score requires the clinical case without --screen-db")
    if a.mirna and a.case != "rna":
        p.error("--mirna requires the rna case")
    if a.fastq_dir and not a.recount:
        p.error("--fastq-dir requires --recount")
    if a.recount and a.case != "rna":
        p.error("--recount requires the rna case")
    if a.screen_db and a.case != "clinical":
        p.error("--screen-db requires the clinical case")
    if a.screen_db:
        from contextlib import closing

        from alzh.research import read_db

        with closing(read_db(a.screen_db)) as db:
            rows = clinical_validation.screen_registry(db)
        sys.stdout.write(
            json.dumps(rows, indent=2) + "\n" if a.format == "json" else tsv(rows)
        )
        return 0
    if not a.case:
        for k, v in CASES.items():
            print(f"{k:<9} {v}")
        print(
            "\nRun alzh evidence <case> for the result, or add --format tsv for the underlying comparisons."
        )
        return 0
    if a.recount:
        raw_mirna.recount(a.recount, a.fastq_dir)
        obj = raw_mirna.analyse(a.recount, a.author_matrix)
    elif a.author_matrix:
        obj = raw_mirna.analyse(author_matrix=a.author_matrix)
    else:
        obj = report(a.case)
    if a.score:
        try:
            with a.score.open() as f:
                submitted = {}
                for row in csv.DictReader(f, delimiter="\t"):
                    if row["trial"] in submitted:
                        raise ValueError("Duplicate trial identifier: " + row["trial"])
                    submitted[row["trial"]] = float(row["probability"])
            result = clinical_validation.challenger(obj["predictions"], submitted)
        except (KeyError, ValueError, OSError) as err:
            p.error(str(err))
        print(json.dumps(result, indent=2, allow_nan=False))
        return 0
    if a.mirna:
        wanted = a.mirna.casefold().removeprefix("hsa-")
        found = [
            {"study": study["study"], **row}
            for study in obj["studies"]
            for row in study["screen"]
            if row["mirna"].casefold().removeprefix("hsa-") == wanted
        ]
        if not found:
            p.error(
                "No eligible feature with that name in either study. Search a mature miRBase name such as miR-132-3p."
            )
        sys.stdout.write(
            tsv(found) if a.format == "tsv" else json.dumps(found, indent=2) + "\n"
        )
        return 0
    if a.format == "json":
        print(json.dumps(obj, indent=2, ensure_ascii=False, allow_nan=False))
    elif a.format == "tsv":
        sys.stdout.write(tsv(table_rows(a.case, obj)))
    else:
        print(CASES[a.case] + "\n" + summary(a.case, obj) + "\n")
        print(obj.get("scope") or obj["interpretation"])
        print(
            f"\nSources and data: https://map.alzh.ai/research/cases/{SLUGS[a.case]}/"
        )
    return 0
