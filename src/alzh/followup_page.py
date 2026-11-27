"""Render the online and downloadable research explorer from the same evidence tables."""

import base64
import json
import re
from html import escape

from alzh import evidence, followup

LABELS = {
    "met": "Met",
    "missed": "Missed",
    "stopped_unresolved": "Stopped, efficacy unresolved",
    "indeterminate": "Indeterminate",
    "treatment_specific": "Treatment-specific",
    "outside_scope": "Outside core design",
}


def trial_detail(row):
    r = {k: escape(v) for k, v in row.items()}
    basis = f"<p>{r['decision_basis']}</p>" if r["decision_basis"] else ""
    source = (
        f' · <a href="{r["decision_source"]}">Decision source</a>'
        if r["decision_source"] != r["registry"]
        else ""
    )
    return f'''<article data-screen="{r["screen"]}" data-decision="{r["decision"]}"><details>
<summary><strong>{r["trial"]}</strong> · {r["title"]} <small>({LABELS[row["decision"]]})</small></summary>
<div><p>{r["screen_reason"]}</p>{basis}<p><strong>Registered primary outcomes</strong> · {r["primary_outcomes"]}</p>
<p><strong>Arms</strong> · {r["arms"]}</p><p><a href="{r["registry"]}">Registry and results</a>{source}</p></div></details></article>'''


def render(*, standalone=False):
    """Return the HTML and the named files exported alongside its public version."""
    data = followup.DATA
    trials = followup.table(data / "trial-adjudication.tsv")
    clinical = followup.trial_replay()
    stage = followup.saved_stage()
    trem2 = followup.trem2()
    assets = {
        name: (data / name).read_bytes()
        for name in (
            "trial-adjudication.tsv",
            "wang-selected-ms4a.tsv",
            "stage-runs.tsv",
            "trem2-other-markers.tsv",
            "trem2-search.tsv",
            "stage/rna-counts.tsv.gz",
            "stage/rna-qc.tsv",
            "stage/stage-donors.png",
            "stage/independent-audit.json",
            "stage/author-audit.json",
            "provenance/registry-protocols.json.gz",
            "provenance/external-files.tsv",
            "provenance/analysis-choices.md",
        )
    }
    for name, rows in [
        ("trial-predictions.tsv", clinical["predictions"]),
        ("stage-donors.tsv", stage["donors"]),
        ("stage-mirnas.tsv", followup.stage_rows(stage)),
    ]:
        assets[name] = evidence.tsv(rows).encode()
    for name, obj in [
        ("trial-replay.json", clinical),
        ("stage.json", stage),
        ("trem2.json", trem2),
    ]:
        assets[name] = (
            json.dumps(obj, ensure_ascii=False, indent=2, allow_nan=False) + "\n"
        ).encode()

    def url(name, mime_type):
        if standalone:
            return f"data:{mime_type};base64," + base64.b64encode(assets[name]).decode(
                "ascii"
            )
        return "../data/followup/" + name

    def download(label, name):
        return f'<a href="{url(name, "text/tab-separated-values")}" download="{name}">{escape(label)}</a>'

    metrics = []
    for key, title in [
        ("original_benchmark", "Published"),
        ("original_test_period", "Additional"),
        ("combined_same_period", "Combined"),
    ]:
        m = clinical["metrics"][key]
        metrics.append(
            f"<tr><td>{title}</td><td>{m['n']}</td><td>{m['met']}</td><td>{m['p']['brier']:.4f}</td><td>{m['base_rate']['brier']:.4f}</td></tr>"
        )
    primary = stage["primary"]
    fields = {
        "metrics": "".join(metrics),
        "trials": "".join(trial_detail(r) for r in trials),
        "plot": url("stage/stage-donors.png", "image/png"),
        "rna_effect": f"{primary['log2_cpm_difference']:+.2f}",
        "rna_p": f"{primary['p']:.5f}",
        "rna_q": f"{primary['q']:.5f}",
        "trial_download": download(
            "Download all 120 decisions", "trial-adjudication.tsv"
        ),
        "pred_download": download("Download 19 scored trials", "trial-predictions.tsv"),
        "donor_download": download(
            "Download 12 donor measurements", "stage-donors.tsv"
        ),
        "mirna_download": download("Download all 573 miRNAs", "stage-mirnas.tsv"),
        "wang_download": download(
            "Download 488 selected variants", "wang-selected-ms4a.tsv"
        ),
        "audit_download": download("Download the source audit", "trem2-search.tsv"),
        "version": followup.VERSION,
        "release": followup.RELEASE,
        "workbench": "https://map.alzh.ai/research/" if standalone else "../",
    }
    template = (data / "explorer.html.tmpl").read_text()
    return re.sub(r"\{\{([a-z_]+)\}\}", lambda m: fields[m.group(1)], template), assets
