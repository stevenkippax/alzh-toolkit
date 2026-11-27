"""Render the amyloid PET timing test and its frozen replay."""

from alzh import __version__, amyloid_timing
from alzh.case_pages import REPO, esc, link, table

TITLE = "Does earlier amyloid lowering predict benefit?"
DESCRIPTION = "Compare final and early amyloid PET models in five Alzheimer’s trials and a held-out donanemab trial."
DATA_URL = "../data/amyloid-timing/"
LABELS = {
    "mean": "Development-trial average",
    "final_pet": "Final PET reduction",
    "final_plus_timing": "Final PET reduction plus timing",
    "week52_pet": "Week-52 PET alone",
}


def points(value):
    return f"{value:.3f}".replace("-", "−")


def render():
    fit, score, assets = amyloid_timing.bundle()
    observed = score["holdout"]
    model_rows = [
        (
            esc(LABELS[name]),
            points(values["blocked_mae"]),
            points(values["prediction"]),
            points(values["absolute_holdout_error"]),
        )
        for name, values in score["models"].items()
    ]
    model_table = table(
        ["Model", "Leave-one-drug-out MAE", "Held-out prediction", "Held-out error"],
        model_rows,
    )
    trial_rows = []
    for t in fit["features"]:
        ident = t["nct_id"]
        is_holdout = ident == fit["holdout"]
        url = observed["source_url"] if is_holdout else "../interventions/#" + ident
        trial_rows.append(
            (
                link(t["trial"], url),
                "Held out" if is_holdout else "Development",
                t["endpoint_week"],
                f'{t["week52_cl"]:.2f}',
                esc(t["week52_basis"]),
                f'{t["final_cl"]:.2f}',
                points(
                    observed["benefit_points"]
                    if is_holdout
                    else t["development_cdr_benefit"]
                ),
            )
        )
    trial_table = table(
        [
            "Trial",
            "Model use",
            "Final week",
            "Week-52 reduction (CL)",
            "Week-52 basis",
            "Final reduction (CL)",
            "CDR-SB benefit",
        ],
        trial_rows,
    )

    def download(filename, label):
        return f'<a href="{DATA_URL}{filename}" download>{esc(label)}</a>'

    citations = " · ".join(
        [
            link("Clarity AD", "https://doi.org/10.1056/NEJMoa2212948"),
            link("GRADUATE I and II", "https://doi.org/10.1056/NEJMoa2304430"),
            link("EMERGE and ENGAGE", "https://doi.org/10.14283/jpad.2022.30"),
            link("Phase 2 TRAILBLAZER-ALZ", "https://doi.org/10.1056/NEJMoa2100708"),
        ]
    )
    release = REPO + "/releases/tag/v" + __version__
    page = f"""<!doctype html><html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>{TITLE} · alzh.ai</title><meta name="description" content="{DESCRIPTION}">
<link rel="stylesheet" href="../workbench.css"></head><body><main id="amyloid-timing" class="shell case">
<p class="case-meta">Trial-level amyloid PET analysis</p><h1>{TITLE}</h1>
<p class="answer">Final PET reduction gave the closest estimate in the held-out donanemab trial. Adding the timing term moved the prediction farther from the observed outcome.</p>
<nav class="case-actions" aria-label="Amyloid analysis sections">
<a href="#model-comparison">Compare models</a><a href="#trial-inputs">Inspect trials</a><a href="#replay">Download and run</a>
</nav>
<section id="model-comparison">
<h2>Prediction in the held-out trial</h2>
<p>Phase 2 TRAILBLAZER-ALZ observed {observed["benefit_points"]:.2f} points less worsening on CDR-SB than placebo at week 76
(95% CI {points(observed["benefit_lower95"])} to {points(observed["benefit_upper95"])}).
CDR-SB was a secondary clinical measure. Each model was fitted using five trials across three other drugs.</p>
{model_table}
<p>Differences are in CDR-SB points. Positive benefit means less worsening than placebo. Final PET improved the development error by only {score["comparison"]["final_pet"]["blocked_mae_improvement"]:.3f} points compared with the trial average. The analysis plan required a {score["comparison_margin_points"]:.2f}-point improvement in both checks.</p>
</section>
<section id="trial-inputs">
<h2>Trial inputs</h2>
<p>PET reductions and clinical benefit compare the change in each active arm with its own placebo group. Timing measures how much lowering had occurred by week 52 relative to a straight line reaching the same final PET reduction.</p>
{trial_table}
<p>The holdout had greater early and final PET reduction than any development trial. Shifting the four chart-derived PET estimates by ±2 centiloids left the timing rule below its advancement threshold in all 16 combinations.</p>
<p>The plan was locked before fitting. The published holdout outcome surfaced during source lookup. The fitter uses only the development outcomes, and the scoring command reads the holdout clinical file separately.</p>
<p>{citations}</p>
</section>
<section id="replay">
<h2>Download and reproduce</h2>
<div class="downloads pilot-links">
{download("models.tsv", "Model results TSV")}
{download("trial-features.tsv", "Trial features TSV")}
{download("inputs/pet.tsv", "PET source rows")}
{download("heldout-score.json", "Scoring JSON")}
{download("SHA256SUMS.txt", "SHA-256 checksums")}
</div>
<pre><code>alzh evidence amyloid-timing fit --out ./amyloid-results
alzh evidence amyloid-timing score --out ./amyloid-results</code></pre>
<p class="pilot-links">{link("Toolkit release and evidence packet", release)} {link("Analysis plan", DATA_URL + "protocol.md")} {link("Source receipts", DATA_URL + "inputs/source-receipts.tsv")}</p>
<p><a href="../interventions/">Explore the 12-trial intervention release</a></p>
</section>
</main></body></html>"""
    return page, assets
