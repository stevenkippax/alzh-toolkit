"""Render the intervention release from its offline replay."""

from alzh import __version__, interventions
from alzh.case_pages import REPO, esc, link, table

TITLE = "Alzheimer’s intervention evidence"
DESCRIPTION = "Compare clinical outcomes, amyloid and other biomarkers, and harms across 12 randomized Alzheimer’s trials."
DECISIONS = {
    "met": "Met primary endpoint",
    "missed": "Missed primary endpoint",
    "safety": "Safety-primary study",
}
BASE = "../data/interventions/"
MISSING = "—"


def _shown(value):
    return MISSING if value is None else esc(value).replace("-", "−")


def _reported_p(value):
    return f"P {esc(value)}" if value.startswith("<") else f"P = {esc(value)}"


def _range(contrast):
    lo = contrast["ci_lower"]
    hi = contrast["ci_upper"]
    if lo is None or hi is None:
        return MISSING
    return f'{_shown(lo)} to {_shown(hi)} ({esc(contrast["ci_level"])}% CI)'


def _harm_count(harm):
    affected, denominator = harm["affected"], harm["denominator"]
    if affected is None or not denominator:
        return MISSING
    return f"{affected}/{denominator} ({100 * affected / denominator:.1f}%)"


def _source(source):
    return (
        link(source["kind"], source["url"])
        + "<small>"
        + esc(source["locator"])
        + "</small>"
    )


def _comparison(trials):
    views = []
    for trial in trials[:3]:
        (cdr,) = (e for e in trial["endpoints"] if e["key"] == "cdr-sb")
        (pet,) = (e for e in trial["endpoints"] if e["key"] == "amyloid-pet")
        (clinical,) = cdr["contrasts"]
        (biomarker,) = pet["contrasts"]
        aria = {
            h["arm"]: h for h in trial["harms"] if h["name"] == "ARIA-E (protocol MRI)"
        }
        views.append(
            f"""<article class="intervention-comparison">
<h3>{link(trial["name"], "#" + trial["id"])}</h3>
<p>{esc(trial["drug"].capitalize())} · {esc(trial["readout"])}</p>
<dl>
<dt>CDR-SB difference</dt><dd><strong>{_shown(clinical["estimate"])} points</strong><small>{_range(clinical)} · {_reported_p(clinical["p"])}</small></dd>
<dt>Amyloid PET difference</dt><dd><strong>{_shown(biomarker["estimate"])} centiloids</strong><small>{_range(biomarker)}</small></dd>
<dt>ARIA-E on MRI</dt><dd>{_harm_count(aria[clinical["arm"]])} vs {_harm_count(aria["placebo"])}<small>Active arm vs placebo</small></dd>
</dl>
<p class="intervention-decision" data-decision="{trial["decision"]}">{DECISIONS[trial["decision"]]}</p>
</article>"""
        )
    return "".join(views)


def _trial_card(trial):
    ident = trial["id"]
    names = {a["id"]: a["label"] for a in trial["arms"]}
    arm_rows = [
        (
            esc(a["label"]),
            esc(a["regimen"]),
            a["flow_count"],
            esc(a["flow_basis"]),
            _source(a["flow_source"]),
        )
        for a in trial["arms"]
    ]
    measure_rows, contrast_rows = [], []
    for e in trial["endpoints"]:
        label = f'{esc(e["name"])}<small>{esc(e["role"].capitalize())} · {esc(e["population"])}</small>'
        for m in e["measurements"]:
            uncertainty = ""
            if m["spread"] is not None and e["dispersion"]:
                uncertainty = (
                    f'<small>{esc(e["dispersion"])} {_shown(m["spread"])}</small>'
                )
            elif m["lower"] is not None and m["upper"] is not None:
                uncertainty = f'<small>{esc(e["dispersion"])} {_shown(m["lower"])} to {_shown(m["upper"])}</small>'
            measure_rows.append(
                (
                    label,
                    esc(m["visit"]),
                    esc(names[m["arm"]]),
                    _shown(m["denominator"]),
                    f'{_shown(m["value"])} {esc(e["unit"])}{uncertainty}<small>{esc(e["statistic"])}</small>',
                    _source(e["source"]),
                )
            )
        for c in e["contrasts"]:
            source = e.get("contrast_source", e["source"])
            population = e.get("contrast_population", e["population"])
            contrast_label = f'{esc(e["name"])}<small>{esc(e["role"].capitalize())} · {esc(population)}</small>'
            contrast_rows.append(
                (
                    contrast_label,
                    esc(e["visit"]),
                    esc(names[c["arm"]]),
                    f'{_shown(c["estimate"])} {esc(e["unit"])}',
                    _range(c),
                    _shown(c["p"]),
                    _source(source),
                )
            )
    harms = [
        (
            esc(h["name"]),
            esc(names[h["arm"]]),
            _harm_count(h),
            esc(h["window"]),
            _source(h["source"]),
        )
        for h in trial["harms"]
    ]
    terms = " ".join(
        [
            ident,
            trial["name"],
            trial["drug"],
            trial["category"],
            trial["mechanism"],
            trial["stage"],
            DECISIONS[trial["decision"]],
            trial["clinical_summary"],
            trial["biology_summary"],
            *(e["name"] for e in trial["endpoints"]),
            *(h["name"] for h in trial["harms"]),
        ]
    )
    notes = (
        "<p><strong>Daily function.</strong> The selected results have no separate daily-function scale. The CDR-SB includes function domains.</p>"
        if not any(e["domain"] == "function" for e in trial["endpoints"])
        else ""
    )
    pilot = (
        '<p><a href="../cases/trem2-replication/#invoke-2">Trace INVOKE-2 back to the MS4A–TREM2 genetics and experiment plan</a></p>'
        if ident == "NCT04592874"
        else ""
    )
    return f"""<details class="intervention-study" id="{ident}" data-search="{esc(terms)}" data-decision="{trial["decision"]}">
<summary><span><strong>{esc(trial["name"])}</strong><small>{esc(trial["drug"])} · {ident} · {esc(trial["readout"])}</small></span><span class="intervention-decision" data-decision="{trial["decision"]}">{DECISIONS[trial["decision"]]}</span></summary>
<div class="intervention-detail">
<p><strong>{esc(trial["phase"])} · {esc(trial["stage"])}</strong></p>
<p>{esc(trial["mechanism"])}</p>
<p><strong>Clinical.</strong> {esc(trial["clinical_summary"])} <strong>Biology.</strong> {esc(trial["biology_summary"])}</p>
<p>{esc(trial["interpretation"])}</p>
{notes}{pilot}
<p class="pilot-links">{link("Primary publication", trial["publication"])} {link("ClinicalTrials.gov", trial["registry_url"])} {link("Link to this trial", "#" + ident)}</p>
<h3>Trial arms</h3><p>{esc(trial["population_note"])}</p>
{table(["Arm", "Planned regimen", "N", "Basis", "Source"], arm_rows)}
<h3>Comparisons with placebo</h3>
{table(["Endpoint and population", "Visit", "Active arm", "Difference", "CI", "Reported P", "Source"], contrast_rows)}
<details class="intervention-measures"><summary>View arm measurements and analysis counts</summary>
{table(["Endpoint and population", "Visit", "Arm", "Analysis N", "Estimate", "Source"], measure_rows)}
</details>
<h3>Harms</h3>
{table(["Event", "Arm", "Participants affected", "Safety window", "Source"], harms)}
</div></details>"""


SCRIPT = r"""
(() => {
  const form = document.querySelector("#intervention-filters");
  const input = document.querySelector("#intervention-search");
  const decision = document.querySelector("#intervention-decision");
  const status = document.querySelector("#intervention-count");
  const empty = document.querySelector("#intervention-empty");
  const cards = [...document.querySelectorAll(".intervention-study")];
  const words = text => text.normalize("NFKD").toLowerCase().replace(/[^\p{L}\p{N}]+/gu, " ").trim();
  const terms = cards.map(card => words(card.dataset.search));
  const params = new URLSearchParams(location.search);
  input.value = params.get("q") || "";
  if ([...decision.options].some(option => option.value === params.get("result"))) {
    decision.value = params.get("result");
  }
  function filter(updateLocation) {
    const tokens = words(input.value).split(" ").filter(Boolean);
    let count = 0;
    cards.forEach((card, i) => {
      const show = tokens.every(token => terms[i].includes(token)) &&
        (!decision.value || card.dataset.decision === decision.value);
      card.hidden = !show;
      if (show) count++;
    });
    status.textContent = count === cards.length ? "All 12 trials" :
      count + (count === 1 ? " trial" : " trials") + " of " + cards.length;
    empty.hidden = count > 0;
    if (updateLocation) {
      const url = new URL(location.href);
      for (const [key, value] of [["q", input.value.trim()], ["result", decision.value]]) {
        if (value) url.searchParams.set(key, value);
        else url.searchParams.delete(key);
      }
      if (cards.some(card => card.hidden && "#" + card.id === url.hash)) url.hash = "intervention-trials";
      history.replaceState(null, "", url.href);
    }
  }
  function reveal() {
    const card = cards.find(card => "#" + card.id === location.hash);
    if (!card) return;
    if (card.hidden) {
      input.value = "";
      decision.value = "";
      filter(true);
    }
    card.open = true;
    requestAnimationFrame(() => card.scrollIntoView({block: "start"}));
  }
  form.hidden = false;
  filter(false);
  reveal();
  form.addEventListener("submit", event => {
    event.preventDefault();
    filter(true);
  });
  input.addEventListener("input", () => filter(true));
  decision.addEventListener("change", () => filter(true));
  document.querySelectorAll("[data-reset-interventions]").forEach(button => {
    button.addEventListener("click", () => {
      input.value = "";
      decision.value = "";
      filter(true);
      input.focus();
    });
  });
  window.addEventListener("hashchange", reveal);
})();
"""


def render():
    data = interventions.report()
    trials = data["trials"]
    forms = "".join(
        f'<option value="{code}">{label}</option>' for code, label in DECISIONS.items()
    )
    downloads = "".join(
        f'<a href="{BASE}{name}" download>{title}</a>'
        for name, title in [
            ("trials.tsv", "Trial designs"),
            ("arms.tsv", "Arms and doses"),
            ("measurements.tsv", "Arm measurements"),
            ("contrasts.tsv", "Placebo comparisons"),
            ("harms.tsv", "Harms"),
            ("report.json", "Full JSON"),
            ("source-receipts.json", "Source receipts"),
            ("SHA256SUMS", "SHA-256 checksums"),
        ]
    )
    repo = REPO + f"/tree/v{__version__}"
    page = f"""<!doctype html><html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>{TITLE} · alzh.ai</title><meta name="description" content="{DESCRIPTION}">
<link rel="stylesheet" href="../workbench.css"></head><body><main class="shell case" id="interventions">
<p class="case-meta">Randomized Alzheimer’s trials</p>
<h1>{TITLE}</h1><p class="answer">{DESCRIPTION}</p>
<nav class="case-actions" aria-label="Intervention evidence sections">
<a href="#intervention-trials">Search all 12 trials</a><a href="#intervention-data">Download tables and reproduce</a>
</nav>
<section id="lecanemab-gantenerumab">
<h2>Lecanemab and gantenerumab</h2>
<p>Both drugs lowered brain amyloid. Clarity AD met its clinical endpoint at 18 months. GRADUATE I and II missed theirs at week 116.</p>
<p>Each comparison uses its own randomized placebo group. Differences are active minus placebo. A smaller rise on the Clinical Dementia Rating–Sum of Boxes (CDR-SB) means less worsening.</p>
<div class="intervention-comparisons">{_comparison(trials)}</div>
<p class="related-finding"><a href="../amyloid-timing/">Test whether earlier amyloid lowering predicts benefit →</a></p>
</section>
<section id="intervention-trials">
<h2>Search the 12 trials</h2>
<p>Open any study for planned doses, arm estimates, placebo comparisons and harms. This selected set spans amyloid interventions and drugs that test immune mechanisms.</p>
<form id="intervention-filters" class="filters" hidden role="search" aria-label="Filter the 12 intervention trials">
<label class="control">Drug, study, endpoint or NCT ID
<input id="intervention-search" type="search" placeholder="e.g. gantenerumab, CDR-SB, TREM2" autocomplete="off"></label>
<label class="control">Primary result<select id="intervention-decision"><option value="">Any result</option>{forms}</select></label>
<button type="button" data-reset-interventions>Clear filters</button>
</form>
<p id="intervention-count" role="status" aria-live="polite">All 12 trials</p>
<p id="intervention-empty" hidden>Try a shorter term or <button type="button" data-reset-interventions>clear filters</button>.</p>
<div aria-label="Trial records">{''.join(_trial_card(trial) for trial in trials)}</div>
<p><a href="../followup/#trials">Search the broader 120-trial screen</a></p>
</section>
<section id="intervention-data">
<h2>Download and reproduce</h2>
<p>Registry values come from a pinned ClinicalTrials.gov API snapshot. Paper-only numbers and conflicts have table or figure locators. Each result keeps its original unit, analysis group and confidence level.</p>
<div class="downloads pilot-links">{downloads}</div>
<pre><code>alzh evidence interventions --out ./intervention-evidence</code></pre>
<p class="pilot-links">{link("Methods and column definitions", BASE + "methods.md")} {link("Toolkit release", repo + "#readme")}</p>
<p>These 12 trials are a curated research set. Use the estimates within each trial and check disease stage, follow-up, outcome scale and safety definitions before comparing patterns across studies.</p>
</section>
</main><script>{SCRIPT}</script></body></html>"""
    return page, interventions.bundle(data)
