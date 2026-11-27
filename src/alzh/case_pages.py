"""Render citable, script-independent evidence pages and small, tabular downloads."""

import hashlib
from html import escape

from alzh import clinical_validation, evidence

C = evidence.CASES
SLUG = evidence.SLUGS
DATA = evidence.DATA
REPO = "https://github.com/stevenkippax/alzh-toolkit"
DESCRIPTIONS = {
    "trem2": "Compare the human genetic result with INVOKE-2 and see what evidence would change the next experiment.",
    "clinical": "Inspect the model score, each held-out prediction and the published trial endpoint.",
    "rna": "Compare two cortical regions and rerun the analysis from archived sequencing reads.",
}


def esc(v):
    return escape(str(v), quote=True)


def link(text, href):
    return f'<a href="{esc(href)}">{esc(text)}</a>'


def table(columns, rows):
    return (
        '<div class="table" tabindex="0" aria-label="Scrollable results"><table><thead><tr>'
        + "".join('<th scope="col">' + esc(c) + "</th>" for c in columns)
        + "</tr></thead><tbody>"
        + "".join(
            "<tr>" + "".join("<td>" + str(cell) + "</td>" for cell in row) + "</tr>"
            for row in rows
        )
        + "</tbody></table></div>"
    )


def overview():
    return (
        '<section id="evidence-start" aria-label="Research questions"><h2>Check a research finding</h2><div class="case-grid">'
        + "".join(
            '<a class="case-tile" href="cases/'
            + SLUG[k]
            + '/"><h3>'
            + esc(C[k])
            + "</h3><p>"
            + esc(DESCRIPTIONS[k])
            + '</p><span aria-hidden="true">→</span></a>'
            for k in C
        )
        + '</div><p><a href="interventions/">Compare clinical outcomes, biomarkers and harms across 12 randomized trials</a></p>'
        + '<p><a href="amyloid-timing/">Test whether earlier amyloid lowering predicts benefit</a></p>'
        + '<p><a href="followup/">Explore the 120-trial screen, GSE48552 recount and ancestry-specific TREM2 results</a></p></section>'
    )


def ms4a_experiment(trial, replay, revision):
    main = replay["analyses"][0]
    low, high = (
        f"{fun(r['h4'] for r in replay['analyses']):.3f}" for fun in (min, max)
    )
    result_url = "../../data/ms4a-pilot/"
    rows = [
        [
            row["dose_mg_kg"],
            f"{row['difference']:+.2f}",
            f"{row['lower95']:+.2f} to {row['upper95']:+.2f}",
            f"{row['registry_p']:.4f}",
        ]
        for row in trial["week96"]
    ]
    p = f"""<nav class="case-sections" aria-label="MS4A–TREM2 pilot sections">
<a href="#genetic-evidence">Human genetics</a><a href="#invoke-2">INVOKE-2 trial</a>
<a href="#next-experiment">Next experiment</a><a href="#regional-replication">Run the analysis</a>
</nav>
<section id="genetic-evidence"><h2>Human genetics</h2>
<p>The rs1582763 A allele tracks with higher CSF soluble TREM2 and lower risk in the EADB Alzheimer’s and proxy-dementia outcome. The public EADB–Western regional replay used {main['n_shared']:,} shared SNPs and gave a shared-signal posterior of {main['h4']:.3f} ({low}–{high} across seven prior and window settings). Both releases name ADNI and GR@ACE. Individual overlap is unknown.</p>
<p>The Gothenburg estimates below support the marker–protein association. The gap is independent regional evidence that the risk signal and the protein signal are shared.</p></section>
<section id="invoke-2"><h2>INVOKE-2 missed its primary clinical endpoint</h2>
<p>The phase 2 trial randomized {trial["participants_randomized"]} people with early Alzheimer’s. The TREM2 agonist AL002 engaged its target in the central nervous system. {esc(trial["target_engagement"])}</p>
<p>Week-96 change in CDR-SB, AL002 minus placebo. Lower values favour AL002. P values are from the registry.</p>"""
    p += table(["Dose (mg/kg)", "Difference in points", "95% CI", "Reported P"], rows)
    p += f"""<p>{esc(trial["safety"])}</p>
<p class="pilot-links">{link("Primary trial paper", trial["sources"]["paper"])} {link("ClinicalTrials.gov results", trial["sources"]["registry"])} {link("Open the atlas trial record", "../../?view=trials&id=NCT04592874")}</p></section>
<section id="next-experiment"><h2>What would change the next experiment?</h2>
<p class="callout"><strong>Current decision · Hold.</strong> Unfiltered, independent regional CSF sTREM2 statistics and matched signed linkage disequilibrium (LD) are needed for this decision.</p>
<dl class="pilot-decisions">
<dt>Prioritise a direct comparison in human microglia</dt>
<dd>Require rs1582763 in both 95% credible sets and at least 0.80 posterior for that shared signal under all three prespecified priors. The A-allele intervals must support higher CSF sTREM2 and lower AD risk, with confirmed cohort independence and passing data checks. Compare perturbation of the supported MS4A candidate with direct TREM2 agonism. Prespecify amyloid-β uptake per viable cell, measure soluble and surface TREM2 alongside it, and test whether the functional response depends on TREM2 across independent donor lines.</dd>
<dt>Redirect toward the MS4A effector</dt>
<dd>If every evaluated CSF signal paired to the sentinel-containing AD signal supports distinct variants across all priors with at least 0.80 posterior, prioritise resolving the MS4A effector gene. A precise opposite A-allele protein effect triggers an assay and allele-coding review.</dd>
<dt>Keep the decision open</dt>
<dd>Incomplete coverage, unresolved overlap, weak signals or prior-sensitive results call for more informative measurements. A cellular result that changes shed TREM2 alone leaves the intervention question open.</dd>
</dl></section>
<section id="regional-replication"><h2>Run the regional replication analysis</h2>
<p>Replay the archived, public discovery result offline from the installed toolkit.</p>
<pre><code>alzh evidence ms4a-trem2 discovery --out discovery.json</code></pre>
<p>Use the same command family with a filled manifest to audit allele alignment and fit multiple signals when both signed LD matrices are available.</p>
<pre><code>alzh evidence ms4a-trem2 run cohort.json --audit aligned.tsv --out replication.json</code></pre>
<p class="pilot-links">{link("Install the toolkit", REPO + "/tree/v" + revision)} {link("Protocol and file formats", result_url + "protocol.md")} {link("Input manifest template", result_url + "independent-manifest.example.json")} {link("Discovery replay JSON", result_url + "discovery-replay.json")}</p>
</section>"""
    return p


def trem2(d):
    c = d["combined"]
    body = '<h2 id="gothenburg">Same variant in Gothenburg</h2><p>Effect per A allele of rs1582763 on the study’s CSF sTREM2 scale. Both individual intervals touch or cross zero at the precision published.</p>'
    rows = [
        [
            r["cohort"],
            r["n"],
            f"{r['beta']:+.2f}",
            f"{r['ci_low']:.2f} to {r['ci_high']:.2f}",
        ]
        for r in d["cohorts"]
    ]
    rows.append(
        [
            "Combined (approximate)",
            c["n"],
            f"{c['beta']:+.3f}",
            f"{c['ci_low']:.3f} to {c['ci_high']:.3f}",
        ]
    )
    body += table(["Cohort", "People", "Effect", "95% interval"], rows)
    body += f"<p>{esc(c['method'])} Two-sided P = {c['two_sided_p']:.4f}. {link('Original forest plot, Figure 2A', d['sources'][0]['data_url'])}.</p>"
    b = d["biofinder"]
    body += "<h2>Regional variants in Vanderbilt and BioFINDER</h2><p>The same effect allele is shown for each source. Effect sizes use the respective study scales. The Western measurement is a CSF protein assay and EADB measures Alzheimer’s disease risk.</p>"
    rows = [
        [
            ("Vanderbilt" if r in d["vanderbilt"] else "BioFINDER"),
            r["rsid"],
            r["effect_allele"],
            f"{r['beta']:+.3f}",
            f"{r['p']:.3g}",
            (
                f"{r['western_beta']:+.3f}"
                if r["western_beta"] is not None
                else "Unavailable"
            ),
            f"{r['eadb_beta']:+.3f}",
        ]
        for r in [*d["vanderbilt"], b]
    ]
    body += table(
        [
            "Cohort",
            "Variant",
            "Allele",
            "External CSF effect",
            "P value",
            "Western CSF effect",
            "EADB risk effect",
        ],
        rows,
    )
    body += (
        "<p>Vanderbilt tested these four correlated variants in the same 135 people using an antibody assay. Two passed P &lt; 0.05. "
        + esc(b["note"])
        + "</p>"
    )
    body += (
        "<h2>What has replicated</h2><p>"
        + esc(d["interpretation"])
        + "</p><p>The original 98.0% shared-variant posterior used 1,300 variants in one discovery comparison. An equivalent independent estimate needs unfiltered regional CSF statistics and allele alignment across the window.</p><details><summary>How cohorts were counted</summary><p>"
        + esc(d["comparison"]["independence_basis"])
        + "</p><ul>"
        + "".join("<li>" + esc(s) + "</li>" for s in d["comparison"]["excluded"])
        + "</ul></details>"
    )
    return body


def clinical(d):
    m = d["metrics"]
    lo, hi = d["brier_difference_cluster_interval"]
    body = (
        "<h2>Can the model beat a simple baseline?</h2><p>At each first registration, the model could use only trials whose primary papers had already appeared. Every trial of the tested drug was withheld. The test covers "
        + str(d["holdout_drugs"])
        + " drugs, with "
        + str(d["holdout_positive"])
        + " successful trials among "
        + str(d["holdout"])
        + ".</p>"
    )
    body += table(
        ["Prediction", "Brier score ↓", "Log loss ↓", "AUROC ↑"],
        [
            [
                label,
                f"{m[k]['brier']:.3f}",
                f"{m[k]['log_loss']:.3f}",
                f"{m[k]['auroc']:.3f}",
            ]
            for k, label in [
                ("p", "Drug mechanism"),
                ("base_rate", "Historical drug base rate"),
                ("neutral", "Constant 50%"),
            ]
        ],
    )
    body += f"<p>The Brier score averages squared probability errors. The mechanism model’s difference from the historical baseline was {m['p']['brier'] - m['base_rate']['brier']:+.3f} (drug-resampled 95% interval {lo:+.3f} to {hi:+.3f}). This replay does not establish an advantage for the mechanism model.</p>"
    preds = {r["trial"]: r for r in d["predictions"]}
    body += """<details id="challenge"><summary>Score your own trial predictions</summary><p>Enter one probability from 0 to 1 for each held-out NCT. This retrospective comparison runs in your browser. Outcomes are already public.</p><p><a href="../../data/validation/trial-prediction-template.tsv">Download the prediction template</a></p><form id="score-form"><label for="score-input">Trial and probability, tab-separated</label><textarea id="score-input" rows="7" required></textarea><button type="submit" disabled>Score predictions</button></form><p id="score-result" role="status"></p></details>"""
    body += '<h2>Check a trial decision</h2><p>Search a drug name or NCT identifier. Each decision links to its registry record and primary paper. An empty prediction cell marks a trial first registered before the evaluation window.</p><div class="fields"><label for="trial-filter">Drug, endpoint or trial ID <input type="search" id="trial-filter" placeholder="e.g. aducanumab"></label><label for="evaluation-filter">Trials <select id="evaluation-filter" disabled><option value="all">All reviewed</option><option value="test">Held-out predictions</option></select></label></div><p id="trial-count" role="status"></p><div id="trial-table">'
    rows = []
    for r in sorted(
        clinical_validation.read_trials(), key=lambda x: (x["drug"], x["trial"])
    ):
        p = preds.get(r["trial"])
        rows.append(
            [
                esc(r["drug"])
                + "<br>"
                + link(
                    r["trial"],
                    "https://clinicaltrials.gov/study/" + r["trial"] + "?tab=results",
                ),
                esc(r["clinical_endpoint"]),
                "Met" if r["outcome"] else "Missed",
                f"{p['p']:.1%} / {p['base_rate']:.1%}" if p else "—",
                esc(r["reason"]) + " " + link("Paper", r["source"]),
            ]
        )
    body += (
        table(
            [
                "Drug and trial",
                "Primary clinical measure",
                "Outcome",
                "Model / baseline",
                "Decision and source",
            ],
            rows,
        )
        + "</div>"
    )
    cv = d["registry_coverage"]
    body += f"<h2>Which trials are missing?</h2><p>The curated panel contains {d['panel_size']} trials of {d['panel_drugs']} drugs. The separate snapshot inventory has {cv['all_phase3_records_with_results']} phase 3 or phase 2/3 registry records with posted results. {cv['panel_members']} overlap this panel. {cv['with_classifiable_primary_p']} inventory records have at least one interpretable primary P value. An unreviewed trial has no outcome label here.</p>"
    body += (
        "<p>"
        + link("Download the screening queue", "../../data/validation/trial-screen.tsv")
        + " · "
        + link(
            "Compare estimates and intervals against seven sets of registry results",
            "../../data/validation/trial-crosscheck.tsv",
        )
        + "</p>"
    )
    return (
        body
        + "<details><summary>Model specification and limitations</summary><p>"
        + esc(d["method"])
        + "</p><p>"
        + esc(d["scope"])
        + "</p></details>"
    )


def rna(d):
    body = "<h2>Donor-level results</h2><p>The primary comparison is miR-132-3p. Negative differences indicate lower median canonical miRNA abundance in AD. Each donor contributes one library.</p>"
    body += table(
        [
            "Region (AD / control)",
            "miRNA",
            "AD minus control, log₂ CPM",
            "Exact two-sided P",
            "Leave-one-donor-out range",
        ],
        [
            [
                esc(s["region"]) + f" ({s['cases']} / {s['controls']})",
                esc(r["mirna"].removeprefix("hsa-")),
                f"{r['log2_cpm_difference']:+.2f}",
                f"{r['p']:.3g}",
                f"{r['leave_one_donor_out'][0]:+.2f} to {r['leave_one_donor_out'][1]:+.2f}",
            ]
            for s in d["studies"]
            for r in s["results"]
        ],
    )
    body += '<figure class="donor-figure"><img loading="lazy" src="../../data/validation/rna-donors.png" alt="Individual donor log2 miR-132-3p counts per million in the temporal and prefrontal series. Medians and group sizes are reported in the table."><figcaption>Each point represents one donor. Horizontal bars mark the group medians.</figcaption></figure>'
    shared = set.intersection(
        *({row["mirna"] for row in study["screen"]} for study in d["studies"])
    )
    primary_q = [
        next(r["q"] for r in study["screen"] if r["mirna"] == d["primary"])
        for study in d["studies"]
    ]
    body += f"<p>In the full expression screen, the adjusted P values for miR-132-3p were {primary_q[0]:.3f} in temporal cortex and {primary_q[1]:.3f} in prefrontal cortex.</p>"
    found = [{r["mirna"]: r for r in study["screen"]} for study in d["studies"]]
    concordant = sum(
        all(g[m]["q"] <= 0.05 for g in found)
        and found[0][m]["log2_cpm_difference"] * found[1][m]["log2_cpm_difference"] > 0
        for m in shared
    )
    body += f"""<h2>Look up another miRNA</h2><p>{len(shared)} mature miRNAs passed the expression filter in both series. {concordant} had the same effect direction and a false discovery rate of 5% or less in each series. {esc(d["screen_method"])}</p>
<form id="mirna-form" class="fields"><label for="mirna-name">Mature miRNA name <input id="mirna-name" placeholder="e.g. miR-129-5p" required></label><button type="submit" disabled>Find miRNA</button></form><p id="mirna-result" role="status"></p><div id="mirna-rows"></div><p>{link("Download the complete miRNA screen (TSV)", "../../data/validation/mirna-screen.tsv")}</p>"""
    body += "<h2>From archived reads to counts</h2><p>The temporal series retains the QIAseq spacer and molecular barcode. We collapse identical mature insert and barcode pairs within each library. The prefrontal archive contains trimmed small-RNA inserts and supplies no molecular barcode.</p>"
    body += table(
        [
            "Study",
            "Archived reads",
            "Exact assigned reads",
            "Assigned units after deduplication where available",
            "Detected miRNAs",
        ],
        [
            [
                link(
                    s["study"],
                    "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=" + s["study"],
                ),
                f"{s['qc']['reads']:,}",
                f"{s['qc']['assigned']:,}",
                f"{s['qc']['molecules']:,}",
                s["quantified_mirnas"],
            ]
            for s in d["studies"]
        ],
    )
    adj = d["covariate_sensitivity"]
    body += f"<p>The temporal groups differed in sex composition ({adj['female_AD']}/10 female AD donors and {adj['female_control']}/9 female controls). After adjustment for age, sex and RNA integrity, the estimated mean AD–control difference was {adj['adjusted_mean_difference']:+.2f} log₂ CPM (HC3 95% interval {adj['ci95'][0]:+.2f} to {adj['ci95'][1]:+.2f}). The small sample limits precision. Comparable individual covariates were unavailable in the prefrontal series.</p>"
    first = d["studies"][0]
    cor = first["author_spearman"]
    body += f"<p>Across {cor['n']} matched temporal libraries, the median Spearman correlation with the deposited expression matrix was {cor['median']:.3f} (range {cor['range'][0]:.3f} to {cor['range'][1]:.3f}). Each correlation uses miRNAs detected by both pipelines in that donor. Archive MD5s, library coverage and gene-level counts are downloadable below.</p>"
    body += (
        "<p>"
        + link(
            "Download the authors’ count matrix",
            "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE309nnn/GSE309036/suppl/GSE309036_counts_all_mature.tsv.gz",
        )
        + " and pass it to <code>alzh evidence rna --author-matrix FILE</code> to recompute this agreement.</p>"
    )
    return (
        body
        + "<details><summary>Normalization, sensitivity and limitations</summary><p>"
        + esc(d["method"])
        + "</p><p>"
        + esc(d["scope"])
        + "</p><p>The TSV includes the sensitivity to using raw miRNA reads per million archive reads. The JSON also includes effects computed from the authors’ temporal-cortex matrix.</p></details>"
    )


def render(out, write, files):
    from alzh import __version__, amyloid_timing_page, followup_page, intervention_page, ms4a_pilot

    followup_dir = out / "followup"
    followup_dir.mkdir(parents=True, exist_ok=True)

    def asset(name, raw):
        path = out / "data" / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(raw)
        files[name] = {"bytes": len(raw), "sha256": hashlib.sha256(raw).hexdigest()}

    page, followup_assets = followup_page.render()
    (followup_dir / "index.html").write_text(page)
    for name, raw in followup_assets.items():
        asset("followup/" + name, raw)

    page, intervention_assets = intervention_page.render()
    intervention_dir = out / "interventions"
    intervention_dir.mkdir(parents=True, exist_ok=True)
    (intervention_dir / "index.html").write_text(page, encoding="utf-8")
    for name, raw in intervention_assets.items():
        asset("interventions/" + name, raw)

    page, timing_assets = amyloid_timing_page.render()
    timing_dir = out / "amyloid-timing"
    timing_dir.mkdir(parents=True, exist_ok=True)
    (timing_dir / "index.html").write_text(page, encoding="utf-8")
    for name, raw in timing_assets.items():
        asset("amyloid-timing/" + name, raw)

    summaries = {}
    for k, label in C.items():
        d = evidence.report(k)
        heading = esc(label)
        answer = esc(evidence.summary(k, d))
        write("validation/" + k + ".json", d)
        summaries[k] = evidence.case_record(k, d)
        asset(
            "validation/" + k + ".tsv", evidence.tsv(evidence.table_rows(k, d)).encode()
        )
        if k == "clinical":
            asset(
                "validation/trial-prediction-template.tsv",
                evidence.tsv(
                    [{"trial": r["trial"], "probability": ""} for r in d["predictions"]]
                ).encode(),
            )
        if k == "rna":
            screen_rows = [
                {
                    "study": s["study"],
                    "mirna": r["mirna"],
                    "donors_detected": r["detected_donors"],
                    "log2_CPM_difference": r["log2_cpm_difference"],
                    "p": r["p"],
                    "q": r["q"],
                }
                for s in d["studies"]
                for r in s["screen"]
            ]
            asset("validation/mirna-screen.tsv", evidence.tsv(screen_rows).encode())
        package_links = []
        for name, title in evidence.FILES[k].items():
            asset("validation/" + name, (DATA / name).read_bytes())
            package_links.append(
                "<li>" + link(title, "../../data/validation/" + name) + "</li>"
            )
        url = "https://map.alzh.ai/research/cases/" + SLUG[k] + "/"
        citation_version = __version__ if k == "trem2" else evidence.RELEASE["version"]
        citation = f"alzh.ai. {label} alzh-toolkit {citation_version}, evidence release 2026-11-27. {url}"
        sources = "".join(
            "<li>" + link(s["title"], s["url"]) + "</li>" for s in d["sources"]
        )
        visit = {
            "trem2": link(
                "Explore TREM2 in the molecular workbench",
                "../../?view=molecular&gene=TREM2",
            ),
            "clinical": link(
                "Explore registry endpoints and arms", "../../?view=trials"
            ),
            "rna": link(
                "Find other cell studies in the catalogue", "../../?view=atlas"
            ),
        }[k]
        body = {"trem2": trem2, "clinical": clinical, "rna": rna}[k](d)
        if k == "trem2":
            replay = ms4a_pilot.discovery()
            trial = ms4a_pilot.read_asset("invoke-2.json")
            write("ms4a-pilot/discovery-replay.json", replay)
            for name in (
                "invoke-2.json",
                "protocol.md",
                "independent-manifest.example.json",
            ):
                asset("ms4a-pilot/" + name, (ms4a_pilot.DATA / name).read_bytes())
            body = ms4a_experiment(trial, replay, __version__) + body
        extension = {
            "clinical": link(
                "Search the 120 additional trial decisions", "../../followup/#trials"
            ),
            "rna": link(
                "See the GSE48552 recount and donor data", "../../followup/#rna"
            ),
            "trem2": link(
                "Check the Wang and CABLE ancestry results", "../../followup/#trem2"
            ),
        }[k]
        upstream = {
            "trem2": link(
                "Compare credible sets in Open Targets",
                "https://platform-docs.opentargets.org/gentropy/colocalisation",
            ),
            "clinical": link(
                "Query all registered trials in AACT",
                "https://aact.ctti-clinicaltrials.org/landing",
            ),
            "rna": link(
                "Compare gene-level brain expression in Agora",
                "https://agora.adknowledgeportal.org/",
            ),
        }[k]
        page = f"""<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>{heading} · alzh.ai</title><meta name="description" content="{answer}"><link rel="stylesheet" href="../../workbench.css"><script defer src="../../case.js"></script></head><body>
<a class="skip" href="#result">Skip to result</a><header><div class="shell top"><a class="brand" href="../../"><b aria-hidden="true">✳</b> alzh.ai <span>research</span></a>{link("All research questions", "../../")}</div></header>
<main class="shell case" id="result"><p class="case-meta">Evidence release · 27 November 2026</p><h1>{heading}</h1><p class="answer">{answer}</p><div class="case-actions">{link("Download results TSV", "../../data/validation/" + k + ".tsv")} {link("Reproduce this result", "#reproduce")} {link("Sources", "#sources")}</div>
<p>{extension}</p>{body}<section id="reproduce"><h2>Reproduce this result</h2><p>The release contains the inputs for an offline replay. From an installed toolkit, run</p><pre><code>alzh evidence {k} --format json</code></pre>{"<p>To recount every library from the public FASTQs, run</p><pre><code>alzh evidence rna --recount ./rna-recount --format json</code></pre>" if k == "rna" else ""}
<p>{link("Install the release", REPO + "/tree/v" + evidence.RELEASE["version"] + "#readme")} · {link("Download result JSON", "../../data/validation/" + k + ".json")} · {link("File checksums", "../../data/manifest.json")}</p><ul>{"".join(package_links)}</ul></section>
<section id="sources"><h2>Sources and citation</h2><ul>{sources}</ul><p class="citation" id="citation">{esc(citation)}</p><button type="button" id="copy-cite" hidden>Copy citation</button><span role="status" id="copy-status"></span></section><p class="next">{visit} · {upstream}</p></main></body></html>"""
        dest = out / "cases" / SLUG[k] / "index.html"
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.write_text(page)
    write("case-index.json", summaries)
