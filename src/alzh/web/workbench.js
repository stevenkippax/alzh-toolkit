"use strict";
const $ = (id) => document.getElementById(id);
const views = {
  targets: "Compare genes",
  loci: "Target gaps",
  molecular: "Molecular evidence",
  brain: "Brain regulation",
  funding: "Funding",
  trials: "Trial results",
  history: "As of a date",
  benchmark: "Benchmarks",
  resources: "Data access",
  papers: "Published tables",
  atlas: "Cell studies",
};
const params = new URLSearchParams(location.search);
let view = Object.hasOwn(views, params.get("view"))
  ? params.get("view")
  : "start";
const panel = $("panel"),
  cache = new Map();
let manifest, sources;
function e(v) {
  return String(v ?? "—").replace(
    /[&<>"']/g,
    (c) =>
      ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;" })[
        c
      ],
  );
}
function num(v) {
  return v == null ? "—" : Number(v).toLocaleString("en-GB");
}
function sig(v) {
  return v == null ? "—" : Number(v).toPrecision(3);
}
function href(q) {
  return "?" + new URLSearchParams(q);
}
function link(text, url) {
  return '<a href="' + e(url) + '">' + e(text) + "</a>";
}
function urlSafe(url) {
  try {
    const u = new URL(url);
    return ["https:", "http:"].includes(u.protocol) ? u.href : "#";
  } catch {
    return "#";
  }
}
function ext(text, url) {
  return link(text, urlSafe(url));
}
function nav(q) {
  return link(
    q.label,
    href(Object.fromEntries(Object.entries(q).filter(([k]) => k !== "label"))),
  );
}
function data(name) {
  if (!cache.has(name))
    cache.set(
      name,
      fetch("data/" + name)
        .then((r) => {
          if (!r.ok) throw Error("Could not load " + name);
          return r.json();
        })
        .catch((err) => {
          cache.delete(name);
          throw err;
        }),
    );
  return cache.get(name);
}
function setParam(key, value) {
  if (value) params.set(key, value);
  else params.delete(key);
  params.set("view", view);
  history.replaceState(null, "", href(params));
}
function head(title, body) {
  panel.innerHTML =
    "<h2>" + e(title) + "</h2><p class=intro>" + e(body) + "</p>";
}
function exportLinks(name, cmd) {
  return (
    '<div class="actions">' +
    link("Download JSON", "data/" + name) +
    "<code>" +
    e(cmd) +
    "</code></div>"
  );
}
function empty(msg) {
  return '<p class="empty">' + e(msg) + "</p>";
}
function table(headers, rows) {
  if (!rows.length) return empty("No matching records in this snapshot.");
  return (
    '<div class="table"><table><thead><tr>' +
    headers.map((x) => '<th scope="col">' + e(x) + "</th>").join("") +
    "</tr></thead><tbody>" +
    rows
      .map(
        (cols) =>
          "<tr>" + cols.map((x) => "<td>" + x + "</td>").join("") + "</tr>",
      )
      .join("") +
    "</tbody></table></div>"
  );
}
function field(label, id, value = "", type = "search") {
  return (
    "<label>" +
    e(label) +
    '<input id="' +
    id +
    '" type="' +
    type +
    '" value="' +
    e(value) +
    '"></label>'
  );
}
function select(label, id, options, current) {
  return (
    "<label>" +
    e(label) +
    '<select id="' +
    id +
    '">' +
    options
      .map(
        ([v, t]) =>
          '<option value="' +
          e(v) +
          '"' +
          (v === current ? " selected" : "") +
          ">" +
          e(t) +
          "</option>",
      )
      .join("") +
    "</select></label>"
  );
}
function source(id) {
  const s = sources.find((x) => x.source_id === id);
  return s ? ext(s.name, s.url) : e(id);
}
function sliced(out, draw, limit = 35) {
  let n = limit;
  const render = () => {
    out.innerHTML = draw(n);
    const b = out.querySelector("[data-more]");
    if (b)
      b.onclick = () => {
        n += limit;
        render();
      };
  };
  render();
}
function more(n, total) {
  return n < total
    ? '<button class="more" data-more>Show more (' +
        num(total - n) +
        " remaining)</button>"
    : "";
}
function bindFilter(rows, inputs, fn, draw) {
  function apply() {
    const match = rows.filter(fn);
    sliced(
      $("rows"),
      (n) =>
        '<p class="count">' +
        num(match.length) +
        " matching records</p>" +
        draw(match.slice(0, n)) +
        more(n, match.length),
    );
  }
  inputs.forEach(
    (id) =>
      ($(id).oninput = () => {
        setParam(id, $(id).value);
        apply();
      }),
  );
  apply();
}
function symbolLink(g) {
  return nav({
    view: "molecular",
    gene: g.symbol,
    label: g.symbol || g.gene_id,
  });
}
async function compare() {
  const genes = await data("targets.json");
  head(
    "Compare the evidence for your genes",
    "Enter up to twelve symbols or Ensembl IDs. Compare genetic support, molecular contexts and recorded trial links using the same definitions.",
  );
  panel.insertAdjacentHTML(
    "beforeend",
    '<form id="find" class="fields">' +
      field(
        "Gene symbols or Ensembl IDs",
        "genes",
        params.get("genes") ?? "TREM2, SORL1, BIN1",
      ) +
      '<button>Compare genes</button></form><div id="rows"></div>',
  );
  function apply() {
    const ids = [
      ...new Set(
        $("genes")
          .value.toUpperCase()
          .split(/[\s,]+/)
          .filter(Boolean),
      ),
    ];
    if (ids.length > 12) {
      $("rows").innerHTML = empty("Enter up to twelve identifiers.");
      return;
    }
    const found = ids.flatMap((id) =>
      genes.filter((g) => g.symbol?.toUpperCase() === id || g.gene_id === id),
    );
    const missing = ids.filter(
      (id) =>
        !found.some((g) => g.symbol?.toUpperCase() === id || g.gene_id === id),
    );
    $("rows").innerHTML =
      (missing.length ? empty("No gene match for " + missing.join(", ")) : "") +
      table(
        [
          "Gene",
          "Top gene at supported loci",
          "Most study groups at one locus",
          "QTL contexts",
          "Mapped drugs",
          "Linked trials",
          "Indexed papers",
        ],
        found.map((g) => [
          symbolLink(g),
          num(g.supported_loci),
          num(g.most_groups),
          num(g.n_coloc_contexts),
          num(g.n_drugs),
          num(g.linked_trials),
          num(g.n_papers),
        ]),
      ) +
      "<p>QTL contexts count biosamples with H4 ≥ 0.8 or CLPP ≥ 0.01. Trial links require a registry intervention mapped to a drug acting on the gene. Blank paper counts mean coverage is unavailable.</p>" +
      exportLinks("targets.json", "alzh compare " + ids.join(" "));
  }
  $("find").onsubmit = (ev) => {
    ev.preventDefault();
    setParam("genes", $("genes").value);
    apply();
  };
  apply();
}
async function gaps() {
  const rows = await data("loci.json");
  head(
    "Which supported loci have a drug link?",
    "Each row starts with a genomic region supported by at least two first-author groups. Follow the model’s leading gene and see whether the map links it to a drug or registry trial.",
  );
  panel.insertAdjacentHTML(
    "beforeend",
    '<div class="fields">' +
      field("Gene, locus or lead variant", "q", params.get("q") || "") +
      select(
        "Drug coverage",
        "coverage",
        [
          ["all", "All supported loci"],
          ["none", "No mapped drug"],
          ["some", "With a mapped drug"],
        ],
        params.get("coverage") || "all",
      ) +
      '</div><div id="rows"></div><div class="actions">' +
      link("Download all loci (TSV)", "data/loci.tsv") +
      link("All loci (JSON)", "data/loci.json") +
      "<code>alzh opportunities</code></div><p>First-author groups can share participants. Missing links depend on ChEMBL target coverage and intervention-name matching.</p>",
  );
  bindFilter(
    rows,
    ["q", "coverage"],
    (r) =>
      [r.symbol, r.locus_id, r.lead_variant_id]
        .join(" ")
        .toLowerCase()
        .includes($("q").value.toLowerCase()) &&
      ($("coverage").value === "all" ||
        (r.mapped_drugs != null &&
          ($("coverage").value === "none") === !r.mapped_drugs)),
    (r) =>
      table(
        [
          "Locus",
          "Top candidate",
          "Study groups",
          "L2G",
          "Mapped drugs",
          "Linked trials",
          "NIH title matches",
        ],
        r.map((x) => [
          link(
            x.locus_id,
            manifest.map_base + "locus/" + encodeURIComponent(x.locus_id) + "/",
          ),
          symbolLink(x),
          num(x.n_groups),
          sig(x.top_gene_score),
          num(x.mapped_drugs),
          num(x.linked_trials),
          x.nih_title_matches == null
            ? "—"
            : nav({
                view: "funding",
                gene: x.symbol,
                label: String(x.nih_title_matches),
              }),
        ]),
      ),
  );
}
async function molecular() {
  const genes = await data("molecular-index.json");
  head(
    "Molecular evidence for a gene",
    "Inspect rare-variant burden, brain cell expression QTLs and measured CSF assay targets. Effect alleles, units and sources belong to their individual analyses.",
  );
  panel.insertAdjacentHTML(
    "beforeend",
    '<form class="fields" id="find">' +
      field(
        "Gene symbol or Ensembl ID",
        "gene",
        params.get("gene") || "TREM2",
      ) +
      '<button>Find evidence</button></form><div id="rows"></div>',
  );
  $("find").onsubmit = (ev) => {
    ev.preventDefault();
    location.search = href({ view, gene: $("gene").value });
  };
  const q = $("gene").value.trim().toUpperCase();
  const matches = genes.filter(
    (g) => g.symbol?.toUpperCase() === q || g.gene_id === q,
  );
  if (matches.length !== 1) {
    $("rows").innerHTML = matches.length
      ? table(
          ["Choose the Ensembl gene"],
          matches.map((g) => [
            nav({ view, gene: g.gene_id, label: g.gene_id }),
          ]),
        )
      : empty(
          "No molecular or map record for this identifier. Try TREM2, SORL1 or BIN1.",
        );
    return;
  }
  const g = matches[0];
  const key = "molecular/" + g.gene_id.slice(-2) + ".json";
  const group = Object.hasOwn(manifest.files, key)
    ? (await data(key))[g.gene_id] || {}
    : {};
  const assays = group.csf_assays || [];
  const qtls = group.brain_eqtl || [],
    burden = group.exome_burden || [],
    safety = group.gene_constraint || [];
  $("rows").innerHTML =
    "<h3>" +
    e(g.symbol) +
    " · " +
    e(g.name) +
    '</h3><div class="actions">' +
    nav({ view: "targets", genes: g.symbol, label: "Compare this gene" }) +
    nav({ view: "brain", q: g.symbol, label: "Find enhancer links" }) +
    "</div>" +
    "<h3>Rare-variant burden</h3><p>Each mask selects a class of variants. Beta is the study’s reported effect estimate.</p>" +
    table(
      ["Mask", "Beta", "SE", "p", "Cumulative minor allele count", "Source"],
      burden.map((r) => [
        e(r.mask),
        sig(r.beta),
        sig(r.se),
        sig(r.pvalue),
        num(r.cmac),
        source(r.source_id),
      ]),
    ) +
    '<h3>Brain cell eQTLs</h3><p>Allelic associations with expression. A shared causal variant and a therapeutic direction require separate evidence.</p><div id="qtls"></div>' +
    (g.symbol === "TREM2" ? '<p class="callout"><a href="cases/trem2-replication/">Check the independent TREM2 replication cohorts</a></p>' : "") +
    (group.molecular_directions?.length
      ? "<h3>Expression on the AD risk allele</h3><p>Allele-matched risk and expression associations. A shared lead supports a follow-up test of mechanism.</p>" +
        table(
          [
            "Cell type",
            "Variant",
            "Risk allele",
            "Expression on risk allele",
            "Risk study",
          ],
          group.molecular_directions.map((r) => [
            e(r.cell_type),
            e(r.rsid),
            e(r.ad_risk_allele),
            e(r.expression_direction),
            ext(r.study_id, "https://www.ebi.ac.uk/gwas/studies/" + r.study_id),
          ]),
        )
      : "") +
    (group.risk_window_stats?.length
      ? "<h3>Measured Alzheimer’s risk associations</h3><p>Prespecified variant lookups in the indexed EADB summary statistics. A trans-locus comparison can sit on a different chromosome from the protein’s gene.</p>" +
        table(
          ["Variant", "Selection", "Effect allele", "Beta", "p", "Source"],
          group.risk_window_stats.map((r) => [
            e(r.rsid),
            e(r.selection),
            e(r.effect_allele),
            sig(r.beta),
            sig(r.pvalue),
            ext(r.study_id, "https://www.ebi.ac.uk/gwas/studies/" + r.study_id),
          ]),
        )
      : "") +
    (group.csf_protein_qtl?.length
      ? "<h3>Measured CSF protein associations</h3>" +
        table(
          ["Analyte", "Variant", "Effect allele", "Beta", "p", "Study"],
          group.csf_protein_qtl.map((r) => [
            e(r.trait),
            e(r.rsid || r.pos),
            e(r.effect_allele),
            sig(r.beta),
            sig(r.pvalue),
            ext(r.study_id, "https://www.ebi.ac.uk/gwas/studies/" + r.study_id),
          ]),
        )
      : "") +
    "<h3>CSF protein assays</h3><p>Assay titles are matched to reviewed UniProt protein names. Each accession opens the original catalogue study.</p>" +
    table(
      ["Study", "Assay", "Source"],
      assays.map((r) => [
        ext(r.study_id, "https://www.ebi.ac.uk/gwas/studies/" + r.study_id),
        e(r.trait),
        source(r.source_id),
      ]),
    ) +
    (group.drug_label_safety?.length
      ? "<h3>Drug labels linked through target annotations</h3>" +
        table(
          ["Product", "Boxed warning", "Label date"],
          group.drug_label_safety.map((r) => [
            ext(r.brand, r.url),
            r.boxed_warning_present ? "Present" : "No boxed section",
            e(r.effective_date),
          ]),
        )
      : "") +
    (safety.length
      ? "<h3>Human loss-of-function constraint</h3>" +
        table(
          ["Observed / expected", "Upper bound (LOEUF)", "Source"],
          safety.map((r) => [sig(r.lof_oe), sig(r.loeuf), source(r.source_id)]),
        ) +
        "<p>LOEUF quantifies depletion of predicted loss-of-function variants in population exomes. Lower values suggest stronger constraint.</p>"
      : "") +
    '<div class="actions"><code>alzh molecular ' +
    e(g.symbol) +
    "</code>" +
    link("All CSF assays", "data/assays.json") +
    "</div>";
  if (g.symbol === "TREM2") {
    const runs = await data("regional-coloc.json"),
      primary = runs.find((x) => x.analysis_id === "main");
    if (primary) {
      const alternate = runs.filter((r) =>
        r.analysis_id.startsWith("alternate_aptamer_"),
      );
      const values = runs
        .filter((r) => !r.analysis_id.startsWith("alternate_aptamer_"))
        .map((r) => r.h4);
      const assays = alternate.length
        ? "<h4>Does the result depend on the assay?</h4>" +
          table(
            ["Western TREM2 assay", "Shared SNPs", "Shared signal (H4)"],
            alternate.map((r) => {
              const accession = r.analysis_id.slice(
                "alternate_aptamer_".length,
              );
              return [
                link(
                  accession,
                  "https://www.ebi.ac.uk/gwas/studies/" +
                    encodeURIComponent(accession),
                ),
                num(r.n_shared),
                (100 * r.h4).toFixed(2) + "%",
              ];
            }),
          ) +
          "<p>These aptamers measured TREM2 in the same cohort. Independent participants would provide a separate replication test.</p>"
        : "";
      $("rows").insertAdjacentHTML(
        "beforeend",
        "<h3>Do the MS4A signals share a causal variant?</h3><p>In " +
          e(primary.region) +
          " (GRCh38), " +
          num(primary.n_shared) +
          " SNPs were usable in both EADB Alzheimer’s risk and Western CSF TREM2. The main model gives " +
          (100 * primary.h4).toFixed(1) +
          "% posterior probability to one shared causal variant (H4) and " +
          (100 * primary.h3).toFixed(1) +
          "% to distinct variants (H3).</p><p>H4 ranges from " +
          (100 * Math.min(...values)).toFixed(1) +
          "% to " +
          (100 * Math.max(...values)).toFixed(1) +
          "% across " +
          values.length +
          " analysis settings. The model assumes one causal variant per trait in the window. The locus was selected retrospectively and cohort membership may overlap. This result concerns the measured aptamer signal.</p>" +
          assays +
          exportLinks("regional-coloc.json", "alzh fetch colocalisation"),
      );
    }
  }
  sliced(
    $("qtls"),
    (n) =>
      table(
        ["Cell type", "Variant", "Effect allele", "Beta", "p", "Source"],
        qtls
          .slice(0, n)
          .map((r) => [
            e(r.cell_type),
            e(r.rsid || r.pos),
            e(r.effect_allele),
            sig(r.beta),
            sig(r.pvalue),
            source(r.source_id),
          ]),
      ) + more(n, qtls.length),
  );
}
async function brain() {
  const [over, exp] = await Promise.all([
    data("enhancers.json"),
    data("experiments.json"),
  ]);
  head(
    "Brain regulation in the Rush collection",
    "Find Alzheimer’s credible-set variants inside predicted enhancers, then inspect the underlying brain experiments by region and assay.",
  );
  const mode = params.get("mode") || "links";
  const items = mode === "assays" ? exp : over;
  panel.insertAdjacentHTML(
    "beforeend",
    '<div class="actions">' +
      nav({
        view,
        mode: "links",
        label: "Enhancer–gene links (" + num(over.length) + ")",
      }) +
      nav({
        view,
        mode: "assays",
        label: "Released experiments (" + num(exp.length) + ")",
      }) +
      '</div><div class="fields">' +
      field(
        mode === "assays"
          ? "Assay, diagnosis label, region or accession"
          : "Gene, Ensembl ID or GRCh38 variant",
        "q",
        params.get("q") || "",
      ) +
      '</div><div id="rows"></div>' +
      (mode === "assays"
        ? "<p>Counts refer to experiments. Multiple assays may use the same donor. The diagnosis field follows the ENCODE biosample annotation.</p>"
        : "<p>These overlaps join single-nucleotide variants to the Guigó lab’s thresholded EPIraction predictions in middle frontal area 46. The score belongs to the enhancer–gene link. Demonstrating a change with disease stage requires a separate analysis.</p>") +
      exportLinks(
        mode === "assays" ? "experiments.json" : "enhancers.json",
        "alzh fetch encode",
      ),
  );
  bindFilter(
    items,
    ["q"],
    (r) =>
      (mode === "assays"
        ? [r.accession, r.assay, r.region, r.diagnosis_label, r.target]
        : [r.variant_id, r.gene_id, r.symbol]
      )
        .join(" ")
        .toLowerCase()
        .includes($("q").value.toLowerCase()),
    (rs) =>
      mode === "assays"
        ? table(
            [
              "Experiment",
              "Region",
              "Assay",
              "Diagnosis annotation",
              "Release",
            ],
            rs.map((r) => [
              ext(
                r.accession,
                "https://www.encodeproject.org/experiments/" +
                  r.accession +
                  "/",
              ),
              e(r.region),
              e([r.assay, r.target].filter(Boolean).join(" · ")),
              e(r.diagnosis_label),
              e(r.release_date),
            ]),
          )
        : table(
            [
              "Variant (GRCh38)",
              "Predicted target",
              "Enhancer (BED)",
              "Link score",
              "Source file",
            ],
            rs.map((r) => [
              e(r.variant_id),
              symbolLink(r),
              e(r.chrom + ":" + r.element_start + "–" + r.element_end),
              sig(r.score),
              ext(
                r.file_accession,
                "https://www.encodeproject.org/files/" + r.file_accession + "/",
              ),
            ]),
          ),
  );
}
async function trials() {
  const id = params.get("id");
  if (
    id &&
    /^NCT\d{8}$/.test(id) &&
    Object.hasOwn(manifest.files, "trial/" + id + ".json")
  ) {
    const [t, labels] = await Promise.all([
      data("trial/" + id + ".json"),
      Object.hasOwn(manifest.files, "validation/trial-endpoints.json") ? data("validation/trial-endpoints.json") : Promise.resolve([]),
    ]);
    const decision = labels.find(row => row.trial === id);
    head(
      t.title,
      id +
        " · First results posted " +
        t.first_posted +
        " · Current revision " +
        t.known_from,
    );
    panel.insertAdjacentHTML(
      "beforeend",
      '<div class="actions">' +
        nav({ view, label: "← All trial results" }) +
        (decision ? link("Published primary outcome: " + (decision.outcome ? "met" : "missed"), "cases/trial-outcomes/?q=" + id) : "") +
        ext("Registry record", t.url) +
        link("Download full results JSON", "data/trial/" + id + ".json") +
        "</div><h3>Primary endpoints</h3>",
    );
    const measures = t.measures.filter((m) => m.measure_type === "PRIMARY");
    if (!measures.length)
      panel.insertAdjacentHTML(
        "beforeend",
        empty("No primary outcome measures posted in this record."),
      );
    for (const m of measures) {
      const arms = Object.fromEntries(m.groups.map((g) => [g.id, g.title]));
      const a = m.analyses;
      panel.insertAdjacentHTML(
        "beforeend",
        '<article class="item"><h3>' +
          e(m.title) +
          "</h3><p>" +
          e(m.time_frame) +
          " · " +
          e(m.units) +
          "</p>" +
          (a.length
            ? table(
                [
                  "Comparison",
                  "Method",
                  "Estimate",
                  "Confidence interval",
                  "Reported p",
                ],
                a.map((x) => [
                  e(
                    JSON.parse(x.group_ids || "[]")
                      .map((k) => arms[k] || k)
                      .join(" / "),
                  ),
                  e(x.method),
                  e(
                    [x.estimate_type, x.estimate].filter(Boolean).join(" ") ||
                      "—",
                  ),
                  e(
                    x.ci_low == null || x.ci_high == null
                      ? "—"
                      : x.ci_low +
                          " to " +
                          x.ci_high +
                          (x.ci_pct ? " (" + x.ci_pct + "%)" : ""),
                  ),
                  e(x.p_value),
                ]),
              )
            : empty("No statistical comparison reported for this endpoint.")) +
          (m.values.length
            ? "<details><summary>Arm measurements (" +
              m.values.length +
              ")</summary>" +
              table(
                ["Group", "Stratum", "Value", "Dispersion"],
                m.values.map((v) => [
                  e(arms[v.group_id] || v.group_id),
                  e(
                    [v.class_label, v.category_label]
                      .filter(Boolean)
                      .join(" · ") || "All reported",
                  ),
                  e(v.value),
                  e(v.spread),
                ]),
              ) +
              "</details>"
            : "") +
          "</article>",
      );
    }
    if (t.safety_groups?.length)
      panel.insertAdjacentHTML(
        "beforeend",
        "<h3>Reported adverse events by arm</h3><p>Participants affected / participants at risk, as supplied by the registry.</p>" +
          table(
            ["Arm", "Serious adverse events", "Deaths"],
            t.safety_groups.map((r) => [
              e(r.title),
              num(r.serious_affected) + " / " + num(r.serious_at_risk),
              num(r.deaths_affected) + " / " + num(r.deaths_at_risk),
            ]),
          ),
      );
    panel.insertAdjacentHTML(
      "beforeend",
      "<p>Endpoints and comparisons come from the registry. Direction of benefit and multiplicity depend on the protocol. The full JSON includes secondary endpoints.</p>",
    );
    return;
  }
  const rs = await data("trials.json");
  head(
    "Read the posted trial results",
    "Search by treatment, study title or NCT number. Open a trial to inspect its primary endpoints, arm-level measurements and reported comparisons.",
  );
  panel.insertAdjacentHTML(
    "beforeend",
    '<div class="fields">' +
      field("Study title, drug or NCT number", "q", params.get("q") || "") +
      '</div><div class="actions">' +
      nav({
        view,
        id: "NCT04994483",
        label: "Inspect simufilam’s two co-primary endpoints →",
      }) +
      '</div><div id="rows"></div>' +
      exportLinks("trials.json", "alzh result NCT04994483"),
  );
  bindFilter(
    rs,
    ["q"],
    (r) =>
      [r.trial_id, r.title]
        .join(" ")
        .toLowerCase()
        .includes($("q").value.toLowerCase()),
    (rs) =>
      table(
        ["Trial", "Study", "First results posted"],
        rs.map((r) => [
          nav({ view, id: r.trial_id, label: r.trial_id }),
          e(r.title),
          e(r.first_posted),
        ]),
      ),
  );
}
async function timeline() {
  const events = await data("history.json");
  head(
    "What was public by this date?",
    "Search dated publications, releases and registry events. A posting date establishes what was public about that event. Later edits and contemporary model scores carry their own dates.",
  );
  const opts = [
    ["", "All event types"],
    ...[...new Set(events.map((x) => x.kind))]
      .sort()
      .map((k) => [k, k.replaceAll("_", " ")]),
  ];
  panel.insertAdjacentHTML(
    "beforeend",
    '<div class="fields">' +
      field(
        "Include evidence through",
        "date",
        params.get("date") || "2025-10-22",
        "date",
      ) +
      field("Title or identifier", "q", params.get("q") || "") +
      select("Event type", "kind", opts, params.get("kind") || "") +
      '</div><div id="rows"></div>' +
      exportLinks("history.json", "alzh as-of YYYY-MM-DD"),
  );
  bindFilter(
    events,
    ["q", "date", "kind"],
    (r) =>
      r.known_from <= $("date").value &&
      (!$("kind").value || r.kind === $("kind").value) &&
      [r.label, r.record_id]
        .join(" ")
        .toLowerCase()
        .includes($("q").value.toLowerCase()),
    (rr) =>
      table(
        ["Known by", "Event", "Record", "Date basis"],
        rr.map((r) => [
          e(r.known_from),
          e(r.kind.replaceAll("_", " ")),
          ext(r.label || r.record_id, r.url),
          e(r.date_basis.replaceAll("_", " ")),
        ]),
      ),
  );
}
async function benchmarks() {
  const [bm, slate, back, mpra] = await Promise.all([
    data("benchmark.json"),
    data("forecast.json"),
    data("trial-backtest.json"),
    data("microglia-mpra.json"),
  ]);
  head(
    "Benchmarks and forecast ledger",
    "Inspect the records behind each score, rerun the comparisons, or submit probabilities against the same questions.",
  );
  panel.insertAdjacentHTML("beforeend", '<p class="callout"><a href="cases/trial-outcomes/">Check clinical efficacy predictions against published trial outcomes</a></p>');
  if (bm && bm.groups) {
    const count = (g) => num(g.matched) + " / " + num(g.total),
      metric = (g, t) =>
        '<div><span class="big">' +
        count(g) +
        "</span><small>" +
        t +
        " · " +
        (g.rate == null
          ? "no candidates"
          : (100 * g.rate).toFixed(1) + "% matched") +
        "</small></div>";
    panel.insertAdjacentHTML(
      "beforeend",
      '<h3>Do earlier loci recur in EADB?</h3><div class="metricrow">' +
        metric(bm.groups.multi, "Multiple study groups") +
        metric(bm.groups.single, "One study group") +
        "</div><p>Training evidence runs through " +
        e(bm.cutoff) +
        ", before the first public EADB preprint. A match requires a genome-wide signal within 500 kb. The analysis reconstructs the comparison using the current Open Targets snapshot.</p>",
    );
    if (bm.ranking) {
      panel.insertAdjacentHTML(
        "beforeend",
        table(
          ["Ranking rule", "AUROC", "Average precision"],
          [
            [
              "Distinct first-author group count",
              sig(bm.ranking.first_author_group_count.auroc),
              sig(bm.ranking.first_author_group_count.average_precision),
            ],
            [
              "Strongest p-value",
              sig(bm.ranking.strongest_p_value.auroc),
              sig(bm.ranking.strongest_p_value.average_precision),
            ],
          ],
        ),
      );
    }
    const s = bm.cohort_sensitivity;
    if (s?.groups)
      panel.insertAdjacentHTML(
        "beforeend",
        '<div class="callout">After excluding ' +
          Object.keys(s.documented_overlap).length +
          " studies with named cohorts in common and rebuilding the loci, " +
          count(s.groups.multi) +
          " multiple-group loci and " +
          count(s.groups.single) +
          " single-group loci matched. Cohort names are missing for " +
          s.missing_training_cohorts.length +
          " earlier studies. Shared participants and ancestry differences limit interpretation.</div>",
      );
    panel.insertAdjacentHTML(
      "beforeend",
      '<div class="actions">' +
        ext("Original preprint", bm.preprint_url) +
        link("Download every scored locus", "data/benchmark.json") +
        "<code>alzh benchmark</code></div>",
    );
  }
  if (mpra) {
    const rows = Object.entries(mpra.assays).map(([assay, values]) => {
      const lead = values.nominations.microglia;
      const common = mpra.common_active_panel.assays[assay].microglia;
      return [
        e(assay),
        num(lead.positive_nominees) + " / " + num(lead.assayed_nominees),
        num(lead.positive_others) + " / " + num(lead.assayed_others),
        lead.rate_ratio.toFixed(2) + "×",
        common.rate_ratio.toFixed(2) + "×",
      ];
    });
    panel.insertAdjacentHTML(
      "beforeend",
      "<h3>Do microglial eQTLs predict reporter activity?</h3><p>We tested SingleBrain lead variants against an independent experimental measurement in two microglial models. A positive is an active reporter SNP showing an allelic effect at FDR below 0.05.</p>" +
        table(
          [
            "Cell model",
            "Positive / nominated",
            "Positive / other tested",
            "Rate ratio",
            "Rate ratio on shared panel",
          ],
          rows,
        ) +
        "<p>Restricting both models to the same " +
        num(mpra.common_active_panel.n) +
        " active SNPs changes the direction of enrichment in iMGL. Variant selection and the experimental model affect the result. This packaged reference calculation includes both denominators, an astrocyte comparison and a leave-one-chromosome-out sensitivity.</p>" +
        ext("Reporter study", mpra.study) +
        " · " +
        ext("SingleBrain release", mpra.predictor_source) +
        exportLinks("microglia-mpra.json", "alzh mpra-benchmark"),
    );
  }
  if (back) {
    panel.insertAdjacentHTML(
      "beforeend",
      "<h3>Trial reporting baseline</h3><p>Among " +
        num(back.phase3_result_records) +
        " Phase 3 records, " +
        num(back.train_n) +
        " trained the historical-frequency baseline and " +
        num(back.test_scores.n) +
        " later records qualified for testing. The outcome was whether every primary endpoint reported a two-group superiority p-value below 0.05.</p>" +
        table(
          ["Forecast", "Held-out trials", "Brier score ↓", "Log loss ↓"],
          [
            [
              "Historical frequency",
              num(back.test_scores.n),
              sig(back.test_scores.brier),
              sig(back.test_scores.log_loss),
            ],
            [
              "Fixed 50%",
              num(back.neutral_baseline.n),
              sig(back.neutral_baseline.brier),
              sig(back.neutral_baseline.log_loss),
            ],
          ],
        ) +
        exportLinks(
          "trial-backtest.json",
          "alzh forecast backtest --cutoff " + back.cutoff,
        ),
    );
  }
  if (slate) {
    const s = slate.slate;
    panel.insertAdjacentHTML(
      "beforeend",
      "<h3>Trial forecast slate</h3><p>" +
        e(s.method) +
        " The SHA-256 verifies the contents. This snapshot has no independent timestamp receipt.</p>" +
        s.questions
          .map(
            (q) =>
              '<details class="item"><summary>' +
              e(q.question) +
              "</summary><p>Probability " +
              (100 * s.probabilities[q.id]).toFixed(0) +
              "% · Resolution deadline " +
              e(q.deadline) +
              "</p><p>" +
              e(q.resolution_rule) +
              "</p>" +
              ext(q.trial_id, q.sources[0]) +
              "</details>",
          )
          .join("") +
        '<div class="actions">' +
        link("Download sealed slate", "data/forecast.json") +
        link("Public file history", "https://github.com/stevenkippax/alzh-toolkit/commits/main/src/alzh/data/forecasts/2026-11-27.json") +
        link("Enter and score a forecast", "https://github.com/stevenkippax/alzh-toolkit/blob/main/docs/trial-forecasting.md") +
        "<code>" +
        e(slate.sha256) +
        "</code></div>",
    );
  }
}
async function resources() {
  const resources = await data("resources.json");
  head(
    "Find and reuse the source data",
    "Check the data provider, release, access route and reuse terms. Research resources with separate terms remain discoverable alongside the datasets included in this build.",
  );
  panel.insertAdjacentHTML(
    "beforeend",
    "<h3>Research access</h3>" +
      table(
        ["Resource", "Scope", "Access and terms"],
        resources.map((r) => [
          ext(r.title, r.url),
          e(r.scope),
          ext(r.access, r.terms_url) + "<br><small>" + e(r.terms) + "</small>",
        ]),
      ) +
      "<h3>Sources in this build</h3>" +
      table(
        ["Source", "Version", "Reuse", "Licence"],
        sources.map((s) => [
          ext(s.name, s.url),
          e(s.version),
          e(s.redistribution),
          e(s.licence),
        ]),
      ) +
      exportLinks("sources.json", "alzh sources"),
  );
}
async function init() {
  $("views").innerHTML = Object.entries(views)
    .map(
      ([k, v]) =>
        '<a href="' +
        href({ view: k }) +
        '"' +
        (k === view ? ' aria-current="page"' : "") +
        ">" +
        e(v) +
        "</a>",
    )
    .join("");
  if (view === "start") return;
  $("evidence-start").hidden = true;
  $("all-workflows").open = true;
  panel.hidden = false;
  [manifest, sources] = await Promise.all([
    data("manifest.json"),
    data("sources.json"),
  ]);
  $("build").textContent = "Snapshot " + manifest.built_at.slice(0, 10) + " ↗";
  $("map-link").href = manifest.map_base;
  await {
    targets: compare,
    loci: gaps,
    molecular,
    brain,
    funding,
    trials,
    history: timeline,
    benchmark: benchmarks,
    resources,
    papers,
    atlas,
  }[view]();
}
init().catch((err) => {
  panel.innerHTML = empty(
    "Evidence could not be loaded. " +
      err.message +
      " · Open this site through its HTTP preview and reload.",
  );
});

async function funding() {
  const { awards, gene_mentions } = await data("funding.json"),
    byId = new Map();
  for (const row of gene_mentions) {
    if (!byId.has(row.appl_id)) byId.set(row.appl_id, []);
    byId.get(row.appl_id).push(row.symbol);
  }
  head(
    "Which Alzheimer’s projects received NIH funding?",
    "Browse the NIH Alzheimer’s Disease spending category. A gene link records an explicit symbol in an award title. Grants may study a gene without naming it in the title.",
  );
  panel.insertAdjacentHTML(
    "beforeend",
    '<div class="fields">' +
      field("Project title, number or institute", "q", params.get("q") || "") +
      field("Exact gene symbol", "gene", params.get("gene") || "") +
      '</div><div id="rows"></div>' +
      exportLinks("funding.json", "alzh fetch funding --year 2025"),
  );
  bindFilter(
    awards,
    ["q", "gene"],
    (r) =>
      [r.title, r.project_num, r.institute]
        .join(" ")
        .toLowerCase()
        .includes($("q").value.toLowerCase()) &&
      (!$("gene").value ||
        (byId.get(r.appl_id) || []).includes(
          $("gene").value.trim().toUpperCase(),
        )),
    (rs) =>
      table(
        [
          "Award title",
          "Project",
          "Institute",
          "Fiscal year",
          "Title mentions",
        ],
        rs.map((r) => [
          ext(r.title, r.url),
          e(r.project_num),
          e(r.institute),
          num(r.fiscal_year).replace(",", ""),
          e((byId.get(r.appl_id) || []).join(", ") || "—"),
        ]),
      ),
  );
}

async function papers() {
  const { tables, rows } = await data("paper-tables.json"),
    schema = new Map(tables.map((t) => [t.table_id, t]));
  head(
    "Search published data tables",
    "Find a gene or variant in published tables, inspect its original row and follow the table back to the paper. Multi-level headings and footnotes are preserved in the source markup.",
  );
  const items = Object.values(rows)
    .flat()
    .filter((r) => r.section !== "thead");
  panel.insertAdjacentHTML(
    "beforeend",
    '<div class="fields">' +
      field("Gene, variant or result", "q", params.get("q") ?? "TREM2") +
      '</div><div id="rows"></div>' +
      exportLinks("paper-tables.json", "alzh tables TREM2"),
  );
  bindFilter(
    items,
    ["q"],
    (r) => r.search_text.toUpperCase().includes($("q").value.toUpperCase()),
    (rr) =>
      rr
        .map((r) => {
          const t = schema.get(r.table_id),
            heads = rows[r.table_id].filter((x) => x.section === "thead");
          return (
            '<article class="item"><p>' +
            ext(t.label + " · " + t.title, t.url) +
            "</p><p>" +
            e(t.caption) +
            '</p><div class="table"><table><thead>' +
            heads
              .map(
                (h) =>
                  "<tr>" +
                  h.cells
                    .map(
                      (c) =>
                        '<th colspan="' +
                        Number(c.colspan || 1) +
                        '" rowspan="' +
                        Number(c.rowspan || 1) +
                        '">' +
                        e(c.text) +
                        "</th>",
                    )
                    .join("") +
                  "</tr>",
              )
              .join("") +
            "</thead><tbody><tr>" +
            [...(r.inherited || []), ...r.cells]
              .sort((a, b) => a.column - b.column)
              .map(
                (c) =>
                  '<td colspan="' +
                  Number(c.colspan || 1) +
                  '">' +
                  e(c.text) +
                  "</td>",
              )
              .join("") +
            "</tr></tbody></table></div><details><summary>Footnotes and attribution</summary><p>" +
            e(t.footnotes || "No footnote supplied.") +
            "</p><p>" +
            e(t.attribution) +
            " · " +
            ext("Article licence", t.licence_url) +
            "</p></details></article>"
          );
        })
        .join("") || empty("No matching published rows."),
  );
}

async function atlas() {
  const atlas = await data("atlas.json");
  const collections = new Map(
    atlas.collections.map((c) => [c.collection_id, c]),
  );
  head(
    "Find brain cell studies across archives",
    "Compare scBaseCount study accessions with human brain collections in CELLxGENE. A shared publication can lead you to related data. Only an explicit collection ID directly links the catalogues.",
  );
  const bases = [
    ["", "All evidence"],
    ["explicit_collection", "Explicit collection link"],
    ["shared_publication", "Shared publication"],
    ["no_identifier_match", "No matching identifier"],
    ["unresolved_study", "Unresolved study"],
  ];
  panel.insertAdjacentHTML(
    "beforeend",
    '<div class="fields">' +
      field("Study, GEO accession or disease", "q", params.get("q") || "") +
      select("Match type", "match", bases, params.get("match") || "") +
      '</div><div id="rows"></div>' +
      exportLinks("atlas.json", "alzh fetch discovery"),
  );
  bindFilter(
    atlas.coverage,
    ["q", "match"],
    (r) =>
      (!$("match").value || r.match_basis === $("match").value) &&
      [r.study_id, r.title, r.geo_accessions, r.disease]
        .join(" ")
        .toLowerCase()
        .includes($("q").value.toLowerCase()),
    (rr) =>
      table(
        [
          "Archive project",
          "Disease",
          "Experiments",
          "Catalogue evidence",
          "CELLxGENE",
        ],
        rr.map((r) => [
          ext(r.title || r.study_id, r.url) +
            "<br><small>" +
            e(r.study_id) +
            " · " +
            e(JSON.parse(r.geo_accessions || "[]").join(", ")) +
            "</small>",
          e(r.disease),
          num(r.n_experiments),
          e(r.match_basis.replaceAll("_", " ")),
          JSON.parse(r.collection_ids || "[]")
            .map((id) =>
              ext(
                collections.get(id)?.title || id,
                "https://cellxgene.cziscience.com/collections/" + id,
              ),
            )
            .join("<br>") || "—",
        ]),
      ),
  );
}
