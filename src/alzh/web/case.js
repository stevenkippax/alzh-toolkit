"use strict";
const filter = document.getElementById("trial-filter");
if (filter) {
  const type = document.getElementById("evaluation-filter");
  const rows = [...document.querySelectorAll("#trial-table tbody tr")];
  const redraw = () => {
    const query = filter.value.toLowerCase().trim();
    let visible = 0;
    rows.forEach(row => {
      const test = row.cells[3].textContent !== "—";
      row.hidden = !row.textContent.toLowerCase().includes(query) || (type.value === "test" && !test);
      if (!row.hidden) visible++;
    });
    document.getElementById("trial-count").textContent = visible + " of " + rows.length + " reviewed trials";
    const url = new URL(location.href);
    if (filter.value) url.searchParams.set("q", filter.value); else url.searchParams.delete("q");
    if (type.value === "test") url.searchParams.set("set", "test"); else url.searchParams.delete("set");
    history.replaceState(null, "", url);
  };
  const params = new URLSearchParams(location.search);
  // The document is usable while the deferred script is still downloading.
  filter.value ||= params.get("q") || "";
  type.value = params.get("set") === "test" ? "test" : "all";
  filter.addEventListener("input", redraw);
  type.addEventListener("change", redraw);
  type.disabled = false;
  redraw();
}
const copy = document.getElementById("copy-cite");
if (copy && navigator.clipboard) {
  copy.hidden = false;
  copy.addEventListener("click", async () => {
    const status = document.getElementById("copy-status");
    try { await navigator.clipboard.writeText(document.getElementById("citation").textContent); status.textContent = " Citation copied."; }
    catch { status.textContent = " Select and copy the citation above."; }
  });
}

function loadPacket(caseName) {
  return fetch("../../data/validation/" + caseName + ".json").then(response => {
    if (!response.ok) throw Error("The evidence download could not be loaded. Try again.");
    return response.json();
  });
}
const challenge = document.getElementById("score-form");
if (challenge) {
  challenge.addEventListener("submit", async event => {
    event.preventDefault();
    const result = document.getElementById("score-result");
    try {
      const {predictions, metrics} = await loadPacket("clinical");
      const lines = document.getElementById("score-input").value.trim().split(/\r?\n/);
      if (lines[0].trim() === "trial\tprobability") lines.shift();
      const probs = new Map();
      const expected = new Set(predictions.map(r => r.trial));
      for (const line of lines) {
        const [id, value, ...rest] = line.trim().split(/\s+/);
        const p = Number(value);
        if (!expected.has(id) || rest.length || value == null || !Number.isFinite(p) || p < 0 || p > 1 || probs.has(id))
          throw Error("Use a single probability between 0 and 1 per held-out NCT. Check " + id + ".");
        probs.set(id,p);
      }
      if (probs.size !== expected.size) throw Error("Missing predictions for " + [...expected].filter(nct => !probs.has(nct)).join(", ") + ".");
      const brier = predictions.reduce((sum,r) => sum + (probs.get(r.trial) - r.outcome) ** 2, 0) / predictions.length;
      result.textContent = "Your Brier score is " + brier.toFixed(3) + " across " + predictions.length + " trials. Historical base rate " + metrics.base_rate.brier.toFixed(3) + ". Lower is better.";
    } catch (err) { result.textContent = err.message; }
  });
  challenge.querySelector("button").disabled = false;
}
const mirna = document.getElementById("mirna-form");
if (mirna) {
  let cached, last = 0;
  const field = document.getElementById("mirna-name");
  const lookup = async () => {
    const seq = ++last;
    const query = field.value.trim().toLowerCase().replace(/^hsa-/,"");
    const status = document.getElementById("mirna-result");
    const dest = document.getElementById("mirna-rows");
    dest.replaceChildren();
    const url = new URL(location.href);
    if (query) url.searchParams.set("mirna", field.value.trim()); else url.searchParams.delete("mirna");
    history.replaceState(null,"",url);
    if (!query) { status.textContent = ""; return; }
    try {
      cached ||= loadPacket("rna").catch(err => { cached = null; throw err; });
      const {studies} = await cached;
      if (last !== seq) return;
      let matches = 0;
      for (const s of studies) {
        const r = s.screen.find(r => r.mirna.toLowerCase().replace(/^hsa-/,"") === query);
        if (!r) continue;
        matches++;
        const p = document.createElement("p");
        p.textContent = s.study + " · " + s.region + " · " + r.mirna + " · AD minus control " + r.log2_cpm_difference.toFixed(2) + " log₂ CPM, P " + r.p.toPrecision(3) + ", FDR " + r.q.toPrecision(3) + ".";
        dest.append(p);
      }
      status.textContent = matches ? matches + " matching cohort" + (matches === 1 ? "" : "s") : "No eligible feature with that mature miRNA name. Try miR-132-3p or download the complete screen.";
    } catch (err) { if (last === seq) status.textContent = err.message; }
  };
  mirna.addEventListener("submit", event => { event.preventDefault(); lookup(); });
  mirna.querySelector("button").disabled = false;
  field.value ||= new URLSearchParams(location.search).get("mirna") || "";
  if (field.value) lookup();
}
