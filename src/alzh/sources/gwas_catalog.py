"""NHGRI-EBI GWAS Catalog (REST API v2): Alzheimer's risk, family-history proxy and endophenotype
studies, their curated top associations, and a licence check of every full summary-statistics release.

    alzh fetch gwas_catalog            # full run
    alzh fetch gwas_catalog --limit 5  # 5 studies only (the largest, key studies first)

Study selection (EFO / MONDO / OBA terms queried through /v2/studies?efo_id=..., checked against the
Catalog's own trait list at /v2/efo-traits on 27 Nov 2026):

  risk           MONDO_0004975  Alzheimer disease, with child traits (late-onset EFO_1001870,
                                early-onset EFO_0022957, familial and monogenic subtypes)
  proxy          EFO_0009268    family history of Alzheimer's disease (GWAX), with child traits
  endophenotype  EFO_0005194    amyloid-beta measurement, with children: CSF beta-amyloid 1-42
                                (EFO_0004670), plasma beta-amyloid 1-42 / 1-40 (EFO_0005660,
                                EFO_0005659) and their ratio (EFO_0600016)
                 EFO_0007709    p-tau:beta-amyloid 1-42 ratio (CSF)
                 EFO_0007708    t-tau:beta-amyloid 1-42 ratio (CSF)
                 EFO_0004763    p-tau measurement (CSF and plasma p-tau181 / p-tau217)
                 EFO_0004760    t-tau measurement (CSF and plasma)
                 EFO_0010750    PHF-tau measurement
                 OBA_2057027    amount of microtubule-associated protein tau in CSF
                 EFO_0007707    cerebral amyloid deposition measurement (amyloid PET)
                 EFO_0007646    amyloid plaque accumulation rate (longitudinal amyloid PET)
                 EFO_0006801    Alzheimer's disease neuropathologic change
                 EFO_0006798    neuritic plaque measurement
                 EFO_0006797    neurofibrillary tangles measurement
                 EFO_0010699    diffuse plaque measurement
                 MONDO_0005544  hippocampal sclerosis of aging
                 OBA_2001000    age of onset of Alzheimer disease
                 EFO_0004847    age at onset            (kept only when the study is about Alzheimer's)
                 EFO_0007710    cognitive decline measurement (kept only when about Alzheimer's)
                 EFO_0006514    Alzheimer's disease biomarker measurement (direct annotations only:
                                ADNI-style CSF, PET, MRI and cognitive-score traits)

Not available as Catalog terms on 27 Nov 2026: tau PET (no term or study found), LATE-NC / TDP-43
pathology (only a CSF TARDBP proteomics pQTL, not pathology; not included). Plasma MAPT pQTL studies
(EFO_0020570, proteome-wide panels) are deliberately left out. A study matching an endophenotype term
is `endophenotype` even if Alzheimer's is also mapped; otherwise `risk` if any Alzheimer's term is
mapped; otherwise `proxy`.

Licences. The Catalog's curated content is under the EMBL-EBI Terms of Use; summary statistics are
CC0 unless otherwise stated (CC0 required for submissions since March 2021; older ones stay under the
EMBL-EBI terms). For every study with full summary statistics this module records the API's
terms_of_license, then reads the study's FTP folder: README files (.txt or .docx) and the
-meta.yaml, keeping any licence, restriction or attribution sentences. It also checks whether the
publication is listed on the CNCR/CTG summary-statistics page, whose own releases (Jansen 2019,
Wightman 2021, ...) are CC BY-NC-SA 4.0. The result is in gc_studies.licence_note and the extra
column sumstats_licence.

Extra columns beyond SCHEMA.md:
  gc_studies: bg_efo_traits, matched_terms, endo_group, pub_title, n_cases, n_controls,
              replication_sample, cohorts, snp_count, licence_url, sumstats_licence, n_associations
  gc_associations: rsids, locations, multi_snp, effect_type, beta_unit, se, ci_lower, ci_upper,
              pvalue_text, reported_gene_ids
"""
from __future__ import annotations

import argparse
import html
import io
import math
import re
import time
import zipfile

from alzh.common import Part

API = "https://www.ebi.ac.uk/gwas/rest/api/v2"
SRC = "gwas_catalog"
FTP_SRC = "gwas_catalog_ftp"
CNCR_SRC = "cncr_ctg"
CNCR_URL = "https://cncr.nl/research/summary_statistics/"
CC0_URL = "creativecommons.org/publicdomain/zero"
EBI_TOU = "ebi.ac.uk/about/terms-of-use"
KEY_STUDIES = ["GCST90027158", "GCST007511", "GCST90704646"]  # Bellenguez 2022, Kunkle 2019, EADB 2026

RISK_TERMS = {"MONDO_0004975": "Alzheimer disease"}
PROXY_TERMS = {"EFO_0009268": "family history of Alzheimer's disease"}
# efo_id: (label, group, include child traits, keep only if the study is about Alzheimer's)
ENDO_TERMS = {
    "EFO_0005194": ("amyloid-beta measurement", "amyloid", True, False),
    "EFO_0007709": ("p-tau:beta-amyloid 1-42 ratio measurement", "tau:amyloid ratio", False, False),
    "EFO_0007708": ("t-tau:beta-amyloid 1-42 ratio measurement", "tau:amyloid ratio", False, False),
    "EFO_0004763": ("p-tau measurement", "tau", False, False),
    "EFO_0004760": ("t-tau measurement", "tau", False, False),
    "EFO_0010750": ("PHF-tau measurement", "tau", False, False),
    "OBA_2057027": ("amount of microtubule-associated protein tau in cerebrospinal fluid", "tau", False, False),
    "EFO_0007707": ("cerebral amyloid deposition measurement", "amyloid PET", False, False),
    "EFO_0007646": ("amyloid plaque accumulation rate", "amyloid PET", False, False),
    "EFO_0006801": ("Alzheimer's disease neuropathologic change", "neuropathology", False, False),
    "EFO_0006798": ("neuritic plaque measurement", "neuropathology", False, False),
    "EFO_0006797": ("neurofibrillary tangles measurement", "neuropathology", False, False),
    "EFO_0010699": ("diffuse plaque measurement", "neuropathology", False, False),
    "MONDO_0005544": ("hippocampal sclerosis of aging", "hippocampal sclerosis", False, False),
    "OBA_2001000": ("age of onset of Alzheimer disease", "age at onset", False, False),
    "EFO_0004847": ("age at onset", "age at onset", False, True),
    "EFO_0007710": ("cognitive decline measurement", "cognitive decline", False, True),
    "EFO_0006514": ("Alzheimer's disease biomarker measurement", "AD biomarker (other)", False, False),
}

# Sentences in READMEs / YAML worth keeping in licence_note.
RESTRICT_RE = re.compile(
    r"non-?commercial|\bNC\b|should not be used|must not be used|not be used for|proviso|data use agreement|"
    r"restrict|permission|terms and conditions|redistribut|licen[cs]e|creative commons|\bCC[- ]?BY|\bCC0\b",
    re.I)
ATTRIB_RE = re.compile(r"should be cited|must (?:be )?cite|please cite|acknowledg", re.I)
RESTRICTIVE_RE = re.compile(r"non-?commercial|\bNC\b|-NC-|should not be used|must not be used|not be used for|"
                            r"proviso|data use agreement", re.I)

# Checked by hand (27 Nov 2026) where the terms sit inside an archive this module does not open.
MANUAL_NOTES = {
    "GCST002245": "IGAP 2013 README inside IGAP_summary_statistics.zip read by hand (27 Nov 2026): "
                  "no licence or use statement.",
}


_pace = {"pause": 0.15}


def api(p: Part, path: str, params: dict | None = None) -> dict:
    """GET from the v2 API. The service answers 429 well below its stated 15 requests/s after a few
    hundred quick calls, so on a 429 we wait, slow down for the rest of the run and try again."""
    for attempt in range(8):
        try:
            return p.get(SRC, f"{API}/{path}", params=params, pause=_pace["pause"], timeout=300)
        except RuntimeError as e:
            if "429" not in str(e) or attempt == 7:
                raise
            _pace["pause"] = min(1.0, _pace["pause"] + 0.1)
            print(f"[gwas_catalog] rate-limited; waiting {60 * (attempt + 1)} s, pause now {_pace['pause']:.2f} s")
            time.sleep(60 * (attempt + 1))
    raise RuntimeError("unreachable")


def paged(p: Part, path: str, key: str, params: dict, size: int = 100) -> list[dict]:
    out, page = [], 0
    while True:
        d = api(p, path, {**params, "size": size, "page": page})
        out.extend(d.get("_embedded", {}).get(key, []))
        pg = d.get("page") or {}
        if page + 1 >= (pg.get("totalPages") or 0):
            return out
        page += 1


# ----------------------------------------------------------------------------- studies
def is_ad(s: dict) -> bool:
    terms = (s.get("efo_traits") or []) + (s.get("bg_efo_traits") or [])
    return "alzheimer" in (s.get("disease_trait") or "").lower() or any(
        "alzheimer" in (t.get("efo_trait") or "").lower() for t in terms)


def select_studies(p: Part) -> dict[str, dict]:
    """accession -> study record with _matched (list of query terms) and _category."""
    hits: dict[str, dict] = {}

    def add(efo: str, child: bool, kind: str, need_ad: bool = False) -> int:
        n = 0
        for s in paged(p, "studies", "studies", {"efo_id": efo, "show_child_trait": str(child).lower()}):
            if need_ad and not is_ad(s):
                continue
            rec = hits.setdefault(s["accession_id"], s | {"_matched": [], "_kinds": set()})
            rec["_matched"].append(efo)
            rec["_kinds"].add(kind)
            n += 1
        print(f"[gwas_catalog] {efo} ({kind}): {n} studies")
        return n

    for efo in RISK_TERMS:
        add(efo, True, "risk")
    for efo in PROXY_TERMS:
        add(efo, True, "proxy")
    for efo, (_label, _group, child, need_ad) in ENDO_TERMS.items():
        add(efo, child, "endophenotype", need_ad)
    for s in hits.values():
        k = s["_kinds"]
        s["_category"] = ("endophenotype" if "endophenotype" in k else "risk" if "risk" in k
                          else "proxy")
    return hits


def endo_group(s: dict) -> str | None:
    if s["_category"] != "endophenotype":
        return None
    group = next(ENDO_TERMS[t][1] for t in s["_matched"] if t in ENDO_TERMS)
    t = (s.get("disease_trait") or "").lower()
    if group in ("amyloid", "tau", "tau:amyloid ratio"):
        if re.search(r"\bpet\b|deposition|\bload\b|positivity|burden|uptake|\bsuvr\b|florbetapir|pittsburgh", t):
            return "tau PET" if "tau" in t and "amyloid" not in t else "amyloid PET"
        if "cerebrospinal" in t or re.search(r"\bcsf\b", t):
            return f"CSF {group}"
        if re.search(r"plasma|serum|blood|circulating", t):
            return f"plasma {group}"
    return group


ANC_RE = re.compile(r"^\s*(\d+)?\s*(.*?)\s*(?:\((.*)\))?\s*$")
SAMPLE_RE = re.compile(r"(\d[\d,]*)\s+([^,;]*?)\b(cases?|controls?|individuals?|trios?|families)\b", re.I)


def parse_ancestry(items: list[str]) -> list[dict]:
    out = []
    for a in items or []:
        m = ANC_RE.match(a)
        if not m:
            continue
        n, group, countries = m.groups()
        out.append({"n": int(n) if n else None, "ancestry": group or None, "countries": countries or None})
    return out


def parse_sample(text: str) -> tuple[int | None, int | None, int | None]:
    cases = controls = other = 0
    found = False
    for n, _desc, kind in SAMPLE_RE.findall(text or ""):
        found = True
        n = int(n.replace(",", ""))
        k = kind.lower()
        if k.startswith("case"):
            cases += n
        elif k.startswith("control"):
            controls += n
        else:
            other += n
    if not found:
        return None, None, None
    return cases or None, controls or None, (cases + controls + other) or None


def https(url: str | None) -> str | None:
    return url.replace("http://", "https://", 1) if url else None


# ----------------------------------------------------------------------------- licences
def sentences(text: str, regex: re.Pattern) -> list[str]:
    """Sentences (or lines, for text without full stops) that match regex, each cut to ~300 chars
    around the match."""
    out = []
    for line in (text or "").splitlines():
        for s in re.split(r"(?<=[.!?])\s+", re.sub(r"\s+", " ", line).strip()):
            m = regex.search(s)
            if m:
                start = max(0, m.start() - 150)
                out.append(("..." if start else "") + s[start:start + 300].strip())
    return out


def docx_text(raw: bytes) -> str:
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        xml = z.read("word/document.xml").decode("utf8", "replace")
    xml = re.sub(r"</w:p>", "\n", xml)
    return html.unescape(re.sub(r"<[^>]+>", "", xml))


def norm(s: str) -> str:
    return re.sub(r"[^a-z0-9]+", "", html.unescape(s or "").lower())


def check_licence(p: Part, s: dict, cncr_text: str) -> tuple[str, str]:
    """Return (licence_note, sumstats_licence) for a study with full summary statistics."""
    terms = s.get("terms_of_license") or ""
    if CC0_URL in terms:
        base, lic = "CC0 1.0 (GWAS Catalog terms_of_license)", "CC0"
    elif EBI_TOU in terms:
        base, lic = ("EMBL-EBI Terms of Use (GWAS Catalog terms_of_license; deposited before the CC0 "
                     "requirement)"), "EMBL-EBI terms"
    else:
        base, lic = f"GWAS Catalog terms_of_license: {terms or 'not stated'}", "other"
    notes = [base]
    url = https(s.get("full_summary_stats"))
    found: list[str] = []
    attrib: list[str] = []
    files: list[str] = []
    if url:
        try:
            listing = p.get(FTP_SRC, url.rstrip("/") + "/", as_json=False, timeout=120).decode("utf8", "replace")
            files = [html.unescape(f) for f in re.findall(r'href="([^"?/][^"]*)"', listing)]
        except RuntimeError as e:
            notes.append(f"FTP folder not readable ({str(e)[:60]})")
        for f in files:
            low = f.lower()
            is_readme = "readme" in low
            is_yaml = low.endswith("-meta.yaml")
            if not (is_readme or is_yaml):
                continue
            if is_readme and low.endswith(".pdf"):
                notes.append(f"{f} is a PDF, not read")
                continue
            try:
                raw = p.get(FTP_SRC, f"{url.rstrip('/')}/{f}", as_json=False, timeout=120)
            except RuntimeError:
                continue
            if low.endswith(".docx"):
                try:
                    text = docx_text(raw)
                except (zipfile.BadZipFile, KeyError):
                    continue
            else:
                text = raw[:200_000].decode("utf8", "replace")
            if is_yaml:  # only licence-like keys or values
                text = " ".join(ln for ln in text.splitlines() if RESTRICT_RE.search(ln))
            found += [f"{f}: \"{x}\"" for x in sentences(text, RESTRICT_RE)]
            attrib += [f"{f}: \"{x}\"" for x in sentences(text, ATTRIB_RE) if not RESTRICT_RE.search(x)]
        if not any("readme" in f.lower() for f in files):
            notes.append("no README in FTP folder")
    if found:
        notes.append("Stated in FTP files: " + " | ".join(dict.fromkeys(found))[:900])
        if any(RESTRICTIVE_RE.search(x) for x in found):
            lic = "use restrictions (README)"
    if attrib:
        notes.append("Attribution: " + " | ".join(dict.fromkeys(attrib))[:400])
    title = norm(s.get("_pub", {}).get("title"))
    if title and len(title) > 25 and title in cncr_text:
        notes.append("Authors' own release is listed on cncr.nl/research/summary_statistics, which is "
                     "CC BY-NC-SA 4.0: treat as non-commercial (link only)")
        lic = "CC BY-NC-SA 4.0 (authors' release)"
    if s["accession_id"] in MANUAL_NOTES:
        notes.append(MANUAL_NOTES[s["accession_id"]])
    return "; ".join(notes), lic


# ----------------------------------------------------------------------------- associations
def to_float(x) -> float | None:
    try:
        v = float(x)
        return v if math.isfinite(v) else None
    except (TypeError, ValueError):
        return None


def assoc_row(a: dict, reported: list[dict]) -> dict:
    alleles = a.get("snp_allele") or []
    rsids = [x.get("rs_id") for x in alleles if x.get("rs_id")]
    rs = [r for r in rsids if r.lower().startswith("rs")]
    effect = alleles[0].get("effect_allele") if len(alleles) == 1 else None
    if effect in ("?", "", "NR"):
        effect = None
    locs = [loc for loc in (a.get("locations") or []) if re.match(r"^[0-9XYMT]+:\d+$", loc or "")]
    chrom = pos = None
    if len(set(locs)) == 1:
        chrom, pos = locs[0].split(":")
        pos = int(pos)
    mant, expo = a.get("pvalue_mantissa"), a.get("pvalue_exponent")
    if mant and expo is not None:
        mlog = -(math.log10(mant) + expo)
        pval = mant * 10.0 ** expo if expo > -300 else a.get("p_value")
    else:
        pval = a.get("p_value")
        mlog = -math.log10(pval) if pval else None
    if a.get("or_per_copy_num") is not None:
        eff, etype = a["or_per_copy_num"], "OR"
    elif a.get("beta_num") is not None:
        eff = -abs(a["beta_num"]) if (a.get("beta_direction") or "").lower() == "decrease" else a["beta_num"]
        etype = "beta"
    else:
        eff = etype = None
    ci = (a.get("range") or "").strip()
    if not ci or "NR" in ci.upper() or ci in ("[]", "-"):
        ci = None
    genes: list[str] = []
    for g in a.get("mapped_genes") or []:
        for x in re.split(r"\s*[,;]\s*|\s+-\s+", g or ""):
            if x and x not in genes:
                genes.append(x)
    rep = [g.get("gene_name") for g in reported if g.get("gene_name") and g["gene_name"] not in ("NR", "intergenic")]
    rep_ids = sorted({i for g in reported for i in (g.get("ensembl_gene_ids") or [])})
    return {
        "assoc_id": str(a["association_id"]), "study_id": a["accession_id"],
        "rsid": rs[0] if rs else None, "variant_id": None,
        "chrom": chrom, "pos": pos, "risk_allele": effect,
        "risk_allele_freq": to_float(a.get("risk_frequency")), "pvalue": pval,
        "pvalue_mlog": round(mlog, 4) if mlog is not None else None,
        "or_beta": eff, "ci": ci, "mapped_genes": genes, "reported_genes": list(dict.fromkeys(rep)),
        "source_id": SRC,
        "rsids": rsids, "locations": a.get("locations") or [],
        "multi_snp": bool(a.get("multi_snp_haplotype") or a.get("snp_interaction") or len(alleles) > 1),
        "effect_type": etype, "beta_unit": a.get("beta_unit"), "se": a.get("standard_error"),
        "ci_lower": a.get("ci_lower"), "ci_upper": a.get("ci_upper"),
        "pvalue_text": (a.get("pvalue_description") or "").strip() or None,
        "reported_gene_ids": rep_ids,
    }


def fetch_associations(p: Part, study_id: str) -> list[dict]:
    # Paging is ordered by p-value, the only sort key the API accepts; tied p-values can shift between
    # pages, so when a pass comes up short we page again in the other direction and unsorted.
    seen: dict[int, dict] = {}
    total = 0
    for order in ({"sort": "p_value", "direction": "asc"}, {"sort": "p_value", "direction": "desc"}, {}):
        page = 0
        while True:
            d = api(p, "associations", {"accession_id": study_id, "size": 200, "page": page, **order})
            for a in d.get("_embedded", {}).get("associations", []):
                seen[a["association_id"]] = a
            pg = d.get("page") or {}
            total = pg.get("totalElements") or 0
            if page + 1 >= (pg.get("totalPages") or 0):
                break
            page += 1
        if len(seen) >= total:
            break
    if len(seen) != total:
        print(f"[gwas_catalog] warning: {study_id}: {len(seen)} associations fetched, API reports {total}")
    rows = []
    for a in seen.values():
        loci = api(p, f"associations/{a['association_id']}/loci").get("_embedded", {}).get("loci", [])
        reported = [g for lc in loci for g in (lc.get("author_reported_genes") or [])]
        rows.append(assoc_row(a, reported))
    return rows


# ----------------------------------------------------------------------------- main
def run(limit: int | None = None) -> None:
    p = Part("gwas_catalog")
    p.source(SRC, name="NHGRI-EBI GWAS Catalog REST API v2", url=API,
             licence=("EMBL-EBI Terms of Use for curated associations and study metadata (no added "
                      "restrictions on reuse or redistribution); summary statistics CC0 1.0 unless the "
                      "study states otherwise (see gc_studies.licence_note)"),
             redistribution="open", version="pending")
    p.source(FTP_SRC, name="GWAS Catalog summary-statistics FTP (README and -meta.yaml only)",
             url="https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/",
             licence="As gwas_catalog; read only to record per-study licence terms",
             redistribution="open", notes="Only licence sentences are kept, in gc_studies.licence_note.")
    p.source(CNCR_SRC, name="CNCR/CTG GWAS summary statistics page (licence check only)", url=CNCR_URL,
             licence="CC BY-NC-SA 4.0 (the page's own statement for its summary statistics)",
             redistribution="link-only",
             notes="Fetched only to flag studies whose authors' release is non-commercial; no values stored.")
    meta = api(p, "metadata")
    version = f"data release {meta.get('data_release_date')}, EFO {meta.get('efo_version')}"
    p.exec("UPDATE _sources SET version=? WHERE source_id IN (?,?)", (version, SRC, FTP_SRC))
    p.exec("""
    CREATE TABLE gc_studies (study_id TEXT PRIMARY KEY, trait TEXT, efo_traits TEXT, category TEXT,
      first_author TEXT, pub_date TEXT, pmid TEXT, journal TEXT, initial_sample TEXT, ancestry TEXT,
      n_total INTEGER, has_full_sumstats INTEGER, sumstats_url TEXT, licence_note TEXT, source_id TEXT,
      bg_efo_traits TEXT, matched_terms TEXT, endo_group TEXT, pub_title TEXT, n_cases INTEGER,
      n_controls INTEGER, replication_sample TEXT, cohorts TEXT, snp_count INTEGER, licence_url TEXT,
      sumstats_licence TEXT, n_associations INTEGER);
    CREATE TABLE gc_associations (assoc_id TEXT PRIMARY KEY, study_id TEXT, rsid TEXT, variant_id TEXT,
      chrom TEXT, pos INTEGER, risk_allele TEXT, risk_allele_freq REAL, pvalue REAL, pvalue_mlog REAL,
      or_beta REAL, ci TEXT, mapped_genes TEXT, reported_genes TEXT, source_id TEXT, rsids TEXT,
      locations TEXT, multi_snp INTEGER, effect_type TEXT, beta_unit TEXT, se REAL, ci_lower REAL,
      ci_upper REAL, pvalue_text TEXT, reported_gene_ids TEXT);
    CREATE INDEX gc_assoc_study ON gc_associations(study_id);
    CREATE INDEX gc_assoc_rsid ON gc_associations(rsid);
    """)

    hits = select_studies(p)
    for s in hits.values():
        s["_ancestry"] = parse_ancestry(s.get("discovery_ancestry"))
        n_anc = sum(a["n"] or 0 for a in s["_ancestry"]) or None
        s["_cases"], s["_controls"], n_text = parse_sample(s.get("initial_sample_size"))
        s["_n"] = n_anc or n_text
    studies = sorted(hits.values(), key=lambda s: (s["accession_id"] not in KEY_STUDIES,
                                                   not s["full_summary_stats_available"], -(s["_n"] or 0)))
    if limit:
        studies = studies[:limit]
    print(f"[gwas_catalog] {len(hits)} studies selected; processing {len(studies)}")

    pubs: dict[str, dict] = {}
    for pm in sorted({str(s["pubmed_id"]) for s in studies if s.get("pubmed_id")}):
        try:
            pubs[pm] = api(p, f"publications/{pm}")
        except RuntimeError as e:
            print(f"[gwas_catalog] publication {pm}: {e}")
    cncr_text = ""
    if any(s["full_summary_stats_available"] for s in studies):
        cncr_text = norm(p.get(CNCR_SRC, CNCR_URL, as_json=False, timeout=120).decode("utf8", "replace"))

    n_assoc = 0
    for i, s in enumerate(studies, 1):
        acc = s["accession_id"]
        pub = pubs.get(str(s.get("pubmed_id")), {})
        s["_pub"] = pub
        authors = pub.get("authors") or []
        if s["full_summary_stats_available"]:
            note, lic = check_licence(p, s, cncr_text)
        else:
            note, lic = "No full summary statistics in the GWAS Catalog; curated associations only", None
        rows = fetch_associations(p, acc)
        n_assoc += p.insert("gc_associations", rows, replace=True)
        p.insert("gc_studies", [{
            "study_id": acc, "trait": s.get("disease_trait"),
            "efo_traits": [{"id": t["efo_id"], "label": t["efo_trait"]} for t in s.get("efo_traits") or []],
            "category": s["_category"],
            "first_author": authors[0]["full_name"] if authors else None,
            "pub_date": pub.get("publication_date"), "pmid": str(s["pubmed_id"]) if s.get("pubmed_id") else None,
            "journal": pub.get("journal"), "initial_sample": s.get("initial_sample_size"),
            "ancestry": s["_ancestry"], "n_total": s["_n"],
            "has_full_sumstats": bool(s["full_summary_stats_available"]),
            "sumstats_url": https(s.get("full_summary_stats")) if s["full_summary_stats_available"] else None,
            "licence_note": note, "source_id": SRC,
            "bg_efo_traits": [{"id": t["efo_id"], "label": t["efo_trait"]} for t in s.get("bg_efo_traits") or []],
            "matched_terms": s["_matched"], "endo_group": endo_group(s), "pub_title": pub.get("title"),
            "n_cases": s["_cases"], "n_controls": s["_controls"],
            "replication_sample": None if (s.get("replication_sample_size") or "NA") in ("NA", "NR")
            else s.get("replication_sample_size"),
            "cohorts": s.get("cohort") or [], "snp_count": s.get("snp_count"),
            "licence_url": s.get("terms_of_license"), "sumstats_licence": lic, "n_associations": len(rows),
        }], replace=True)
        if i % 25 == 0 or i == len(studies):
            print(f"[gwas_catalog] {i}/{len(studies)} studies, {n_assoc} associations")
    p.close()


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--limit", type=int, help="only the first N studies (key studies, then largest)")
    a = ap.parse_args(argv)
    run(limit=a.limit)


if __name__ == "__main__":
    main()
