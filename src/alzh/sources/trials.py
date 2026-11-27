"""Alzheimer's clinical trials (ClinicalTrials.gov API v2) and drug candidates (ChEMBL via Open Targets).

    alzh fetch trials              # full run
    alzh fetch trials --limit 50   # first 50 studies only (quick test)

Tables (see SCHEMA.md; extra columns are marked +):
  trials(trial_id, title, acronym, phase, status, why_stopped, stop_category, start_date, completion_date,
         enrollment, sponsor, sponsor_class, has_results, study_type, conditions, url, source_id,
         +primary_completion_date, +enrollment_type, +last_update, +stop_category_source, +ot_stop_categories)
  trial_interventions(trial_id, name, type, drug_id, source_id, +other_names, +match_method)
  drugs(drug_id, name, drug_type, max_phase_ad, mechanism_summary, source_id,
        +max_phase_any, +parent_drug_id, +ad_candidate, +trade_names, +synonyms)
  drug_targets(drug_id, gene_id, action_type, mechanism, source_id, +target_name, +inherited_from)
  drug_indications(drug_id, disease_id, phase, status, trial_ids, source_id, +providers, +other_refs)

Sources and licences:
  ctgov      ClinicalTrials.gov (US NLM). Its Terms and Conditions (last updated 31 Jan 2023) allow free
             reuse if we attribute ClinicalTrials.gov, show the date the data were processed, say what we
             modified and keep the data current. NLM asserts copyright outside the US and some records may
             carry third-party copyright, so this is "open with attribution", not worldwide public domain.
  ot_clinical  Open Targets Platform clinical reports (CC0): per-trial stop-reason categories and the
             drugs Open Targets cites for each trial. Used to derive columns, not republished as rows.
  chembl_ot  ChEMBL via Open Targets (CC BY-SA 3.0, share-alike): drugs, mechanisms, targets and the
             Open Targets drug-indication model. Kept in its own source_id and tables.

stop_category
  Route used: hybrid. Open Targets classifies the free-text stop reason of the trials it holds
  (ClinicalReport.trialStopReasonCategories), so that category is used whenever Open Targets has one
  for the trial (stop_category_source = 'opentargets'). Every other stopped trial gets a category from
  the keyword rules below (stop_category_source = 'keyword_rule'). Trials that are not stopped get
  'not_stopped' and stopped trials with no reason text get 'no_reason_given' (source 'status').

  Categories: efficacy_futility, safety, covid19, enrolment, funding (funding or resources),
  business_strategic, other, no_reason_given, not_stopped.
  "Stopped" means overall status TERMINATED, WITHDRAWN or SUSPENDED.

  Open Targets category -> ours (when a trial has several, the highest in the priority list wins):
    Safety_Sideeffects -> safety; Negative -> efficacy_futility; Covid19 -> covid19;
    Insufficient_Enrollment -> enrolment; Logistics_Resources -> funding;
    Business_Administrative -> business_strategic; everything else (Another_Study, Study_Design,
    Regulatory, Study_Staff_Moved, Invalid_Reason, No_Context, Uncategorised, Endpoint_Met, Success,
    Interim_Analysis, Ethical_Reason, Insufficient_Data) -> other.

  Keyword rules (case-insensitive, applied to why_stopped; first match in this order wins):
    0. Clean-up first: drop negated mentions such as "not based on safety concerns", "no safety concern",
       "not due to safety", "not based on any safety or efficacy concerns" and "safety profile remained
       unchanged"; read "safety and efficacy" as "efficacy".
    1. safety             safety | adverse event | side effect | toxic | death | liver enzyme |
                          transaminase | ALT/AST | hepat | ARIA
    2. efficacy_futility  futil | efficac | endpoint / end point | did not meet / show / demonstrate /
                          achieve | failed to | no (clinical) benefit | unlikely to | not likely to |
                          interim analysis | benefit-risk / risk-benefit | target engagement |
                          no (significant / treatment) effect | not (a) useful | statistical significance |
                          no evidence | uptake | non-specific | no clinical | lack of effect
    3. covid19            covid | sars-cov | coronavirus | pandemic
    4. enrolment          recruit | enrol / enroll | accrual | inclusion(s) | included | inclure |
                          no / not enough / lack of patients, participants or subjects | eligible
    5. funding            fund | budget | financ | resource(s) | lack of support | grant
    6. business_strategic sponsor | business | strateg | compan(y/ies) | administrativ | commercial |
                          portfolio | development | program(me) | ownership | organi[sz]ation |
                          withdrew support | focus | operating plan | ceased operations | decision
    7. other              any other text

Matching trial interventions to ChEMBL drug IDs (match_method), in order; drug_id stays NULL otherwise:
  Placebo, sham, vehicle and saline arms are never matched (match_method 'placebo'). Bare isotopes
  ("Fluorine-18"), water and "standard of care" are never used as names.
  Keys: case-insensitive, whitespace-collapsed text; also tried without a trailing dose ("Donepezil 10 mg",
  only when nothing but dose or formulation words follow) and without a leading radiolabel
  ("[18F]AV-1451" -> "av-1451").
  "Cited drugs" are the ChEMBL drugs Open Targets cites for this NCT ID: its clinical report for the
  trial plus the Alzheimer's drug candidates that list the trial.
  1. ot_trial_name  The intervention name or one of its other names equals a cited drug's ChEMBL name,
                    trade name or synonym; within this trial-restricted set only, punctuation is also
                    ignored ("MK0677" = "MK-0677").
  2. ot_trial_cited Otherwise, the intervention name equals the text Open Targets itself linked to a cited
                    drug for this trial (ClinicalReport.drugs.drugFromSource), e.g. a sponsor code such as
                    "DAOI-B" -> sodium benzoate; refused if any of its names reads as a combination.
  3. ot_trial_word  Otherwise, a cited drug's ChEMBL name or synonym (4+ characters) appears as a whole word
                    in the intervention name ("Experimental Bapineuzumab"; a preceding hyphen does not count,
                    so "R-pramipexole" is not pramipexole). A name nested in a longer matched name is
                    ignored. Not trusted inside combination text ("Curcumin and ginkgo extract").
  At steps 1-3, if the intervention's names reveal two different cited drugs (a combination product
  such as AMX0035) drug_id stays NULL.
  4. name / trade_name / synonym  Otherwise (types DRUG, BIOLOGICAL, DIETARY_SUPPLEMENT,
                    COMBINATION_PRODUCT, GENETIC, RADIATION, DIAGNOSTIC_TEST), an exact match of the main
                    name, or failing that the other names, to a ChEMBL preferred name, then a trade name,
                    then a ChEMBL synonym, across all drugs Open Targets returns for the term (mapIds). The
                    match must be unique within the first tier that matches (salt forms of one parent resolve
                    to the parent), and other names must not point at a different drug.
  Several different drugs at any step give match_method 'ambiguous' and drug_id NULL.
  Synonyms that Open Targets derived from trial text (source "AACT") are never used as names, because
  they are noisy (rivastigmine lists "aricept" and "donepezil").
"""
from __future__ import annotations

import argparse
import collections
import re

from alzh.common import Part

CT_API = "https://clinicaltrials.gov/api/v2/studies"
CT_VERSION = "https://clinicaltrials.gov/api/v2/version"
OT_API = "https://api.platform.opentargets.org/api/v4/graphql"
SRC_CT = "ctgov"
SRC_OTC = "ot_clinical"
SRC_CHEMBL = "chembl_ot"
CONDITION = "Alzheimer Disease"
DISEASE = "MONDO_0004975"

CT_FIELDS = ",".join([
    "NCTId", "BriefTitle", "Acronym", "Phase", "OverallStatus", "WhyStopped", "StartDate", "CompletionDate",
    "PrimaryCompletionDate", "EnrollmentCount", "EnrollmentType", "LeadSponsorName", "LeadSponsorClass",
    "HasResults", "StudyType", "Condition", "InterventionType", "InterventionName", "InterventionOtherName",
    "LastUpdatePostDate",
])

STOPPED = {"TERMINATED", "WITHDRAWN", "SUSPENDED"}
ONGOING = {"RECRUITING", "ACTIVE_NOT_RECRUITING", "NOT_YET_RECRUITING", "ENROLLING_BY_INVITATION", "AVAILABLE"}
STAGE_RANK = {"APPROVAL": 9, "PHASE_4": 8, "PHASE_3": 7, "PHASE_2_3": 6, "PHASE_2": 5, "PHASE_1_2": 4,
              "PHASE_1": 3, "EARLY_PHASE_1": 2, "IND": 1, "PRECLINICAL": 0}
# intervention types tried against all of ChEMBL (step 4); OTHER is left out because it holds everyday words
# ("Balance") that happen to be ChEMBL synonyms. Every type is tried against the drugs cited for its trial.
MATCH_TYPES_GLOBAL = {"DRUG", "BIOLOGICAL", "DIETARY_SUPPLEMENT", "COMBINATION_PRODUCT", "GENETIC",
                      "RADIATION", "DIAGNOSTIC_TEST", None}

# --- stop categories -----------------------------------------------------------------------------
PRIORITY = ["safety", "efficacy_futility", "covid19", "enrolment", "funding", "business_strategic", "other"]
OT_STOP_MAP = {
    "Safety_Sideeffects": "safety", "Negative": "efficacy_futility", "Covid19": "covid19",
    "Insufficient_Enrollment": "enrolment", "Logistics_Resources": "funding",
    "Business_Administrative": "business_strategic",
}
_NEGATIONS = [
    r"\b(?:not|no|never|without)\b[^.;:]{0,40}?\b(?:safety|efficacy)\b(?:\s*(?:or|and|/)\s*(?:safety|efficacy))?"
    r"(?:\s+(?:concerns?|reasons?|issues?|signals?|findings?))?",
    r"\bsafety profile (?:remained|remains|was) unchanged\b",
]
_RULES = [
    ("safety", r"safety|adverse event|side[- ]effect|toxic|\bdeaths?\b|liver enzyme|transaminase|\balt\b|\bast\b"
               r"|hepat|\baria\b"),
    ("efficacy_futility", r"futil|efficac|end ?point|did(?:n'?t| not) (?:meet|show|demonstrate|achieve)|failed to"
                          r"|fail to|no (?:clinical )?benefit|unlikely to|not likely to|interim analys"
                          r"|benefit[- /]?risk|risk[- /]?benefit|target engagement"
                          r"|no (?:significant |treatment )?effect|not (?:a )?useful|statistical(?:ly)? significan"
                          r"|no evidence|uptake|non-?specific|no clinical|lack of effect"),
    ("covid19", r"covid|sars-cov|coronavirus|pandemic"),
    ("enrolment", r"recruit|enrol|accrual|\binclusions?\b|\bincluded\b|\binclure\b"
                  r"|(?:no|not enough|lack of|insufficient) (?:\w+ )?(?:patients?|participants?|subjects?)|eligible"),
    ("funding", r"fund|budget|financ|\bresources?\b|lack of support|\bgrants?\b"),
    ("business_strategic", r"sponsor|business|strateg|compan(?:y|ies)|administrativ|commercial|portfolio"
                           r"|development|program|ownership|organi[sz]ation|withdrew support|focus"
                           r"|operating plan|ceased operations|decision"),
]


def rule_stop_category(why: str) -> str:
    t = why.casefold()
    t = re.sub(r"safety\s*(?:and|&|\\&)\s*efficacy|efficacy\s*(?:and|&|\\&)\s*safety", "efficacy", t)
    for pat in _NEGATIONS:
        t = re.sub(pat, " ", t)
    for cat, pat in _RULES:
        if re.search(pat, t):
            return cat
    return "other"


def ot_stop_category(cats: list[str]) -> str | None:
    if not cats:
        return None
    mapped = {OT_STOP_MAP.get(c, "other") for c in cats}
    return min(mapped, key=PRIORITY.index)


def stop_category(status: str | None, why: str | None, ot_cats: list[str] | None) -> tuple[str, str]:
    if status not in STOPPED:
        return "not_stopped", "status"
    ot = ot_stop_category(ot_cats or [])
    if ot:
        return ot, "opentargets"
    if not (why or "").strip():
        return "no_reason_given", "status"
    return rule_stop_category(why), "keyword_rule"


# --- name keys for matching ------------------------------------------------------------------------
_DOSE = re.compile(r"[\s,;:(\[-]*\d+(?:[.,]\d+)?\s*(?:mg|mcg|µg|μg|ug|g|ml|iu|units?|%|mg/kg|mg/day)(?![a-z])")
# words allowed after a dose for it to count as a trailing dose ("10 mg tablet once daily")
_DOSE_TAIL = {"tablet", "tablets", "tab", "capsule", "capsules", "cap", "oral", "daily", "once", "twice", "day",
              "per", "dose", "doses", "bid", "tid", "qid", "qd", "injection", "infusion", "solution", "patch",
              "kg", "week", "weekly", "month", "monthly", "film", "coated", "release", "extended", "odt", "sc",
              "intravenous", "subcutaneous", "the", "and", "for", "weeks", "months", "days", "times", "group",
              "arm", "low", "high", "cohort", "level", "titration", "mg", "ml", "x"}
PLACEBO = re.compile(r"\bplacebos?\b|\bsham\b|\bdummy\b|\bvehicle\b|\bsaline\b", re.I)
_LABEL = re.compile(r"^\[?(?:18f|11c|15o|123i|125i|99mtc|64cu|68ga|f-?18|c-?11)\]?[- ]?")
# names that are never matched on their own: bare isotopes, water, generic care
_GENERIC = re.compile(r"^(?:\[?(?:18f|11c|15o|123i|99mtc)\]?|f-? ?18|c-? ?11|fluorine-? ?18|carbon-? ?11|oxygen-? ?15"
                      r"|(?:15 ?o )?water|standard (?:of )?care|usual care|study drug|investigational product)$")
# text that joins two agents; a whole-word hit is not trusted when the rest of the term has such a joiner
# and another word that is not a dose or formulation word ("Curcumin and ginkgo extract", "hydrocodone/APAP")
_COMBO = re.compile(r"\band\b|\+|/|\bplus\b|\bwith\b|,|&|\bcombin|;")
_DOSE_ANY = re.compile(r"\d+(?:[.,]\d+)?\s*(?:mg|mcg|µg|μg|ug|g|ml|iu|units?|%|cm\^?2)(?:\s*/\s*\d*\s*[a-z]+)?")
FORM_WORDS = {"hcl", "hydrochloride", "odt", "er", "xr", "ir", "sr", "cr", "transdermal", "system", "tablets",
              "orally", "disintegrating", "formulation", "treatment", "experimental", "active", "dose", "pet",
              "scan", "imaging", "injection", "intranasal", "nasal", "spray", "suspension", "drops"}


def k_exact(s: str) -> str:
    s = re.sub(r"[®™©]", "", s or "")
    return re.sub(r"\s+", " ", s).strip(" .,;:").casefold()


def k_dose(s: str) -> str:
    """k_exact without a trailing dose, only if nothing but dose/formulation words follow it."""
    e = k_exact(s)
    m = _DOSE.search(e)
    if not m or m.start() == 0:
        return e
    tail = set(re.findall(r"[a-z]{2,}", e[m.end():]))
    return e[:m.start()].strip(" .,;:-") if tail <= _DOSE_TAIL else e


def k_label(s: str) -> str:
    """k_dose without a leading radiolabel ("[18F]AV-1451" -> "av-1451")."""
    d = k_dose(s)
    return _LABEL.sub("", d).strip() or d


def k_alnum(s: str) -> str:
    """Punctuation-free k_label ("MK0677" = "MK-0677"). Trial-restricted use only."""
    return re.sub(r"[^0-9a-z]", "", k_label(s))


# --- fetching --------------------------------------------------------------------------------------
def gql(p: Part, src: str, query: str, variables: dict | None = None) -> dict:
    res = p.post(src, OT_API, {"query": query, "variables": variables or {}}, pause=0.15)
    if res.get("errors"):
        raise RuntimeError(f"Open Targets error: {res['errors'][0].get('message', '')[:400]}")
    return res["data"]


def fetch_ctgov(p: Part, limit: int | None) -> list[dict]:
    studies, token = [], None
    size = min(limit or 1000, 1000)
    while True:
        params = {"query.cond": CONDITION, "pageSize": size, "fields": CT_FIELDS, "format": "json"}
        if token:
            params["pageToken"] = token
        page = p.get(SRC_CT, CT_API, params=params, pause=0.5)
        studies.extend(page.get("studies") or [])
        token = page.get("nextPageToken")
        print(f"[trials] ClinicalTrials.gov: {len(studies)} studies")
        if not token or (limit and len(studies) >= limit):
            break
    return studies[:limit] if limit else studies


CANDIDATE_Q = """query($id:String!){ disease(efoId:$id){ id name drugAndClinicalCandidates{ count rows{
    maxClinicalStage drug{ id }
    clinicalReports{ id source trialOverallStatus } } } } }"""

REPORT_Q = """query($ids:[String!]!){ clinicalReports(clinicalReportsIds:$ids){ id source trialOverallStatus
    trialWhyStopped trialStopReasonCategories drugs{ drugFromSource drug{ id } } } }"""

DRUG_Q = """query($ids:[String!]!){ drugs(chemblIds:$ids){ id name drugType maximumClinicalStage
    synonyms{ label source } tradeNames{ label source } parentMolecule{ id }
    mechanismsOfAction{ rows{ mechanismOfAction actionType targetName targets{ id } } } } }"""

MAPIDS_Q = """query($t:[String!]!){ mapIds(queryTerms:$t, entityNames:["drug"]){ mappings{ term hits{ id entity } } } }"""


def fetch_drugs(p: Part, ids: set[str], have: dict[str, dict]) -> None:
    todo = sorted(i for i in ids if i and i not in have)
    for b in range(0, len(todo), 50):
        for d in gql(p, SRC_CHEMBL, DRUG_Q, {"ids": todo[b:b + 50]})["drugs"]:
            have[d["id"]] = d
    if todo:
        print(f"[trials] fetched {len(todo)} drug records ({len(have)} total)")


def drug_names(d: dict) -> dict[str, set[str]]:
    """Trusted names of a drug by tier: ChEMBL preferred name, trade names, ChEMBL synonyms."""
    return {
        "name": {d["name"]},
        "trade_name": {x["label"] for x in d.get("tradeNames") or [] if x.get("source") != "AACT"},
        "synonym": {x["label"] for x in d.get("synonyms") or [] if x.get("source") != "AACT"},
    }


def family(d: dict) -> str:
    return ((d.get("parentMolecule") or {}).get("id")) or d["id"]


def resolve(ids: set[str], drugs: dict[str, dict]) -> str | None:
    """One drug ID, or the shared parent when every candidate is a form of the same parent molecule."""
    if len(ids) == 1:
        return next(iter(ids))
    fams = {family(drugs[i]) for i in ids if i in drugs}
    if len(fams) == 1 and len(ids) == len([i for i in ids if i in drugs]):
        return next(iter(fams))
    return None


# --- main ------------------------------------------------------------------------------------------
def run(limit: int | None = None) -> None:
    p = Part("trials")
    p.source(SRC_CT, name="ClinicalTrials.gov API v2", url="https://clinicaltrials.gov/data-api/api",
             licence="ClinicalTrials.gov Terms and Conditions (last updated 31 Jan 2023): US Government (NLM) data, "
                     "free reuse with attribution; NLM asserts copyright outside the US; some records may carry "
                     "third-party copyright",
             redistribution="open", version="pending",
             notes="Terms: https://clinicaltrials.gov/about-site/terms-conditions . Attribute 'ClinicalTrials.gov', "
                   "show the data timestamp (version column), keep current, and state modifications: we add "
                   "stop_category (Open Targets class or keyword rules) and ChEMBL drug IDs for interventions; "
                   "values are otherwise as published. Query: query.cond='Alzheimer Disease', all study types.")
    p.source(SRC_OTC, name="Open Targets Platform clinical reports", url="https://platform.opentargets.org",
             licence="CC0 1.0", redistribution="open", version="pending",
             notes="ClinicalReport.trialStopReasonCategories and per-trial drug citations; used to derive "
                   "trials.stop_category and trial_interventions.drug_id.")
    p.source(SRC_CHEMBL, name="ChEMBL via Open Targets Platform", url="https://www.ebi.ac.uk/chembl/",
             licence="CC BY-SA 3.0 (ChEMBL); Open Targets clinical model CC0", redistribution="share-alike",
             version="pending",
             notes="Drug names, types, synonyms, mechanisms of action and targets come from ChEMBL as bundled in "
                   "Open Targets. drug_indications is Open Targets' drug-indication model, which aggregates "
                   "ChEMBL, AACT/ClinicalTrials.gov, TTD, DailyMed, FDA, EMA, PMDA and USAN records; only their "
                   "identifiers are kept (other_refs), no text from them.")

    ct_ver = p.get(SRC_CT, CT_VERSION, pause=0.5)
    ct_version = f"API {ct_ver.get('apiVersion')}, data {ct_ver.get('dataTimestamp')}"
    v = gql(p, SRC_OTC, "{ meta { dataVersion { year month iteration } } }")["meta"]["dataVersion"]
    ot_version = f"{v['year']}.{v['month']}" + (f".{v['iteration']}" if v.get("iteration") else "")
    p.exec("UPDATE _sources SET version=? WHERE source_id=?", (ct_version, SRC_CT))
    p.exec("UPDATE _sources SET version=? WHERE source_id IN (?, ?)", (ot_version, SRC_OTC, SRC_CHEMBL))
    print(f"[trials] ClinicalTrials.gov {ct_version}; Open Targets {ot_version}")

    p.exec("""
    CREATE TABLE trials (trial_id TEXT PRIMARY KEY, title TEXT, acronym TEXT, phase TEXT, status TEXT,
      why_stopped TEXT, stop_category TEXT, start_date TEXT, completion_date TEXT, enrollment INTEGER, sponsor TEXT,
      sponsor_class TEXT, has_results INTEGER, study_type TEXT, conditions TEXT, url TEXT, source_id TEXT,
      primary_completion_date TEXT, enrollment_type TEXT, last_update TEXT, stop_category_source TEXT,
      ot_stop_categories TEXT);
    CREATE TABLE trial_interventions (trial_id TEXT, name TEXT, type TEXT, drug_id TEXT, source_id TEXT,
      other_names TEXT, match_method TEXT);
    CREATE TABLE drugs (drug_id TEXT PRIMARY KEY, name TEXT, drug_type TEXT, max_phase_ad TEXT,
      mechanism_summary TEXT, source_id TEXT, max_phase_any TEXT, parent_drug_id TEXT, ad_candidate INTEGER,
      trade_names TEXT, synonyms TEXT);
    CREATE TABLE drug_targets (drug_id TEXT, gene_id TEXT, action_type TEXT, mechanism TEXT, source_id TEXT,
      target_name TEXT, inherited_from TEXT, PRIMARY KEY (drug_id, gene_id, mechanism));
    CREATE TABLE drug_indications (drug_id TEXT, disease_id TEXT, phase TEXT, status TEXT, trial_ids TEXT,
      source_id TEXT, providers TEXT, other_refs TEXT, PRIMARY KEY (drug_id, disease_id));
    CREATE INDEX ti_trial ON trial_interventions(trial_id);
    CREATE INDEX ti_drug ON trial_interventions(drug_id);
    """)

    # 1. ClinicalTrials.gov ---------------------------------------------------------------------
    studies = fetch_ctgov(p, limit)
    nct_ids = [s["protocolSection"]["identificationModule"]["nctId"] for s in studies]

    # 2. Open Targets: Alzheimer's drug candidates (MONDO_0004975 and its descendants) ------------
    dis = gql(p, SRC_CHEMBL, '{ disease(efoId:"%s"){ id descendants } }' % DISEASE)["disease"]
    disease_ids = [DISEASE] + sorted(dis["descendants"])
    candidates: list[tuple[str, dict]] = []
    for did in disease_ids:
        d = gql(p, SRC_CHEMBL, CANDIDATE_Q, {"id": did})["disease"]
        rows = (d or {}).get("drugAndClinicalCandidates", {}).get("rows") or []
        candidates += [(did, r) for r in rows if r.get("drug")]
        print(f"[trials] Open Targets candidates for {did}: {len(rows)}")
    cited_by_trial: dict[str, set[str]] = collections.defaultdict(set)  # NCT -> drug IDs
    for _, r in candidates:
        for cr in r["clinicalReports"]:
            if cr["source"] == "ClinicalTrials.gov":
                cited_by_trial[cr["id"].upper()].add(r["drug"]["id"])

    # 3. Open Targets clinical reports for every trial: stop categories and cited drugs ------------
    reports: dict[str, dict] = {}
    for b in range(0, len(nct_ids), 500):
        ids = sorted(i.lower() for i in nct_ids[b:b + 500])
        for r in gql(p, SRC_OTC, REPORT_Q, {"ids": ids})["clinicalReports"]:
            reports[r["id"].upper()] = r
    from_source: dict[str, list[tuple[str, str]]] = collections.defaultdict(list)  # NCT -> [(text, drug)]
    for nct, r in reports.items():
        for d in r["drugs"]:
            if d.get("drug"):
                cited_by_trial[nct].add(d["drug"]["id"])
                from_source[nct].append((d["drugFromSource"] or "", d["drug"]["id"]))
    print(f"[trials] Open Targets has clinical reports for {len(reports)} of {len(nct_ids)} trials")

    drugs: dict[str, dict] = {}
    fetch_drugs(p, {r["drug"]["id"] for _, r in candidates} | set().union(*cited_by_trial.values()), drugs)

    # 4. trials rows ----------------------------------------------------------------------------
    trial_rows, iv_rows = [], []
    for s in studies:
        ps = s["protocolSection"]
        idm, sm = ps["identificationModule"], ps.get("statusModule") or {}
        dm, sp = ps.get("designModule") or {}, (ps.get("sponsorCollaboratorsModule") or {}).get("leadSponsor") or {}
        nct = idm["nctId"]
        rep = reports.get(nct) or {}
        cats = rep.get("trialStopReasonCategories") or []
        status, why = sm.get("overallStatus"), sm.get("whyStopped")
        cat, cat_src = stop_category(status, why, cats)
        phases = dm.get("phases") or []
        enr = dm.get("enrollmentInfo") or {}
        trial_rows.append({
            "trial_id": nct, "title": idm.get("briefTitle"), "acronym": idm.get("acronym"),
            "phase": "/".join(phases) or None, "status": status, "why_stopped": why, "stop_category": cat,
            "start_date": (sm.get("startDateStruct") or {}).get("date"),
            "completion_date": (sm.get("completionDateStruct") or {}).get("date"),
            "enrollment": enr.get("count"), "sponsor": sp.get("name"), "sponsor_class": sp.get("class"),
            "has_results": bool(s.get("hasResults")), "study_type": dm.get("studyType"),
            "conditions": (ps.get("conditionsModule") or {}).get("conditions") or [],
            "url": f"https://clinicaltrials.gov/study/{nct}", "source_id": SRC_CT,
            "primary_completion_date": (sm.get("primaryCompletionDateStruct") or {}).get("date"),
            "enrollment_type": enr.get("type"),
            "last_update": (sm.get("lastUpdatePostDateStruct") or {}).get("date"),
            "stop_category_source": cat_src, "ot_stop_categories": cats or None,
        })
        seen = set()
        for iv in (ps.get("armsInterventionsModule") or {}).get("interventions") or []:
            key = (iv.get("name"), iv.get("type"))
            if not iv.get("name") or key in seen:
                continue
            seen.add(key)
            iv_rows.append({"trial_id": nct, "name": iv["name"], "type": iv.get("type"), "drug_id": None,
                            "source_id": SRC_CT, "other_names": iv.get("otherNames") or [], "match_method": None})

    # 5. match interventions to ChEMBL ------------------------------------------------------------
    def trusted(did: str) -> set[str]:
        d = drugs.get(did)
        return set().union(*drug_names(d).values()) if d else set()

    def families(ids: set[str]) -> set[str]:
        return {family(drugs[i]) if i in drugs else i for i in ids}

    def equal_hits(terms: list[str], names_by_drug: dict[str, set[str]]) -> set[str]:
        hits = set()
        for keyf in (k_exact, k_dose, k_label, k_alnum):
            tk = {keyf(t) for t in terms} - {""}
            hits |= {did for did, nm in names_by_drug.items() if tk & ({keyf(n) for n in nm} - {""})}
            if hits:
                break
        return hits

    def word_hits(terms: list[str], cands: set[str]) -> tuple[set[str], set[str], bool]:
        """Cited drugs whose ChEMBL name occurs as a whole word: (clean hits, every hit, any hit inside
        combination text)."""
        found: dict[str, str] = {}
        seen_any: set[str] = set()
        combo = False
        for t in terms:
            for tk in {k_exact(t), k_label(t)}:
                for did in cands:
                    for n in trusted(did):
                        kn = k_exact(n)
                        if len(kn) < 4:
                            continue
                        m = re.search(r"(?<![0-9a-z-])" + re.escape(kn) + r"(?![0-9a-z])", tk)
                        if not m:
                            continue
                        seen_any.add(did)
                        rest = _DOSE_ANY.sub(" ", tk[:m.start()] + " " + tk[m.end():])
                        if _COMBO.search(rest) and set(re.findall(r"[a-z]{3,}", rest)) - _DOSE_TAIL - FORM_WORDS:
                            combo = True
                        else:
                            found[kn] = did
        nested = {a for a in found for b in found if a != b and a in b}  # "donepezil" inside "donepezil hcl"
        return {did for n, did in found.items() if n not in nested}, seen_any, combo

    def usable(t: str) -> bool:
        return bool(t) and not PLACEBO.search(t) and not _GENERIC.match(k_label(t)) and not _GENERIC.match(k_exact(t))

    for iv in iv_rows:
        if PLACEBO.search(iv["name"]):
            iv["match_method"] = "placebo"
            continue
        terms = [t for t in [iv["name"]] + list(iv["other_names"]) if usable(t)]
        iv["_terms"] = terms
        cands = cited_by_trial.get(iv["trial_id"], set())
        if not cands or not terms:
            continue
        words, every, combo = word_hits(terms, cands)
        # 5a. named exactly as a cited drug's ChEMBL name, trade name or synonym ...
        hits, method = equal_hits(terms, {did: trusted(did) for did in cands}), "ot_trial_name"
        if not hits:  # ... or exactly as the text Open Targets itself linked to that drug for this trial
            src = collections.defaultdict(set)
            for t, did in from_source.get(iv["trial_id"], []):
                src[did].add(t)
            hits, method = equal_hits(terms, src), "ot_trial_cited"
        if hits:
            got = resolve(hits, drugs)
            # the weakest route also refuses names that read as a combination ("PB and Taurursodiol")
            mixed = method == "ot_trial_cited" and any(
                _COMBO.search(r) and set(re.findall(r"[a-z]{3,}", r)) - _DOSE_TAIL - FORM_WORDS
                for r in (_DOSE_ANY.sub(" ", k_exact(t)) for t in terms))
            if got and not mixed and len(families(every | {got})) == 1:
                iv["drug_id"], iv["match_method"] = got, method
            else:  # several drugs, e.g. a combination product whose other names list its components
                iv["match_method"] = "ambiguous"
            continue
        # 5b. a cited drug's ChEMBL name appears as a whole word, outside combination text
        if words:
            got = resolve(words, drugs)
            if got and not combo:
                iv["drug_id"], iv["match_method"] = got, "ot_trial_word"
            else:
                iv["match_method"] = "ambiguous"
        elif combo:
            iv["match_method"] = "ambiguous"

    # 5c. exact name / trade name / synonym across Open Targets drugs (mapIds), for the rest
    todo = [iv for iv in iv_rows if not iv["match_method"] and iv["type"] in MATCH_TYPES_GLOBAL and iv["_terms"]]
    terms = sorted({k for iv in todo for t in iv["_terms"] for k in (k_exact(t), k_dose(t), k_label(t)) if len(k) >= 3})
    hit_ids: set[str] = set()
    for b in range(0, len(terms), 100):
        for m in gql(p, SRC_CHEMBL, MAPIDS_Q, {"t": terms[b:b + 100]})["mapIds"]["mappings"]:
            hit_ids |= {h["id"] for h in m.get("hits") or [] if h.get("entity") == "drug"}
    fetch_drugs(p, hit_ids, drugs)
    index: dict[str, dict[str, set[str]]] = {t: collections.defaultdict(set) for t in ("name", "trade_name", "synonym")}
    for d in drugs.values():
        for tier, labels in drug_names(d).items():
            for lab in labels:
                index[tier][k_exact(lab)].add(d["id"])

    def global_hit(t: str) -> tuple[str | None, str | None]:
        """(drug, tier) for one term; (None, 'ambiguous') if its first matching tier names several drugs."""
        keys = {k_exact(t), k_dose(t), k_label(t)} - {""}
        for tier in ("name", "trade_name", "synonym"):
            hits = set().union(*(index[tier].get(k, set()) for k in keys))
            if hits:
                got = resolve(hits, drugs)
                return (got, tier) if got else (None, "ambiguous")
        return None, None

    for iv in todo:
        main, *others = iv["_terms"] if usable(iv["name"]) else [None] + iv["_terms"]
        res = [global_hit(t) for t in ([main] if main else []) + others]
        if any(tier == "ambiguous" for _, tier in res):
            iv["match_method"] = "ambiguous"
            continue
        got = [(d, tier) for d, tier in res if d]
        if not got:
            continue
        if len(families({d for d, _ in got})) > 1:  # other names point at a different drug
            iv["match_method"] = "ambiguous"
            continue
        iv["drug_id"], iv["match_method"] = got[0]  # the main name's match when it has one

    # 6. drugs, targets, indications ------------------------------------------------------------
    used = {iv["drug_id"] for iv in iv_rows if iv["drug_id"]}
    cand_ids = {r["drug"]["id"] for _, r in candidates}
    fetch_drugs(p, used, drugs)  # resolve() may return a parent not yet fetched
    keep = used | cand_ids
    parents = {family(drugs[i]) for i in keep if i in drugs} - set(drugs)
    fetch_drugs(p, parents, drugs)

    max_ad: dict[str, str] = {}  # highest stage across Alzheimer's disease and its descendants
    for _, r in candidates:
        did, st = r["drug"]["id"], r["maxClinicalStage"]
        if did not in max_ad or STAGE_RANK.get(st, -1) > STAGE_RANK.get(max_ad[did], -1):
            max_ad[did] = st

    def moa_rows(d: dict) -> list[dict]:
        return [m for m in ((d.get("mechanismsOfAction") or {}).get("rows") or [])]

    drug_rows, target_rows = [], {}
    for did in sorted(keep):
        d = drugs.get(did)
        if not d:
            continue
        rows, inherited = moa_rows(d), None
        par = (d.get("parentMolecule") or {}).get("id")
        if not any(m["targets"] for m in rows) and par and par in drugs and moa_rows(drugs[par]):
            rows, inherited = moa_rows(drugs[par]), par
        mechs = sorted({m["mechanismOfAction"] for m in rows if m.get("mechanismOfAction")})
        names = drug_names(d)
        drug_rows.append({
            "drug_id": did, "name": d["name"], "drug_type": d.get("drugType"), "max_phase_ad": max_ad.get(did),
            "mechanism_summary": "; ".join(mechs) or None, "source_id": SRC_CHEMBL,
            "max_phase_any": d.get("maximumClinicalStage"), "parent_drug_id": par, "ad_candidate": did in cand_ids,
            "trade_names": sorted(names["trade_name"]), "synonyms": sorted(names["synonym"]),
        })
        for m in rows:
            for t in m.get("targets") or []:
                target_rows[(did, t["id"], m["mechanismOfAction"])] = {
                    "drug_id": did, "gene_id": t["id"], "action_type": m.get("actionType"),
                    "mechanism": m["mechanismOfAction"], "source_id": SRC_CHEMBL,
                    "target_name": m.get("targetName"), "inherited_from": inherited}

    ind_rows = []
    for did_disease, r in candidates:
        reps = r["clinicalReports"]
        ct = [c for c in reps if c["source"] == "ClinicalTrials.gov"]
        statuses = {c.get("trialOverallStatus") for c in ct}
        if r["maxClinicalStage"] == "APPROVAL":
            status = "approved"
        elif statuses & ONGOING:
            status = "ongoing"
        elif "COMPLETED" in statuses:
            status = "completed"
        elif ct and statuses <= STOPPED:
            status = "stopped"
        else:
            status = "unknown"
        ind_rows.append({
            "drug_id": r["drug"]["id"], "disease_id": did_disease, "phase": r["maxClinicalStage"], "status": status,
            "trial_ids": sorted({c["id"].upper() for c in ct}), "source_id": SRC_CHEMBL,
            "providers": sorted({c["source"] for c in reps}),
            "other_refs": sorted({f"{c['source']}:{c['id']}" for c in reps if c["source"] != "ClinicalTrials.gov"}),
        })

    p.insert("trials", trial_rows)
    p.insert("trial_interventions", [{k: v for k, v in iv.items() if not k.startswith("_")} for iv in iv_rows])
    p.insert("drugs", drug_rows)
    p.insert("drug_targets", target_rows.values())
    p.insert("drug_indications", ind_rows, replace=True)

    # 7. summary ----------------------------------------------------------------------------------
    drugish = [iv for iv in iv_rows if iv["type"] in ("DRUG", "BIOLOGICAL")]
    real = [iv for iv in drugish if iv["match_method"] != "placebo"]
    n_match = sum(1 for iv in real if iv["drug_id"])
    print(f"[trials] {len(trial_rows)} trials ({sum(1 for t in trial_rows if t['study_type'] == 'INTERVENTIONAL')} "
          f"interventional, {sum(1 for t in trial_rows if t['has_results'])} with results)")
    print(f"[trials] drug/biological interventions: {len(drugish)}, non-placebo {len(real)}, matched {n_match} "
          f"({100 * n_match / max(1, len(real)):.1f}%); by method "
          f"{dict(collections.Counter(iv['match_method'] for iv in iv_rows if iv['match_method']))}")
    print(f"[trials] stop_category: {dict(collections.Counter(t['stop_category'] for t in trial_rows))}")
    missing = set(cited_by_trial) - set(nct_ids)
    print(f"[trials] {len(missing)} NCT IDs cited by Open Targets for Alzheimer's are not in the ClinicalTrials.gov "
          f"condition query (kept only in drug_indications.trial_ids)")
    p.close()


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--limit", type=int, help="only the first N ClinicalTrials.gov studies")
    a = ap.parse_args(argv)
    run(limit=a.limit)


if __name__ == "__main__":
    main()
