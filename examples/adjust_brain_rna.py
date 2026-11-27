"""Run the exploratory age, sex and RIN sensitivity in the temporal cohort.

Use the case's archived counts and the three published covariates from Table 1.
Dependencies: numpy and scipy. No participant-level output is written.
"""

import argparse
import csv
import gzip
import hashlib
import json
import urllib.request
from pathlib import Path
from xml.etree import ElementTree

import numpy as np
from scipy.stats import t

from alzh.raw_mirna import DATA, TARGETS, inputs

SOURCE = "https://pmc-oa-opendata.s3.amazonaws.com/PMC12910096.1/PMC12910096.1.xml"


def analyse(data=DATA, xml=None):
    if xml:
        raw = xml.read_bytes()
    else:
        with urllib.request.urlopen(SOURCE, timeout=30) as response:
            raw = response.read()
    root = ElementTree.fromstring(raw)
    table = root.find(".//table-wrap[@id='Tab1']/table")
    fields = ["Sample", "Sex", "Age (years)", "RIN"]
    headings = ["".join(c.itertext()) for c in table.findall(".//tr")[0].findall("th")]
    cols = [headings.index(s) for s in fields]
    meta = {}
    for row in table.findall(".//tr")[1:]:
        cells = row.findall("td")
        if cells:
            name, sex, age, rin = ("".join(cells[j].itertext()).strip() for j in cols)
            meta[name] = (sex, float(age), float(rin))
    samples = [r for r in inputs() if r["study"] == "GSE309036"]
    with (data / "rna-qc.tsv").open() as f:
        total = {
            r["run"]: int(r["molecules"]) for r in csv.DictReader(f, delimiter="\t")
        }
    with gzip.open(data / "rna-counts.tsv.gz", "rt") as f:
        counts = {
            r["run"]: int(r["molecules"])
            for r in csv.DictReader(f, delimiter="\t")
            if r["mirna"] == TARGETS[0]
        }
    cov = [meta[r["table1_label"]] for r in samples]
    indicator = np.array([int(r["group"] == "AD") for r in samples])
    age = np.array([m[1] for m in cov])
    rin = np.array([m[2] for m in cov])
    female = np.array([int(m[0] == "F") for m in cov])
    y = np.log2(
        [1e6 * (counts.get(r["run"], 0) + 0.5) / (total[r["run"]] + 1) for r in samples]
    )
    x = np.column_stack(
        [np.ones(len(y)), indicator, age - age.mean(), female, rin - rin.mean()]
    )
    if np.linalg.matrix_rank(x) < x.shape[1]:
        raise ValueError("The covariate design is not full rank")
    pinv = np.linalg.pinv(x)
    coef = pinv @ y
    hat = np.diag(x @ pinv)
    residual = (y - x @ coef) / (1 - hat)
    se = np.sqrt(np.diag((pinv * residual**2) @ pinv.T))[1]
    df = len(y) - x.shape[1]
    delta = t.ppf(0.975, df) * se
    return {
        "study": "GSE309036",
        "mirna": TARGETS[0],
        "n": len(y),
        "female_AD": int(female[indicator == 1].sum()),
        "female_control": int(female[indicator == 0].sum()),
        "adjusted_mean_difference": float(coef[1]),
        "hc3_se": float(se),
        "df": df,
        "ci95": [float(coef[1] - delta), float(coef[1] + delta)],
        "p": float(2 * t.sf(abs(coef[1] / se), df)),
        "source": SOURCE,
        "source_sha256": hashlib.sha256(raw).hexdigest(),
        "method": "Exploratory linear regression of donor log2 canonical CPM on AD status, age, recorded sex and RIN. HC3 standard errors and t intervals with n minus p degrees of freedom. Group overlap is limited. Prefrontal covariates were unavailable at matched donor level.",
    }


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--xml", type=Path)
    ap.add_argument("--data", type=Path, default=DATA)
    args = ap.parse_args()
    print(json.dumps(analyse(args.data, args.xml), indent=2, allow_nan=False))
