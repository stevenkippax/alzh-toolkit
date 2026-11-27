"""Build the versioned offline explorer and evidence ZIP from the installed toolkit."""

import argparse
import hashlib
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

from alzh import evidence, followup, followup_page


def build(destination):
    page, assets = followup_page.render(standalone=True)
    files = {
        "Open results.html": page.encode(),
        **{"data/" + name: raw for name, raw in assets.items()},
    }
    source = Path(__file__).resolve().parents[1]
    for document in (
        "docs/open-data-followup.md",
        "docs/open-data-results.md",
        "DATA_LICENCES.md",
        "LICENSE",
    ):
        files[document] = (source / document).read_bytes()
    files["README.md"] = f"""# Alzheimer’s open-data evidence · v{followup.VERSION}

Open **Open results.html** in a browser to search the trial decisions and inspect the donor and marker results offline. The **data** folder holds the machine-readable downloads. For the underlying methods and interpretation, read **docs/open-data-followup.md** and **docs/open-data-results.md**.

From the tagged source, run these commands with Python 3.12+ and uv.

```sh
uv run --frozen alzh evidence followup trials
uv run --frozen alzh evidence followup stage
uv run --frozen alzh evidence followup trem2
```

The stage FASTQ manifest lists public ENA accessions, file sizes and MD5s. The release provides the derived counts and the independent count audit. The trial protocol snapshot is compressed JSON. Its external-files checksum refers to the uncompressed JSON. See the supplied source audits and original study records when citing these data. The package also includes a blank second-review worksheet.

Verify the extracted files with `shasum -a 256 -c SHA256SUMS`. [Open the public toolkit release]({followup.RELEASE})
""".encode()
    rows = followup.table(followup.DATA / "trial-adjudication.tsv")
    columns = (
        "trial",
        "title",
        "phase",
        "population",
        "arms",
        "primary_outcomes",
        "registry",
    )
    blank = (
        "second_screen",
        "second_outcome",
        "second_evidence",
        "second_source",
        "uncertainty",
    )
    review = [
        {**{key: row[key] for key in columns}, **dict.fromkeys(blank, "")}
        for row in rows
    ]
    files["second-review/worksheet.tsv"] = evidence.tsv(review).encode()
    files["second-review/README.md"] = b"""# Independent second review

Use worksheet.tsv before consulting the existing decisions. Record the design, your study-level outcome, the prespecified rule, the population and a primary source. The screen targets randomized, placebo-controlled drug studies in AD or AD-risk populations with primary clinical cognition, daily function, incidence or global progression outcomes. Record symptom, safety, biomarker, comparator, population and other exclusions separately. Record mixed treatment results, unclear success rules and premature stops that prevent interpretation as separate outcomes.

After completing the worksheet, join by the NCT identifier to data/trial-adjudication.tsv. Report design agreement for all 120 and decision agreement for core trials with two reviews. Preserve competing interpretations and their sources.
"""
    files["SHA256SUMS"] = "".join(
        f"{hashlib.sha256(raw).hexdigest()}  {name}\n"
        for name, raw in sorted(files.items())
    ).encode()
    destination.parent.mkdir(parents=True, exist_ok=True)
    with ZipFile(destination, "w") as archive:
        for name, raw in sorted(files.items()):
            info = ZipInfo(name, (2026, 11, 27, 0, 0, 0))
            info.create_system = 3
            info.external_attr = 0o100644 << 16
            archive.writestr(info, raw, compress_type=ZIP_DEFLATED, compresslevel=9)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    build(parser.parse_args().output)
