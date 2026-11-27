"""Extract Wang et al. supplementary Table S5, with its European-significance filter intact.

Usage: python examples/extract_wang_trem2.py supplement.xlsx output.tsv
Install openpyxl for this optional source-workbook check.
"""

import argparse
import csv
import hashlib
from pathlib import Path

import openpyxl

SOURCE = "https://pmc-oa-opendata.s3.amazonaws.com/PMC10763080.1/13024_2023_687_MOESM2_ESM.xlsx"
WINDOW = (60_004_475, 60_504_475)


def extract(source, destination):
    sheet = openpyxl.load_workbook(source, read_only=True, data_only=True)["TS5"]
    rows = iter(sheet.values)
    title, population, fields = next(rows), next(rows), next(rows)
    if (
        "P<5e-8 in EUR" not in title[0]
        or population[16] != "nonEUR"
        or fields[16:21] != ("EAF", "N", "β", "SE", "P")
    ):
        raise ValueError("Unexpected Table S5 title or column labels")
    with destination.open("w") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(
            [
                "variant",
                "chrom",
                "position_grch38",
                "effect_allele",
                "other_allele",
                "eur_eaf",
                "eur_n",
                "eur_beta",
                "eur_se",
                "eur_p",
                "noneur_eaf",
                "noneur_n",
                "noneur_beta",
                "noneur_se",
                "noneur_p",
                "excel_row",
            ]
        )
        for location, row in enumerate(rows, 4):
            if row[1] != 11 or not WINDOW[0] <= row[2] <= WINDOW[1]:
                continue
            effect, other = row[3].split("/")
            writer.writerow(
                [
                    row[0],
                    row[1],
                    row[2],
                    effect,
                    other,
                    *row[10:15],
                    *row[16:21],
                    location,
                ]
            )
    print(f"Source workbook SHA-256 {hashlib.sha256(source.read_bytes()).hexdigest()}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("workbook", type=Path)
    parser.add_argument("destination", type=Path)
    args = parser.parse_args()
    extract(args.workbook, args.destination)
