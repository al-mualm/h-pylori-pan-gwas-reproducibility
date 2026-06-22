#!/usr/bin/env python3
"""Recalculate pan-genome category counts from Roary gene_presence_absence.csv."""

from __future__ import annotations

import csv
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
GPA = ROOT / "data" / "pangenome" / "gene_presence_absence.csv"


def main() -> None:
    with GPA.open(newline="") as handle:
        rows = list(csv.DictReader(handle))

    sample_count = len(rows[0].keys()) - 14

    counts = {
        "core_99_100": 0,
        "soft_core_95_99": 0,
        "shell_15_95": 0,
        "cloud_0_15": 0,
    }

    for row in rows:
        present = int(row["No. isolates"])
        fraction = present / sample_count
        if fraction >= 0.99:
            counts["core_99_100"] += 1
        elif fraction >= 0.95:
            counts["soft_core_95_99"] += 1
        elif fraction >= 0.15:
            counts["shell_15_95"] += 1
        else:
            counts["cloud_0_15"] += 1

    print(f"sample_count\t{sample_count}")
    print(f"total_gene_families\t{len(rows)}")
    for key, value in counts.items():
        print(f"{key}\t{value}")


if __name__ == "__main__":
    main()

