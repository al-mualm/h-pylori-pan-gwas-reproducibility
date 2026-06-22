#!/usr/bin/env python3
"""Recalculate LMM BH q-values and lambdaGC from the Pyseer result table."""

from __future__ import annotations

import csv
import math
import statistics
from collections import Counter
from pathlib import Path
from statistics import NormalDist


ROOT = Path(__file__).resolve().parents[1]
PYSEER = ROOT / "data" / "gwas" / "pyseer_results.tsv"


def as_float(value: str) -> float | None:
    try:
        parsed = float(value)
    except (TypeError, ValueError):
        return None
    return parsed if math.isfinite(parsed) else None


def bh_adjust(pairs: list[tuple[str, float]]) -> dict[str, float]:
    """Benjamini-Hochberg adjustment with monotonic step-up correction."""

    ordered = sorted(pairs, key=lambda item: item[1])
    n = len(ordered)
    adjusted: dict[str, float] = {}
    running = 1.0

    for index in range(n - 1, -1, -1):
        key, pvalue = ordered[index]
        rank = index + 1
        running = min(running, pvalue * n / rank)
        adjusted[key] = min(running, 1.0)

    return adjusted


def lambda_gc(pvalues: list[float]) -> float:
    """Median observed chi-square divided by expected median under chi-square(1)."""

    normal = NormalDist()
    chi_square_values = []
    for pvalue in pvalues:
        if 0 < pvalue <= 1:
            z_score = normal.inv_cdf(1 - pvalue / 2)
            chi_square_values.append(z_score * z_score)

    expected_median = normal.inv_cdf(0.75) ** 2
    return statistics.median(chi_square_values) / expected_median


def main() -> None:
    with PYSEER.open(newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))

    note_counts = Counter((row.get("notes") or "").strip() or "<blank>" for row in rows)

    all_lrt = [
        (row["variant"], as_float(row["lrt-pvalue"]))
        for row in rows
        if as_float(row["lrt-pvalue"]) is not None
    ]
    all_lrt = [(variant, pvalue) for variant, pvalue in all_lrt if pvalue is not None]

    unflagged_rows = [row for row in rows if not (row.get("notes") or "").strip()]
    unflagged_lrt = [
        (row["variant"], as_float(row["lrt-pvalue"]))
        for row in unflagged_rows
        if as_float(row["lrt-pvalue"]) is not None
    ]
    unflagged_lrt = [(variant, pvalue) for variant, pvalue in unflagged_lrt if pvalue is not None]

    all_q = bh_adjust(all_lrt)
    unflagged_q = bh_adjust(unflagged_lrt)

    unflagged_pvalues = [pvalue for _, pvalue in unflagged_lrt]

    print(f"pyseer_rows\t{len(rows)}")
    print("note_counts\t" + ",".join(f"{key}:{value}" for key, value in note_counts.items()))
    print(f"all_lmm_lrt_tests\t{len(all_lrt)}")
    print(f"all_lmm_lrt_fdr_0.05\t{sum(q <= 0.05 for q in all_q.values())}")
    print(f"unflagged_lmm_lrt_tests\t{len(unflagged_lrt)}")
    print(f"unflagged_lmm_lrt_fdr_0.05\t{sum(q <= 0.05 for q in unflagged_q.values())}")
    print(f"unflagged_lmm_lrt_lambda_gc\t{lambda_gc(unflagged_pvalues):.3f}")


if __name__ == "__main__":
    main()

