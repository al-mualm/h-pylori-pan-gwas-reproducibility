#!/usr/bin/env python3
"""Generate corrected Figure 4 from LMM lrt-pvalue results."""

from __future__ import annotations

import csv
import math
import statistics
from pathlib import Path
from statistics import NormalDist

import matplotlib.pyplot as plt


ROOT = Path(__file__).resolve().parents[1]
PYSEER = ROOT / "data" / "gwas" / "pyseer_results.tsv"
OUT = ROOT / "figures" / "figure4_lmm_unflagged.png"


def as_float(value: str) -> float | None:
    try:
        parsed = float(value)
    except (TypeError, ValueError):
        return None
    return parsed if math.isfinite(parsed) else None


def lambda_gc(pvalues: list[float]) -> float:
    normal = NormalDist()
    observed = []
    for pvalue in pvalues:
        if 0 < pvalue <= 1:
            z_score = normal.inv_cdf(1 - pvalue / 2)
            observed.append(z_score * z_score)
    expected_median = normal.inv_cdf(0.75) ** 2
    return statistics.median(observed) / expected_median


def main() -> None:
    with PYSEER.open(newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))

    all_lrt = []
    unflagged_lrt = []
    flagged_x = []
    flagged_y = []
    unflagged_x = []
    unflagged_y = []

    for index, row in enumerate(rows, start=1):
        pvalue = as_float(row["lrt-pvalue"])
        if pvalue is None or pvalue <= 0:
            continue
        y_value = -math.log10(pvalue)
        all_lrt.append(pvalue)
        if (row.get("notes") or "").strip():
            flagged_x.append(index)
            flagged_y.append(y_value)
        else:
            unflagged_lrt.append(pvalue)
            unflagged_x.append(index)
            unflagged_y.append(y_value)

    observed = sorted([-math.log10(pvalue) for pvalue in unflagged_lrt])
    n = len(observed)
    expected = sorted([-math.log10((rank - 0.5) / n) for rank in range(1, n + 1)])
    lam = lambda_gc(unflagged_lrt)

    fig, axes = plt.subplots(
        1,
        2,
        figsize=(10.5, 3.6),
        gridspec_kw={"width_ratios": [2.25, 1]},
        constrained_layout=True,
    )

    axes[0].scatter(flagged_x, flagged_y, s=8, c="#bdbdbd", linewidths=0, label="flagged")
    axes[0].scatter(unflagged_x, unflagged_y, s=10, c="#111111", linewidths=0, label="unflagged")
    axes[0].axhline(-math.log10(1e-5), color="#d62728", linewidth=1.0)
    axes[0].set_title("A  LMM pan-GWAS")
    axes[0].set_xlabel("Tested gene-cluster index (1-3,259)")
    axes[0].set_ylabel("-log10(lrt-pvalue)")
    axes[0].legend(frameon=False, fontsize=8, loc="upper right")

    axes[1].scatter(expected, observed, s=10, c="#1f77b4", linewidths=0)
    max_axis = max(expected[-1], observed[-1]) * 1.05
    axes[1].plot([0, max_axis], [0, max_axis], color="#9ecae1", linewidth=1)
    axes[1].set_title(f"B  QQ plot (lambdaGC={lam:.2f})")
    axes[1].set_xlabel("Expected -log10(p)")
    axes[1].set_ylabel("Observed -log10(p)")
    axes[1].set_xlim(0, max_axis)
    axes[1].set_ylim(0, max_axis)

    fig.savefig(OUT, dpi=300)
    print(f"wrote\t{OUT}")


if __name__ == "__main__":
    main()

