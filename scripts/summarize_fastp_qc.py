#!/usr/bin/env python3
"""Summarize final fastp JSON reports for the 41 newly sequenced isolates."""

from __future__ import annotations

import json
import statistics
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
QC_DIR = ROOT / "data" / "qc" / "fastp_json"


def main() -> None:
    q30_rates = []
    total_before = 0
    total_after = 0

    for path in sorted(QC_DIR.glob("*.json")):
        data = json.loads(path.read_text())
        before = data["summary"]["before_filtering"]
        after = data["summary"]["after_filtering"]
        total_before += int(before["total_reads"])
        total_after += int(after["total_reads"])
        q30_rates.append(float(after["q30_rate"]) * 100)

    print(f"fastp_reports\t{len(q30_rates)}")
    print(f"q30_percent_min\t{min(q30_rates):.2f}")
    print(f"q30_percent_median\t{statistics.median(q30_rates):.2f}")
    print(f"q30_percent_max\t{max(q30_rates):.2f}")
    print(f"reads_before_filtering\t{total_before}")
    print(f"reads_after_filtering\t{total_after}")
    print(f"surviving_reads_percent\t{(total_after / total_before * 100):.2f}")


if __name__ == "__main__":
    main()

