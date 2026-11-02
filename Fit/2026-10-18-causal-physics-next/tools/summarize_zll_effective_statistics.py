#!/usr/bin/env python3
"""Summarize fit-template support and explicit signed-weight data gaps."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path


GENERATORS = ("Sherpa", "MadGraph", "Powheg")


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as stream:
        rows = list(csv.DictReader(stream))
    if not rows:
        raise RuntimeError(f"Empty effective-statistics input: {path}")
    return rows


def write_csv(path: Path, rows: list[dict[str, str]]) -> None:
    if not rows:
        raise RuntimeError(f"Refusing to write empty statistics summary: {path}")
    if path.exists():
        raise FileExistsError(path)
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results_dir", type=Path)
    args = parser.parse_args()
    primary = read_csv(args.results_dir / "ZLL_EFFECTIVE_STATISTICS.csv")
    composite = read_csv(args.results_dir / "ZLL_EFFECTIVE_STATISTICS_FIT_COMPOSITE.csv")

    support_rows = []
    sign_rows = []
    for source_scope, rows in (
        ("alternative Z+jets only", primary),
        ("configured alternative plus common backgrounds", composite),
    ):
        for generator in GENERATORS:
            current = [row for row in rows if row["generator"] == generator]
            if len(current) != 468:
                raise RuntimeError(
                    f"Expected 468 exact template-bin rows for {generator}/{source_scope}; found {len(current)}"
                )
            all_neff = [float(row["fit_msv_bin_neff"]) for row in current]
            wp85_90 = [
                row for row in current
                if row["pcbt_interval"] in ("90-85", "85-77")
            ]
            pt60_140 = [
                row for row in wp85_90
                if row["pt_low_GeV"] == "60" and row["pt_high_GeV"] == "140"
            ]
            low_counts = {
                threshold: sum(float(row["fit_msv_bin_neff"]) < threshold for row in current)
                for threshold in (5, 10, 20, 50)
            }
            support_rows.append({
                "generator": generator,
                "template_scope": source_scope,
                "fit_template_bin_count": str(len(current)),
                "min_Neff_all_fit_bins": f"{min(all_neff):.17g}",
                "min_Neff_WP90_85_and_85_77_all_pT": f"{min(float(r['fit_msv_bin_neff']) for r in wp85_90):.17g}",
                "min_Neff_WP90_85_and_85_77_pT60_140": f"{min(float(r['fit_msv_bin_neff']) for r in pt60_140):.17g}",
                "cells_Neff_lt_5": str(low_counts[5]),
                "cells_Neff_lt_10": str(low_counts[10]),
                "cells_Neff_lt_20": str(low_counts[20]),
                "cells_Neff_lt_50": str(low_counts[50]),
                "raw_event_count": "unavailable from projected weighted histograms",
                "root_entries_are_raw_count": "no; representative GetEntries values are non-integral",
            })
            sign_rows.append({
                "generator": generator,
                "template_scope": source_scope,
                "positive_sumw": "not retained separately in the fit-facing histograms",
                "negative_sumw": "not retained separately in the fit-facing histograms",
                "negative_weight_fraction": "not retained; cannot be reconstructed from signed net bins",
                "available_statistic": "per-bin SumW, SumW2, and derived Neff in the paired effective-statistics table",
                "source_limitation": (
                    "fit-facing pTSplits TH1 templates retain weighted totals and Sumw2 but not event-level "
                    "weight signs or raw fill counts"
                ),
            })

    write_csv(args.results_dir / "ZLL_EFFECTIVE_STATISTICS_SUMMARY.csv", support_rows)
    write_csv(args.results_dir / "ZLL_NEGATIVE_WEIGHT_AUDIT.csv", sign_rows)
    print(
        f"Wrote {len(support_rows)} support summaries and {len(sign_rows)} signed-weight availability rows"
    )


if __name__ == "__main__":
    main()
