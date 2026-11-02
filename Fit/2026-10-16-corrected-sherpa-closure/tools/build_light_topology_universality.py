#!/usr/bin/env python3
"""Build raw and common-pT standardized ttbar/Zll light-SF comparisons.

U1 uses a shared four-bin pT distribution equal to the average of the two
nominal light-jet pT distributions. The result is central-value-only because
the source products do not retain shared-event/background covariance.
"""

from __future__ import annotations

import csv
import math
from pathlib import Path


CAMPAIGN = Path(__file__).resolve().parents[1]
INPUT = CAMPAIGN / "results" / "light_topology_u0_gn2flip" / "tagger_process_sf_points.csv"
OUTPUT = CAMPAIGN / "results" / "LIGHT_TOPOLOGY_UNIVERSALITY.csv"
PT_BINS = ((20, 40), (40, 60), (60, 140), (140, 400))
INTERVALS = ("100-90", "90-85", "85-77", "77-70", "70-65", "65-0")
PROBES = ("bLep", "W")


def _bin_efficiencies(row: dict[str, str], prefix: str) -> tuple[float, float, float]:
    passed = float(row[f"{prefix}_pass_sumw"])
    failed = float(row[f"{prefix}_fail_sumw"])
    total = passed + failed
    if not math.isfinite(total) or total <= 0:
        raise ValueError(f"Invalid {prefix} light-jet denominator in row: {row}")
    efficiency = passed / total
    if not math.isfinite(efficiency) or not 0.0 <= efficiency <= 1.0:
        raise ValueError(f"Invalid {prefix} efficiency in row: {row}")
    return efficiency, total, passed


def _raw_sf(rows: list[dict[str, str]]) -> float:
    efficiencies = {}
    for prefix in ("nominal", "alternative"):
        passed = 0.0
        total = 0.0
        for row in rows:
            _, denominator, numerator = _bin_efficiencies(row, prefix)
            passed += numerator
            total += denominator
        efficiencies[prefix] = passed / total
    if efficiencies["nominal"] <= 0:
        raise ValueError("Raw pT-integrated nominal efficiency is zero")
    return efficiencies["alternative"] / efficiencies["nominal"]


def _standardized_sf(rows: list[dict[str, str]], weights: tuple[float, ...]) -> float:
    by_bin = {(int(row["pt_low"]), int(row["pt_high"])): row for row in rows}
    nominal = 0.0
    alternative = 0.0
    for weight, pt in zip(weights, PT_BINS, strict=True):
        row = by_bin[pt]
        nominal += weight * _bin_efficiencies(row, "nominal")[0]
        alternative += weight * _bin_efficiencies(row, "alternative")[0]
    if nominal <= 0:
        raise ValueError("Common-pT standardized nominal efficiency is zero")
    return alternative / nominal


def _group(
    rows: list[dict[str, str]], process: str, probe: str, interval: str
) -> list[dict[str, str]]:
    selected = [
        row for row in rows
        if row["process"] == process
        and row["probe"] == probe
        and row["physical_tagger"] == "GN2v01"
        and row["flavour"] == "light"
        and row["pcbt_interval"] == interval
    ]
    if len(selected) != len(PT_BINS):
        raise ValueError(
            f"Expected {len(PT_BINS)} pT rows for process={process}, probe={probe}; "
            f"found {len(selected)}"
        )
    found_bins = {(int(row["pt_low"]), int(row["pt_high"])) for row in selected}
    if found_bins != set(PT_BINS):
        raise ValueError(
            f"Incompatible pT grid for process={process}, probe={probe}: {found_bins}"
        )
    return sorted(selected, key=lambda row: (int(row["pt_low"]), int(row["pt_high"])))


def main() -> None:
    with INPUT.open(newline="", encoding="utf-8") as stream:
        rows = list(csv.DictReader(stream))
    if not rows:
        raise ValueError(f"Empty input table: {INPUT}")

    output_rows = []
    for interval in INTERVALS:
        for probe in PROBES:
            ttbar = _group(rows, "ttbar", probe, interval)
            zll = _group(rows, "zll", "zll", interval)

            nominal_shapes = []
            for group_rows in (ttbar, zll):
                totals = [_bin_efficiencies(row, "nominal")[1] for row in group_rows]
                total = sum(totals)
                if not math.isfinite(total) or total <= 0:
                    raise ValueError(f"Invalid nominal pT spectrum for {probe}, {interval}")
                nominal_shapes.append(tuple(value / total for value in totals))
            common_weights = tuple(
                0.5 * (left + right)
                for left, right in zip(nominal_shapes[0], nominal_shapes[1], strict=True)
            )
            weight_sum = sum(common_weights)
            if not math.isclose(weight_sum, 1.0, rel_tol=0.0, abs_tol=1e-14):
                raise ValueError(f"Common pT weights do not sum to one: {common_weights}")

            raw_ttbar = _raw_sf(ttbar)
            raw_zll = _raw_sf(zll)
            matched_ttbar = _standardized_sf(ttbar, common_weights)
            matched_zll = _standardized_sf(zll, common_weights)
            output_rows.append({
                "physical_tagger": "GN2v01",
                "flavour": "light",
                "ttbar_probe": probe,
                "pcbt_interval": interval,
                "pt_bins": ";".join(f"{low}-{high}" for low, high in PT_BINS),
                "raw_sf_ttbar": raw_ttbar,
                "raw_sf_zll": raw_zll,
                "U0_raw_transfer_ttbar_over_zll": raw_ttbar / raw_zll,
                "U1_common_pt_sf_ttbar": matched_ttbar,
                "U1_common_pt_sf_zll": matched_zll,
                "U1_common_pt_transfer_ttbar_over_zll": matched_ttbar / matched_zll,
                "pt_weight_20_40": common_weights[0],
                "pt_weight_40_60": common_weights[1],
                "pt_weight_60_140": common_weights[2],
                "pt_weight_140_400": common_weights[3],
                "U0_U1_uncertainty_status": "central_value_only; shared topology covariance unavailable",
                "U2_pt_eta_status": "unavailable; source truth parents have no probe-eta axis",
                "U3_pt_eta_qg_status": "unavailable; no producer-validated quark/gluon label",
            })

    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    with OUTPUT.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(output_rows[0]))
        writer.writeheader()
        writer.writerows(output_rows)
    print(f"Wrote {OUTPUT} ({len(output_rows)} topology/interval rows; U0 and U1 central values)")


if __name__ == "__main__":
    main()
