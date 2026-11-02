#!/usr/bin/env python3
"""Summarise primary-bin Zll q/g results from the canonical CSV tables.

This script does not read ROOT files or redefine event selections. It keeps the
configured 20--400 GeV pT bins and integrates the parent composition over eta.
"""

from __future__ import annotations

import argparse
import csv
import math
import statistics
from pathlib import Path


PRIMARY_PT_HIGH_GEV = 400.0
ORIGINS = ("uds", "gluon", "other", "unavailable")
PAIRS = ("PP8/Sherpa", "MG/Sherpa")
RANK_LABELS = {
    1: "100-90",
    2: "90-85",
    3: "85-77",
    4: "77-70",
    5: "70-65",
    6: "65-0",
}


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def number(row: dict[str, str], field: str) -> float | None:
    raw = row.get(field, "")
    if raw in (None, ""):
        return None
    value = float(raw)
    return value if math.isfinite(value) else None


def required_number(row: dict[str, str], field: str, context: str) -> float:
    value = number(row, field)
    if value is None:
        raise RuntimeError(f"Missing or non-finite {field} for {context}")
    return value


def median(rows: list[dict[str, str]], field: str) -> float | str:
    values = [value for row in rows if (value := number(row, field)) is not None]
    return statistics.median(values) if values else ""


def write_csv(path: Path, rows: list[dict[str, object]]) -> None:
    if not rows:
        raise RuntimeError(f"Refusing to write an empty summary: {path}")
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def primary_decision_rows(
    sf_rows: list[dict[str, str]],
    counterfactual_rows: list[dict[str, str]],
    origin_rows: list[dict[str, str]],
) -> list[dict[str, object]]:
    output: list[dict[str, object]] = []
    for pair in PAIRS:
        for rank, interval in RANK_LABELS.items():
            selected_sf = [
                row for row in sf_rows
                if row["generator_pair"] == pair
                and int(row["rank"]) == rank
                and float(row["pt_high_GeV"]) <= PRIMARY_PT_HIGH_GEV
                and row["origin"] in ("inclusive", "uds", "gluon")
            ]
            selected_cf = [
                row for row in counterfactual_rows
                if row["generator_pair"] == pair
                and int(row["rank"]) == rank
                and float(row["pt_high_GeV"]) <= PRIMARY_PT_HIGH_GEV
            ]
            selected_origin = [
                row for row in origin_rows
                if row["generator_pair"] == pair
                and int(row["rank"]) == rank
                and float(row["pt_high_GeV"]) <= PRIMARY_PT_HIGH_GEV
            ]
            if (len(selected_sf), len(selected_cf), len(selected_origin)) != (48, 16, 16):
                raise RuntimeError(
                    f"Unexpected primary-cell coverage for {pair} {interval}: "
                    f"SF={len(selected_sf)}/48, counterfactual={len(selected_cf)}/16, "
                    f"origin comparison={len(selected_origin)}/16"
                )

            result: dict[str, object] = {
                "topology": "zll",
                "generator_pair": pair,
                "reference_generator": "Sherpa",
                "rank": rank,
                "pcbt_interval": interval,
                "primary_pt_scope_GeV": "20-400",
                "total_pt_eta_cells": 16,
            }
            for origin in ("inclusive", "uds", "gluon"):
                rows = [row for row in selected_sf if row["origin"] == origin]
                valid = [
                    row for row in rows
                    if row["plot_status"] == "VALID" and number(row, "transfer_sf") is not None
                ]
                result[f"{origin}_transfer_median_valid"] = median(valid, "transfer_sf")
                result[f"{origin}_transfer_error_median"] = median(valid, "transfer_sf_error")
                result[f"{origin}_valid_cells"] = len(valid)
                result[f"{origin}_low_support_cells"] = sum(row["plot_status"] == "LOW_SUPPORT" for row in rows)
                result[f"{origin}_invalid_cells"] = sum(row["plot_status"] == "INVALID" for row in rows)

            numerical_cf = [
                row for row in selected_cf
                if all(number(row, field) is not None for field in ("R_actual", "R_comp", "R_resp", "D_comp", "D_resp"))
            ]
            valid_cf = [
                row for row in numerical_cf
                if row["composition_only_status"] == "VALID"
                and row["fixed_composition_response_status"] == "VALID"
            ]
            low_cf = [
                row for row in numerical_cf
                if row not in valid_cf
                and row["composition_only_status"] in ("VALID", "LOW_SUPPORT")
                and row["fixed_composition_response_status"] in ("VALID", "LOW_SUPPORT")
            ]
            d_comp = [number(row, "D_comp") for row in valid_cf]
            d_resp = [number(row, "D_resp") for row in valid_cf]
            comp_wins = sum(a < b for a, b in zip(d_comp, d_resp))
            response_wins = sum(b < a for a, b in zip(d_comp, d_resp))
            if not valid_cf:
                classification = "STATISTICALLY_INCONCLUSIVE"
            elif comp_wins > len(valid_cf) / 2.0:
                classification = "COMPOSITION_DOMINATED"
            elif response_wins > len(valid_cf) / 2.0:
                classification = "RESPONSE_DOMINATED"
            else:
                classification = "MIXED"
            result.update(
                {
                    "counterfactual_valid_cells": len(valid_cf),
                    "counterfactual_low_support_cells": len(low_cf),
                    "counterfactual_invalid_cells": 16 - len(valid_cf) - len(low_cf),
                    "R_actual_median_valid": median(valid_cf, "R_actual"),
                    "R_comp_median_valid": median(valid_cf, "R_comp"),
                    "R_resp_median_valid": median(valid_cf, "R_resp"),
                    "D_comp_median_valid": statistics.median([v for v in d_comp if v is not None]) if valid_cf else "",
                    "D_resp_median_valid": statistics.median([v for v in d_resp if v is not None]) if valid_cf else "",
                    "composition_closer_cells": comp_wins,
                    "response_closer_cells": response_wins,
                    "counterfactual_classification": classification,
                    "counterfactual_classification_basis": "median distances and per-cell wins over VALID cells; no additive decomposition or counterfactual covariance assumed",
                }
            )

            valid_origin = [
                row for row in selected_origin
                if row["support_status"] == "VALID"
                and number(row, "abs_uds_minus_gluon") is not None
                and number(row, "origin_difference_pull") is not None
            ]
            pulls = [abs(number(row, "origin_difference_pull")) for row in valid_origin]
            result.update(
                {
                    "origin_comparison_valid_cells": len(valid_origin),
                    "origin_comparison_low_support_cells": sum(row["support_status"] == "LOW_SUPPORT" for row in selected_origin),
                    "origin_comparison_invalid_cells": sum(row["support_status"] == "INVALID" for row in selected_origin),
                    "median_abs_uds_minus_gluon_transfer": median(valid_origin, "abs_uds_minus_gluon"),
                    "median_abs_origin_difference_pull": statistics.median(pulls) if pulls else "",
                    "origin_difference_cells_abs_pull_ge_2": sum(value >= 2.0 for value in pulls),
                    "origin_pull_uncertainty_assumption": "independent disjoint origins and generator samples",
                }
            )
            provenance = next((row.get("sample_provenance_key", "") for row in selected_sf), "")
            result["sample_provenance_key"] = provenance
            output.append(result)
    return output


def composition_pt_rows(composition_rows: list[dict[str, str]]) -> list[dict[str, object]]:
    groups: dict[tuple[str, float, float], list[dict[str, str]]] = {}
    for row in composition_rows:
        low, high = float(row["pt_low_GeV"]), float(row["pt_high_GeV"])
        if high <= PRIMARY_PT_HIGH_GEV:
            groups.setdefault((row["generator"], low, high), []).append(row)

    output: list[dict[str, object]] = []
    for (generator, low, high), rows in sorted(groups.items()):
        by_origin: dict[str, list[dict[str, str]]] = {}
        for row in rows:
            by_origin.setdefault(row["origin"], []).append(row)
        if "inclusive" not in by_origin:
            raise RuntimeError(f"Missing inclusive composition denominator for {generator} {low}-{high} GeV")
        context = f"{generator} {low}-{high} GeV"
        if len(rows) != 20 or any(len(by_origin.get(origin, [])) != 4 for origin in ("inclusive", *ORIGINS)):
            raise RuntimeError(f"Unexpected composition coverage for {context}: expected 4 eta bins per origin")
        for origin_rows in by_origin.values():
            eta_bins = {(row["abs_eta_low"], row["abs_eta_high"]) for row in origin_rows}
            if len(eta_bins) != 4:
                raise RuntimeError(f"Duplicate or missing eta bin in composition rows for {context}")

        def sum_field(origin: str, field: str) -> float:
            return sum(required_number(row, field, context) for row in by_origin[origin])

        all_den = sum_field("inclusive", "all_probe_sumw")
        valid_den = sum_field("inclusive", "valid_rank_sumw")
        if all_den in (None, 0.0) or valid_den in (None, 0.0):
            raise RuntimeError(f"Invalid parent SumW denominator for {generator} {low}-{high} GeV")
        result: dict[str, object] = {
            "topology": "zll",
            "generator": generator,
            "pt_low_GeV": low,
            "pt_high_GeV": high,
            "eta_scope": "0-2.5, integrated over configured eta bins",
            "eta_bins": 4,
            "all_probe_parent_sumw": all_den,
            "all_probe_parent_sumw2": sum_field("inclusive", "all_probe_sumw2"),
            "valid_rank_parent_sumw": valid_den,
            "valid_rank_parent_sumw2": sum_field("inclusive", "valid_rank_sumw2"),
            "sample_provenance_key": by_origin["inclusive"][0].get("sample_provenance_key", ""),
        }
        for origin in ORIGINS:
            all_sumw = sum_field(origin, "all_probe_sumw")
            valid_sumw = sum_field(origin, "valid_rank_sumw")
            result[f"all_probe_{origin}_sumw"] = all_sumw
            result[f"all_probe_{origin}_fraction"] = all_sumw / all_den
            result[f"valid_rank_{origin}_sumw"] = valid_sumw
            result[f"valid_rank_{origin}_fraction"] = valid_sumw / valid_den
        for basis in ("all_probe", "valid_rank"):
            fraction_sum = sum(float(result[f"{basis}_{origin}_fraction"]) for origin in ORIGINS)
            if not math.isclose(fraction_sum, 1.0, rel_tol=1e-10, abs_tol=1e-12):
                raise RuntimeError(f"{basis} parent fractions do not close for {context}: {fraction_sum}")
        output.append(result)
    expected_pt_bins = {(20.0, 40.0), (40.0, 60.0), (60.0, 140.0), (140.0, 400.0)}
    expected_generators = {"sherpa", "powheg", "madgraph"}
    actual_bins = {(float(row["pt_low_GeV"]), float(row["pt_high_GeV"])) for row in output}
    actual_generators = {str(row["generator"]) for row in output}
    if len(output) != 12 or actual_bins != expected_pt_bins or actual_generators != expected_generators:
        raise RuntimeError("Primary parent composition summary does not cover all generators and configured pT bins")
    return output


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", type=Path, required=True, help="Directory containing canonical Zll result CSVs")
    parser.add_argument("--output-dir", type=Path, help="Summary output directory (defaults to --data-dir)")
    args = parser.parse_args()
    output_dir = args.output_dir or args.data_dir
    output_dir.mkdir(parents=True, exist_ok=True)

    sf_rows = read_csv(args.data_dir / "SF_TABLE.csv")
    counterfactual_rows = read_csv(args.data_dir / "COMPOSITION_RESPONSE_DECOMPOSITION.csv")
    origin_rows = read_csv(args.data_dir / "ZLL_ORIGIN_RESPONSE_COMPARISON.csv")
    composition_rows = read_csv(args.data_dir / "QG_COMPOSITION.csv")

    decision = primary_decision_rows(sf_rows, counterfactual_rows, origin_rows)
    composition = composition_pt_rows(composition_rows)
    write_csv(output_dir / "ZLL_PRIMARY_DECISION_SUMMARY.csv", decision)
    write_csv(output_dir / "QG_PARENT_COMPOSITION_PT_SUMMARY.csv", composition)
    print(f"Wrote {len(decision)} primary-bin decision rows and {len(composition)} pT composition rows to {output_dir}")


if __name__ == "__main__":
    main()
