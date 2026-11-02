#!/usr/bin/env python3
"""Build campaign and Sherpa charge-split checks from ttbar source moments."""

from __future__ import annotations

import argparse
import csv
import math
from collections import Counter, defaultdict
from pathlib import Path

from qg_binning import ETA_EDGES, PT_EDGES
from qg_truth_labels import ORIGINS

CAMPAIGN = Path(__file__).resolve().parents[1]
import sys
sys.path.insert(0, str(CAMPAIGN / "tools"))
from prepare_ttbar_qg_fastframes import PERIOD_CAMPAIGNS, PERIOD_GENERATOR_DSIDS  # noqa: E402

RANKS = (1, 2, 3, 4, 5, 6)
ORIGIN_CELLS = ("inclusive", *ORIGINS)
MOMENT_FIELDS = (
    "denominator_sumw", "numerator_sumw", "den_cluster_sumw2",
    "num_cluster_sumw2", "cov_num_den", "denominator_probes",
    "numerator_probes", "denominator_events", "numerator_events",
)


def read_csv(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        raise FileNotFoundError(f"missing ttbar compatibility input: {path}")
    with path.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    if not rows:
        raise ValueError(f"empty ttbar compatibility input: {path}")
    return rows


def write_csv(path: Path, rows: list[dict]) -> None:
    if not rows:
        raise ValueError(f"refusing to write empty compatibility table: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def add_moment(target: dict, row: dict[str, str], context: str) -> None:
    for field in MOMENT_FIELDS:
        try:
            value = float(row[field])
        except (KeyError, ValueError) as error:
            raise ValueError(f"invalid {field} in {context}: {row}") from error
        if not math.isfinite(value) or (field.endswith("sumw2") and value < 0):
            raise ValueError(f"non-finite/negative {field} in {context}: {row}")
        target[field] += value


def efficiency(moment: dict[str, float]) -> tuple[float | None, float | None, str]:
    denominator = moment["denominator_sumw"]
    numerator = moment["numerator_sumw"]
    if denominator == 0 or not math.isfinite(denominator):
        return None, None, "ZERO_DENOMINATOR"
    value = numerator / denominator
    variance = (
        moment["num_cluster_sumw2"]
        + value * value * moment["den_cluster_sumw2"]
        - 2.0 * value * moment["cov_num_den"]
    ) / (denominator * denominator)
    tolerance = 1e-10 * max(
        1.0,
        moment["num_cluster_sumw2"] / (denominator * denominator),
        value * value * moment["den_cluster_sumw2"] / (denominator * denominator),
    )
    if not math.isfinite(value) or not math.isfinite(variance) or variance < -tolerance:
        return value, None, "INVALID_CLUSTER_VARIANCE"
    return value, math.sqrt(max(0.0, variance)), "VALID"


def ratio(a: float | None, ea: float | None, b: float | None, eb: float | None):
    if a is None or ea is None or b is None or eb is None:
        return None, None, "MISSING_EFFICIENCY"
    if b == 0:
        return None, None, "ZERO_REFERENCE_EFFICIENCY"
    value = a / b
    variance = ea * ea / (b * b) + a * a * eb * eb / (b ** 4)
    if not math.isfinite(value) or not math.isfinite(variance) or variance < 0:
        return value, None, "INVALID_RATIO_VARIANCE"
    return value, math.sqrt(variance), "VALID"


def cell_grid():
    for origin in ORIGIN_CELLS:
        for rank in RANKS:
            for pt_low, pt_high in zip(PT_EDGES[:-1], PT_EDGES[1:]):
                for eta_low, eta_high in zip(ETA_EDGES[:-1], ETA_EDGES[1:]):
                    yield origin, rank, pt_low, pt_high, eta_low, eta_high


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run2-dir", type=Path, required=True)
    parser.add_argument("--run3-dir", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()

    source_moments = defaultdict(lambda: {field: 0.0 for field in MOMENT_FIELDS})
    group_sources = Counter()
    selected_probes = Counter()
    for period, directory in (("Run2", args.run2_dir), ("Run3", args.run3_dir)):
        qa_rows = read_csv(directory / "ttbar_qg_ntuple_qa.csv")
        for row in qa_rows:
            if row.get("period") != period:
                raise ValueError(f"period mismatch in {directory / 'ttbar_qg_ntuple_qa.csv'}: {row}")
            key = (period, row["generator"].lower(), int(row["dsid"]), row["campaign"])
            group_sources[key] += 1
            selected_probes[key] += int(row["selected_w_probes"])
        moments_path = directory / "ttbar_qg_source_cell_moments.csv"
        seen_cells = set()
        for row in read_csv(moments_path):
            if row.get("period") != period:
                raise ValueError(f"period mismatch in {moments_path}: {row}")
            key = (period, row["generator"].lower(), int(row["dsid"]), row["campaign"])
            cell = (
                float(row["pt_low_GeV"]), float(row["pt_high_GeV"]),
                float(row["abs_eta_low"]), float(row["abs_eta_high"]),
                row["origin"], int(row["rank"]),
            )
            identity = (*key, *cell)
            if identity in seen_cells:
                raise ValueError(f"duplicate source-cell moment row in {moments_path}: {identity}")
            seen_cells.add(identity)
            target = source_moments[identity]
            add_moment(target, row, str(moments_path))

    expected_groups = set()
    for period, generator_map in PERIOD_GENERATOR_DSIDS.items():
        expected_groups.update(
            (period, generator, dsid, campaign)
            for generator, dsids in generator_map.items()
            for dsid in dsids
            for campaign in PERIOD_CAMPAIGNS[period]
        )
    if set(group_sources) != expected_groups:
        raise ValueError(
            "ttbar source-group coverage mismatch: "
            f"missing={sorted(expected_groups-set(group_sources))}, "
            f"unexpected={sorted(set(group_sources)-expected_groups)}"
        )
    for key in sorted(expected_groups):
        if group_sources[key] != 20 or selected_probes[key] <= 0:
            raise ValueError(
                f"incomplete/empty ttbar source group {key}: "
                f"shards={group_sources[key]}, selected_w_probes={selected_probes[key]}"
            )

    def group_sum(period: str, generator: str, campaign: str, origin: str,
                  rank: int, pt_low: float, pt_high: float,
                  eta_low: float, eta_high: float, dsid: int | None = None):
        value = {field: 0.0 for field in MOMENT_FIELDS}
        dsids = PERIOD_GENERATOR_DSIDS[period][generator]
        if dsid is not None:
            dsids = (dsid,)
        for current_dsid in dsids:
            identity = (
                period, generator, current_dsid, campaign,
                pt_low, pt_high, eta_low, eta_high, origin, rank,
            )
            moment = source_moments.get(identity)
            if moment:
                for field in MOMENT_FIELDS:
                    value[field] += moment[field]
        return value

    campaign_rows = []
    for period in ("Run2", "Run3"):
        campaigns = PERIOD_CAMPAIGNS[period]
        for generator in PERIOD_GENERATOR_DSIDS[period]:
            for campaign_a_index in range(len(campaigns)):
                for campaign_b in campaigns[campaign_a_index + 1:]:
                    campaign_a = campaigns[campaign_a_index]
                    for origin, rank, pt_low, pt_high, eta_low, eta_high in cell_grid():
                        moment_a = group_sum(period, generator, campaign_a, origin, rank, pt_low, pt_high, eta_low, eta_high)
                        moment_b = group_sum(period, generator, campaign_b, origin, rank, pt_low, pt_high, eta_low, eta_high)
                        eff_a, err_a, status_a = efficiency(moment_a)
                        eff_b, err_b, status_b = efficiency(moment_b)
                        value, error, status = ratio(eff_a, err_a, eff_b, err_b)
                        if status_a != "VALID" or status_b != "VALID":
                            status = f"{status_a}|{status_b}"
                        campaign_rows.append({
                            "period": period,
                            "generator": generator,
                            "campaign_a": campaign_a,
                            "campaign_b": campaign_b,
                            "origin": origin,
                            "rank": rank,
                            "pcbt_interval": ("100-90", "90-85", "85-77", "77-70", "70-65", "65-0")[rank - 1],
                            "pt_low_GeV": pt_low,
                            "pt_high_GeV": pt_high,
                            "abs_eta_low": eta_low,
                            "abs_eta_high": eta_high,
                            "efficiency_a": "" if eff_a is None else eff_a,
                            "efficiency_a_error": "" if err_a is None else err_a,
                            "efficiency_b": "" if eff_b is None else eff_b,
                            "efficiency_b_error": "" if err_b is None else err_b,
                            "efficiency_ratio_a_over_b": "" if value is None else value,
                            "efficiency_ratio_error": "" if error is None else error,
                            "campaign_a_denominator_sumw": moment_a["denominator_sumw"],
                            "campaign_a_numerator_sumw": moment_a["numerator_sumw"],
                            "campaign_b_denominator_sumw": moment_b["denominator_sumw"],
                            "campaign_b_numerator_sumw": moment_b["numerator_sumw"],
                            "statistical_assumption": "independent campaign MC samples; event-cluster variance within each campaign",
                            "status": status,
                        })

    charge_rows = []
    for period in ("Run2", "Run3"):
        dsid_a, dsid_b = PERIOD_GENERATOR_DSIDS[period]["sherpa"]
        for campaign in PERIOD_CAMPAIGNS[period]:
            for origin, rank, pt_low, pt_high, eta_low, eta_high in cell_grid():
                moment_a = group_sum(period, "sherpa", campaign, origin, rank, pt_low, pt_high, eta_low, eta_high, dsid_a)
                moment_b = group_sum(period, "sherpa", campaign, origin, rank, pt_low, pt_high, eta_low, eta_high, dsid_b)
                moment_all = {field: moment_a[field] + moment_b[field] for field in MOMENT_FIELDS}
                eff_a, err_a, status_a = efficiency(moment_a)
                eff_b, err_b, status_b = efficiency(moment_b)
                eff_all, err_all, status_all = efficiency(moment_all)
                value, error, ratio_status = ratio(eff_a, err_a, eff_b, err_b)
                status = "VALID" if status_a == status_b == status_all == ratio_status == "VALID" else "|".join((status_a, status_b, status_all, ratio_status))
                charge_rows.append({
                    "period": period,
                    "generator": "sherpa",
                    "campaign": campaign,
                    "dsid_a": dsid_a,
                    "dsid_b": dsid_b,
                    "origin": origin,
                    "rank": rank,
                    "pcbt_interval": ("100-90", "90-85", "85-77", "77-70", "70-65", "65-0")[rank - 1],
                    "pt_low_GeV": pt_low,
                    "pt_high_GeV": pt_high,
                    "abs_eta_low": eta_low,
                    "abs_eta_high": eta_high,
                    "efficiency_dsid_a": "" if eff_a is None else eff_a,
                    "efficiency_dsid_a_error": "" if err_a is None else err_a,
                    "efficiency_dsid_b": "" if eff_b is None else eff_b,
                    "efficiency_dsid_b_error": "" if err_b is None else err_b,
                    "dsid_a_over_dsid_b": "" if value is None else value,
                    "dsid_a_over_dsid_b_error": "" if error is None else error,
                    "combined_efficiency": "" if eff_all is None else eff_all,
                    "combined_efficiency_error": "" if err_all is None else err_all,
                    "combined_denominator_sumw": moment_all["denominator_sumw"],
                    "combined_numerator_sumw": moment_all["numerator_sumw"],
                    "normalisation": "FastFrames event weights include each DSID cross section and campaign sumweights; no arithmetic DSID average",
                    "status": status,
                })

    args.output_dir.mkdir(parents=True, exist_ok=True)
    write_csv(args.output_dir / "TTBAR_CAMPAIGN_COMPATIBILITY.csv", campaign_rows)
    write_csv(args.output_dir / "TTBAR_SHERPA_CHARGE_SPLIT_COMPATIBILITY.csv", charge_rows)
    print(f"campaign comparisons: {len(campaign_rows)} rows")
    print(f"Sherpa charge-split comparisons: {len(charge_rows)} rows")


if __name__ == "__main__":
    main()
