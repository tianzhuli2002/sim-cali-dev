#!/usr/bin/env python3
"""Scan the saved TREx workspace's actual V HistoSys interpolation.

The scan freezes every workspace variable to the value saved by the TREx
histogram/workspace preflight, then changes only alpha_Zll_CV_SVPresence.
It records the full channel-bin expectation, the interpolated per-flavour
template endpoints, and whether each bin is monotonic across the signed
parameter scan.  This is a prefit response diagnostic, not a new fit.
"""

from __future__ import annotations

import argparse
import csv
from pathlib import Path

import ROOT


THETAS = (-1.0, -0.5, 0.0, 0.5, 1.0)
WP_CHANNELS = (("90", "85"), ("85", "77"))
CHILDREN = ("low", "high")
FLAVOURS = ("b", "c", "light")


def write_csv(path: Path, rows: list[dict[str, object]]) -> None:
    if not rows:
        raise RuntimeError(f"Refusing to write an empty table: {path}")
    if path.exists():
        raise FileExistsError(f"Refusing to overwrite existing output: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("x", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def expected_bin_counts(workspace, region: str, theta: float) -> tuple[list[float], list[tuple[float, float]]]:
    alpha = workspace.var("alpha_Zll_CV_SVPresence")
    observable = workspace.var(f"obs_x_{region}")
    model = workspace.pdf(f"{region}_model")
    if not alpha or not observable or not model:
        raise RuntimeError(f"Missing workspace V parameter or model for {region}")

    binning = observable.getBinning()
    edges = [float(binning.binLow(i)) for i in range(binning.numBins())]
    edges.append(float(binning.binHigh(binning.numBins() - 1)))
    obs_set = ROOT.RooArgSet(observable)
    alpha.setVal(theta)
    total = float(model.expectedEvents(obs_set))
    counts: list[float] = []
    ranges: list[tuple[float, float]] = []
    for index, (low, high) in enumerate(zip(edges[:-1], edges[1:])):
        range_name = f"scan_{region}_{index}"
        observable.setRange(range_name, low, high)
        integral = model.createIntegral(
            obs_set,
            ROOT.RooFit.NormSet(obs_set),
            ROOT.RooFit.Range(range_name),
        )
        fraction = float(integral.getVal())
        counts.append(total * fraction)
        ranges.append((low, high))
    if not all(value == value and abs(value) < float("inf") for value in counts):
        raise RuntimeError(f"Non-finite workspace prediction at {region}, theta={theta}")
    if abs(sum(counts) - total) > max(1e-7, 1e-10 * abs(total)):
        raise RuntimeError(
            f"Binned workspace prediction does not close at {region}, theta={theta}: "
            f"sum={sum(counts)}, total={total}"
        )
    return counts, ranges


def endpoint_closure(workspace, region: str, ranges: list[tuple[float, float]]) -> list[dict[str, object]]:
    alpha = workspace.var("alpha_Zll_CV_SVPresence")
    observable = workspace.var(f"obs_x_{region}")
    rows: list[dict[str, object]] = []
    for flavour in FLAVOURS:
        sample = f"Zll_{flavour}_jets_pass_pcbt{region.split('_')[2]}"
        # The sample and channel are both named with the exclusive PCBT threshold.
        # Keep the exact generated workspace names and fail if they are absent.
        prefix = f"{sample}_"
        matching = [
            name for name in (item.GetName() for item in workspace.allFunctions())
            if name.startswith(prefix) and name.endswith(f"{region}_Hist_alpha")
        ]
        if len(matching) != 1:
            raise RuntimeError(f"Expected one V interpolation for {flavour}/{region}, found {matching}")
        interpolated = workspace.function(matching[0])
        low_endpoint = workspace.function(matching[0] + "_0low")
        high_endpoint = workspace.function(matching[0] + "_0high")
        if not low_endpoint or not high_endpoint:
            raise RuntimeError(f"Missing V endpoints for {matching[0]}")
        for index, (low, high) in enumerate(ranges):
            center = 0.5 * (low + high)
            observable.setVal(center)
            alpha.setVal(-1.0)
            low_value = float(low_endpoint.getVal())
            interpolated_low = float(interpolated.getVal())
            alpha.setVal(1.0)
            high_value = float(high_endpoint.getVal())
            interpolated_high = float(interpolated.getVal())
            rows.append({
                "region": region,
                "flavour_sample": flavour,
                "fit_bin": index,
                "bin_low": low,
                "bin_high": high,
                "down_endpoint_value": low_value,
                "theta_minus1_value": interpolated_low,
                "down_abs_difference": abs(interpolated_low - low_value),
                "up_endpoint_value": high_value,
                "theta_plus1_value": interpolated_high,
                "up_abs_difference": abs(interpolated_high - high_value),
            })
    return rows


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--workspace", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    handle = ROOT.TFile.Open(str(args.workspace))
    if not handle or handle.IsZombie():
        raise OSError(f"Cannot open TREx workspace ROOT file: {args.workspace}")
    workspace = handle.Get("combined")
    if not workspace:
        raise RuntimeError(f"Missing combined RooWorkspace in {args.workspace}")

    scan_rows: list[dict[str, object]] = []
    endpoint_rows: list[dict[str, object]] = []
    per_channel: dict[str, dict[float, list[float]]] = {}
    channel_ranges: dict[str, list[tuple[float, float]]] = {}
    for low_wp, high_wp in WP_CHANNELS:
        interval = f"{low_wp}_{high_wp}"
        for child in CHILDREN:
            region = f"Zll_SCORE_{interval}_C_{child}_t0p90_60_140"
            per_channel[region] = {}
            for theta in THETAS:
                counts, ranges = expected_bin_counts(workspace, region, theta)
                channel_ranges[region] = ranges
                per_channel[region][theta] = counts
                for index, (value, (bin_low, bin_high)) in enumerate(zip(counts, ranges)):
                    scan_rows.append({
                        "region": region,
                        "wp_interval": interval,
                        "cvsl_child": child,
                        "theta_V": theta,
                        "fit_bin": index,
                        "bin_low": bin_low,
                        "bin_high": bin_high,
                        "bin_state": "no_usable_SV" if index == 0 else "usable_SV_mass",
                        "predicted_events": value,
                        "delta_from_theta0": value - per_channel[region].get(0.0, counts)[index],
                        "generator_endpoint_mapping": "theta=-1 MadGraph; theta=+1 Powheg; nominal Sherpa",
                    })
            # Backfill deltas after all points are present; theta 0 is guaranteed.
            nominal = per_channel[region][0.0]
            for row in scan_rows:
                if row["region"] == region:
                    row["delta_from_theta0"] = row["predicted_events"] - nominal[row["fit_bin"]]
            endpoint_rows.extend(endpoint_closure(workspace, region, channel_ranges[region]))

    summary_rows: list[dict[str, object]] = []
    for region, theta_values in per_channel.items():
        for index, (low, high) in enumerate(channel_ranges[region]):
            values = [theta_values[theta][index] for theta in THETAS]
            differences = [right - left for left, right in zip(values[:-1], values[1:])]
            nonzero = [difference for difference in differences if abs(difference) > 1e-10]
            monotonic = not nonzero or all(value >= 0 for value in nonzero) or all(value <= 0 for value in nonzero)
            minus_slope = (theta_values[0.0][index] - theta_values[-1.0][index])
            plus_slope = (theta_values[1.0][index] - theta_values[0.0][index])
            summary_rows.append({
                "region": region,
                "fit_bin": index,
                "bin_low": low,
                "bin_high": high,
                "bin_state": "no_usable_SV" if index == 0 else "usable_SV_mass",
                "theta_values": ";".join(f"{theta:g}:{theta_values[theta][index]:.12g}" for theta in THETAS),
                "delta_theta_minus1_from_nominal": theta_values[-1.0][index] - theta_values[0.0][index],
                "delta_theta_plus1_from_nominal": theta_values[1.0][index] - theta_values[0.0][index],
                "one_sided_change_minus_to_zero": minus_slope,
                "one_sided_change_zero_to_plus": plus_slope,
                "monotonic_on_signed_scan": monotonic,
                "endpoint_changes_same_side_of_nominal": (
                    (theta_values[-1.0][index] - theta_values[0.0][index])
                    * (theta_values[1.0][index] - theta_values[0.0][index]) > 0
                ),
            })

    output_dir = args.output_dir
    write_csv(output_dir / "ZLL_V_WORKSPACE_INTERPOLATION_SCAN.csv", scan_rows)
    write_csv(output_dir / "ZLL_V_WORKSPACE_INTERPOLATION_SUMMARY.csv", summary_rows)
    write_csv(output_dir / "ZLL_V_WORKSPACE_ENDPOINT_CLOSURE.csv", endpoint_rows)

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    figure, axes = plt.subplots(2, 2, figsize=(11, 7), sharex=True)
    theta_axis = list(THETAS)
    for axis, (region, theta_values) in zip(axes.flat, per_channel.items()):
        no_sv = [theta_values[theta][0] for theta in theta_axis]
        usable_sv = [sum(theta_values[theta][1:]) for theta in theta_axis]
        nominal_no_sv = theta_values[0.0][0]
        nominal_usable = sum(theta_values[0.0][1:])
        axis.plot(theta_axis, [x / nominal_no_sv for x in no_sv], marker="o", label="no usable SV")
        axis.plot(theta_axis, [x / nominal_usable for x in usable_sv], marker="s", label="usable SV")
        axis.axhline(1.0, color="black", linewidth=0.8)
        axis.set_title(region.replace("Zll_SCORE_", "").replace("_t0p90_60_140", ""))
        axis.set_ylabel("fit prediction / theta=0")
        axis.grid(alpha=0.25)
    for axis in axes[-1, :]:
        axis.set_xlabel(r"$\theta_V$")
    axes[0, 0].legend(frameon=False)
    figure.suptitle("TREx workspace V interpolation, 60–140 GeV")
    figure.tight_layout()
    figure.savefig(output_dir / "ZLL_V_WORKSPACE_INTERPOLATION_SCAN.png", dpi=180)
    figure.savefig(output_dir / "ZLL_V_WORKSPACE_INTERPOLATION_SCAN.pdf")
    plt.close(figure)
    handle.Close()
    print(f"Wrote V interpolation scan to {output_dir}")


if __name__ == "__main__":
    main()
