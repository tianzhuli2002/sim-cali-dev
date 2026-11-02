#!/usr/bin/env python3
"""Save the exact-workspace scan for the bounded common V-logit candidate."""

from __future__ import annotations

import csv
import hashlib
import json
import math
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import ROOT


HERE = Path(__file__).resolve().parent
CAMPAIGN = HERE.parents[2]
CONT = CAMPAIGN / "continuation/zll"
WORKSPACE = (
    CONT / "exact_fits/v_logit_common_mode/closure_madgraph/trex/"
    "SIM_CAL_GN2v01_PCBT_HyPER_zll_causal_sherpa_madgraph_cvslall_hier3_sf65_start_1p0/"
    "RooStats/SIM_CAL_GN2v01_PCBT_HyPER_zll_causal_sherpa_madgraph_cvslall_hier3_sf65_start_1p0_"
    "combined_SIM_CAL_GN2v01_PCBT_HyPER_zll_causal_sherpa_madgraph_cvslall_hier3_sf65_start_1p0_model.root"
)
CSV = HERE / "ZLL_V_LOGIT_COMMON_MODE_WORKSPACE_SCAN.csv"
ENDPOINT_CSV = HERE / "ZLL_V_LOGIT_COMMON_MODE_WORKSPACE_ENDPOINTS.csv"
PNG = HERE / "ZLL_V_LOGIT_COMMON_MODE_WORKSPACE_SCAN.png"
PDF = HERE / "ZLL_V_LOGIT_COMMON_MODE_WORKSPACE_SCAN.pdf"
PROVENANCE = HERE / "ZLL_V_LOGIT_COMMON_MODE_WORKSPACE_SCAN_PROVENANCE.json"
THETAS = (-1.0, -0.5, 0.0, 0.5, 1.0)
REGIONS = tuple(
    f"Zll_SCORE_{wp}_{child}_60_140"
    for wp in ("90_85", "85_77")
    for child in ("C_low_t0p90", "C_high_t0p90")
)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def expected_bins(workspace, region: str, theta: float) -> tuple[list[float], list[tuple[float, float]], float]:
    alpha = workspace.var("alpha_Zll_CV_VLogitCommon")
    observable = workspace.var(f"obs_x_{region}")
    model = workspace.pdf(f"{region}_model")
    if not alpha or not observable or not model:
        raise RuntimeError(f"Missing V parameter, observable or model for {region}")
    alpha.setVal(theta)
    binning = observable.getBinning()
    edges = [float(binning.binLow(i)) for i in range(binning.numBins())]
    edges.append(float(binning.binHigh(binning.numBins() - 1)))
    obs_set = ROOT.RooArgSet(observable)
    total = float(model.expectedEvents(obs_set))
    values, ranges = [], []
    for index, (low, high) in enumerate(zip(edges[:-1], edges[1:])):
        range_name = f"vlogit_saved_scan_{region}_{index}"
        observable.setRange(range_name, low, high)
        integral = model.createIntegral(
            obs_set, ROOT.RooFit.NormSet(obs_set), ROOT.RooFit.Range(range_name)
        )
        values.append(total * float(integral.getVal()))
        ranges.append((low, high))
    if any(not math.isfinite(value) for value in values):
        raise RuntimeError(f"Non-finite predicted bins for {region}, theta={theta}")
    if not math.isclose(math.fsum(values), total, rel_tol=1e-10, abs_tol=1e-7):
        raise RuntimeError(f"Workspace bins fail closure for {region}, theta={theta}")
    return values, ranges, total


def monotonic(values: list[float]) -> bool:
    differences = np.diff(np.asarray(values, dtype=float))
    nonzero = differences[np.abs(differences) > 1e-9]
    return len(nonzero) == 0 or bool(np.all(nonzero > 0) or np.all(nonzero < 0))


def main() -> None:
    for path in (CSV, ENDPOINT_CSV, PNG, PDF, PROVENANCE):
        if path.exists():
            raise FileExistsError(f"Refusing to overwrite workspace scan output: {path}")
    if not WORKSPACE.is_file() or WORKSPACE.stat().st_size == 0:
        raise FileNotFoundError(f"Missing candidate workspace: {WORKSPACE}")
    root_file = ROOT.TFile.Open(str(WORKSPACE), "READ")
    if not root_file or root_file.IsZombie():
        raise OSError(f"Cannot open candidate workspace: {WORKSPACE}")
    ws = root_file.Get("combined")
    if not ws:
        root_file.Close()
        raise RuntimeError(f"Missing combined workspace: {WORKSPACE}")

    rows = []
    endpoint_rows = []
    scan_values = {}
    try:
        functions = ws.allFunctions()
        for region in REGIONS:
            by_theta = {}
            ranges = None
            for theta in THETAS:
                values, this_ranges, total = expected_bins(ws, region, theta)
                if ranges is None:
                    ranges = this_ranges
                elif ranges != this_ranges:
                    raise RuntimeError(f"Fit binning changed for {region}")
                by_theta[theta] = values
            scan_values[region] = by_theta
            for index, (low, high) in enumerate(ranges or []):
                sequence = [by_theta[theta][index] for theta in THETAS]
                rows.append({
                    "region": region,
                    "wp_interval": region.split("_")[2] + "_" + region.split("_")[3],
                    "cvsl_child": "low" if "C_low_" in region else "high",
                    "fit_bin": index,
                    "bin_low": low,
                    "bin_high": high,
                    "bin_state": "no_usable_SV" if index == 0 else "usable_SV_mass",
                    **{f"theta_{str(theta).replace('-', 'm').replace('.', 'p')}": value
                       for theta, value in zip(THETAS, sequence, strict=True)},
                    "monotonic": str(monotonic(sequence)).lower(),
                    "direction_plus1_minus_nominal": sequence[-1] - sequence[2],
                    "symmetric_derivative_at_zero": sequence[3] - sequence[1],
                    "up_and_down_same_side_of_nominal": str(
                        (sequence[0] - sequence[2]) * (sequence[4] - sequence[2]) > 0
                    ).lower(),
                })
            for label, indices in (("aggregate_no_usable_SV", (0,)),
                                   ("aggregate_usable_SV", tuple(range(1, len(ranges or []))))):
                sequence = [math.fsum(by_theta[theta][i] for i in indices) for theta in THETAS]
                rows.append({
                    "region": region,
                    "wp_interval": region.split("_")[2] + "_" + region.split("_")[3],
                    "cvsl_child": "low" if "C_low_" in region else "high",
                    "fit_bin": label,
                    "bin_low": "", "bin_high": "", "bin_state": label,
                    **{f"theta_{str(theta).replace('-', 'm').replace('.', 'p')}": value
                       for theta, value in zip(THETAS, sequence, strict=True)},
                    "monotonic": str(monotonic(sequence)).lower(),
                    "direction_plus1_minus_nominal": sequence[-1] - sequence[2],
                    "symmetric_derivative_at_zero": sequence[3] - sequence[1],
                    "up_and_down_same_side_of_nominal": str(
                        (sequence[0] - sequence[2]) * (sequence[4] - sequence[2]) > 0
                    ).lower(),
                })
            wp_code = region.split("_")[2]
            observable = ws.var(f"obs_x_{region}")
            alpha = ws.var("alpha_Zll_CV_VLogitCommon")
            for flavour in ("b", "c", "light"):
                sample = f"Zll_{flavour}_jets_pass_pcbt{wp_code}"
                matching = [str(obj.GetName()) for obj in functions
                            if str(obj.GetName()).startswith(sample + "_")
                            and str(obj.GetName()).endswith(f"{region}_Hist_alpha")]
                if len(matching) != 1:
                    raise RuntimeError(f"Expected one V interpolation for {sample}/{region}: {matching}")
                interpolation = ws.function(matching[0])
                down = ws.function(matching[0] + "_0low")
                up = ws.function(matching[0] + "_0high")
                if not interpolation or not down or not up:
                    raise RuntimeError(f"Missing saved V endpoints for {matching[0]}")
                for index, (low, high) in enumerate(ranges or []):
                    observable.setVal(0.5 * (low + high))
                    alpha.setVal(-1.0)
                    observed_down = float(interpolation.getVal())
                    expected_down = float(down.getVal())
                    alpha.setVal(1.0)
                    observed_up = float(interpolation.getVal())
                    expected_up = float(up.getVal())
                    endpoint_rows.append({
                        "region": region, "sample": sample, "fit_bin": index,
                        "theta_minus1_interpolation": observed_down,
                        "theta_minus1_saved_endpoint": expected_down,
                        "theta_minus1_abs_difference": abs(observed_down - expected_down),
                        "theta_plus1_interpolation": observed_up,
                        "theta_plus1_saved_endpoint": expected_up,
                        "theta_plus1_abs_difference": abs(observed_up - expected_up),
                    })
    finally:
        root_file.Close()

    fields = list(rows[0])
    with CSV.open("x", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)
    with ENDPOINT_CSV.open("x", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(endpoint_rows[0]))
        writer.writeheader()
        writer.writerows(endpoint_rows)

    fig, axes = plt.subplots(2, 2, figsize=(12, 8), sharex=True)
    theta_values = np.asarray(THETAS)
    for ax, region in zip(axes.flat, REGIONS, strict=True):
        scan = scan_values[region]
        no_sv = np.asarray([scan[theta][0] for theta in THETAS])
        usable = np.asarray([math.fsum(scan[theta][1:]) for theta in THETAS])
        ax.plot(theta_values, no_sv - no_sv[2], marker="o", label="No usable SV")
        ax.plot(theta_values, usable - usable[2], marker="s", label="Usable SV")
        ax.axhline(0.0, color="black", linewidth=0.7)
        ax.axvline(0.0, color="black", linewidth=0.5, alpha=0.4)
        wp = region.split("_")[2] + "/" + region.split("_")[3]
        child = "C-low" if "C_low_" in region else "C-high"
        ax.set_title(f"{wp}, {child}")
        ax.set_ylabel("Predicted events − nominal")
        ax.grid(alpha=0.2)
    axes[-1, 0].set_xlabel(r"$\theta_V$")
    axes[-1, 1].set_xlabel(r"$\theta_V$")
    axes[0, 0].legend(frameon=False)
    fig.suptitle("Exact workspace response to the common usable-SV logit mode")
    fig.tight_layout()
    fig.savefig(PNG, dpi=180)
    fig.savefig(PDF)
    plt.close(fig)

    PROVENANCE.write_text(json.dumps({
        "workspace": str(WORKSPACE),
        "workspace_sha256": sha256(WORKSPACE),
        "regions": REGIONS,
        "theta_values": THETAS,
        "scan_rows": len(rows),
        "endpoint_rows": len(endpoint_rows),
        "max_endpoint_interpolation_abs_difference": max(
            max(row["theta_minus1_abs_difference"], row["theta_plus1_abs_difference"])
            for row in endpoint_rows
        ),
        "all_fit_bins_monotonic": all(row["monotonic"] == "true" for row in rows
                                       if isinstance(row["fit_bin"], int)),
        "all_state_aggregates_monotonic": all(row["monotonic"] == "true" for row in rows
                                               if isinstance(row["fit_bin"], str)),
        "note": "Saved workspace prediction scan; non-monotonicity is recorded, not masked.",
    }, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {len(rows)} workspace scan rows to {CSV}")


if __name__ == "__main__":
    main()
