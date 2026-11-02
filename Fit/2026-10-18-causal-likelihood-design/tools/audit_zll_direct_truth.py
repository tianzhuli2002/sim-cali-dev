#!/usr/bin/env python3
"""Independently recompute Zll direct PCBT references from final ROOT inputs."""

from __future__ import annotations

import csv
import ctypes
import math
from pathlib import Path
import re

import ROOT


CAMPAIGN = Path(__file__).resolve().parents[1]
ROOT_INPUTS = CAMPAIGN / "inputs/postprocess_16_10_symmetric/splitByPt"
OUTPUT = CAMPAIGN / "results/ZLL_DIRECT_TRUTH_CROSSCHECK.csv"
PRIOR_LIGHT_TRUTH = Path(__file__).resolve().parents[1] / "results"
PRIOR_LIGHT_TRUTH = Path(__file__).resolve().parents[2] / "2026-10-16-corrected-sherpa-closure/results/ZLL_POWHEG_MADGRAPH_DIRECT_TRUTH_CLOSURE.csv"
FIT_STORAGE = Path("/data/leet/FF/campaign_outputs/sim_cali_fit_18_10_causal")

PT_BINS = ((20, 40), (40, 60), (60, 140), (140, 400))
INTERVALS = ("100", "90", "85", "77", "70", "65")
NORMAL_WPS = ("90", "85", "77", "70")
SAMPLES = {
    "nominal": (
        "Zll_Z_jets_Sherpa",
        "Zll_VBS",
        "Zll_W_jets_Sherpa",
        "Zll_ttbar",
        "Zll_ZZ",
        "Zll_WZ",
        "Zll_single_top",
    ),
    "madgraph": (
        "Zll_Z_jets_MadGraph",
        "Zll_VBS",
        "Zll_W_jets_Sherpa",
        "Zll_ttbar",
        "Zll_ZZ",
        "Zll_WZ",
        "Zll_single_top",
    ),
    "powheg": (
        "Zll_Z_jets_Powheg_Pythia",
        "Zll_VBS",
        "Zll_W_jets_Sherpa",
        "Zll_ttbar",
        "Zll_ZZ",
        "Zll_WZ",
        "Zll_single_top",
    ),
}
GENERATORS = {
    "madgraph": "MadGraph+Pythia8",
    "powheg": "Powheg+Pythia8",
}
FIXED_SF_RE = re.compile(r"^NormFactor: (SF[bc]_pcbt\d+_\d+_\d+)$")


def source_group(sample_stems: tuple[str, ...], flavour: str, wp: str, low: int, high: int):
    total_sumw = total_sumw2 = numerator_sumw = numerator_sumw2 = 0.0
    histogram_paths = []
    axis_signatures = set()
    for sample in sample_stems:
        root_path = ROOT_INPUTS / f"{sample}_run3.root"
        if not root_path.is_file():
            raise FileNotFoundError(root_path)
        root_file = ROOT.TFile.Open(str(root_path), "READ")
        if not root_file or root_file.IsZombie():
            raise RuntimeError(f"Cannot open ROOT input: {root_path}")
        try:
            for interval in INTERVALS:
                region = f"Zll_basic_final_GN2v01_passPCBTWP{interval}_{flavour}"
                hist_path = (
                    f"pTSplits/{region}/"
                    f"jet1_SV_mass_pt{low}to{high}_{region}"
                )
                hist = root_file.Get(hist_path)
                if not hist:
                    raise RuntimeError(
                        f"Missing exact direct-truth histogram: file={root_path}, "
                        f"histogram={hist_path}, flavour={flavour}, WP={interval}, pT={low}-{high}"
                    )
                if not hist.InheritsFrom("TH1") or hist.GetDimension() != 1:
                    raise TypeError(
                        f"Wrong ROOT class/dimension: file={root_path}, histogram={hist_path}, "
                        f"class={hist.ClassName()}, dimension={hist.GetDimension()}"
                    )
                if hist.GetSumw2N() <= 0:
                    raise RuntimeError(f"Missing Sumw2: file={root_path}, histogram={hist_path}")
                signature = (
                    hist.GetNbinsX(),
                    float(hist.GetXaxis().GetXmin()),
                    float(hist.GetXaxis().GetXmax()),
                )
                axis_signatures.add(signature)
                error = ctypes.c_double(0.0)
                sumw = float(hist.IntegralAndError(0, hist.GetNbinsX(), error))
                sumw2 = float(error.value) ** 2
                if not math.isfinite(sumw) or not math.isfinite(sumw2) or sumw2 < 0:
                    raise RuntimeError(
                        f"Non-finite histogram yield: file={root_path}, histogram={hist_path}, "
                        f"Sumw={sumw}, Sumw2={sumw2}"
                    )
                total_sumw += sumw
                total_sumw2 += sumw2
                if interval == wp or (wp == "65_union" and interval in {"70", "65"}):
                    numerator_sumw += sumw
                    numerator_sumw2 += sumw2
                histogram_paths.append(f"{sample}:{hist_path}")
        finally:
            root_file.Close()
    if len(axis_signatures) != 1:
        raise RuntimeError(f"Incompatible direct-truth axes for flavour={flavour}, pT={low}-{high}: {axis_signatures}")
    fail_sumw = total_sumw - numerator_sumw
    fail_sumw2 = total_sumw2 - numerator_sumw2
    if total_sumw <= 0 or numerator_sumw < 0 or fail_sumw < 0:
        raise RuntimeError(
            f"Invalid efficiency populations for flavour={flavour}, WP={wp}, pT={low}-{high}: "
            f"pass={numerator_sumw}, fail={fail_sumw}, total={total_sumw}"
        )
    efficiency = numerator_sumw / total_sumw
    variance = (
        fail_sumw * fail_sumw * numerator_sumw2
        + numerator_sumw * numerator_sumw * fail_sumw2
    ) / total_sumw**4
    if not math.isfinite(variance) or variance < 0:
        raise RuntimeError(f"Invalid efficiency variance for {flavour}/{wp}/{low}-{high}: {variance}")
    return {
        "numerator_sumw": numerator_sumw,
        "numerator_sumw2": numerator_sumw2,
        "denominator_sumw": total_sumw,
        "denominator_sumw2": total_sumw2,
        "efficiency": efficiency,
        "efficiency_error": math.sqrt(variance),
        "histogram_paths": " | ".join(histogram_paths),
        "axis": next(iter(axis_signatures)),
    }


def config_fixed_sf_values(generator: str, start: str = "0p75"):
    fit = f"zll_causal_sherpa_{generator}_cvslall_hier3_sf65_start_{start}"
    path = FIT_STORAGE / fit / "trex/configs" / f"config_SIM_CAL_GN2v01_PCBT_HyPER_{fit}.config"
    if not path.is_file():
        raise FileNotFoundError(path)
    values = {}
    current = None
    for line in path.read_text(encoding="utf-8").splitlines():
        stripped = line.strip()
        if stripped.startswith("NormFactor:"):
            match = FIXED_SF_RE.fullmatch(stripped)
            current = match.group(1) if match else None
        elif current and stripped.startswith("Nominal:"):
            values[current] = float(stripped.split(":", 1)[1].strip())
        elif current and stripped.startswith("Constant:"):
            if stripped.split(":", 1)[1].strip().upper() != "TRUE":
                raise RuntimeError(f"Truth-fixed SF is not Constant=TRUE: {path}:{current}")
    expected = {
        f"SF{flavour}_pcbt{wp}_{low}_{high}"
        for flavour in ("b", "c")
        for wp in (*NORMAL_WPS, "65")
        for low, high in PT_BINS
    }
    if set(values) != expected:
        raise RuntimeError(
            f"Expected {len(expected)} fixed SFb/SFc values in {path}; "
            f"missing={sorted(expected-set(values))}, extra={sorted(set(values)-expected)}"
        )
    return values, str(path)


def prior_light_truth():
    if not PRIOR_LIGHT_TRUTH.is_file():
        raise FileNotFoundError(PRIOR_LIGHT_TRUTH)
    with PRIOR_LIGHT_TRUTH.open(newline="", encoding="utf-8") as stream:
        return {
            (
                "madgraph" if row["generator_alternative"] == "MadGraph+Pythia8" else "powheg",
                row["parameter"],
            ): float(row["direct_truth_sf"])
            for row in csv.DictReader(stream)
        }


def main() -> None:
    ROOT.gROOT.SetBatch(True)
    old_light = prior_light_truth()
    rows = []
    for generator, label in GENERATORS.items():
        fixed_values, config = config_fixed_sf_values(generator)
        for flavour in ("b", "c", "l"):
            wps = (*NORMAL_WPS, "65") if flavour in {"b", "c"} else (*NORMAL_WPS, "65_union")
            for wp in wps:
                for low, high in PT_BINS:
                    nominal = source_group(SAMPLES["nominal"], flavour, wp, low, high)
                    alternative = source_group(SAMPLES[generator], flavour, wp, low, high)
                    if nominal["axis"] != alternative["axis"]:
                        raise RuntimeError(
                            f"Direct-truth axis mismatch for {generator}/{flavour}/{wp}/{low}-{high}: "
                            f"{nominal['axis']} vs {alternative['axis']}"
                        )
                    if nominal["efficiency"] <= 0:
                        raise ZeroDivisionError(f"Nonpositive nominal efficiency for {flavour}/{wp}/{low}-{high}")
                    ratio = alternative["efficiency"] / nominal["efficiency"]
                    ratio_error = math.hypot(
                        alternative["efficiency_error"] / nominal["efficiency"],
                        alternative["efficiency"] * nominal["efficiency_error"] / nominal["efficiency"]**2,
                    )
                    parameter = (
                        f"SF{flavour}_pcbt{wp}_{low}_{high}"
                        if flavour in {"b", "c"}
                        else (f"SFl_pcbt65_{low}_{high}" if wp == "65_union" else f"SFl_pcbt{wp}_{low}_{high}")
                    )
                    config_value = fixed_values.get(parameter, math.nan)
                    config_delta = config_value - ratio if math.isfinite(config_value) else math.nan
                    prior_value = old_light.get((generator, parameter), math.nan) if flavour == "l" else math.nan
                    prior_delta = prior_value - ratio if math.isfinite(prior_value) else math.nan
                    config_rounded = float(f"{ratio:.6g}")
                    if flavour in {"b", "c"} and not math.isclose(
                        config_value, config_rounded, rel_tol=0.0, abs_tol=1.0e-12
                    ):
                        raise RuntimeError(
                            f"Generated fixed truth differs from independent ROOT calculation: "
                            f"{generator}/{parameter}: config={config_value:.9g}, "
                            f"direct={ratio:.12g}, six-significant-digit direct={config_rounded:.9g}"
                        )
                    if flavour == "l" and math.isfinite(prior_value) and not math.isclose(
                        prior_value, ratio, rel_tol=0.0, abs_tol=1.0e-10
                    ):
                        raise RuntimeError(
                            f"Prior direct-light truth differs from independent ROOT calculation: "
                            f"{generator}/{parameter}: prior={prior_value:.12g}, direct={ratio:.12g}"
                        )
                    rows.append({
                        "generator_alternative": label,
                        "flavour": flavour,
                        "working_point": "65 union (70+65)" if wp == "65_union" else wp,
                        "pt_low_GeV": low,
                        "pt_high_GeV": high,
                        "numerator_intervals": "70+65" if wp == "65_union" else wp,
                        "nominal_efficiency": nominal["efficiency"],
                        "nominal_efficiency_error": nominal["efficiency_error"],
                        "alternative_efficiency": alternative["efficiency"],
                        "alternative_efficiency_error": alternative["efficiency_error"],
                        "independent_direct_truth_sf": ratio,
                        "independent_direct_truth_error": ratio_error,
                        "truth_policy": "exclusive PCBT interval; 65 light is exact 70+65 union; primary source plus common nominal backgrounds",
                        "fixed_config_parameter": parameter if flavour in {"b", "c"} else "",
                        "fixed_config_value": config_value if flavour in {"b", "c"} else "",
                        "config_minus_independent": config_delta,
                        "prior_light_reference": prior_value,
                        "prior_light_minus_independent": prior_delta,
                        "truth_reference_config": config,
                        "source_groups": " | ".join(SAMPLES["nominal"]) + " -> " + " | ".join(SAMPLES[generator]),
                        "nominal_axis_nbins_xmin_xmax": nominal["axis"],
                        "nominal_histogram_paths": nominal["histogram_paths"],
                        "alternative_histogram_paths": alternative["histogram_paths"],
                        "status": "PASS",
                    })
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    with OUTPUT.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print(f"Wrote {len(rows)} direct-truth rows to {OUTPUT}")
    print("Verified fixed SFb/SFc against independent exact ROOT integrals and light references against the retained direct-truth table.")


if __name__ == "__main__":
    main()
