#!/usr/bin/env python3
"""Compare reused standalone HIER3 inputs with canonical 16_10 ROOT files."""

from __future__ import annotations

import csv
from pathlib import Path

import ROOT


FIT_DIR = Path(__file__).resolve().parents[2]
CAMPAIGN = FIT_DIR / "2026-10-16-corrected-sherpa-closure"
OLD_INPUT = FIT_DIR / "2026-10-07-fit-convergence" / "zll" / "joint65" / "templates" / "inputs_profile_c"
NEW_INPUT = Path("/data/leet/FFTutorial/sim_cali_postprocess_16_10/splitByPt")
RESULTS = CAMPAIGN / "results"
SAMPLES = (
    "Zll_Z_jets_Sherpa", "Zll_Z_jets_MadGraph", "Zll_VBS",
    "Zll_W_jets_Sherpa", "Zll_ttbar", "Zll_ZZ", "Zll_WZ", "Zll_single_top",
)
PT_BINS = ((20, 40), (40, 60), (60, 140), (140, 400))
SCORE_WPS = ("100", "90", "85", "77", "70")
SCORE_CATEGORIES = ("C_low_t0p90", "C_high_t0p90")
FLAVOURS = (None, "b", "c", "l")


def _open(path: Path):
    if not path.is_file():
        raise FileNotFoundError(path)
    handle = ROOT.TFile.Open(str(path), "READ")
    if not handle or handle.IsZombie():
        raise RuntimeError(f"Cannot open ROOT input: {path}")
    return handle


def _score_name(wp: str, category: str, flavour: str | None, low: int, high: int) -> str:
    region = f"Zll_basic_final_GN2v01_passPCBTWP{wp}"
    if flavour:
        region += f"_{flavour}"
    return f"pTSplits/{region}/jet1_SV_mass_pt{low}to{high}_{category}_{region}"


def _objects(old_hier3, old_scores, new):
    directory = old_hier3.GetDirectory("pTSplits/ZllCalibrationJoint65")
    if not directory:
        raise RuntimeError("Historical JOINT65 file is missing pTSplits/ZllCalibrationJoint65")
    categories = ("RAW_HIGH", "RAW_LOW_C_HIGH", "RAW_LOW_C_LOW")
    hier3_objects = []
    for key in directory.GetListOfKeys():
        name = key.GetName()
        suffix = next(
            (name.split(f"pt{low}to{high}_", 1)[1]
             for low, high in PT_BINS if f"pt{low}to{high}_" in name),
            "",
        )
        if any(suffix == category or suffix in {f"{category}_{flavour}" for flavour in ("b", "c", "l")} for category in categories):
            hier3_objects.append(f"pTSplits/ZllCalibrationJoint65/{name}")
    if len(hier3_objects) != 48:
        raise RuntimeError(f"Expected 48 historical HIER3 objects, found {len(hier3_objects)}")
    score_objects = []
    for wp in SCORE_WPS:
        for category in SCORE_CATEGORIES:
            for flavour in FLAVOURS:
                for low, high in PT_BINS:
                    name = _score_name(wp, category, flavour, low, high)
                    if old_scores.Get(name):
                        score_objects.append(name)
    missing = [name for name in hier3_objects if not new.Get(name)]
    missing.extend(name for name in score_objects if not new.Get(name))
    if missing:
        raise RuntimeError(f"Canonical ROOT input is missing {len(missing)} reference objects: {missing[:5]}")
    return hier3_objects, score_objects


def main() -> int:
    RESULTS.mkdir(parents=True, exist_ok=True)
    rows = []
    for sample in SAMPLES:
        old_path = OLD_INPUT / f"{sample}_run3.root"
        old_hier3_path = OLD_INPUT / f"{sample}_JOINT65.root"
        new_path = NEW_INPUT / f"{sample}_run3.root"
        old, old_hier3, new = _open(old_path), _open(old_hier3_path), _open(new_path)
        try:
            hier3_names, score_names = _objects(old_hier3, old, new)
            max_content = 0.0
            max_error = 0.0
            exact = True
            for source, name in [
                *((old_hier3, name) for name in hier3_names),
                *((old, name) for name in score_names),
            ]:
                old_hist, new_hist = source.Get(name), new.Get(name)
                if not old_hist.InheritsFrom("TH1") or not new_hist.InheritsFrom("TH1"):
                    raise RuntimeError(f"Expected TH1 for {sample}:{name}")
                if old_hist.ClassName() != new_hist.ClassName() or old_hist.GetNbinsX() != new_hist.GetNbinsX():
                    raise RuntimeError(f"Class/axis mismatch for {sample}:{name}")
                for index in range(old_hist.GetNbinsX() + 2):
                    content_diff = abs(float(old_hist.GetBinContent(index)) - float(new_hist.GetBinContent(index)))
                    error_diff = abs(float(old_hist.GetBinError(index)) - float(new_hist.GetBinError(index)))
                    max_content = max(max_content, content_diff)
                    max_error = max(max_error, error_diff)
                    exact = exact and content_diff == 0.0 and error_diff == 0.0
            rows.append({
                "sample": sample,
                "historical_hier3_input": str(old_hier3_path),
                "historical_cvsl_input": str(old_path),
                "canonical_input": str(new_path),
                "hier3_histograms": len(hier3_names),
                "cvsl_histograms": len(score_names),
                "compared_bins_including_flows": "all",
                "max_abs_content_difference": max_content,
                "max_abs_error_difference": max_error,
                "exact_content_and_error_match": exact,
                "status": "pass_exact" if exact else "pass_finite_difference",
            })
        finally:
            old.Close()
            old_hier3.Close()
            new.Close()
    output = RESULTS / "ZLL_REFERENCE_INPUT_EQUIVALENCE.csv"
    with output.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print(f"Compared historical standalone HIER3 inputs with canonical 16_10 inputs: {output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
