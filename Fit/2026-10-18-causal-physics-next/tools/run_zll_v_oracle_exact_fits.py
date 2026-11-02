#!/usr/bin/env python3
"""Run exact standalone Zll pseudo-data fits for V and C+V source oracles.

The fixed counterfactual changes only the alternative Z+jets input used to
construct pseudo-data.  Nominal Sherpa and common-background templates stay
unchanged.  These are closure fits, not floating-nuisance fits or injections.
"""

from __future__ import annotations

import csv
import hashlib
import json
import math
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import ROOT


CAMPAIGN = Path(__file__).resolve().parents[1]
FIT_DIR = Path(__file__).resolve().parents[2]
TOOLS = CAMPAIGN / "tools"
CONTINUATION = CAMPAIGN / "continuation/zll"
RESULTS = CONTINUATION / "results"
INPUTS = CAMPAIGN / "inputs/powheg_relineaged"
sys.path.insert(0, str(TOOLS))

import analyze_zll_causal_oracles as oracle  # noqa: E402
import analyze_zll_joint_response_geometry as geometry  # noqa: E402


CANDIDATES = ("V_sv_existence", "C_plus_V")
GENERATORS = ("MadGraph", "Powheg")
MASS_ROOT_BINS = ((1, 1), (2, 13), (14, 25))
BASELINE_CLOSURE = CAMPAIGN / "results/ZLL_COMMON_START_CLOSURE.csv"
PROVENANCE = RESULTS / "ZLL_JOINT_RESPONSE_PROVENANCE.json"


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def write_csv(path: Path, rows: list[dict]) -> None:
    if not rows:
        raise RuntimeError(f"Refusing to write empty output: {path}")
    if path.exists():
        raise FileExistsError(f"Refusing to overwrite output: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def checked_hist(root_file, path: str, context: str, allowed_bins=(3, 25)):
    hist = root_file.Get(path)
    if not hist or not hist.InheritsFrom("TH1") or hist.GetDimension() != 1:
        raise RuntimeError(f"Missing or incompatible 1D ROOT histogram: {context}/{path}")
    if hist.GetNbinsX() not in allowed_bins or int(hist.GetSumw2N()) <= 0:
        raise RuntimeError(
            f"Unexpected mass binning or missing Sumw2 for {context}/{path}: "
            f"bins={hist.GetNbinsX()}, Sumw2N={hist.GetSumw2N()}"
        )
    axis = hist.GetXaxis()
    if hist.GetNbinsX() == 25:
        expected = (-1000.0, 0.0, 0.0, 3000.0, 3000.0, 6000.0)
        edges = (axis.GetBinLowEdge(1), axis.GetBinUpEdge(1),
                 axis.GetBinLowEdge(2), axis.GetBinUpEdge(13),
                 axis.GetBinLowEdge(14), axis.GetBinUpEdge(25))
    else:
        expected = (-1000.0, 0.0, 3000.0, 0.0, 3000.0, 6000.0)
        edges = (axis.GetBinLowEdge(1), axis.GetBinLowEdge(2),
                 axis.GetBinLowEdge(3), axis.GetBinUpEdge(1),
                 axis.GetBinUpEdge(2), axis.GetBinUpEdge(3))
    if any(not math.isclose(float(a), b, rel_tol=0.0, abs_tol=1e-9)
           for a, b in zip(edges, expected, strict=True)):
        raise RuntimeError(f"Unexpected mass-axis endpoints for {context}/{path}: {edges}")
    for index in range(0, hist.GetNbinsX() + 2):
        values = (float(hist.GetBinContent(index)), float(hist.GetBinError(index)))
        if any(not math.isfinite(value) for value in values) or values[1] < 0:
            raise RuntimeError(f"Non-finite content/error for {context}/{path}, bin {index}: {values}")
    return hist


def mass_state_ranges(hist) -> tuple[tuple[int, int], ...]:
    if hist.GetNbinsX() == 25:
        return MASS_ROOT_BINS
    if hist.GetNbinsX() == 3:
        return ((1, 1), (2, 2), (3, 3))
    raise RuntimeError(f"Unsupported fit-mass bin count: {hist.GetNbinsX()}")


def inclusive_source_ranges(inclusive_hist, source_hist) -> tuple[tuple[int, int], ...]:
    inclusive_bins = int(inclusive_hist.GetNbinsX())
    source_bins = int(source_hist.GetNbinsX())
    if inclusive_bins == 25 and source_bins == 25:
        return tuple((index, index) for index in range(1, 26))
    if inclusive_bins == 3 and source_bins == 25:
        return MASS_ROOT_BINS
    if inclusive_bins == 3 and source_bins == 3:
        return ((1, 1), (2, 2), (3, 3))
    raise RuntimeError(
        f"Incompatible inclusive and flavour mass binning: "
        f"inclusive={inclusive_bins}, flavour={source_bins}"
    )


def inclusive_hist_path(region, low: int, high: int) -> str:
    if region.kind == "hier3":
        return oracle.inclusive_hier3_path(region.child, low, high)
    name = f"Zll_basic_final_GN2v01_passPCBTWP{region.wp}"
    return (
        f"pTSplits/{name}/jet1_SV_mass_pt{low}to{high}_"
        f"{region.child}_{name}"
    )


def state_factors(original: np.ndarray, transformed: np.ndarray, context: str) -> tuple[float, float, float]:
    factors = []
    for index in range(3):
        before, after = float(original[index]), float(transformed[index])
        if before == 0.0:
            if after != 0.0:
                raise RuntimeError(f"Oracle created unsupported mass-state yield in {context}/{index}")
            factors.append(1.0)
        else:
            factors.append(after / before)
    populated_valid_factors = [factors[i] for i in (1, 2) if float(original[i]) != 0.0]
    if (len(populated_valid_factors) == 2 and not math.isclose(
            populated_valid_factors[0], populated_valid_factors[1], rel_tol=2e-10, abs_tol=1e-10)):
        raise RuntimeError(
            f"Candidate altered conditional valid-SV mass shape in {context}: {factors}"
        )
    if any(not math.isfinite(factor) or factor < 0.0 for factor in factors):
        raise RuntimeError(f"Invalid source-oracle factor in {context}: {factors}")
    return tuple(factors)


def apply_oracle_to_root(source_path: Path, output_path: Path, source_templates: dict,
                         transformed: dict, generator: str, candidate: str) -> dict:
    if output_path.exists():
        raise FileExistsError(f"Refusing to overwrite oracle ROOT file: {output_path}")
    shutil.copy2(source_path, output_path)
    source_file = ROOT.TFile.Open(str(source_path), "READ")
    output_file = ROOT.TFile.Open(str(output_path), "UPDATE")
    if not source_file or source_file.IsZombie() or not output_file or output_file.IsZombie():
        raise OSError(f"Could not open staged/candidate ROOT for {generator}/{candidate}")
    changed_histograms = 0
    max_input_partition_residual = 0.0
    try:
        for region in oracle.REGIONS:
            for flavour in oracle.FLAVOURS:
                for low, high in oracle.PT_BINS:
                    key = (region.key, flavour, low, high)
                    old_y, _old_v = source_templates[key]
                    new_y, _new_v = transformed[key]
                    factors = state_factors(
                        np.asarray(old_y), np.asarray(new_y),
                        f"{generator}/{candidate}/{region.key}/{flavour}/{low}-{high}",
                    )
                    truth_hist_path = oracle.hist_path(region, flavour, low, high)
                    source_hist = checked_hist(source_file, truth_hist_path, f"{generator}/{flavour}")
                    target_hist = checked_hist(output_file, truth_hist_path, f"{candidate}/{flavour}")
                    if source_hist.GetNbinsX() != target_hist.GetNbinsX():
                        raise RuntimeError(f"Source/candidate axis mismatch for {truth_hist_path}")
                    for mass_index, (first, last) in enumerate(mass_state_ranges(source_hist)):
                        factor = factors[mass_index]
                        for bin_index in range(first, last + 1):
                            target_hist.SetBinContent(
                                bin_index,
                                source_hist.GetBinContent(bin_index) * factor,
                            )
                            target_hist.SetBinError(
                                bin_index,
                                source_hist.GetBinError(bin_index) * factor,
                            )
                    target_hist.Write("", ROOT.TObject.kOverwrite)
                    changed_histograms += 1

        # The fit consumes the inclusive data histograms.  Rebuild each from
        # mutually exclusive b/c/light source histograms after applying the
        # truth-flavour-specific factors above; fail if the original inclusive
        # histogram does not close exactly to that partition.
        for region in oracle.REGIONS:
            for low, high in oracle.PT_BINS:
                inclusive_path = inclusive_hist_path(region, low, high)
                old_inclusive = checked_hist(
                    source_file, inclusive_path, "original inclusive", allowed_bins=(3, 25)
                )
                new_inclusive = checked_hist(
                    output_file, inclusive_path, "candidate inclusive", allowed_bins=(3, 25)
                )
                source_hists, target_hists, flavour_ranges = {}, {}, {}
                for flavour in oracle.FLAVOURS:
                    truth_path = oracle.hist_path(region, flavour, low, high)
                    source_hists[flavour] = checked_hist(source_file, truth_path, f"original {flavour}")
                    target_hists[flavour] = checked_hist(output_file, truth_path, f"candidate {flavour}")
                    if source_hists[flavour].GetNbinsX() != target_hists[flavour].GetNbinsX():
                        raise RuntimeError(f"Source/candidate axis mismatch for {truth_path}")
                    flavour_ranges[flavour] = inclusive_source_ranges(old_inclusive, source_hists[flavour])
                for bin_index in range(1, old_inclusive.GetNbinsX() + 1):
                    expected_y = math.fsum(
                        math.fsum(
                            float(source_hists[flavour].GetBinContent(i))
                            for i in range(flavour_ranges[flavour][bin_index - 1][0],
                                           flavour_ranges[flavour][bin_index - 1][1] + 1)
                        )
                        for flavour in oracle.FLAVOURS
                    )
                    expected_v = math.fsum(
                        math.fsum(
                            float(source_hists[flavour].GetBinError(i)) ** 2
                            for i in range(flavour_ranges[flavour][bin_index - 1][0],
                                           flavour_ranges[flavour][bin_index - 1][1] + 1)
                        )
                        for flavour in oracle.FLAVOURS
                    )
                    observed_y = float(old_inclusive.GetBinContent(bin_index))
                    observed_v = float(old_inclusive.GetBinError(bin_index)) ** 2
                    max_input_partition_residual = max(
                        max_input_partition_residual,
                        abs(observed_y - expected_y), abs(observed_v - expected_v),
                    )
                    if not math.isclose(observed_y, expected_y, rel_tol=1e-8, abs_tol=1e-7):
                        raise RuntimeError(
                            f"Inclusive SumW does not equal truth-flavour sum: {generator}/"
                            f"{region.key}/{low}-{high}/bin{bin_index}: {observed_y} vs {expected_y}"
                        )
                    if not math.isclose(observed_v, expected_v, rel_tol=1e-8, abs_tol=1e-7):
                        raise RuntimeError(
                            f"Inclusive Sumw2 does not equal truth-flavour sum: {generator}/"
                            f"{region.key}/{low}-{high}/bin{bin_index}: {observed_v} vs {expected_v}"
                        )
                    updated_y = math.fsum(
                        math.fsum(
                            float(target_hists[flavour].GetBinContent(i))
                            for i in range(flavour_ranges[flavour][bin_index - 1][0],
                                           flavour_ranges[flavour][bin_index - 1][1] + 1)
                        )
                        for flavour in oracle.FLAVOURS
                    )
                    updated_v = math.fsum(
                        math.fsum(
                            float(target_hists[flavour].GetBinError(i)) ** 2
                            for i in range(flavour_ranges[flavour][bin_index - 1][0],
                                           flavour_ranges[flavour][bin_index - 1][1] + 1)
                        )
                        for flavour in oracle.FLAVOURS
                    )
                    new_inclusive.SetBinContent(bin_index, updated_y)
                    new_inclusive.SetBinError(bin_index, math.sqrt(max(updated_v, 0.0)))
                # Flow bins are outside the fit and retain the original inclusive values.
                for bin_index in (0, new_inclusive.GetNbinsX() + 1):
                    new_inclusive.SetBinContent(bin_index, old_inclusive.GetBinContent(bin_index))
                    new_inclusive.SetBinError(bin_index, old_inclusive.GetBinError(bin_index))
                new_inclusive.Write("", ROOT.TObject.kOverwrite)
                changed_histograms += 1
        output_file.Write()
    finally:
        output_file.Close()
        source_file.Close()
    validation_file = ROOT.TFile.Open(str(output_path), "READ")
    if not validation_file or validation_file.IsZombie():
        raise OSError(f"Cannot reopen candidate ROOT for validation: {output_path}")
    try:
        for region in oracle.REGIONS:
            for flavour in oracle.FLAVOURS:
                for low, high in oracle.PT_BINS:
                    key = (region.key, flavour, low, high)
                    observed_y, observed_v = oracle.read_hist(
                        validation_file, oracle.hist_path(region, flavour, low, high),
                        f"written candidate {generator}/{candidate}/{key}",
                    )
                    expected_y, expected_v = transformed[key]
                    if not np.allclose(observed_y, expected_y, rtol=1e-8, atol=1e-7):
                        raise RuntimeError(
                            f"Written candidate SumW differs from oracle for {generator}/{candidate}/{key}: "
                            f"{observed_y} vs {expected_y}"
                        )
                    if not np.allclose(observed_v, expected_v, rtol=1e-8, atol=1e-7):
                        raise RuntimeError(
                            f"Written candidate Sumw2 differs from oracle for {generator}/{candidate}/{key}: "
                            f"{observed_v} vs {expected_v}"
                        )
        for region in oracle.REGIONS:
            for low, high in oracle.PT_BINS:
                path = inclusive_hist_path(region, low, high)
                observed_y, observed_v = oracle.read_hist(
                    validation_file, path, f"written inclusive candidate {generator}/{candidate}/{region.key}/{low}-{high}"
                )
                expected_y = sum((transformed[(region.key, flavour, low, high)][0]
                                  for flavour in oracle.FLAVOURS), np.zeros(3))
                expected_v = sum((transformed[(region.key, flavour, low, high)][1]
                                  for flavour in oracle.FLAVOURS), np.zeros(3))
                if not np.allclose(observed_y, expected_y, rtol=1e-8, atol=1e-7):
                    raise RuntimeError(
                        f"Written inclusive SumW differs from transformed flavours for {generator}/"
                        f"{candidate}/{region.key}/{low}-{high}: {observed_y} vs {expected_y}"
                    )
                if not np.allclose(observed_v, expected_v, rtol=1e-8, atol=1e-7):
                    raise RuntimeError(
                        f"Written inclusive Sumw2 differs from transformed flavours for {generator}/"
                        f"{candidate}/{region.key}/{low}-{high}: {observed_v} vs {expected_v}"
                    )
    finally:
        validation_file.Close()
    return {
        "changed_histograms": changed_histograms,
        "max_original_inclusive_vs_bcl_partition_residual": max_input_partition_residual,
        "candidate_root_sha256": sha256(output_path),
    }


def make_transformed(generator: str, candidate: str, source: dict, sherpa: dict) -> tuple[dict, dict]:
    output = {}
    support = defaultdict_float()
    for low, high in oracle.PT_BINS:
        pT = (low, high)
        if candidate == "V_sv_existence":
            transformed, one_support = geometry.make_v_oracle(generator, source, sherpa, pT)
        elif candidate == "C_plus_V":
            c_only, _ = oracle.make_oracle(generator, source, sherpa, pT, "Z1_child_migration")
            transformed, one_support = geometry.make_v_oracle(generator, c_only, sherpa, pT)
        else:
            raise ValueError(candidate)
        output.update(transformed)
        for key, value in one_support.items():
            support[key] += value
    return output, dict(support)


def defaultdict_float():
    from collections import defaultdict
    return defaultdict(float)


def make_overlay(generator: str, candidate: str) -> Path:
    overlay = CONTINUATION / "inputs" / f"{candidate.lower()}_{generator.lower()}"
    if overlay.exists():
        raise FileExistsError(f"Refusing to overwrite Zll exact-fit input overlay: {overlay}")
    overlay.mkdir(parents=True, exist_ok=False)
    alt_name = f"{oracle.PRIMARY[generator]}_run3.root"
    for sample in (*oracle.PRIMARY.values(), *oracle.COMMON):
        name = f"{sample}_run3.root"
        destination = overlay / name
        if name == alt_name:
            continue
        else:
            destination.symlink_to((INPUTS / name).resolve())
    return overlay


def rewrite_config(source_config: Path, output_dir: Path, histo_path: Path, config_path: Path) -> str:
    original = source_config.read_text(encoding="utf-8")

    def replace(text: str, key: str, value: str) -> tuple[str, str]:
        pattern = re.compile(rf"(?m)^([ \t]*{re.escape(key)}:[ \t]*)(.*?)(\r?\n|$)")
        matches = list(pattern.finditer(text))
        if len(matches) != 1:
            raise RuntimeError(f"Expected exactly one {key} in {source_config}, found {len(matches)}")
        match = matches[0]
        updated = text[:match.start()] + match.group(1) + value + match.group(3) + text[match.end():]
        return updated, match.group(2)

    updated, old_histo_path = replace(original, "HistoPath", str(histo_path.resolve()))
    updated, old_output_dir = replace(updated, "OutputDir", str(output_dir.resolve()))
    restored, _ = replace(updated, "HistoPath", old_histo_path)
    restored, _ = replace(restored, "OutputDir", old_output_dir)
    if restored != original:
        raise RuntimeError("Exact-oracle config changed fields beyond HistoPath and OutputDir")
    if config_path.exists():
        raise FileExistsError(f"Refusing to overwrite exact-oracle config: {config_path}")
    config_path.parent.mkdir(parents=True, exist_ok=False)
    config_path.write_text(updated, encoding="utf-8")
    return hashlib.sha256(updated.encode()).hexdigest()


def run_exact_fit(generator: str, candidate: str, overlay: Path) -> tuple[dict, list[dict]]:
    fit_id = f"zll_causal_sherpa_{generator.lower()}_cvslall_hier3_sf65_start_1p0"
    source_config = oracle.config_path(generator)
    if not source_config.is_file():
        raise FileNotFoundError(f"Missing validated baseline generated config: {source_config}")
    run_dir = CONTINUATION / "exact_fits" / f"{candidate.lower()}_{generator.lower()}"
    local_trex = run_dir / "trex"
    if local_trex.exists():
        raise FileExistsError(f"Refusing to overwrite exact fit output: {local_trex}")
    config_path = local_trex / "configs" / source_config.name
    config_sha = rewrite_config(source_config, local_trex, overlay, config_path)
    job = f"SIM_CAL_GN2v01_PCBT_HyPER_{fit_id}"
    histogram_dir = local_trex / job / "Histograms"
    roostats_dir = local_trex / job / "RooStats"
    workspace = roostats_dir / f"{job}_combined_{job}_model.root"
    result_path = local_trex / job / "Fits" / f"{job}.root"
    log_dir = CONTINUATION / "logs"
    log_dir.mkdir(parents=True, exist_ok=True)
    wrapper = FIT_DIR / "trex-fit.sh"

    stages = [
        ("h", [str(wrapper), str(config_path), "h"]),
        ("pseudodata", [sys.executable, "-m", "root_tools.trex_pseudodata",
                         "--histograms-dir", str(histogram_dir), "--config", str(config_path),
                         "--mode", "round"]),
        ("w", [str(wrapper), str(config_path), "w"]),
        ("validate", [sys.executable, "-m", "root_tools.trex_pseudodata",
                       "--validate-only", "--validate-xml", str(roostats_dir),
                       "--xml-base-dir", str(FIT_DIR), "--workspace", str(workspace)]),
        ("f", [str(wrapper), str(config_path), "f"]),
    ]
    for stage, command in stages:
        log_path = log_dir / f"{candidate.lower()}_{generator.lower()}_{stage}.log"
        if log_path.exists():
            raise FileExistsError(f"Refusing to overwrite exact fit log: {log_path}")
        with log_path.open("x", encoding="utf-8") as log:
            log.write("COMMAND: " + " ".join(command) + "\n")
            log.flush()
            subprocess.run(command, cwd=local_trex, stdout=log, stderr=subprocess.STDOUT, check=True)
        print(f"{candidate}/{generator}: {stage} completed", flush=True)
    if not result_path.is_file() or result_path.stat().st_size == 0:
        raise RuntimeError(f"Exact fit completed without non-empty RooFitResult: {result_path}")

    root_file = ROOT.TFile.Open(str(result_path), "READ")
    if not root_file or root_file.IsZombie():
        raise OSError(f"Cannot open exact candidate fit result: {result_path}")
    try:
        results = []
        for key in root_file.GetListOfKeys():
            obj = key.ReadObj()
            if obj and obj.InheritsFrom("RooFitResult"):
                results.append(obj)
        if len(results) != 1:
            raise RuntimeError(f"Expected one RooFitResult in {result_path}, found {len(results)}")
        fit = results[0]
        coordinate_rows = []
        for index in range(fit.floatParsFinal().getSize()):
            parameter = fit.floatParsFinal().at(index)
            name = str(parameter.GetName())
            if not name.startswith("SFl_pcbt"):
                continue
            parts = name.split("_")
            if len(parts) != 4:
                raise RuntimeError(f"Unexpected SFl parameter name in candidate fit: {name}")
            coordinate_rows.append({
                "generator": generator,
                "candidate": candidate,
                "coordinate": name,
                "working_point": parts[1].removeprefix("pcbt"),
                "fit_value": float(parameter.getVal()),
                "fit_error": float(parameter.getError()),
                "fit_status": int(fit.status()),
                "covQual": int(fit.covQual()),
            })
        if len(coordinate_rows) != 20:
            raise RuntimeError(f"Expected 20 fitted SFl coordinates, found {len(coordinate_rows)} in {result_path}")
        status = {
            "generator": generator,
            "candidate": candidate,
            "fit_id": fit_id,
            "fit_status": int(fit.status()),
            "covQual": int(fit.covQual()),
            "edm": float(fit.edm()),
            "fit_root": str(result_path),
            "generated_config": str(config_path),
            "generated_config_sha256": config_sha,
            "source_config": str(source_config),
            "input_overlay": str(overlay),
            "fit_log_prefix": str(log_dir / f"{candidate.lower()}_{generator.lower()}"),
        }
        return status, coordinate_rows
    finally:
        root_file.Close()


def main() -> None:
    output_paths = (
        RESULTS / "ZLL_EXACT_ORACLE_CLOSURE.csv",
        RESULTS / "ZLL_EXACT_ORACLE_SUMMARY.csv",
        RESULTS / "ZLL_EXACT_ORACLE_FIT_STATUS.csv",
        RESULTS / "ZLL_EXACT_ORACLE_PROVENANCE.json",
    )
    if any(path.exists() for path in output_paths):
        raise FileExistsError(f"Existing exact-oracle output found: {output_paths}")
    previous = json.loads(PROVENANCE.read_text(encoding="utf-8"))
    expected_hashes = previous["input_root_sha256"]
    files = oracle.load_files()
    try:
        oracle.verify_partitions(files)
        templates = oracle.load_templates(files)
        truth = oracle.load_direct_truth()
        actual_hashes = {}
        for sample in (*oracle.PRIMARY.values(), *oracle.COMMON):
            path = INPUTS / f"{sample}_run3.root"
            digest = sha256(path)
            actual_hashes[path.name] = digest
            if expected_hashes.get(path.name) != digest:
                raise RuntimeError(f"Staged ROOT differs from audited source lineage: {path}")

        exact_rows, status_rows, summary_rows = [], [], []
        baseline_rows = list(csv.DictReader(BASELINE_CLOSURE.open(newline="", encoding="utf-8")))
        baseline = {}
        for row in baseline_rows:
            fit_id = row["fit_id"]
            if "start_1p0" not in fit_id:
                continue
            generator = "MadGraph" if "madgraph" in fit_id else "Powheg"
            baseline[(generator, row["parameter"])] = row

        for generator in GENERATORS:
            sample = oracle.PRIMARY[generator]
            source = {
                (region.key, flavour, low, high): tuple(
                    array.copy() for array in templates[(sample, region.key, flavour, low, high)]
                )
                for region in oracle.REGIONS for flavour in oracle.FLAVOURS
                for low, high in oracle.PT_BINS
            }
            sherpa = {
                (region.key, flavour, low, high): templates[(oracle.PRIMARY["Sherpa"], region.key, flavour, low, high)]
                for region in oracle.REGIONS for flavour in oracle.FLAVOURS
                for low, high in oracle.PT_BINS
            }
            source_root = INPUTS / f"{sample}_run3.root"
            for candidate in CANDIDATES:
                transformed, support = make_transformed(generator, candidate, source, sherpa)
                overlay = make_overlay(generator, candidate)
                root_path = overlay / f"{sample}_run3.root"
                transform_audit = apply_oracle_to_root(
                    source_root, root_path, source, transformed, generator, candidate
                )
                status, coordinates = run_exact_fit(generator, candidate, overlay)
                status_rows.append({
                    **status,
                    **transform_audit,
                    "source_oracle_support": json.dumps(support, sort_keys=True),
                })
                for row in coordinates:
                    name = row["coordinate"]
                    ref = baseline[(generator, name)]
                    truth_value = float(ref["direct_truth_sf"])
                    truth_error = float(ref["direct_truth_error"])
                    error = float(row["fit_error"])
                    residual = float(row["fit_value"]) - truth_value
                    pull = residual / error
                    stat_pull = residual / math.hypot(error, truth_error)
                    row.update({
                        "direct_truth_sf": truth_value,
                        "direct_truth_error": truth_error,
                        "baseline_fit_value": float(ref["fit_value"]),
                        "baseline_fit_error": float(ref["fit_error"]),
                        "baseline_pull": float(ref["pull_fit_error_only"]),
                        "fit_minus_truth": residual,
                        "pull_fit_error_only": pull,
                        "pull_fit_and_truth_stat": stat_pull,
                        "candidate_over_baseline_error": error / float(ref["fit_error"]),
                    })
                    exact_rows.append(row)
                normal_coordinates = [row for row in coordinates if row["working_point"] != "65"]
                baseline_generator_rows = [
                    row for row in baseline_rows
                    if (generator == "MadGraph" and "madgraph" in row["fit_id"] or
                        generator == "Powheg" and "powheg" in row["fit_id"])
                    and "start_1p0" in row["fit_id"]
                ]
                baseline_normal_rows = [row for row in baseline_generator_rows
                                        if row["working_point"] != "65"]
                pulls = [float(row["pull_fit_error_only"]) for row in coordinates]
                stat_aware_pulls = [float(row["pull_fit_and_truth_stat"]) for row in coordinates]
                normal_pulls = [float(row["pull_fit_error_only"]) for row in normal_coordinates]
                normal_stat_pulls = [float(row["pull_fit_and_truth_stat"]) for row in normal_coordinates]
                summary_rows.append({
                    "generator": generator,
                    "candidate": candidate,
                    "all_wp_coordinate_count": len(pulls),
                    "normal_wp_coordinate_count": len(normal_pulls),
                    "exact_all_wp_SFl_pull_RMS_fit_error_only": math.sqrt(
                        math.fsum(value * value for value in pulls) / len(pulls)
                    ),
                    "exact_all_wp_SFl_pull_RMS_fit_plus_truth_stat": math.sqrt(
                        math.fsum(value * value for value in stat_aware_pulls) / len(stat_aware_pulls)
                    ),
                    "exact_normal_wp_SFl_pull_RMS_fit_error_only": math.sqrt(
                        math.fsum(value * value for value in normal_pulls) / len(normal_pulls)
                    ),
                    "exact_normal_wp_SFl_pull_RMS_fit_plus_truth_stat": math.sqrt(
                        math.fsum(value * value for value in normal_stat_pulls) / len(normal_stat_pulls)
                    ),
                    "baseline_exact_all_wp_SFl_pull_RMS": math.sqrt(math.fsum(
                        float(row["pull_fit_error_only"]) ** 2 for row in baseline_generator_rows
                    ) / len(baseline_generator_rows)),
                    "baseline_exact_normal_wp_SFl_pull_RMS": math.sqrt(math.fsum(
                        float(row["pull_fit_error_only"]) ** 2 for row in baseline_normal_rows
                    ) / len(baseline_normal_rows)),
                    "fit_status": status["fit_status"],
                    "covQual": status["covQual"],
                    "max_all_wp_candidate_over_baseline_SFl_error": max(
                        float(row["candidate_over_baseline_error"]) for row in coordinates
                    ),
                    "max_normal_wp_candidate_over_baseline_SFl_error": max(
                        float(row["candidate_over_baseline_error"]) for row in normal_coordinates
                    ),
                    "max_abs_baseline_all_wp_SFl_pull": max(
                        abs(float(row["baseline_pull"])) for row in coordinates
                    ),
                    "max_abs_baseline_normal_wp_SFl_pull": max(
                        abs(float(row["baseline_pull"])) for row in normal_coordinates
                    ),
                    "max_abs_candidate_all_wp_SFl_pull": max(abs(value) for value in pulls),
                    "max_abs_candidate_normal_wp_SFl_pull": max(abs(value) for value in normal_pulls),
                    "source_oracle_support": json.dumps(support, sort_keys=True),
                    "interpretation": "exact counterfactual pseudo-data closure against unchanged Sherpa fit templates; no new floating nuisance or injection",
                })

        write_csv(output_paths[0], exact_rows)
        write_csv(output_paths[1], summary_rows)
        write_csv(output_paths[2], status_rows)
        output_paths[3].write_text(json.dumps({
            "input_root_sha256": actual_hashes,
            "baseline_closure": str(BASELINE_CLOSURE),
            "baseline_generated_configs": {g: str(oracle.config_path(g)) for g in GENERATORS},
            "fit_pipeline": ["TREx h", "round pseudo-data", "TREx w", "XML/workspace validation", "TREx f"],
            "candidates": {
                "V_sv_existence": "replace P(no usable SV | truth flavour, pT, exclusive PCBT, CvsLight child) with Sherpa, preserving each child total and conditional valid-SV mass shape",
                "C_plus_V": "Z1 CvsLight child migration followed by V SV-existence standardization; valid-SV conditional mass shape unchanged",
            },
            "nominal_fit_model_unchanged": "Sherpa and common-background ROOTs are symlinked unchanged into the isolated input overlays; only alternative Z+jets inclusive pseudo-data histograms are transformed",
            "exact_fits_are_nuisance_injections": False,
            "candidate_nuisance_or_control_fit_performed": False,
        }, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    finally:
        for root_file in files.values():
            root_file.Close()


if __name__ == "__main__":
    main()
