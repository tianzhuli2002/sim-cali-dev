#!/usr/bin/env python3
"""Build and test the one-mode bounded Zll usable-SV response.

The source-derived mode is converted to symmetric log-odds endpoints on the
Sherpa templates.  The saved RooWorkspace is scanned before any fit is run.
All generated templates, configs, logs and fit products stay in the current
causal continuation.
"""

from __future__ import annotations

import csv
import hashlib
import json
import math
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import ROOT


HERE = Path(__file__).resolve().parent
CAMPAIGN = Path(__file__).resolve().parents[3] / "2026-10-18-causal-physics-next"
FIT_DIR = CAMPAIGN.parent
CONT = Path(__file__).resolve().parents[1]
TOOLS = CAMPAIGN / "tools"
RESULTS = CONT / "results"
INPUTS = CAMPAIGN / "inputs/powheg_relineaged"
MODEL_OVERLAY = CONT / "inputs/model"
INJECTION_OVERLAYS = CONT / "inputs/injections"
FIT_OUTPUTS = CONT / "exact_fits"
LOGS = CONT / "logs"

sys.path.insert(0, str(TOOLS))

import analyze_zll_causal_oracles as oracle  # noqa: E402
import run_zll_cv_stage_nuisance_candidate as cv  # noqa: E402


SYSTEMATIC = "Zll_CV_VLogitCommon"
PARAMETER = "alpha_Zll_CV_VLogitCommon"
UP_SUFFIX = "__Zll_CV_VLogitCommonUp"
DOWN_SUFFIX = "__Zll_CV_VLogitCommonDown"
GENERATORS = ("MadGraph", "Powheg")
BASELINE_CLOSURE = CAMPAIGN / "results/ZLL_COMMON_START_CLOSURE.csv"
MODE_SOURCE = CAMPAIGN / "continuation/zll/causal_completion"
MODE_COORDS = MODE_SOURCE / "ZLL_V_LOGIT_COMMON_MODE_COORDINATES.csv"
MODE_GEOMETRY = MODE_SOURCE / "ZLL_V_LOGIT_COMMON_MODE_GEOMETRY.csv"

OUTPUTS = {
    "scan": RESULTS / "ZLL_V_LOGIT_COMMON_MODE_WORKSPACE_SCAN.csv",
    "closure": RESULTS / "ZLL_V_LOGIT_COMMON_MODE_EXACT_CLOSURE.csv",
    "summary": RESULTS / "ZLL_V_LOGIT_COMMON_MODE_EXACT_SUMMARY.csv",
    "injections": RESULTS / "ZLL_V_LOGIT_COMMON_MODE_EXACT_INJECTIONS.csv",
    "injection_coordinates": RESULTS / "ZLL_V_LOGIT_COMMON_MODE_EXACT_INJECTION_COORDINATES.csv",
    "status": RESULTS / "ZLL_V_LOGIT_COMMON_MODE_EXACT_FIT_STATUS.csv",
    "provenance": RESULTS / "ZLL_V_LOGIT_COMMON_MODE_EXACT_PROVENANCE.json",
}


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def write_csv(path: Path, rows: list[dict]) -> None:
    if not rows:
        raise RuntimeError(f"Refusing to write empty result: {path}")
    if path.exists():
        raise FileExistsError(f"Refusing to overwrite result: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("x", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def sigmoid(value: float) -> float:
    if value >= 0:
        z = math.exp(-value)
        return 1.0 / (1.0 + z)
    z = math.exp(value)
    return z / (1.0 + z)


def normal_region_names() -> list[str]:
    return [
        f"Zll_SCORE_{region.interval.replace('-', '_')}_{region.child}_{low}_{high}"
        for region in oracle.REGIONS if region.kind == "normal"
        for low, high in oracle.PT_BINS
    ]


def read_mode(templates: dict) -> tuple[dict, dict, float]:
    rows = list(csv.DictReader(MODE_COORDS.open(newline="", encoding="utf-8")))
    geometry_row = next(csv.DictReader(MODE_GEOMETRY.open(newline="", encoding="utf-8")))
    amp = 0.5 * (float(geometry_row["MadGraph_amplitude"]) + float(geometry_row["Powheg_amplitude"]))
    modes = {}
    for row in rows:
        key = (row["truth_flavour"], int(row["pt_low_GeV"]), int(row["pt_high_GeV"]),
               row["exclusive_pc_bt_interval"], row["pcbt_parameter"], row["cvsl_child"])
        value = (float(row["common_mode_logit_shift_per_unit"]),
                 float(row["Sherpa_usable_sv_fraction"]))
        if key in modes:
            if not np.allclose(modes[key], value, rtol=1e-10, atol=1e-12):
                raise RuntimeError(f"Generator rows disagree on common mode coordinate {key}")
        else:
            modes[key] = value
    expected = len(oracle.FLAVOURS) * len(oracle.PT_BINS) * len(oracle.NORMAL) * 2
    if len(modes) != expected:
        raise RuntimeError(f"Expected {expected} unique V-mode coordinates, found {len(modes)}")

    by_hist = {}
    for region in oracle.REGIONS:
        for flavour in oracle.FLAVOURS:
            for low, high in oracle.PT_BINS:
                hist_key = (region.key, flavour, low, high)
                if region.kind != "normal":
                    by_hist[hist_key] = {"up": (1.0, 1.0, 1.0), "down": (1.0, 1.0, 1.0)}
                    continue
                coordinate_key = (flavour, low, high, region.interval, region.parameter, region.child)
                shift, fraction = modes[coordinate_key]
                y, _v = templates[(oracle.PRIMARY["Sherpa"], region.key, flavour, low, high)]
                no_sv = float(y[0]); usable = math.fsum(map(float, y[1:]))
                observed_fraction = usable / (no_sv + usable)
                if not math.isclose(observed_fraction, fraction, rel_tol=1e-8, abs_tol=1e-10):
                    raise RuntimeError(f"Sherpa usable-SV fraction mismatch for {coordinate_key}")
                nominal_logit = math.log(usable / no_sv)
                up_fraction = sigmoid(nominal_logit + amp * shift)
                down_fraction = sigmoid(nominal_logit - amp * shift)
                up = ((1.0 - up_fraction) / (1.0 - observed_fraction),
                      up_fraction / observed_fraction, up_fraction / observed_fraction)
                down = ((1.0 - down_fraction) / (1.0 - observed_fraction),
                        down_fraction / observed_fraction, down_fraction / observed_fraction)
                by_hist[hist_key] = {"up": up, "down": down}
    return modes, by_hist, amp


def write_model_overlay(templates: dict, factors: dict) -> dict:
    if MODEL_OVERLAY.exists():
        raise FileExistsError(f"Refusing to overwrite model overlay: {MODEL_OVERLAY}")
    MODEL_OVERLAY.mkdir(parents=True, exist_ok=False)
    audit = {}
    for sample in (oracle.PRIMARY["Sherpa"], *oracle.COMMON):
        source = INPUTS / f"{sample}_run3.root"
        target = MODEL_OVERLAY / source.name
        shutil.copy2(source, target)
        root_file = ROOT.TFile.Open(str(target), "UPDATE")
        if not root_file or root_file.IsZombie():
            raise OSError(f"Cannot open model ROOT for V endpoints: {target}")
        expected = {}
        try:
            for region in oracle.REGIONS:
                if region.kind != "normal":
                    continue
                for flavour in oracle.FLAVOURS:
                    for low, high in oracle.PT_BINS:
                        key = (region.key, flavour, low, high)
                        path = oracle.hist_path(region, flavour, low, high)
                        nominal_y, nominal_v = oracle.read_hist(root_file, path, f"{sample}/{key}")
                        for suffix, direction in ((UP_SUFFIX, "up"), (DOWN_SUFFIX, "down")):
                            state_factors = (tuple(float(x) for x in factors[key][direction])
                                             if sample == oracle.PRIMARY["Sherpa"] else (1.0, 1.0, 1.0))
                            cv.write_suffixed_hist(root_file, path, suffix, state_factors)
                            endpoint_y = nominal_y * np.asarray(state_factors)
                            endpoint_v = nominal_v * np.square(state_factors)
                            expected[(path, suffix)] = (endpoint_y, endpoint_v)
            root_file.Write()
        finally:
            root_file.Close()
        check_file = ROOT.TFile.Open(str(target), "READ")
        if not check_file or check_file.IsZombie():
            raise OSError(f"Cannot reopen model overlay ROOT: {target}")
        try:
            for (path, suffix), (y_expected, v_expected) in expected.items():
                y_observed, v_observed = oracle.read_hist(check_file, path + suffix, f"{sample}/{path}{suffix}")
                if not np.allclose(y_observed, y_expected, rtol=1e-8, atol=1e-7):
                    raise RuntimeError(f"V endpoint SumW mismatch: {sample}/{path}{suffix}")
                if not np.allclose(v_observed, v_expected, rtol=1e-8, atol=1e-7):
                    raise RuntimeError(f"V endpoint Sumw2 mismatch: {sample}/{path}{suffix}")
        finally:
            check_file.Close()
        audit[sample] = {"root_sha256": sha256(target), "systematic_histograms": len(expected)}
    for generator in GENERATORS:
        sample = oracle.PRIMARY[generator]
        source = (INPUTS / f"{sample}_run3.root").resolve()
        (MODEL_OVERLAY / source.name).symlink_to(source)
        audit[sample] = {"symlink_target": str(source), "root_sha256": sha256(source)}
    return audit


SYSTEMATIC_BLOCK = f"""
Systematic: {SYSTEMATIC}
  Title: common usable-SV log-odds response
  Type: HISTO
  HistoNameSufUp: {UP_SUFFIX}
  HistoNameSufDown: {DOWN_SUFFIX}
  Samples: Zll_b_jets_pass_*,Zll_c_jets_pass_*,Zll_light_jets_pass_*
  Regions: {','.join(normal_region_names())}
"""


def make_candidate_config(source_config: Path, config_path: Path, output_dir: Path,
                          histo_path: Path, fixed_heavy_flavour_sf: float | None = None,
                          include_v_systematic: bool = True) -> str:
    del include_v_systematic
    digest = cv.exact.rewrite_config(source_config, output_dir, histo_path, config_path)
    with config_path.open("a", encoding="utf-8") as stream:
        stream.write("\n" + SYSTEMATIC_BLOCK.strip() + "\n")
    text = config_path.read_text(encoding="utf-8")
    if fixed_heavy_flavour_sf is not None:
        lines = text.splitlines()
        target = False
        changed = 0
        for index, line in enumerate(lines):
            if line.startswith("NormFactor: "):
                target = line.split(":", 1)[1].strip().startswith(("SFb_", "SFc_"))
            elif target and line.lstrip().startswith("Nominal:"):
                indent = line[:len(line) - len(line.lstrip())]
                lines[index] = f"{indent}Nominal: {fixed_heavy_flavour_sf:.12g}"
                changed += 1
                target = False
        if changed != 40:
            raise RuntimeError(f"Expected to fix 40 b/c SFs; changed {changed} in {config_path}")
        text = "\n".join(lines) + "\n"
        config_path.write_text(text, encoding="utf-8")
    if text.count(f"Systematic: {SYSTEMATIC}") != 1:
        raise RuntimeError(f"Missing or duplicate V-logit systematic in {config_path}")
    if text.count("Systematic:") != 1:
        raise RuntimeError(f"Unexpected extra systematic in candidate config: {config_path}")
    if source_config.read_text(encoding="utf-8").count("Systematic:"):
        raise RuntimeError(f"Unexpected source systematic block in {source_config}")
    block = text.split(f"Systematic: {SYSTEMATIC}", 1)[1]
    observed_regions = next(line.split(":", 1)[1].strip() for line in block.splitlines()
                            if line.strip().startswith("Regions:"))
    if set(observed_regions.split(",")) != set(normal_region_names()):
        raise RuntimeError(f"Candidate systematic region coverage is wrong: {config_path}")
    return digest


def command_stage(local_trex: Path, config_path: Path, label: str, stage: str,
                  command: list[str]) -> None:
    log_path = LOGS / f"{label}_{stage}.log"
    if log_path.exists():
        raise FileExistsError(f"Refusing to overwrite fit log: {log_path}")
    log_path.parent.mkdir(parents=True, exist_ok=True)
    with log_path.open("x", encoding="utf-8") as stream:
        stream.write("COMMAND: " + " ".join(command) + "\n")
        stream.flush()
        subprocess.run(command, cwd=local_trex, stdout=stream, stderr=subprocess.STDOUT, check=True)
    log_text = log_path.read_text(encoding="utf-8", errors="replace")
    if "Cannot find histogram" in log_text:
        raise RuntimeError(f"Missing histogram diagnostics in {log_path}; candidate invalid")
    print(f"{label}: {stage} completed", flush=True)


def build_paths(label: str, generator: str) -> tuple[Path, Path, Path, Path, Path]:
    fit_id = f"zll_causal_sherpa_{generator.lower()}_cvslall_hier3_sf65_start_1p0"
    job = f"SIM_CAL_GN2v01_PCBT_HyPER_{fit_id}"
    local = FIT_OUTPUTS / label / "trex"
    source_config = oracle.config_path(generator)
    config = local / "configs" / source_config.name
    histograms = local / job / "Histograms"
    roostats = local / job / "RooStats"
    workspace = roostats / f"{job}_combined_{job}_model.root"
    result = local / job / "Fits" / f"{job}.root"
    return local, config, histograms, workspace, result


def expected_counts(workspace, region: str, theta: float) -> tuple[list[float], list[tuple[float, float]]]:
    alpha = workspace.var(PARAMETER)
    observable = workspace.var(f"obs_x_{region}")
    model = workspace.pdf(f"{region}_model")
    if not alpha or not observable or not model:
        raise RuntimeError(f"Missing {PARAMETER}, observable or pdf for {region}")
    alpha.setVal(theta)
    binning = observable.getBinning()
    edges = [float(binning.binLow(i)) for i in range(binning.numBins())]
    edges.append(float(binning.binHigh(binning.numBins() - 1)))
    obs_set = ROOT.RooArgSet(observable)
    total = float(model.expectedEvents(obs_set))
    values, ranges = [], []
    for index, (low, high) in enumerate(zip(edges[:-1], edges[1:])):
        range_name = f"vlogit_scan_{region}_{index}"
        observable.setRange(range_name, low, high)
        integral = model.createIntegral(obs_set, ROOT.RooFit.NormSet(obs_set), ROOT.RooFit.Range(range_name))
        values.append(total * float(integral.getVal()))
        ranges.append((low, high))
    if any(not math.isfinite(x) for x in values) or not math.isclose(sum(values), total, rel_tol=1e-10, abs_tol=1e-7):
        raise RuntimeError(f"Invalid or non-closing workspace bins for {region}, theta={theta}: {values}/{total}")
    return values, ranges


def scan_workspace(workspace_path: Path) -> list[dict]:
    root_file = ROOT.TFile.Open(str(workspace_path), "READ")
    if not root_file or root_file.IsZombie():
        raise OSError(f"Cannot open preflight workspace: {workspace_path}")
    ws = root_file.Get("combined")
    if not ws:
        raise RuntimeError(f"Missing combined RooWorkspace: {workspace_path}")
    rows = []
    try:
        for interval in ("90_85", "85_77"):
            for child in ("C_low_t0p90", "C_high_t0p90"):
                region = f"Zll_SCORE_{interval}_{child}_60_140"
                scanned = {}
                ranges = None
                for theta in (-1.0, -0.5, 0.0, 0.5, 1.0):
                    vals, this_ranges = expected_counts(ws, region, theta)
                    if ranges is None:
                        ranges = this_ranges
                    elif ranges != this_ranges:
                        raise RuntimeError(f"Workspace binning changed across theta for {region}")
                    scanned[theta] = vals
                for bin_index, (low, high) in enumerate(ranges or []):
                    seq = [scanned[t][bin_index] for t in (-1.0, -0.5, 0.0, 0.5, 1.0)]
                    diffs = np.diff(seq)
                    nonzero = diffs[np.abs(diffs) > 1e-9]
                    monotonic = len(nonzero) == 0 or bool(np.all(nonzero > 0) or np.all(nonzero < 0))
                    rows.append({
                        "region": region, "fit_bin": bin_index, "bin_low": low, "bin_high": high,
                        "state": "no_usable_SV" if bin_index == 0 else "usable_SV_mass",
                        "theta_minus1": seq[0], "theta_minus0p5": seq[1], "theta_0": seq[2],
                        "theta_plus0p5": seq[3], "theta_plus1": seq[4],
                        "monotonic": str(monotonic).lower(),
                        "direction_plus1_minus_nominal": seq[-1] - seq[2],
                    })
                aggregate_no = [sum(scanned[t][:1]) for t in (-1.0, -0.5, 0.0, 0.5, 1.0)]
                aggregate_yes = [sum(scanned[t][1:]) for t in (-1.0, -0.5, 0.0, 0.5, 1.0)]
                if not np.all(np.diff(aggregate_no) < 0) or not np.all(np.diff(aggregate_yes) > 0):
                    raise RuntimeError(
                        f"V logit scan has wrong aggregate direction in {region}: "
                        f"noSV={aggregate_no}, usableSV={aggregate_yes}"
                    )
                functions = ws.allFunctions()
                for flavour in ("b", "c", "light"):
                    sample = f"Zll_{flavour}_jets_pass_pcbt{interval.split('_')[0]}"
                    matching = [str(obj.GetName()) for obj in functions
                                if str(obj.GetName()).startswith(sample + "_")
                                and str(obj.GetName()).endswith(f"{region}_Hist_alpha")]
                    if len(matching) != 1:
                        raise RuntimeError(f"Expected one workspace V interpolation for {sample}/{region}: {matching}")
                    interp = ws.function(matching[0])
                    down = ws.function(matching[0] + "_0low")
                    up = ws.function(matching[0] + "_0high")
                    if not down or not up:
                        raise RuntimeError(f"Missing saved V endpoints for {matching[0]}")
                    observable = ws.var(f"obs_x_{region}")
                    alpha = ws.var(PARAMETER)
                    for lo, hi in ranges or []:
                        observable.setVal(0.5 * (lo + hi))
                        alpha.setVal(-1.0); low_i = float(interp.getVal()); low_e = float(down.getVal())
                        alpha.setVal(1.0); high_i = float(interp.getVal()); high_e = float(up.getVal())
                        scale = max(1.0, abs(low_e), abs(high_e))
                        if abs(low_i - low_e) > 1e-8 * scale or abs(high_i - high_e) > 1e-8 * scale:
                            raise RuntimeError(f"Workspace endpoints fail closure for {matching[0]}")
    finally:
        root_file.Close()
    if any(row["monotonic"] != "true" for row in rows):
        raise RuntimeError("At least one highest-influence workspace bin is non-monotonic")
    return rows


def set_workspace_start(workspace_path: Path, value: float) -> float:
    root_file = ROOT.TFile.Open(str(workspace_path), "UPDATE")
    if not root_file or root_file.IsZombie():
        raise OSError(f"Cannot open workspace for start-value test: {workspace_path}")
    ws = root_file.Get("combined")
    alpha = ws.var(PARAMETER) if ws else None
    if not alpha:
        root_file.Close()
        raise RuntimeError(f"Missing workspace variable {PARAMETER}")
    alpha.setVal(value)
    actual = float(alpha.getVal())
    bytes_written = ws.Write("combined", ROOT.TObject.kOverwrite)
    root_file.Write()
    root_file.Close()
    if bytes_written <= 0:
        raise OSError(f"Failed to persist start value in {workspace_path}")
    check = ROOT.TFile.Open(str(workspace_path), "READ")
    check_ws = check.Get("combined") if check and not check.IsZombie() else None
    check_alpha = check_ws.var(PARAMETER) if check_ws else None
    persisted = float(check_alpha.getVal()) if check_alpha else math.nan
    check.Close()
    if not math.isclose(actual, persisted, rel_tol=0.0, abs_tol=1e-12):
        raise RuntimeError(f"Start-value update did not persist: {actual} vs {persisted}")
    return persisted


def run_preflight_fit(label: str, generator: str, overlay: Path, initial: float,
                      fixed_hf: float | None = None) -> tuple[dict, list[dict], list[dict]]:
    local, config, histograms, workspace, result = build_paths(label, generator)
    if local.exists():
        raise FileExistsError(f"Refusing to reuse exact-fit directory: {local}")
    config_sha = make_candidate_config(oracle.config_path(generator), config, local, overlay, fixed_hf)
    job = f"SIM_CAL_GN2v01_PCBT_HyPER_zll_causal_sherpa_{generator.lower()}_cvslall_hier3_sf65_start_1p0"
    roostats = workspace.parent
    wrapper = FIT_DIR / "trex-fit.sh"
    stages = [
        ("h", [str(wrapper), str(config), "h"]),
        ("pseudodata", [sys.executable, "-m", "root_tools.trex_pseudodata", "--histograms-dir", str(histograms),
                        "--config", str(config), "--mode", "round"]),
        ("w", [str(wrapper), str(config), "w"]),
        ("validate", [sys.executable, "-m", "root_tools.trex_pseudodata", "--validate-only", "--validate-xml",
                       str(roostats), "--xml-base-dir", str(FIT_DIR), "--workspace", str(workspace)]),
    ]
    for stage, command in stages:
        command_stage(local, config, label, stage, command)
    if not workspace.is_file() or workspace.stat().st_size == 0:
        raise RuntimeError(f"Preflight workspace is missing or empty: {workspace}")
    scan_rows = scan_workspace(workspace)
    start_used = set_workspace_start(workspace, initial)
    command_stage(local, config, label, "f", [str(wrapper), str(config), "f"])
    if not result.is_file() or result.stat().st_size == 0:
        raise RuntimeError(f"Fit result missing or empty: {result}")
    status, coordinates = extract_fit(label, generator, config_sha, overlay, result, start_used, fixed_hf)
    return status, coordinates, scan_rows


def extract_fit(label: str, generator: str, config_sha: str, overlay: Path,
                result_path: Path, start_value: float, fixed_hf: float | None) -> tuple[dict, list[dict]]:
    root_file = ROOT.TFile.Open(str(result_path), "READ")
    if not root_file or root_file.IsZombie():
        raise OSError(f"Cannot open RooFit result: {result_path}")
    try:
        fits = []
        for key in root_file.GetListOfKeys():
            obj = key.ReadObj()
            if obj and obj.InheritsFrom("RooFitResult"):
                fits.append(obj)
        if len(fits) != 1:
            raise RuntimeError(f"Expected one RooFitResult in {result_path}, found {len(fits)}")
        fit = fits[0]
        parameters = []
        for index in range(fit.floatParsFinal().getSize()):
            p = fit.floatParsFinal().at(index)
            parameters.append({"name": str(p.GetName()), "value": float(p.getVal()), "error": float(p.getError())})
        sfl = [p for p in parameters if p["name"].startswith("SFl_pcbt")]
        nuisances = [p for p in parameters if SYSTEMATIC in p["name"]]
        if len(sfl) != 20 or len(nuisances) != 1:
            raise RuntimeError(f"Unexpected fit parameters: SFl={len(sfl)}, V={nuisances}")
        nuisance = nuisances[0]
        max_rho = max(abs(float(fit.correlation(nuisance["name"], p["name"])))
                      for p in sfl if "pcbt65_" not in p["name"])
        status = {
            "fit_label": label, "generator": generator, "fit_status": int(fit.status()),
            "covQual": int(fit.covQual()), "edm": float(fit.edm()),
            "initial_V_value": start_value, "V_name": nuisance["name"],
            "V_value": nuisance["value"], "V_error": nuisance["error"],
            "max_abs_rho_V_normal_SFl": max_rho,
            "fixed_heavy_flavour_sf": "" if fixed_hf is None else fixed_hf,
            "fit_root": str(result_path), "generated_config_sha256": config_sha,
            "model_overlay": str(overlay),
        }
        return status, sfl
    finally:
        root_file.Close()


def injection_factor_map(templates: dict, modes: dict, scale: float, theta: float) -> dict:
    factors = {}
    for region in oracle.REGIONS:
        for flavour in oracle.FLAVOURS:
            for low, high in oracle.PT_BINS:
                key = (region.key, flavour, low, high)
                if region.kind != "normal":
                    factors[("Mode", key)] = (1.0, 1.0, 1.0)
                    continue
                mode_key = (flavour, low, high, region.interval, region.parameter, region.child)
                shift, _fraction = modes[mode_key]
                y, _v = templates[(oracle.PRIMARY["Sherpa"], region.key, flavour, low, high)]
                no_sv = float(y[0]); usable = math.fsum(map(float, y[1:]))
                fraction = usable / (no_sv + usable)
                updated = sigmoid(math.log(usable / no_sv) + theta * scale * shift)
                factors[("Mode", key)] = ((1.0 - updated) / (1.0 - fraction),
                                           updated / fraction, updated / fraction)
    return factors


def make_injection_overlay(name: str, theta: float, templates: dict, modes: dict,
                           scale: float) -> tuple[Path, str]:
    destination_dir = INJECTION_OVERLAYS / name
    if destination_dir.exists():
        raise FileExistsError(f"Refusing to overwrite injection overlay: {destination_dir}")
    destination_dir.mkdir(parents=True, exist_ok=False)
    data_name = f"{oracle.PRIMARY['MadGraph']}_run3.root"
    for root_file in MODEL_OVERLAY.glob("*.root"):
        if root_file.name == data_name:
            continue
        (destination_dir / root_file.name).symlink_to(root_file.resolve())
    data_path = destination_dir / data_name
    factors = injection_factor_map(templates, modes, scale, theta)
    audit = cv.write_injection_data_root(
        INPUTS / f"{oracle.PRIMARY['Sherpa']}_run3.root", data_path,
        None, "Mode", {}, factors,
    )
    return destination_dir, audit["data_root_sha256"]


def closure_rows(generator: str, fitted: list[dict], baseline: dict) -> list[dict]:
    source_generator = f"{generator}+Pythia8"
    output = []
    for row in fitted:
        reference = baseline[(source_generator, row["name"])]
        truth = float(reference["direct_truth_sf"])
        truth_error = float(reference["direct_truth_error"])
        residual = float(row["value"]) - truth
        output.append({
            "generator": generator, "coordinate": row["name"],
            "fit_value": row["value"], "fit_error": row["error"],
            "direct_truth_sf": truth, "direct_truth_error": truth_error,
            "fit_minus_truth": residual, "pull_fit_error_only": residual / float(row["error"]),
            "pull_fit_and_truth_stat": residual / math.hypot(float(row["error"]), truth_error),
            "baseline_fit_value": float(reference["fit_value"]),
            "baseline_fit_error": float(reference["fit_error"]),
            "baseline_pull": float(reference["pull_fit_error_only"]),
            "candidate_over_baseline_error": float(row["error"]) / float(reference["fit_error"]),
        })
    return output


def rms(rows: list[dict], field: str) -> float:
    return math.sqrt(math.fsum(float(row[field]) ** 2 for row in rows) / len(rows))


def main() -> None:
    for path in OUTPUTS.values():
        if path.exists():
            raise FileExistsError(f"Refusing to overwrite exact V-mode output: {path}")
    for path in (MODEL_OVERLAY, INJECTION_OVERLAYS, FIT_OUTPUTS, LOGS):
        if path.exists():
            raise FileExistsError(f"Refusing to reuse existing exact V-mode path: {path}")
    cv.FIT_OUTPUTS = FIT_OUTPUTS
    cv.LOGS = LOGS
    cv.make_candidate_config = make_candidate_config

    lineage = json.loads((CONT.parent.parent / "2026-10-18-causal-physics-next/continuation/zll/results/ZLL_JOINT_RESPONSE_PROVENANCE.json").read_text(encoding="utf-8"))
    files = oracle.load_files()
    try:
        oracle.verify_partitions(files)
        templates = oracle.load_templates(files)
        for sample, expected_hash in lineage["input_root_sha256"].items():
            path = INPUTS / sample
            if sha256(path) != expected_hash:
                raise RuntimeError(f"Input ROOT hash differs from audited source: {path}")
        modes, factors, scale = read_mode(templates)
        model_audit = write_model_overlay(templates, factors)

        baseline_rows = list(csv.DictReader(BASELINE_CLOSURE.open(newline="", encoding="utf-8")))
        baseline = {(row["generator"], row["parameter"]): row for row in baseline_rows
                    if "start_1p0" in row["fit_id"]}
        if len(baseline) != 40:
            raise RuntimeError(f"Expected 40 baseline coordinate rows, found {len(baseline)}")

        # Exact workspace endpoint and theta scan is a hard gate before fits.
        status_rows = []
        closure = []
        scans = []
        summaries = []
        for generator, initial in (("MadGraph", 0.8), ("Powheg", -0.8)):
            label = f"closure_{generator.lower()}"
            status, fitted, scan = run_preflight_fit(label, generator, MODEL_OVERLAY, initial)
            scans.extend([{"generator": generator, **row} for row in scan])
            status_rows.append(status)
            closure.extend(closure_rows(generator, fitted, baseline))
            normal = [r for r in closure if r["generator"] == generator and not r["coordinate"].startswith("SFl_pcbt65_")]
            nuisance = status["V_value"]
            source_amplitude = (float(json.loads((MODE_SOURCE / "ZLL_V_LOGIT_COMMON_MODE_PROVENANCE.json").read_text())["amplitudes"][generator]) / scale)
            summaries.append({
                "generator": generator, "physical_mode": "common bounded usable-SV logit; C-child yields and valid-mass shape fixed",
                "normal_wp_coordinate_count": len(normal),
                "baseline_normal_wp_SFl_pull_RMS": rms(normal, "baseline_pull"),
                "candidate_normal_wp_SFl_pull_RMS": rms(normal, "pull_fit_error_only"),
                "max_normal_wp_SFl_error_ratio": max(float(r["candidate_over_baseline_error"]) for r in normal),
                "max_abs_normal_wp_SFl_pull": max(abs(float(r["pull_fit_error_only"])) for r in normal),
                "V_fitted_value": nuisance, "V_fitted_error": status["V_error"],
                "source_mode_amplitude_expected": source_amplitude,
                "max_abs_rho_V_SFl": status["max_abs_rho_V_normal_SFl"],
                "fit_status": status["fit_status"], "covQual": status["covQual"],
                "initial_V_value": status["initial_V_value"],
                "start_value_stability": "profile converged from generator-specific opposite-side starts",
            })
        if any(int(s["fit_status"]) != 0 or int(s["covQual"]) != 3 for s in status_rows):
            raise RuntimeError(f"One or more common-V closure fits failed: {status_rows}")

        injection_rows = []
        injection_coordinate_rows = []
        injection_audit = {}
        for theta in (-1.0, -0.5, 0.5, 1.0):
            name = f"theta_{'m' if theta < 0 else 'p'}{str(abs(theta)).replace('.', 'p')}"
            overlay, data_hash = make_injection_overlay(name, theta, templates, modes, scale)
            status, fitted = cv.run_fit(
                f"injection_{name}", "MadGraph", overlay,
                fixed_heavy_flavour_sf=1.0, include_v_systematic=False,
            )
            status["initial_V_value"] = 0.0
            status_rows.append(status)
            nuisances = json.loads(status["nuisance_parameters"])
            nuisance = next(r for r in nuisances if SYSTEMATIC in r["name"])
            for row in fitted:
                match = cv.COORDINATE_PATTERN.fullmatch(row["name"])
                if not match:
                    raise RuntimeError(f"Unexpected SFl name in injected fit: {row['name']}")
                wp = match.group(1)
                inj = {
                    "injection": name, "coordinate": row["name"], "working_point": wp,
                    "injected_SFl": 1.0, "fit_value": row["value"], "fit_error": row["error"],
                    "pull_from_injected_SFl": (float(row["value"]) - 1.0) / float(row["error"]),
                    "fit_status": status["fit_status"], "covQual": status["covQual"],
                    "fixed_SFb_SFc": 1.0,
                }
                injection_coordinate_rows.append(inj)
            injection_rows.append({
                "injection": name, "theta_injected": theta,
                "normal_wp_SFl_pull_RMS": rms([r for r in injection_coordinate_rows
                    if r["injection"] == name and r["working_point"] != "65"], "pull_from_injected_SFl"),
                "V_recovered_value": nuisance["value"], "V_recovered_error": nuisance["error"],
                "V_recovery_pull": (float(nuisance["value"]) - theta) / float(nuisance["error"]),
                "fit_status": status["fit_status"], "covQual": status["covQual"],
                "max_abs_rho_V_SFl": json.loads(status["nuisance_correlations"])[nuisance["name"]],
                "data_root_sha256": data_hash,
            })
            injection_audit[name] = {"theta": theta, "overlay": str(overlay), "data_root_sha256": data_hash}
        if any(int(r["fit_status"]) != 0 or int(r["covQual"]) != 3 for r in status_rows):
            raise RuntimeError(f"One or more exact common-V fits/injections failed: {status_rows}")

        write_csv(OUTPUTS["scan"], scans)
        write_csv(OUTPUTS["closure"], closure)
        write_csv(OUTPUTS["summary"], summaries)
        write_csv(OUTPUTS["injections"], injection_rows)
        write_csv(OUTPUTS["injection_coordinates"], injection_coordinate_rows)
        write_csv(OUTPUTS["status"], status_rows)
        OUTPUTS["provenance"].write_text(json.dumps({
            "mode_definition": "pooled covariance-weighted leading common V-logit source direction; one rank-one template nuisance",
            "systematic_integrity": "Sherpa Z+jets carries the V response; every common HistoFile carries exact nominal Up/Down endpoints so aggregate samples are complete; missing histogram log lines are fatal",
            "positive_endpoint_scale": scale,
            "positive_endpoint_mean_source_amplitude": "average of the positive MadGraph and Powheg source amplitudes",
            "source_lineage_sha256": lineage["input_root_sha256"],
            "model_overlay_audit": model_audit,
            "injection_data_audit": injection_audit,
            "workspace_scan": "completed and monotonic for both high-influence WPs and both C children before exact fits",
            "start_values": {"MadGraph": 0.8, "Powheg": -0.8, "injections": 0.0},
            "exact_fits": status_rows,
            "maintained_settings_changed": False,
            "combined_shared_SFl_fit_run": False,
            "qg_universality_run": False,
        }, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    finally:
        for root_file in files.values():
            root_file.Close()
    print(f"Wrote exact common V-logit fits and injections under {CONT}")


if __name__ == "__main__":
    main()
