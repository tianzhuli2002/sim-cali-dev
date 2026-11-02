#!/usr/bin/env python3
"""Test a two-mode Zll C-migration and SV-presence model with exact fits/injections.

The two template modes are anchored to the observed MG and Powheg endpoint
fractions.  They change only C-child migration and SV existence; valid-SV
conditional mass shapes and each parent yield remain fixed.  All products are
isolated under continuation/zll and do not change maintained settings.
"""

from __future__ import annotations

import csv
import hashlib
import json
import math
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
INPUTS = CAMPAIGN / "inputs/powheg_relineaged"
RESULTS = CONTINUATION / "results"
MODEL_OVERLAY = CONTINUATION / "inputs/cv_stage_nuisance_retry1/model"
INJECTION_OVERLAYS = CONTINUATION / "inputs/cv_stage_nuisance_retry1/injections"
FIT_OUTPUTS = CONTINUATION / "exact_fits/cv_stage_nuisance_retry1"
LOGS = CONTINUATION / "logs/cv_stage_nuisance_retry1"
PROVENANCE = RESULTS / "ZLL_JOINT_RESPONSE_PROVENANCE.json"
BASELINE_CLOSURE = CAMPAIGN / "results/ZLL_COMMON_START_CLOSURE.csv"

OUTPUTS = {
    "closure": RESULTS / "ZLL_CV_STAGE_NUISANCE_CLOSURE.csv",
    "summary": RESULTS / "ZLL_CV_STAGE_NUISANCE_SUMMARY.csv",
    "injections": RESULTS / "ZLL_CV_STAGE_NUISANCE_INJECTIONS.csv",
    "injection_coordinates": RESULTS / "ZLL_CV_STAGE_NUISANCE_INJECTION_COORDINATES.csv",
    "status": RESULTS / "ZLL_CV_STAGE_NUISANCE_FIT_STATUS.csv",
    "provenance": RESULTS / "ZLL_CV_STAGE_NUISANCE_PROVENANCE.json",
}
SF1_INJECTION_OUTPUTS = {
    "summary": RESULTS / "ZLL_CV_STAGE_NUISANCE_SF1_INJECTIONS.csv",
    "coordinates": RESULTS / "ZLL_CV_STAGE_NUISANCE_SF1_INJECTION_COORDINATES.csv",
    "status": RESULTS / "ZLL_CV_STAGE_NUISANCE_SF1_INJECTION_FIT_STATUS.csv",
    "provenance": RESULTS / "ZLL_CV_STAGE_NUISANCE_SF1_INJECTION_PROVENANCE.json",
}
RAW_ENDPOINT_OUTPUTS = {
    "closure": RESULTS / "ZLL_CV_STAGE_NUISANCE_RAW_ENDPOINT_CLOSURE.csv",
    "summary": RESULTS / "ZLL_CV_STAGE_NUISANCE_RAW_ENDPOINT_SUMMARY.csv",
    "injections": RESULTS / "ZLL_CV_STAGE_NUISANCE_RAW_ENDPOINT_INJECTIONS.csv",
    "injection_coordinates": RESULTS / "ZLL_CV_STAGE_NUISANCE_RAW_ENDPOINT_INJECTION_COORDINATES.csv",
    "status": RESULTS / "ZLL_CV_STAGE_NUISANCE_RAW_ENDPOINT_FIT_STATUS.csv",
    "provenance": RESULTS / "ZLL_CV_STAGE_NUISANCE_RAW_ENDPOINT_PROVENANCE.json",
}
C_ONLY_OUTPUTS = {
    "closure": RESULTS / "ZLL_C_MIGRATION_ONLY_ENDPOINT_CLOSURE.csv",
    "summary": RESULTS / "ZLL_C_MIGRATION_ONLY_ENDPOINT_SUMMARY.csv",
    "status": RESULTS / "ZLL_C_MIGRATION_ONLY_ENDPOINT_FIT_STATUS.csv",
    "provenance": RESULTS / "ZLL_C_MIGRATION_ONLY_ENDPOINT_PROVENANCE.json",
}

sys.path.insert(0, str(TOOLS))
import run_zll_v_oracle_exact_fits as exact  # noqa: E402

oracle = exact.oracle
MASS_ROOT_BINS = exact.MASS_ROOT_BINS
C_UP_SUFFIX = "__Zll_CV_CMigrationUp"
C_DOWN_SUFFIX = "__Zll_CV_CMigrationDown"
V_UP_SUFFIX = "__Zll_CV_SVPresenceUp"
V_DOWN_SUFFIX = "__Zll_CV_SVPresenceDown"
SYSTEMATIC_BLOCKS = f"""
Systematic: Zll_CV_CMigration
  Title: Zll CvsLight child migration
  Type: HISTO
  HistoNameSufUp: {C_UP_SUFFIX}
  HistoNameSufDown: {C_DOWN_SUFFIX}
  Samples: Zll_b_jets_pass_*,Zll_c_jets_pass_*,Zll_light_jets_pass_*
  Regions: Zll_SCORE_*,Zll_HIER3_*

Systematic: Zll_CV_SVPresence
  Title: Zll secondary-vertex existence
  Type: HISTO
  HistoNameSufUp: {V_UP_SUFFIX}
  HistoNameSufDown: {V_DOWN_SUFFIX}
  Samples: Zll_b_jets_pass_*,Zll_c_jets_pass_*,Zll_light_jets_pass_*
  Regions: Zll_SCORE_*,Zll_HIER3_*
"""
COORDINATE_PATTERN = re.compile(r"^SFl_pcbt(\d+)_(\d+)_(\d+)$")
MODEL_REGION_NAMES = tuple(
    f"Zll_SCORE_{region.interval.replace('-', '_')}_{region.child}_{low}_{high}"
    if region.kind == "normal"
    else f"Zll_HIER3_{region.child}_{low}_{high}"
    for region in oracle.REGIONS for low, high in oracle.PT_BINS
)
if len(MODEL_REGION_NAMES) != len(set(MODEL_REGION_NAMES)):
    raise RuntimeError("Candidate systematic region list contains duplicate names")
SYSTEMATIC_BLOCKS = SYSTEMATIC_BLOCKS.replace(
    "Zll_SCORE_*,Zll_HIER3_*", ",".join(MODEL_REGION_NAMES)
)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def write_csv(path: Path, rows: list[dict]) -> None:
    if path.exists():
        raise FileExistsError(f"Refusing to overwrite candidate result: {path}")
    if not rows:
        raise RuntimeError(f"Refusing to write empty candidate result: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("x", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def read_csv(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        raise FileNotFoundError(path)
    with path.open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def read_root_templates(files: dict[str, object]):
    return oracle.load_templates(files)


def source_by_generator(templates, generator: str) -> dict:
    sample = oracle.PRIMARY[generator]
    return {
        (region.key, flavour, low, high): tuple(
            array.copy() for array in templates[(sample, region.key, flavour, low, high)]
        )
        for region in oracle.REGIONS for flavour in oracle.FLAVOURS
        for low, high in oracle.PT_BINS
    }


def sherpa_templates(templates) -> dict:
    return {
        (region.key, flavour, low, high): templates[
            (oracle.PRIMARY["Sherpa"], region.key, flavour, low, high)
        ]
        for region in oracle.REGIONS for flavour in oracle.FLAVOURS
        for low, high in oracle.PT_BINS
    }


def c_child_groups() -> list[list[object]]:
    groups: dict[tuple, list] = {}
    for region in oracle.REGIONS:
        if region.kind == "normal":
            groups.setdefault(region.parent_key, []).append(region)
    low_children = [
        region for region in oracle.REGIONS
        if region.kind == "hier3" and region.child in ("RAW_LOW_C_HIGH", "RAW_LOW_C_LOW")
    ]
    if len(low_children) != 2:
        raise RuntimeError(f"Expected two HIER3 RAW_LOW CvsLight children, got {len(low_children)}")
    groups[("hier3_raw_low_cvs", "65")] = low_children
    result = list(groups.values())
    if len(result) != 6 or any(len(group) != 2 for group in result):
        raise RuntimeError(f"Unexpected CvsLight parent grouping: {[len(group) for group in result]}")
    return result


def c_migration_factors(source_by_gen: dict, sherpa: dict) -> tuple[dict, dict]:
    """Sherpa->generator child fractions, preserving each flavour/pT parent total."""
    factors = {
        (generator, key): 1.0
        for generator in exact.GENERATORS
        for key in sherpa
    }
    audits = {}
    for generator in exact.GENERATORS:
        source = source_by_gen[generator]
        maximum_closure = 0.0
        groups = 0
        for children in c_child_groups():
            for flavour in oracle.FLAVOURS:
                for low, high in oracle.PT_BINS:
                    nominal_yields = {
                        region.key: math.fsum(sherpa[(region.key, flavour, low, high)][0])
                        for region in children
                    }
                    alternative_yields = {
                        region.key: math.fsum(source[(region.key, flavour, low, high)][0])
                        for region in children
                    }
                    nominal_total = math.fsum(nominal_yields.values())
                    alternative_total = math.fsum(alternative_yields.values())
                    if (not math.isfinite(nominal_total + alternative_total)
                            or nominal_total <= 0 or alternative_total <= 0
                            or any(value < 0 for value in nominal_yields.values())
                            or any(value <= 0 for value in alternative_yields.values())):
                        raise RuntimeError(
                            f"Unsupported C migration parent {generator}/{flavour}/{low}-{high}: "
                            f"Sherpa={nominal_yields}, alternative={alternative_yields}"
                        )
                    for region in children:
                        nominal_fraction = nominal_yields[region.key] / nominal_total
                        alternative_fraction = alternative_yields[region.key] / alternative_total
                        if nominal_fraction <= 0:
                            raise RuntimeError(
                                f"Zero Sherpa child support for C variation: {generator}/"
                                f"{region.key}/{flavour}/{low}-{high}"
                            )
                        factors[(generator, (region.key, flavour, low, high))] = (
                            alternative_fraction / nominal_fraction
                        )
                    changed_total = math.fsum(
                        nominal_yields[region.key]
                        * factors[(generator, (region.key, flavour, low, high))]
                        for region in children
                    )
                    residual = abs(changed_total - nominal_total)
                    maximum_closure = max(maximum_closure, residual)
                    if not math.isclose(changed_total, nominal_total, rel_tol=1e-10, abs_tol=1e-7):
                        raise RuntimeError(
                            f"C migration does not preserve parent yield: {generator}/"
                            f"{flavour}/{low}-{high}: {changed_total} vs {nominal_total}"
                        )
                    groups += 1
        audits[generator] = {
            "parent_flavour_pt_groups": groups,
            "max_abs_parent_SumW_closure_residual": maximum_closure,
            "up_endpoint": "Powheg child fractions relative to Sherpa",
            "down_endpoint": "MadGraph child fractions relative to Sherpa",
        }
    return factors, audits


def sv_presence_factors(source_by_gen: dict, sherpa: dict) -> tuple[dict, dict]:
    """Sherpa->generator no-SV fraction, preserving child total and valid-mass shape."""
    factors = {}
    audits = {}
    for generator in exact.GENERATORS:
        source = source_by_gen[generator]
        support = {"groups": 0, "transformed": 0, "signed_or_invalid": 0,
                   "unsupported": 0, "uncovered_nominal_sumw": 0.0,
                   "nominal_sumw": 0.0, "skipped_groups": []}
        for key, (nominal_y, _nominal_v) in sherpa.items():
            alternative_y, _alternative_v = source[key]
            support["groups"] += 1
            total_nominal = math.fsum(nominal_y)
            total_alternative = math.fsum(alternative_y)
            valid_nominal = math.fsum(nominal_y[1:])
            valid_alternative = math.fsum(alternative_y[1:])
            if (np.any(nominal_y < 0) or np.any(alternative_y < 0)
                    or total_nominal <= 0 or total_alternative <= 0
                    or valid_nominal <= 0 or valid_alternative <= 0):
                support["signed_or_invalid"] += 1
                support["uncovered_nominal_sumw"] += max(total_nominal, 0.0)
                support["nominal_sumw"] += max(total_nominal, 0.0)
                support["skipped_groups"].append(str(key))
                factors[(generator, key)] = (1.0, 1.0, 1.0)
                continue
            target_no_sv = total_nominal * float(alternative_y[0]) / total_alternative
            target_valid = total_nominal * valid_alternative / total_alternative
            if (nominal_y[0] == 0 and target_no_sv > 0):
                support["unsupported"] += 1
                support["uncovered_nominal_sumw"] += total_nominal
                support["nominal_sumw"] += total_nominal
                support["skipped_groups"].append(str(key))
                factors[(generator, key)] = (1.0, 1.0, 1.0)
                continue
            no_sv_factor = target_no_sv / float(nominal_y[0]) if nominal_y[0] != 0 else 1.0
            valid_factor = target_valid / valid_nominal
            group_factors = (no_sv_factor, valid_factor, valid_factor)
            if any(not math.isfinite(value) or value < 0 for value in group_factors):
                raise RuntimeError(f"Invalid V factors for {generator}/{key}: {group_factors}")
            factors[(generator, key)] = group_factors
            support["transformed"] += 1
            support["nominal_sumw"] += total_nominal
        if support["unsupported"]:
            raise RuntimeError(f"V endpoint has unsupported states for {generator}: {support}")
        audits[generator] = support
    return factors, audits


def scale_histogram(hist, state_factors: tuple[float, float, float], uniform_factor: float = 1.0):
    result = hist.Clone()
    result.SetDirectory(0)
    if hist.GetNbinsX() == 25:
        ranges = MASS_ROOT_BINS
    elif hist.GetNbinsX() == 3:
        ranges = ((1, 1), (2, 2), (3, 3))
    else:
        raise RuntimeError(f"Unexpected histogram bin count: {hist.GetNbinsX()}")
    for state_index, (first, last) in enumerate(ranges):
        factor = uniform_factor * state_factors[state_index]
        for bin_index in range(first, last + 1):
            result.SetBinContent(bin_index, hist.GetBinContent(bin_index) * factor)
            result.SetBinError(bin_index, hist.GetBinError(bin_index) * factor)
    return result


def write_suffixed_hist(root_file, hist_path: str, suffix: str, factors=(1.0, 1.0, 1.0), uniform=1.0):
    if root_file.Get(hist_path + suffix):
        raise FileExistsError(f"Systematic histogram already exists: {hist_path + suffix}")
    nominal = exact.checked_hist(root_file, hist_path, "systematic nominal")
    directory_path, nominal_name = hist_path.rsplit("/", 1)
    directory = root_file.GetDirectory(directory_path)
    if not directory:
        raise RuntimeError(f"Missing ROOT directory for systematic template: {directory_path}")
    directory.cd()
    varied = scale_histogram(nominal, tuple(float(x) for x in factors), float(uniform))
    varied.SetName(nominal_name + suffix)
    varied.SetTitle(nominal.GetTitle())
    varied.SetDirectory(directory)
    bytes_written = varied.Write("", ROOT.TObject.kOverwrite)
    if bytes_written <= 0:
        raise OSError(f"Could not write systematic histogram: {hist_path + suffix}")
    root_file.cd()
    return varied


def add_systematic_variations(root_path: Path, generator: str | None,
                               c_factors: dict, v_factors: dict) -> dict:
    root_file = ROOT.TFile.Open(str(root_path), "UPDATE")
    if not root_file or root_file.IsZombie():
        raise OSError(f"Cannot open ROOT file for systematic variations: {root_path}")
    expected = {}
    count = 0
    try:
        for region in oracle.REGIONS:
            for flavour in oracle.FLAVOURS:
                for low, high in oracle.PT_BINS:
                    key = (region.key, flavour, low, high)
                    path = oracle.hist_path(region, flavour, low, high)
                    nominal_y, nominal_v = oracle.read_hist(root_file, path, f"{root_path.name}/{key}")
                    if generator is None:
                        c_up = c_down = 1.0
                        v_up = v_down = (1.0, 1.0, 1.0)
                    else:
                        c_up = c_factors[("Powheg", key)]
                        c_down = c_factors[("MadGraph", key)]
                        v_up = v_factors[("Powheg", key)]
                        v_down = v_factors[("MadGraph", key)]
                    for suffix, cfactor, vfactor in (
                        (C_UP_SUFFIX, c_up, (1.0, 1.0, 1.0)),
                        (C_DOWN_SUFFIX, c_down, (1.0, 1.0, 1.0)),
                        (V_UP_SUFFIX, 1.0, v_up),
                        (V_DOWN_SUFFIX, 1.0, v_down),
                    ):
                        write_suffixed_hist(root_file, path, suffix, vfactor, cfactor)
                        expected[(path, suffix)] = (
                            nominal_y * float(cfactor) * np.asarray(vfactor, dtype=float),
                            nominal_v * (float(cfactor) * np.asarray(vfactor, dtype=float)) ** 2,
                        )
                        count += 1
        root_file.Write()
    finally:
        root_file.Close()
    if count != 4 * len(oracle.REGIONS) * len(oracle.FLAVOURS) * len(oracle.PT_BINS):
        raise RuntimeError(f"Unexpected number of systematic histograms written: {count}")

    validation_file = ROOT.TFile.Open(str(root_path), "READ")
    if not validation_file or validation_file.IsZombie():
        raise OSError(f"Cannot reopen systematic ROOT file: {root_path}")
    try:
        for (path, suffix), (expected_y, expected_v) in expected.items():
            observed_y, observed_v = oracle.read_hist(
                validation_file, path + suffix, f"{root_path.name}/{path}{suffix}"
            )
            if not np.allclose(observed_y, expected_y, rtol=1e-8, atol=1e-7):
                raise RuntimeError(f"Systematic SumW differs from expected: {root_path}/{path}{suffix}")
            if not np.allclose(observed_v, expected_v, rtol=1e-8, atol=1e-7):
                raise RuntimeError(f"Systematic Sumw2 differs from expected: {root_path}/{path}{suffix}")
    finally:
        validation_file.Close()
    return {"systematic_histograms_written": count, "root_sha256": sha256(root_path)}


def make_model_overlay(c_factors: dict, v_factors: dict) -> tuple[Path, dict]:
    if MODEL_OVERLAY.exists():
        raise FileExistsError(f"Refusing to overwrite candidate model overlay: {MODEL_OVERLAY}")
    MODEL_OVERLAY.mkdir(parents=True, exist_ok=False)
    audits = {}
    samples = (oracle.PRIMARY["Sherpa"], *oracle.COMMON)
    for sample in samples:
        source = INPUTS / f"{sample}_run3.root"
        destination = MODEL_OVERLAY / source.name
        shutil.copy2(source, destination)
        audits[sample] = add_systematic_variations(
            destination,
            "Sherpa" if sample == oracle.PRIMARY["Sherpa"] else None,
            c_factors,
            v_factors,
        )
    for generator in exact.GENERATORS:
        sample = oracle.PRIMARY[generator]
        source = (INPUTS / f"{sample}_run3.root").resolve()
        (MODEL_OVERLAY / source.name).symlink_to(source)
        audits[sample] = {"symlink_target": str(source), "root_sha256": sha256(source)}
    return MODEL_OVERLAY, audits


def combined_state_factors(key, c_generator: str | None, v_generator: str | None,
                           c_factors: dict, v_factors: dict) -> tuple[float, float, float]:
    c = c_factors[(c_generator, key)] if c_generator else 1.0
    v = v_factors[(v_generator, key)] if v_generator else (1.0, 1.0, 1.0)
    return tuple(float(c) * float(value) for value in v)


def write_injection_data_root(source_sherpa: Path, destination: Path,
                              c_generator: str | None, v_generator: str | None,
                              c_factors: dict, v_factors: dict) -> dict:
    if destination.exists():
        raise FileExistsError(f"Refusing to overwrite injection data ROOT: {destination}")
    shutil.copy2(source_sherpa, destination)
    output_file = ROOT.TFile.Open(str(destination), "UPDATE")
    if not output_file or output_file.IsZombie():
        raise OSError(f"Cannot open injection data ROOT: {destination}")
    try:
        for region in oracle.REGIONS:
            for low, high in oracle.PT_BINS:
                path = exact.inclusive_hist_path(region, low, high)
                inclusive = exact.checked_hist(
                    output_file, path, "injection inclusive data", allowed_bins=(3, 25)
                )
                source_hists, ranges, scale_factors = {}, {}, {}
                for flavour in oracle.FLAVOURS:
                    key = (region.key, flavour, low, high)
                    truth_path = oracle.hist_path(region, flavour, low, high)
                    source_hists[flavour] = exact.checked_hist(
                        output_file, truth_path, "injection source flavour"
                    )
                    ranges[flavour] = exact.inclusive_source_ranges(
                        inclusive, source_hists[flavour]
                    )
                    scale_factors[flavour] = combined_state_factors(
                        key, c_generator, v_generator, c_factors, v_factors
                    )
                for data_bin in range(1, inclusive.GetNbinsX() + 1):
                    values, variances = [], []
                    for flavour in oracle.FLAVOURS:
                        first, last = ranges[flavour][data_bin - 1]
                        for bin_index in range(first, last + 1):
                            state_index = next(
                                i for i, (state_first, state_last) in enumerate(
                                    exact.mass_state_ranges(source_hists[flavour])
                                ) if state_first <= bin_index <= state_last
                            )
                            factor = scale_factors[flavour][state_index]
                            values.append(source_hists[flavour].GetBinContent(bin_index) * factor)
                            variances.append((source_hists[flavour].GetBinError(bin_index) * factor) ** 2)
                    inclusive.SetBinContent(data_bin, math.fsum(values))
                    inclusive.SetBinError(data_bin, math.sqrt(math.fsum(variances)))
                inclusive.Write("", ROOT.TObject.kOverwrite)
        output_file.Write()
    finally:
        output_file.Close()

    validation_file = ROOT.TFile.Open(str(destination), "READ")
    if not validation_file or validation_file.IsZombie():
        raise OSError(f"Cannot reopen injection data ROOT: {destination}")
    try:
        for region in oracle.REGIONS:
            for low, high in oracle.PT_BINS:
                observed_y, observed_v = oracle.read_hist(
                    validation_file, exact.inclusive_hist_path(region, low, high),
                    f"injection inclusive {destination.name}/{region.key}/{low}-{high}",
                )
                expected_y = np.zeros(3)
                expected_v = np.zeros(3)
                for flavour in oracle.FLAVOURS:
                    key = (region.key, flavour, low, high)
                    nominal_y, nominal_v = oracle.read_hist(
                        validation_file, oracle.hist_path(region, flavour, low, high),
                        f"injection source {destination.name}/{key}",
                    )
                    factors = np.asarray(combined_state_factors(
                        key, c_generator, v_generator, c_factors, v_factors
                    ))
                    expected_y += nominal_y * factors
                    expected_v += nominal_v * factors * factors
                if not np.allclose(observed_y, expected_y, rtol=1e-8, atol=1e-7):
                    raise RuntimeError(
                        f"Injection inclusive SumW mismatch: {destination}/{region.key}/{low}-{high}"
                    )
                if not np.allclose(observed_v, expected_v, rtol=1e-8, atol=1e-7):
                    raise RuntimeError(
                        f"Injection inclusive Sumw2 mismatch: {destination}/{region.key}/{low}-{high}"
                    )
    finally:
        validation_file.Close()
    return {"data_root": str(destination), "data_root_sha256": sha256(destination)}


def make_injection_overlays(c_factors: dict, v_factors: dict) -> dict[str, Path]:
    cases = {
        "C_only_plus1": ("Powheg", None),
        "V_only_plus1": (None, "Powheg"),
        "C_and_V_plus1": ("Powheg", "Powheg"),
    }
    output = {}
    for case, (c_generator, v_generator) in cases.items():
        overlay = INJECTION_OVERLAYS / case
        if overlay.exists():
            raise FileExistsError(f"Refusing to overwrite injection overlay: {overlay}")
        overlay.mkdir(parents=True, exist_ok=False)
        for root_file in MODEL_OVERLAY.glob("*.root"):
            if root_file.name == f"{oracle.PRIMARY['MadGraph']}_run3.root":
                continue
            (overlay / root_file.name).symlink_to(root_file.resolve())
        alt_name = f"{oracle.PRIMARY['MadGraph']}_run3.root"
        destination = overlay / alt_name
        source_sherpa = INPUTS / f"{oracle.PRIMARY['Sherpa']}_run3.root"
        audit = write_injection_data_root(
            source_sherpa, destination, c_generator, v_generator, c_factors, v_factors
        )
        output[case] = {"overlay": overlay, **audit,
                        "injected_C_endpoint": c_generator,
                        "injected_V_endpoint": v_generator}
    return output


def make_candidate_config(source_config: Path, config_path: Path,
                          output_dir: Path, histo_path: Path,
                          fixed_heavy_flavour_sf: float | None = None,
                          include_v_systematic: bool = True) -> str:
    digest = exact.rewrite_config(source_config, output_dir, histo_path, config_path)
    systematic_blocks = SYSTEMATIC_BLOCKS
    if not include_v_systematic:
        systematic_blocks = SYSTEMATIC_BLOCKS.split(
            "\nSystematic: Zll_CV_SVPresence", 1
        )[0].strip()
    with config_path.open("a", encoding="utf-8") as stream:
        stream.write("\n" + systematic_blocks.strip() + "\n")
    text = config_path.read_text(encoding="utf-8")
    if fixed_heavy_flavour_sf is not None:
        lines = text.splitlines()
        target_normfactor = False
        replaced_heavy_flavour_sfs = 0
        for index, line in enumerate(lines):
            if line.startswith("NormFactor: "):
                name = line.split(":", 1)[1].strip()
                target_normfactor = name.startswith(("SFb_", "SFc_"))
            elif target_normfactor and line.lstrip().startswith("Nominal:"):
                leading = line[:len(line) - len(line.lstrip())]
                lines[index] = f"{leading}Nominal: {fixed_heavy_flavour_sf:.12g}"
                replaced_heavy_flavour_sfs += 1
                target_normfactor = False
        if replaced_heavy_flavour_sfs != 40:
            raise RuntimeError(
                f"Expected to set 40 fixed b/c SFs for the Sherpa injection, "
                f"changed {replaced_heavy_flavour_sfs} in {config_path}"
            )
        text = "\n".join(lines) + "\n"
        config_path.write_text(text, encoding="utf-8")
    expected_systematics = ["Zll_CV_CMigration"]
    if include_v_systematic:
        expected_systematics.append("Zll_CV_SVPresence")
    if any(text.count(f"Systematic: {name}") != 1 for name in expected_systematics):
        raise RuntimeError(f"Candidate config has missing or duplicate response modes: {config_path}")
    unexpected_systematics = set(("Zll_CV_CMigration", "Zll_CV_SVPresence")) - set(expected_systematics)
    if any(text.count(f"Systematic: {name}") for name in unexpected_systematics):
        raise RuntimeError(f"Candidate config contains an unrequested response mode: {config_path}")
    configured_regions = {
        line.split(":", 1)[1].strip()
        for line in text.splitlines() if line.startswith("Region: ")
    }
    if configured_regions != set(MODEL_REGION_NAMES):
        raise RuntimeError(
            f"Candidate region coverage differs from the baseline model: "
            f"missing={set(MODEL_REGION_NAMES) - configured_regions}, "
            f"extra={configured_regions - set(MODEL_REGION_NAMES)}"
        )
    systematic_region_lists = [
        line.split(":", 1)[1].strip()
        for line in text.splitlines() if line.strip().startswith("Regions:")
        and ("Zll_SCORE_" in line or "Zll_HIER3_" in line)
    ][-len(expected_systematics):]
    if len(systematic_region_lists) != len(expected_systematics) or any(
            set(value.split(",")) != set(MODEL_REGION_NAMES)
            for value in systematic_region_lists):
        raise RuntimeError(f"Candidate systematics do not cover all model regions: {config_path}")
    if "Systematic:" in source_config.read_text(encoding="utf-8"):
        raise RuntimeError(f"Unexpected pre-existing Systematic block in baseline config: {source_config}")
    return sha256(config_path)


def run_fit(fit_label: str, config_generator: str, overlay: Path,
            fixed_heavy_flavour_sf: float | None = None,
            include_v_systematic: bool = True) -> tuple[dict, list[dict]]:
    fit_id = f"zll_causal_sherpa_{config_generator.lower()}_cvslall_hier3_sf65_start_1p0"
    source_config = oracle.config_path(config_generator)
    if not source_config.is_file():
        raise FileNotFoundError(source_config)
    local_trex = FIT_OUTPUTS / fit_label / "trex"
    if local_trex.exists():
        raise FileExistsError(f"Refusing to overwrite candidate fit output: {local_trex}")
    config_path = local_trex / "configs" / source_config.name
    config_sha = make_candidate_config(
        source_config, config_path, local_trex, overlay, fixed_heavy_flavour_sf,
        include_v_systematic,
    )
    job = f"SIM_CAL_GN2v01_PCBT_HyPER_{fit_id}"
    histograms = local_trex / job / "Histograms"
    roostats = local_trex / job / "RooStats"
    workspace = roostats / f"{job}_combined_{job}_model.root"
    result_path = local_trex / job / "Fits" / f"{job}.root"
    LOGS.mkdir(parents=True, exist_ok=True)
    wrapper = FIT_DIR / "trex-fit.sh"
    stages = [
        ("h", [str(wrapper), str(config_path), "h"]),
        ("pseudodata", [sys.executable, "-m", "root_tools.trex_pseudodata",
                        "--histograms-dir", str(histograms), "--config", str(config_path),
                        "--mode", "round"]),
        ("w", [str(wrapper), str(config_path), "w"]),
        ("validate", [sys.executable, "-m", "root_tools.trex_pseudodata",
                       "--validate-only", "--validate-xml", str(roostats),
                       "--xml-base-dir", str(FIT_DIR), "--workspace", str(workspace)]),
        ("f", [str(wrapper), str(config_path), "f"]),
    ]
    for stage, command in stages:
        log = LOGS / f"{fit_label}_{stage}.log"
        if log.exists():
            raise FileExistsError(f"Refusing to overwrite candidate fit log: {log}")
        with log.open("x", encoding="utf-8") as stream:
            stream.write("COMMAND: " + " ".join(command) + "\n")
            stream.flush()
            subprocess.run(command, cwd=local_trex, stdout=stream, stderr=subprocess.STDOUT, check=True)
        print(f"{fit_label}: {stage} completed", flush=True)
    if not result_path.is_file() or result_path.stat().st_size == 0:
        raise RuntimeError(f"Fit result is missing or empty: {result_path}")
    root_file = ROOT.TFile.Open(str(result_path), "READ")
    if not root_file or root_file.IsZombie():
        raise OSError(f"Cannot open fit result: {result_path}")
    try:
        results = []
        for key in root_file.GetListOfKeys():
            obj = key.ReadObj()
            if obj and obj.InheritsFrom("RooFitResult"):
                results.append(obj)
        if len(results) != 1:
            raise RuntimeError(f"Expected one RooFitResult in {result_path}, got {len(results)}")
        fit = results[0]
        parameters = []
        for index in range(fit.floatParsFinal().getSize()):
            parameter = fit.floatParsFinal().at(index)
            parameters.append({
                "name": str(parameter.GetName()),
                "value": float(parameter.getVal()),
                "error": float(parameter.getError()),
            })
        sfl = [row for row in parameters if row["name"].startswith("SFl_pcbt")]
        nuisances = [row for row in parameters if "Zll_CV_" in row["name"]]
        if len(sfl) != 20:
            raise RuntimeError(f"Expected 20 floated SFl coordinates, found {len(sfl)}")
        expected_nuisance_count = 2 if include_v_systematic else 1
        if len(nuisances) != expected_nuisance_count:
            raise RuntimeError(
                f"Expected {expected_nuisance_count} floated response parameters, "
                f"found {[r['name'] for r in nuisances]}"
            )
        correlations = {}
        for nuisance in nuisances:
            correlations[nuisance["name"]] = max(
                abs(float(fit.correlation(nuisance["name"], parameter["name"])))
                for parameter in sfl if "pcbt65_" not in parameter["name"]
            )
        if include_v_systematic:
            correlations["C_vs_V"] = float(
                fit.correlation(nuisances[0]["name"], nuisances[1]["name"])
            )
        status = {
            "fit_label": fit_label,
            "config_generator": config_generator,
            "fit_id": fit_id,
            "fit_status": int(fit.status()),
            "covQual": int(fit.covQual()),
            "edm": float(fit.edm()),
            "fit_root": str(result_path),
            "generated_config": str(config_path),
            "generated_config_sha256": config_sha,
            "input_overlay": str(overlay),
            "fit_log_prefix": str(LOGS / fit_label),
            "fixed_heavy_flavour_sf": "" if fixed_heavy_flavour_sf is None else fixed_heavy_flavour_sf,
            "include_v_systematic": include_v_systematic,
            "nuisance_parameters": json.dumps(nuisances, sort_keys=True),
            "nuisance_correlations": json.dumps(correlations, sort_keys=True),
        }
        return status, sfl
    finally:
        root_file.Close()


def rms(rows: list[dict], value_key: str) -> float:
    if not rows:
        raise RuntimeError(f"Cannot calculate RMS from empty rows: {value_key}")
    return math.sqrt(math.fsum(float(row[value_key]) ** 2 for row in rows) / len(rows))


def write_completed_provenance() -> None:
    """Validate and record completed candidate products without rerunning fits."""
    if OUTPUTS["provenance"].exists():
        raise FileExistsError(f"Refusing to overwrite candidate provenance: {OUTPUTS['provenance']}")
    required_tables = (OUTPUTS["closure"], OUTPUTS["summary"], OUTPUTS["injections"],
                       OUTPUTS["injection_coordinates"], OUTPUTS["status"])
    if any(not path.is_file() or path.stat().st_size == 0 for path in required_tables):
        raise RuntimeError("Cannot finalize provenance: one or more candidate tables are missing")

    lineage = json.loads(PROVENANCE.read_text(encoding="utf-8"))["input_root_sha256"]
    files = oracle.load_files()
    try:
        oracle.verify_partitions(files)
        templates = read_root_templates(files)
        actual_hashes = {}
        for sample in (*oracle.PRIMARY.values(), *oracle.COMMON):
            path = INPUTS / f"{sample}_run3.root"
            digest = sha256(path)
            actual_hashes[path.name] = digest
            if lineage.get(path.name) != digest:
                raise RuntimeError(f"Input ROOT lineage mismatch: {path}")
        source = {generator: source_by_generator(templates, generator)
                  for generator in exact.GENERATORS}
        sherpa = sherpa_templates(templates)
        _c_factors, c_support = c_migration_factors(source, sherpa)
        _v_factors, v_support = sv_presence_factors(source, sherpa)
    finally:
        for root_file in files.values():
            root_file.Close()

    input_audit = {}
    for sample in (*oracle.PRIMARY.values(), *oracle.COMMON):
        path = MODEL_OVERLAY / f"{sample}_run3.root"
        if not path.is_file():
            raise FileNotFoundError(f"Missing validated candidate model input: {path}")
        if sample in (oracle.PRIMARY["MadGraph"], oracle.PRIMARY["Powheg"]):
            expected = (INPUTS / path.name).resolve()
            if not path.is_symlink() or path.resolve() != expected:
                raise RuntimeError(f"Alternative-MC candidate input is not the exact source ROOT: {path}")
            input_audit[sample] = {"symlink_target": str(expected), "root_sha256": sha256(path)}
        else:
            root_file = ROOT.TFile.Open(str(path), "READ")
            if not root_file or root_file.IsZombie():
                raise OSError(f"Cannot reopen candidate model ROOT: {path}")
            try:
                for region in oracle.REGIONS:
                    for flavour in oracle.FLAVOURS:
                        for low, high in oracle.PT_BINS:
                            hist_path = oracle.hist_path(region, flavour, low, high)
                            for suffix in (C_UP_SUFFIX, C_DOWN_SUFFIX, V_UP_SUFFIX, V_DOWN_SUFFIX):
                                exact.checked_hist(root_file, hist_path + suffix,
                                                   f"completed candidate {sample}/{hist_path}{suffix}")
            finally:
                root_file.Close()
            input_audit[sample] = {
                "systematic_histograms_written": 4 * len(oracle.REGIONS)
                * len(oracle.FLAVOURS) * len(oracle.PT_BINS),
                "root_sha256": sha256(path),
            }

    injection_cases = {
        "C_only_plus1": ("Powheg", None),
        "V_only_plus1": (None, "Powheg"),
        "C_and_V_plus1": ("Powheg", "Powheg"),
    }
    injection_audit = {}
    for case, (c_generator, v_generator) in injection_cases.items():
        overlay = INJECTION_OVERLAYS / case
        data_path = overlay / f"{oracle.PRIMARY['MadGraph']}_run3.root"
        if not data_path.is_file() or data_path.is_symlink():
            raise RuntimeError(f"Missing copied injection pseudo-data ROOT: {data_path}")
        for sample in (*oracle.PRIMARY.values(), *oracle.COMMON):
            if sample == oracle.PRIMARY["MadGraph"]:
                continue
            linked = overlay / f"{sample}_run3.root"
            expected = (MODEL_OVERLAY / linked.name).resolve()
            if not linked.is_symlink() or linked.resolve() != expected:
                raise RuntimeError(f"Injection overlay lineage mismatch: {linked}")
        root_file = ROOT.TFile.Open(str(data_path), "READ")
        if not root_file or root_file.IsZombie():
            raise OSError(f"Cannot reopen injection pseudo-data ROOT: {data_path}")
        try:
            for region in oracle.REGIONS:
                for low, high in oracle.PT_BINS:
                    observed_y, observed_v = oracle.read_hist(
                        root_file, exact.inclusive_hist_path(region, low, high),
                        f"completed injection {case}/{region.key}/{low}-{high}",
                    )
                    expected_y = np.zeros(3)
                    expected_v = np.zeros(3)
                    for flavour in oracle.FLAVOURS:
                        key = (region.key, flavour, low, high)
                        nominal_y, nominal_v = sherpa[key]
                        factors = np.asarray(combined_state_factors(
                            key, c_generator, v_generator, _c_factors, _v_factors
                        ))
                        expected_y += nominal_y * factors
                        expected_v += nominal_v * factors * factors
                    if not np.allclose(observed_y, expected_y, rtol=1e-8, atol=1e-7):
                        raise RuntimeError(f"Completed injection SumW mismatch: {case}/{region.key}/{low}-{high}")
                    if not np.allclose(observed_v, expected_v, rtol=1e-8, atol=1e-7):
                        raise RuntimeError(f"Completed injection Sumw2 mismatch: {case}/{region.key}/{low}-{high}")
        finally:
            root_file.Close()
        injection_audit[case] = {
            "overlay": str(overlay),
            "data_root": str(data_path),
            "data_root_sha256": sha256(data_path),
            "injected_C_endpoint": c_generator,
            "injected_V_endpoint": v_generator,
        }

    statuses = read_csv(OUTPUTS["status"])
    if len(statuses) != 5 or any(
            int(row["fit_status"]) != 0 or int(row["covQual"]) != 3 for row in statuses):
        raise RuntimeError(f"Candidate fit status table is incomplete or invalid: {statuses}")
    payload = {
        "input_root_sha256": actual_hashes,
        "baseline_closure": str(BASELINE_CLOSURE),
        "candidate_modes": {
            "C": "CvsLight child fractions relative to Sherpa; Up endpoint is Powheg, Down endpoint is MadGraph; parent flavour/pT SumW preserved",
            "V": "P(no usable SV | flavour, pT, exclusive PCBT, CvsLight child); Up endpoint is Powheg, Down endpoint is MadGraph; child total and valid-SV conditional mass shape preserved",
        },
        "candidate_systematic_histogram_suffixes": {
            "C_up": C_UP_SUFFIX, "C_down": C_DOWN_SUFFIX,
            "V_up": V_UP_SUFFIX, "V_down": V_DOWN_SUFFIX,
        },
        "variation_support": {"C": c_support, "V": v_support},
        "input_file_audit": input_audit,
        "injection_data_audit": injection_audit,
        "fit_pipeline": ["TREx h", "round pseudo-data", "TREx w", "XML/workspace validation", "TREx f"],
        "injections": {
            "C_only_plus1": "Powheg C endpoint, nominal V, SFs=1",
            "V_only_plus1": "Powheg V endpoint, nominal C, SFs=1",
            "C_and_V_plus1": "Powheg C and V endpoints, SFs=1",
        },
        "maintained_config_or_code_changed": False,
        "combined_shared_SFl_fit_run": False,
        "exact_fit_statuses": statuses,
    }
    OUTPUTS["provenance"].parent.mkdir(parents=True, exist_ok=True)
    with OUTPUTS["provenance"].open("x", encoding="utf-8") as stream:
        json.dump(payload, stream, indent=2, sort_keys=True, default=str)
        stream.write("\n")


def run_sherpa_sf1_injections() -> None:
    """Repeat the three injections with the fixed b/c SFs matching Sherpa."""
    for output in SF1_INJECTION_OUTPUTS.values():
        if output.exists():
            raise FileExistsError(f"Refusing to overwrite SF=1 injection result: {output}")
    if not OUTPUTS["provenance"].is_file():
        raise FileNotFoundError(f"Missing validated candidate provenance: {OUTPUTS['provenance']}")
    candidate_provenance = json.loads(OUTPUTS["provenance"].read_text(encoding="utf-8"))
    injection_audit = candidate_provenance["injection_data_audit"]
    cases = {
        "C_only_plus1": ("Powheg", None),
        "V_only_plus1": (None, "Powheg"),
        "C_and_V_plus1": ("Powheg", "Powheg"),
    }
    summary_rows, coordinate_rows, status_rows = [], [], []
    for case, (c_generator, v_generator) in cases.items():
        fit_label = f"injection_sf1_{case.lower()}"
        status, fitted_coordinates = run_fit(
            fit_label, "MadGraph", INJECTION_OVERLAYS / case,
            fixed_heavy_flavour_sf=1.0,
        )
        status_rows.append(status)
        normal_rows, all_rows = [], []
        for row in fitted_coordinates:
            match = COORDINATE_PATTERN.fullmatch(row["name"])
            if not match:
                raise RuntimeError(f"Unexpected injected SFl parameter name: {row['name']}")
            wp, low, high = match.groups()
            injection_residual = row["value"] - 1.0
            output = {
                "injection_case": case,
                "coordinate": row["name"],
                "working_point": wp,
                "pt_low_GeV": low,
                "pt_high_GeV": high,
                "injected_SFl": 1.0,
                "fit_value": row["value"],
                "fit_error": row["error"],
                "pull_from_injected_SFl": injection_residual / row["error"],
                "fit_status": status["fit_status"],
                "covQual": status["covQual"],
                "fixed_SFb_SFc": 1.0,
                "nuisance_parameters": status["nuisance_parameters"],
            }
            coordinate_rows.append(output)
            all_rows.append(output)
            if wp != "65":
                normal_rows.append(output)
        params = json.loads(status["nuisance_parameters"])
        correlations = json.loads(status["nuisance_correlations"])
        c_param = next(row for row in params if "CMigration" in row["name"])
        v_param = next(row for row in params if "SVPresence" in row["name"])
        injected_c = 1.0 if c_generator else 0.0
        injected_v = 1.0 if v_generator else 0.0
        summary = {
            "injection_case": case,
            "normal_wp_coordinate_count": len(normal_rows),
            "normal_wp_injected_SFl_pull_RMS": rms(normal_rows, "pull_from_injected_SFl"),
            "all_wp_injected_SFl_pull_RMS": rms(all_rows, "pull_from_injected_SFl"),
            "fit_status": status["fit_status"],
            "covQual": status["covQual"],
            "fixed_SFb_SFc": 1.0,
            "C_injected_value": injected_c,
            "C_recovered_value": c_param["value"],
            "C_recovered_error": c_param["error"],
            "C_recovery_pull": (c_param["value"] - injected_c) / c_param["error"],
            "V_injected_value": injected_v,
            "V_recovered_value": v_param["value"],
            "V_recovered_error": v_param["error"],
            "V_recovery_pull": (v_param["value"] - injected_v) / v_param["error"],
            "C_max_abs_rho_with_normal_SFl": correlations[c_param["name"]],
            "V_max_abs_rho_with_normal_SFl": correlations[v_param["name"]],
            "C_V_nuisance_correlation": correlations["C_vs_V"],
            "data_root_sha256": injection_audit[case]["data_root_sha256"],
        }
        summary_rows.append(summary)

    write_csv(SF1_INJECTION_OUTPUTS["summary"], summary_rows)
    write_csv(SF1_INJECTION_OUTPUTS["coordinates"], coordinate_rows)
    write_csv(SF1_INJECTION_OUTPUTS["status"], status_rows)
    with SF1_INJECTION_OUTPUTS["provenance"].open("x", encoding="utf-8") as stream:
        json.dump({
            "parent_candidate_provenance": str(OUTPUTS["provenance"]),
            "candidate_provenance_sha256": sha256(OUTPUTS["provenance"]),
            "fixed_heavy_flavour_scale_factors": 1.0,
            "injection_truth": "Sherpa nominal source with requested Powheg C/V modes; all SFs injected at 1",
            "fit_modes": "SFl floats; SFb and SFc are held at 1 to match the Sherpa injection",
            "fit_statuses": status_rows,
            "combined_shared_SFl_fit_run": False,
        }, stream, indent=2, sort_keys=True, default=str)
        stream.write("\n")


def run_raw_endpoint_candidate() -> None:
    """Fit exact asymmetric generator endpoints and their three SF=1 injections."""
    for output in RAW_ENDPOINT_OUTPUTS.values():
        if output.exists():
            raise FileExistsError(f"Refusing to overwrite raw-endpoint result: {output}")
    if not OUTPUTS["provenance"].is_file():
        raise FileNotFoundError(f"Missing candidate input provenance: {OUTPUTS['provenance']}")
    parent = json.loads(OUTPUTS["provenance"].read_text(encoding="utf-8"))
    baseline = {}
    for row in read_csv(BASELINE_CLOSURE):
        generator = "MadGraph" if "madgraph" in row["fit_id"] else "Powheg" if "powheg" in row["fit_id"] else None
        if generator and "start_1p0" in row["fit_id"]:
            baseline[(generator, row["parameter"])] = row
    if len(baseline) != 40:
        raise RuntimeError(f"Expected 40 baseline generator/coordinate rows, got {len(baseline)}")

    closure_rows, summary_rows, injection_rows = [], [], []
    injection_coordinate_rows, status_rows = [], []
    for generator in exact.GENERATORS:
        fit_label = f"raw_endpoint_generator_{generator.lower()}"
        status, fitted_coordinates = run_fit(fit_label, generator, MODEL_OVERLAY)
        status_rows.append(status)
        coordinates = []
        for row in fitted_coordinates:
            match = COORDINATE_PATTERN.fullmatch(row["name"])
            if not match:
                raise RuntimeError(f"Unexpected SFl parameter name: {row['name']}")
            wp, low, high = match.groups()
            reference = baseline[(generator, row["name"])]
            truth = float(reference["direct_truth_sf"])
            truth_error = float(reference["direct_truth_error"])
            residual = row["value"] - truth
            result = {
                "generator": generator,
                "coordinate": row["name"],
                "working_point": wp,
                "pt_low_GeV": low,
                "pt_high_GeV": high,
                "fit_value": row["value"],
                "fit_error": row["error"],
                "direct_truth_sf": truth,
                "direct_truth_error": truth_error,
                "fit_minus_truth": residual,
                "pull_fit_error_only": residual / row["error"],
                "pull_fit_and_truth_stat": residual / math.hypot(row["error"], truth_error),
                "baseline_fit_value": float(reference["fit_value"]),
                "baseline_fit_error": float(reference["fit_error"]),
                "baseline_pull": float(reference["pull_fit_error_only"]),
                "candidate_over_baseline_error": row["error"] / float(reference["fit_error"]),
                "fit_status": status["fit_status"],
                "covQual": status["covQual"],
            }
            closure_rows.append(result)
            coordinates.append(result)
        normal = [row for row in coordinates if row["working_point"] != "65"]
        parameters = json.loads(status["nuisance_parameters"])
        correlations = json.loads(status["nuisance_correlations"])
        c_param = next(row for row in parameters if "CMigration" in row["name"])
        v_param = next(row for row in parameters if "SVPresence" in row["name"])
        summary_rows.append({
            "generator": generator,
            "physical_modes": "CvsLight child migration + SV existence",
            "symmetrisation": "omitted; raw Powheg/MadGraph templates retained as asymmetric endpoints",
            "all_wp_coordinate_count": len(coordinates),
            "normal_wp_coordinate_count": len(normal),
            "normal_wp_SFl_pull_RMS": rms(normal, "pull_fit_error_only"),
            "baseline_normal_wp_SFl_pull_RMS": math.sqrt(math.fsum(
                float(row["baseline_pull"]) ** 2 for row in normal
            ) / len(normal)),
            "all_wp_SFl_pull_RMS": rms(coordinates, "pull_fit_error_only"),
            "max_normal_wp_SFl_error_ratio": max(row["candidate_over_baseline_error"] for row in normal),
            "max_all_wp_SFl_error_ratio": max(row["candidate_over_baseline_error"] for row in coordinates),
            "max_abs_normal_wp_SFl_pull": max(abs(float(row["pull_fit_error_only"])) for row in normal),
            "C_nuisance_name": c_param["name"],
            "C_nuisance_value": c_param["value"],
            "C_nuisance_error": c_param["error"],
            "C_max_abs_rho_with_normal_SFl": correlations[c_param["name"]],
            "V_nuisance_name": v_param["name"],
            "V_nuisance_value": v_param["value"],
            "V_nuisance_error": v_param["error"],
            "V_max_abs_rho_with_normal_SFl": correlations[v_param["name"]],
            "C_V_nuisance_correlation": correlations["C_vs_V"],
            "fit_status": status["fit_status"],
            "covQual": status["covQual"],
            "nuisance_parameters": status["nuisance_parameters"],
            "nuisance_correlations": status["nuisance_correlations"],
        })

    cases = {
        "C_only_plus1": ("Powheg", None),
        "V_only_plus1": (None, "Powheg"),
        "C_and_V_plus1": ("Powheg", "Powheg"),
    }
    for case, (c_generator, v_generator) in cases.items():
        fit_label = f"raw_endpoint_injection_{case.lower()}"
        status, fitted_coordinates = run_fit(
            fit_label, "MadGraph", INJECTION_OVERLAYS / case,
            fixed_heavy_flavour_sf=1.0,
        )
        status_rows.append(status)
        all_rows, normal_rows = [], []
        for row in fitted_coordinates:
            match = COORDINATE_PATTERN.fullmatch(row["name"])
            if not match:
                raise RuntimeError(f"Unexpected injected SFl parameter name: {row['name']}")
            wp, low, high = match.groups()
            output = {
                "injection_case": case,
                "coordinate": row["name"],
                "working_point": wp,
                "pt_low_GeV": low,
                "pt_high_GeV": high,
                "injected_SFl": 1.0,
                "fit_value": row["value"],
                "fit_error": row["error"],
                "pull_from_injected_SFl": (row["value"] - 1.0) / row["error"],
                "fit_status": status["fit_status"],
                "covQual": status["covQual"],
                "fixed_SFb_SFc": 1.0,
                "nuisance_parameters": status["nuisance_parameters"],
            }
            injection_coordinate_rows.append(output)
            all_rows.append(output)
            if wp != "65":
                normal_rows.append(output)
        params = json.loads(status["nuisance_parameters"])
        correlations = json.loads(status["nuisance_correlations"])
        c_param = next(row for row in params if "CMigration" in row["name"])
        v_param = next(row for row in params if "SVPresence" in row["name"])
        c_injected, v_injected = float(bool(c_generator)), float(bool(v_generator))
        injection_rows.append({
            "injection_case": case,
            "normal_wp_coordinate_count": len(normal_rows),
            "normal_wp_injected_SFl_pull_RMS": rms(normal_rows, "pull_from_injected_SFl"),
            "all_wp_injected_SFl_pull_RMS": rms(all_rows, "pull_from_injected_SFl"),
            "fit_status": status["fit_status"],
            "covQual": status["covQual"],
            "fixed_SFb_SFc": 1.0,
            "C_injected_value": c_injected,
            "C_recovered_value": c_param["value"],
            "C_recovered_error": c_param["error"],
            "C_recovery_pull": (c_param["value"] - c_injected) / c_param["error"],
            "V_injected_value": v_injected,
            "V_recovered_value": v_param["value"],
            "V_recovered_error": v_param["error"],
            "V_recovery_pull": (v_param["value"] - v_injected) / v_param["error"],
            "C_max_abs_rho_with_normal_SFl": correlations[c_param["name"]],
            "V_max_abs_rho_with_normal_SFl": correlations[v_param["name"]],
            "C_V_nuisance_correlation": correlations["C_vs_V"],
            "data_root_sha256": parent["injection_data_audit"][case]["data_root_sha256"],
        })

    if len(status_rows) != 5 or any(
            int(row["fit_status"]) != 0 or int(row["covQual"]) != 3 for row in status_rows):
        raise RuntimeError(f"Raw-endpoint candidate fits are incomplete or invalid: {status_rows}")
    write_csv(RAW_ENDPOINT_OUTPUTS["closure"], closure_rows)
    write_csv(RAW_ENDPOINT_OUTPUTS["summary"], summary_rows)
    write_csv(RAW_ENDPOINT_OUTPUTS["injections"], injection_rows)
    write_csv(RAW_ENDPOINT_OUTPUTS["injection_coordinates"], injection_coordinate_rows)
    write_csv(RAW_ENDPOINT_OUTPUTS["status"], status_rows)
    with RAW_ENDPOINT_OUTPUTS["provenance"].open("x", encoding="utf-8") as stream:
        json.dump({
            "parent_candidate_provenance": str(OUTPUTS["provenance"]),
            "parent_candidate_provenance_sha256": sha256(OUTPUTS["provenance"]),
            "systematic_symmetrisation": "omitted to preserve the asymmetric raw generator endpoints",
            "endpoint_validation": "TREx h output Up/Down equals Up_orig/Down_orig for the V-only preflight cell",
            "fixed_heavy_flavour_sf_for_injections": 1.0,
            "candidate_modes": parent["candidate_modes"],
            "input_file_audit": parent["input_file_audit"],
            "injection_data_audit": parent["injection_data_audit"],
            "fit_statuses": status_rows,
            "maintained_config_or_code_changed": False,
            "combined_shared_SFl_fit_run": False,
        }, stream, indent=2, sort_keys=True, default=str)
        stream.write("\n")


def run_c_only_endpoint_closure() -> None:
    """Check whether C migration alone is portable across MG and Powheg."""
    for output in C_ONLY_OUTPUTS.values():
        if output.exists():
            raise FileExistsError(f"Refusing to overwrite C-only result: {output}")
    parent = json.loads(OUTPUTS["provenance"].read_text(encoding="utf-8"))
    baseline = {}
    for row in read_csv(BASELINE_CLOSURE):
        generator = "MadGraph" if "madgraph" in row["fit_id"] else "Powheg" if "powheg" in row["fit_id"] else None
        if generator and "start_1p0" in row["fit_id"]:
            baseline[(generator, row["parameter"])] = row
    if len(baseline) != 40:
        raise RuntimeError(f"Expected 40 baseline generator/coordinate rows, got {len(baseline)}")

    closure_rows, summary_rows, status_rows = [], [], []
    for generator in exact.GENERATORS:
        fit_label = f"c_only_raw_endpoint_generator_{generator.lower()}"
        status, fitted_coordinates = run_fit(
            fit_label, generator, MODEL_OVERLAY, include_v_systematic=False
        )
        status_rows.append(status)
        coordinates = []
        for row in fitted_coordinates:
            match = COORDINATE_PATTERN.fullmatch(row["name"])
            if not match:
                raise RuntimeError(f"Unexpected SFl parameter name: {row['name']}")
            wp, low, high = match.groups()
            reference = baseline[(generator, row["name"])]
            truth = float(reference["direct_truth_sf"])
            truth_error = float(reference["direct_truth_error"])
            residual = row["value"] - truth
            result = {
                "generator": generator,
                "coordinate": row["name"],
                "working_point": wp,
                "pt_low_GeV": low,
                "pt_high_GeV": high,
                "fit_value": row["value"],
                "fit_error": row["error"],
                "direct_truth_sf": truth,
                "direct_truth_error": truth_error,
                "fit_minus_truth": residual,
                "pull_fit_error_only": residual / row["error"],
                "pull_fit_and_truth_stat": residual / math.hypot(row["error"], truth_error),
                "baseline_fit_value": float(reference["fit_value"]),
                "baseline_fit_error": float(reference["fit_error"]),
                "baseline_pull": float(reference["pull_fit_error_only"]),
                "candidate_over_baseline_error": row["error"] / float(reference["fit_error"]),
                "fit_status": status["fit_status"],
                "covQual": status["covQual"],
            }
            closure_rows.append(result)
            coordinates.append(result)
        normal = [row for row in coordinates if row["working_point"] != "65"]
        params = json.loads(status["nuisance_parameters"])
        correlations = json.loads(status["nuisance_correlations"])
        c_param = next(row for row in params if "CMigration" in row["name"])
        summary_rows.append({
            "generator": generator,
            "physical_mode": "CvsLight child migration only",
            "symmetrisation": "omitted; raw Powheg/MadGraph templates retained as asymmetric endpoints",
            "normal_wp_coordinate_count": len(normal),
            "normal_wp_SFl_pull_RMS": rms(normal, "pull_fit_error_only"),
            "baseline_normal_wp_SFl_pull_RMS": math.sqrt(math.fsum(
                float(row["baseline_pull"]) ** 2 for row in normal
            ) / len(normal)),
            "all_wp_SFl_pull_RMS": rms(coordinates, "pull_fit_error_only"),
            "max_normal_wp_SFl_error_ratio": max(row["candidate_over_baseline_error"] for row in normal),
            "max_all_wp_SFl_error_ratio": max(row["candidate_over_baseline_error"] for row in coordinates),
            "max_abs_normal_wp_SFl_pull": max(abs(float(row["pull_fit_error_only"])) for row in normal),
            "C_nuisance_name": c_param["name"],
            "C_nuisance_value": c_param["value"],
            "C_nuisance_error": c_param["error"],
            "C_max_abs_rho_with_normal_SFl": correlations[c_param["name"]],
            "fit_status": status["fit_status"],
            "covQual": status["covQual"],
            "nuisance_parameters": status["nuisance_parameters"],
            "nuisance_correlations": status["nuisance_correlations"],
        })
    if len(status_rows) != 2 or any(
            int(row["fit_status"]) != 0 or int(row["covQual"]) != 3 for row in status_rows):
        raise RuntimeError(f"C-only endpoint fits are incomplete or invalid: {status_rows}")
    write_csv(C_ONLY_OUTPUTS["closure"], closure_rows)
    write_csv(C_ONLY_OUTPUTS["summary"], summary_rows)
    write_csv(C_ONLY_OUTPUTS["status"], status_rows)
    with C_ONLY_OUTPUTS["provenance"].open("x", encoding="utf-8") as stream:
        json.dump({
            "parent_candidate_provenance": str(OUTPUTS["provenance"]),
            "parent_candidate_provenance_sha256": sha256(OUTPUTS["provenance"]),
            "candidate_modes": "CvsLight child migration only; V systematics omitted from the fit config",
            "input_file_audit": parent["input_file_audit"],
            "fit_statuses": status_rows,
            "combined_shared_SFl_fit_run": False,
        }, stream, indent=2, sort_keys=True, default=str)
        stream.write("\n")


def main() -> None:
    if sys.argv[1:] == ["--finalize-provenance"]:
        write_completed_provenance()
        return
    if sys.argv[1:] == ["--run-sherpa-sf1-injections"]:
        run_sherpa_sf1_injections()
        return
    if sys.argv[1:] == ["--run-raw-endpoint-candidate"]:
        run_raw_endpoint_candidate()
        return
    if sys.argv[1:] == ["--run-c-only-endpoint-closure"]:
        run_c_only_endpoint_closure()
        return
    for output in OUTPUTS.values():
        if output.exists():
            raise FileExistsError(f"Refusing to overwrite candidate result: {output}")
    for path in (MODEL_OVERLAY, INJECTION_OVERLAYS, FIT_OUTPUTS, LOGS):
        if path.exists():
            raise FileExistsError(f"Refusing to overwrite candidate output directory: {path}")

    lineage = json.loads(PROVENANCE.read_text(encoding="utf-8"))["input_root_sha256"]
    files = oracle.load_files()
    try:
        oracle.verify_partitions(files)
        templates = read_root_templates(files)
        actual_hashes = {}
        for sample in (*oracle.PRIMARY.values(), *oracle.COMMON):
            path = INPUTS / f"{sample}_run3.root"
            digest = sha256(path)
            actual_hashes[path.name] = digest
            if lineage.get(path.name) != digest:
                raise RuntimeError(f"Input ROOT lineage mismatch: {path}")

        source = {generator: source_by_generator(templates, generator)
                  for generator in exact.GENERATORS}
        sherpa = sherpa_templates(templates)
        c_factors, c_support = c_migration_factors(source, sherpa)
        v_factors, v_support = sv_presence_factors(source, sherpa)
        model_overlay, input_audit = make_model_overlay(c_factors, v_factors)
        injection_audit = make_injection_overlays(c_factors, v_factors)

        baseline = {}
        for row in read_csv(BASELINE_CLOSURE):
            generator = "MadGraph" if "madgraph" in row["fit_id"] else "Powheg" if "powheg" in row["fit_id"] else None
            if generator and "start_1p0" in row["fit_id"]:
                baseline[(generator, row["parameter"])] = row
        if len(baseline) != 40:
            raise RuntimeError(f"Expected 40 baseline generator/coordinate rows, got {len(baseline)}")

        closure_rows, summary_rows, status_rows = [], [], []
        injection_rows, injection_coordinate_rows = [], []
        fit_inputs = [("MadGraph", "MadGraph", model_overlay),
                      ("Powheg", "Powheg", model_overlay)]
        for fit_label, generator, overlay in fit_inputs:
            status, fitted_coordinates = run_fit(f"generator_{generator.lower()}", generator, overlay)
            status_rows.append(status)
            coordinate_rows = []
            for row in fitted_coordinates:
                match = COORDINATE_PATTERN.fullmatch(row["name"])
                if not match:
                    raise RuntimeError(f"Unexpected SFl parameter name: {row['name']}")
                wp, low, high = match.groups()
                reference = baseline[(generator, row["name"])]
                direct_truth = float(reference["direct_truth_sf"])
                direct_truth_error = float(reference["direct_truth_error"])
                residual = row["value"] - direct_truth
                exact_row = {
                    "generator": generator,
                    "coordinate": row["name"],
                    "working_point": wp,
                    "pt_low_GeV": low,
                    "pt_high_GeV": high,
                    "fit_value": row["value"],
                    "fit_error": row["error"],
                    "direct_truth_sf": direct_truth,
                    "direct_truth_error": direct_truth_error,
                    "fit_minus_truth": residual,
                    "pull_fit_error_only": residual / row["error"],
                    "pull_fit_and_truth_stat": residual / math.hypot(row["error"], direct_truth_error),
                    "baseline_fit_value": float(reference["fit_value"]),
                    "baseline_fit_error": float(reference["fit_error"]),
                    "baseline_pull": float(reference["pull_fit_error_only"]),
                    "candidate_over_baseline_error": row["error"] / float(reference["fit_error"]),
                    "fit_status": status["fit_status"],
                    "covQual": status["covQual"],
                }
                closure_rows.append(exact_row)
                coordinate_rows.append(exact_row)
            normal = [row for row in coordinate_rows if row["working_point"] != "65"]
            all_errors = [row["candidate_over_baseline_error"] for row in coordinate_rows]
            normal_errors = [row["candidate_over_baseline_error"] for row in normal]
            params = json.loads(status["nuisance_parameters"])
            correlations = json.loads(status["nuisance_correlations"])
            c_param = next(row for row in params if "CMigration" in row["name"])
            v_param = next(row for row in params if "SVPresence" in row["name"])
            summary_rows.append({
                "generator": generator,
                "physical_modes": "CvsLight child migration + SV existence",
                "all_wp_coordinate_count": len(coordinate_rows),
                "normal_wp_coordinate_count": len(normal),
                "normal_wp_SFl_pull_RMS": rms(normal, "pull_fit_error_only"),
                "baseline_normal_wp_SFl_pull_RMS": math.sqrt(math.fsum(
                    float(row["baseline_pull"]) ** 2 for row in normal
                ) / len(normal)),
                "all_wp_SFl_pull_RMS": rms(coordinate_rows, "pull_fit_error_only"),
                "max_normal_wp_SFl_error_ratio": max(normal_errors),
                "max_all_wp_SFl_error_ratio": max(all_errors),
                "max_abs_normal_wp_SFl_pull": max(abs(float(row["pull_fit_error_only"])) for row in normal),
                "C_nuisance_name": c_param["name"],
                "C_nuisance_value": c_param["value"],
                "C_nuisance_error": c_param["error"],
                "C_max_abs_rho_with_normal_SFl": correlations[c_param["name"]],
                "V_nuisance_name": v_param["name"],
                "V_nuisance_value": v_param["value"],
                "V_nuisance_error": v_param["error"],
                "V_max_abs_rho_with_normal_SFl": correlations[v_param["name"]],
                "C_V_nuisance_correlation": correlations["C_vs_V"],
                "fit_status": status["fit_status"],
                "covQual": status["covQual"],
                "nuisance_parameters": status["nuisance_parameters"],
                "nuisance_correlations": status["nuisance_correlations"],
            })

        for case, overlay in ((name, details["overlay"]) for name, details in injection_audit.items()):
            status, fitted_coordinates = run_fit(f"injection_{case.lower()}", "MadGraph", overlay)
            status_rows.append(status)
            normal_rows, all_rows = [], []
            for row in fitted_coordinates:
                match = COORDINATE_PATTERN.fullmatch(row["name"])
                if not match:
                    raise RuntimeError(f"Unexpected injected SFl parameter name: {row['name']}")
                wp, low, high = match.groups()
                residual = row["value"] - 1.0
                output = {
                    "injection_case": case,
                    "coordinate": row["name"],
                    "working_point": wp,
                    "pt_low_GeV": low,
                    "pt_high_GeV": high,
                    "injected_SFl": 1.0,
                    "fit_value": row["value"],
                    "fit_error": row["error"],
                    "pull_from_injected_SFl": residual / row["error"],
                    "fit_status": status["fit_status"],
                    "covQual": status["covQual"],
                    "nuisance_parameters": status["nuisance_parameters"],
                }
                injection_coordinate_rows.append(output)
                all_rows.append(output)
                if wp != "65":
                    normal_rows.append(output)
            injection_summary = {
                "injection_case": case,
                "normal_wp_coordinate_count": len(normal_rows),
                "normal_wp_injected_SFl_pull_RMS": rms(normal_rows, "pull_from_injected_SFl"),
                "all_wp_injected_SFl_pull_RMS": rms(all_rows, "pull_from_injected_SFl"),
                "fit_status": status["fit_status"],
                "covQual": status["covQual"],
                "nuisance_parameters": status["nuisance_parameters"],
                "nuisance_correlations": status["nuisance_correlations"],
                "injected_C_endpoint": injection_audit[case]["injected_C_endpoint"],
                "injected_V_endpoint": injection_audit[case]["injected_V_endpoint"],
            }
            recovered = json.loads(status["nuisance_parameters"])
            recovered_c = next(row for row in recovered if "CMigration" in row["name"])
            recovered_v = next(row for row in recovered if "SVPresence" in row["name"])
            injected_c = 1.0 if injection_audit[case]["injected_C_endpoint"] else 0.0
            injected_v = 1.0 if injection_audit[case]["injected_V_endpoint"] else 0.0
            for label, fit_parameter, injected_value in (
                ("C", recovered_c, injected_c), ("V", recovered_v, injected_v)
            ):
                injection_summary[f"{label}_injected_value"] = injected_value
                injection_summary[f"{label}_recovered_value"] = fit_parameter["value"]
                injection_summary[f"{label}_recovered_error"] = fit_parameter["error"]
                injection_summary[f"{label}_recovery_pull"] = (
                    fit_parameter["value"] - injected_value
                ) / fit_parameter["error"]
            injection_rows.append(injection_summary)

        write_csv(OUTPUTS["closure"], closure_rows)
        write_csv(OUTPUTS["summary"], summary_rows)
        write_csv(OUTPUTS["injections"], injection_rows)
        write_csv(OUTPUTS["injection_coordinates"], injection_coordinate_rows)
        write_csv(OUTPUTS["status"], status_rows)
        OUTPUTS["provenance"].write_text(json.dumps({
            "input_root_sha256": actual_hashes,
            "baseline_closure": str(BASELINE_CLOSURE),
            "candidate_modes": {
                "C": "CvsLight child fractions relative to Sherpa; Up endpoint is Powheg, Down endpoint is MadGraph; parent flavour/pT SumW preserved",
                "V": "P(no usable SV | flavour, pT, exclusive PCBT, CvsLight child); Up endpoint is Powheg, Down endpoint is MadGraph; child total and valid-SV conditional mass shape preserved",
            },
            "candidate_systematic_histogram_suffixes": {
                "C_up": C_UP_SUFFIX, "C_down": C_DOWN_SUFFIX,
                "V_up": V_UP_SUFFIX, "V_down": V_DOWN_SUFFIX,
            },
            "variation_support": {"C": c_support, "V": v_support},
            "input_file_audit": input_audit,
            "injection_data_audit": injection_audit,
            "fit_pipeline": ["TREx h", "round pseudo-data", "TREx w", "XML/workspace validation", "TREx f"],
            "injections": {
                "C_only_plus1": "Powheg C endpoint, nominal V, SFs=1",
                "V_only_plus1": "Powheg V endpoint, nominal C, SFs=1",
                "C_and_V_plus1": "Powheg C and V endpoints, SFs=1",
            },
            "maintained_config_or_code_changed": False,
            "combined_shared_SFl_fit_run": False,
        }, indent=2, sort_keys=True, default=str) + "\n", encoding="utf-8")
    finally:
        for root_file in files.values():
            root_file.Close()


if __name__ == "__main__":
    main()
