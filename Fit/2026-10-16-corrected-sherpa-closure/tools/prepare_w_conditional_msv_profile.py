#!/usr/bin/env python3
"""Build one isolated common-support W conditional-mSV fit candidate.

Run from Fit/ after sourcing setup.sh. The ``--study`` option selects the
corrected-Sherpa or full-Herwig comparison. The nuisance is one-sided: its
positive endpoint is the total-preserving W-B oracle on common mSV support;
bins without positive alternative support retain nominal content and are
recorded individually. Its negative endpoint is nominal. It changes only the
selected W-probe templates.
"""

from __future__ import annotations

import argparse
import math
import csv
from pathlib import Path
import re
import sys

import ROOT

FIT_DIR = Path(__file__).resolve().parents[2]
CAMPAIGN = FIT_DIR / "2026-10-16-corrected-sherpa-closure"
TOOL_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(TOOL_DIR))

import build_ttbar_wpair_diagnostics as diagnostics
import build_w_response_profile_screen as profile


SYSTEMATIC = "W_CONDITIONAL_MSV_RESPONSE_COMMON_SUPPORT"
NUISANCE = "theta_W_CONDITIONAL_MSV_RESPONSE_COMMON_SUPPORT"
STUDY = None
FIT_NAME = ""
BASE_CONFIG = Path()
OUTPUT_ROOT = Path()
OUTPUT_CONFIG = Path()
VARIATION_ROOT = Path()
UP_DIR = Path()
DOWN_DIR = Path()
UP_PATH = Path()
DOWN_PATH = Path()
SUPPORT_AUDIT_PATH = Path()


def configure_study(study_name: str) -> None:
    global STUDY, FIT_NAME, BASE_CONFIG, OUTPUT_ROOT, OUTPUT_CONFIG
    global VARIATION_ROOT, UP_DIR, DOWN_DIR, UP_PATH, DOWN_PATH, SUPPORT_AUDIT_PATH

    studies = {"sherpa": profile.STUDIES[0], "herwig": profile.STUDIES[1]}
    STUDY = studies[study_name]
    BASE_CONFIG = STUDY["config"]
    if not BASE_CONFIG.is_file():
        raise FileNotFoundError(f"Required {study_name} fit config is missing: {BASE_CONFIG}")
    job_names = re.findall(r"(?m)^Job:\s*(\S+)\s*$", BASE_CONFIG.read_text())
    require(len(job_names) == 1, f"Expected one Job name in {BASE_CONFIG}; found {len(job_names)}")
    FIT_NAME = job_names[0].removesuffix("_C2_SPLIT")
    OUTPUT_ROOT = Path(
        "/data/leet/FF/campaign_outputs/sim_cali_fit_16_10/"
        f"{STUDY['fit_id']}_wconditional_msv_common_support_exact/trex"
    )
    OUTPUT_CONFIG = OUTPUT_ROOT / "configs" / f"config_{FIT_NAME}_W_CONDITIONAL_MSV_COMMON_SUPPORT.config"
    VARIATION_ROOT = OUTPUT_ROOT / "inputs" / SYSTEMATIC
    UP_DIR = VARIATION_ROOT / "up"
    DOWN_DIR = VARIATION_ROOT / "down"
    UP_PATH = UP_DIR / f"{SYSTEMATIC}_UP.root"
    DOWN_PATH = DOWN_DIR / f"{SYSTEMATIC}_DOWN.root"
    audit_name = (
        "TTBAR_W_RESPONSE_COMMON_SUPPORT_MASK.csv"
        if study_name == "sherpa"
        else "TTBAR_W_RESPONSE_HERWIG_COMMON_SUPPORT_MASK.csv"
    )
    SUPPORT_AUDIT_PATH = CAMPAIGN / "results" / audit_name


def require(condition: bool, message: str) -> None:
    if not condition:
        raise RuntimeError(message)


def histogram(root_file, path: str):
    obj = root_file.Get(path)
    if not obj:
        raise RuntimeError(f"Missing required W-response histogram: {root_file.GetName()}:{path}")
    if not obj.InheritsFrom("TH1") or obj.GetDimension() != 1:
        raise TypeError(
            f"Expected one-dimensional W-response histogram: "
            f"{root_file.GetName()}:{path} ({obj.ClassName()})"
        )
    return obj


def axis_signature(hist) -> tuple[float, ...]:
    axis = hist.GetXaxis()
    return tuple(float(axis.GetBinLowEdge(i)) for i in range(1, hist.GetNbinsX() + 2))


def write_hist(root_file, key: str, hist) -> None:
    parts = key.split("/")
    directory = root_file
    for part in parts[:-1]:
        nested = directory.GetDirectory(part)
        if not nested:
            nested = directory.mkdir(part)
        require(bool(nested), f"Could not create ROOT directory for W-response histogram {key}")
        directory = nested
    directory.cd()
    hist.SetName(parts[-1])
    hist.Write(parts[-1], ROOT.TObject.kOverwrite)
    root_file.cd()


def set_control_plot_policy(config_text: str) -> str:
    setting = re.compile(r"(?m)^  SystControlPlots: (?:TRUE|FALSE)$")
    if len(setting.findall(config_text)) != 1:
        raise RuntimeError("Expected exactly one global SystControlPlots setting in the fit config")
    config_text = setting.sub("  SystControlPlots: FALSE", config_text)
    additions = []
    for setting_name in ("DoSystNormalizationPlots", "DrawPruningPlot"):
        if re.search(rf"(?m)^  {setting_name}:", config_text):
            config_text = re.sub(rf"(?m)^  {setting_name}:.*$", f"  {setting_name}: FALSE", config_text)
        else:
            additions.append(f"  {setting_name}: FALSE")
    if additions:
        insertion = "  SystControlPlots: FALSE\n"
        config_text = config_text.replace(insertion, insertion + "\n".join(additions) + "\n", 1)
    return config_text


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--study", choices=("sherpa", "herwig"), default="sherpa")
    args = parser.parse_args()
    configure_study(args.study)

    require(BASE_CONFIG.is_file(), f"Required {args.study} baseline config is missing: {BASE_CONFIG}")
    require(not OUTPUT_ROOT.exists(), f"Refusing to overwrite W-response candidate output root: {OUTPUT_ROOT}")
    require(not OUTPUT_CONFIG.exists(), f"Refusing to overwrite W-response candidate config: {OUTPUT_CONFIG}")
    require(not SUPPORT_AUDIT_PATH.exists(), f"Refusing to overwrite W-response support audit: {SUPPORT_AUDIT_PATH}")

    args = diagnostics._args(STUDY["settings"])
    templates = diagnostics._load_templates(BASE_CONFIG, args)
    blocks = profile.fit_yield_contract._parse_config_blocks(BASE_CONFIG.read_text())
    regions = profile.sample_path_regions(blocks)
    for item in templates.values():
        region = regions.get((item["sample"], item["path"]))
        if not region:
            raise RuntimeError(
                f"Missing exact W-probe region mapping: sample={item['sample']}, histogram={item['path']}"
            )
        item["region"] = region
    source_templates = diagnostics._source_templates(templates, args, STUDY)
    oracle = profile.w_b_oracle(source_templates)
    require(len(source_templates) == len(oracle) > 0, "W-B oracle does not cover every configured W-probe template")

    paths = [item["path"] for item in source_templates.values()]
    require(len(paths) == len(set(paths)), "The W-probe templates do not map one-to-one to ROOT histogram paths")
    samples = sorted({item["sample"] for item in source_templates.values()})
    wprobe_regions = sorted({item["region"] for item in source_templates.values()})
    require(samples and wprobe_regions, "The exact W-probe sample and region lists are empty")

    # Validate every endpoint before creating the output root or any files.
    endpoint_rows = []
    support_rows = []
    grouped_rows: dict[tuple, list[tuple]] = {}
    grouped_targets: dict[tuple, float] = {}
    for source_key, item in source_templates.items():
        key = (item["region"], item["cell"], item["pair"], item["path"])
        oracle_values, _nominal_pair_total, _common, _all = oracle[key]
        nominal_values = item["nominal"][0]
        require(len(oracle_values) == len(nominal_values), f"W-B endpoint dimension mismatch: {key}")
        if not all(math.isfinite(float(value)) for value in oracle_values + nominal_values):
            raise RuntimeError(f"Non-finite W-B endpoint: {key}")
        total_key = (item["cell"], item["pair"])
        grouped_rows.setdefault(total_key, []).append(
            (source_key, item, key, tuple(float(x) for x in oracle_values))
        )
        grouped_targets[total_key] = grouped_targets.get(total_key, 0.0) + math.fsum(item["alternative"][0])

    # Keep nominal content where the alternative endpoint has no positive MC
    # support.  Then renormalise the remaining supported bins within each
    # (ordered W-pT cell, pair-flavour) group to the exact alternative pair
    # total.  This is an explicit support restriction, not a floor or a
    # smoothed substitute; every modified bin is written to the audit table.
    group_scales = []
    support_preserved_sumw = 0.0
    for total_key, entries in grouped_rows.items():
        target = grouped_targets[total_key]
        fixed = 0.0
        supported = 0.0
        for _source_key, item, _key, raw_values in entries:
            nominal_values = item["nominal"][0]
            for nominal, varied in zip(nominal_values, raw_values):
                if varied <= 1e-12:
                    fixed += nominal if nominal > 0.0 else 0.0
                else:
                    supported += varied
        if not (math.isfinite(target) and math.isfinite(fixed) and math.isfinite(supported)):
            raise RuntimeError(f"Non-finite W-B support group: {total_key}")
        if target <= fixed or supported <= 0.0:
            raise RuntimeError(
                f"W-B common-support endpoint cannot preserve the alternative pair total: "
                f"{total_key}, target={target}, retained_nominal={fixed}, supported={supported}"
            )
        scale = (target - fixed) / supported
        if not math.isfinite(scale) or scale <= 0.0:
            raise RuntimeError(f"Invalid W-B common-support group scale: {total_key}, scale={scale}")
        group_scales.append(scale)
        for source_key, item, key, raw_values in entries:
            nominal_values = item["nominal"][0]
            adjusted_values = []
            for index, (nominal, varied) in enumerate(zip(nominal_values, raw_values)):
                if varied <= 1e-12:
                    value = nominal if nominal > 0.0 else 0.0
                    reason = (
                        "negative_signed_WB_bin" if varied < 0.0
                        else "nominal_positive_without_alt_support" if nominal > 0.0
                        else "nonpositive_WB_bin_without_nominal_support"
                    )
                    if value != varied:
                        support_rows.append({
                            "w1_pt_low": item["cell"][0][0],
                            "w1_pt_high": item["cell"][0][1],
                            "w2_pt_low": item["cell"][1][0],
                            "w2_pt_high": item["cell"][1][1],
                            "pair_flavour": item["pair"],
                            "region": item["region"],
                            "sample": item["sample"],
                            "histogram": item["path"],
                            "msv_bin_index": index,
                            "nominal_sumw": nominal,
                            "raw_WB_sumw": varied,
                            "support_preserving_sumw": value,
                            "group_rescale_factor": scale,
                            "reason": reason,
                        })
                    if nominal > 0.0:
                        support_preserved_sumw += nominal
                else:
                    value = varied * scale
                if not math.isfinite(value) or value < 0.0:
                    raise RuntimeError(f"Invalid support-preserving W-B bin: {key}, bin={index}, value={value}")
                if nominal > 0.0 and value <= 0.0:
                    raise RuntimeError(
                        f"Support-preserving W-B endpoint still has a zero nominal-positive bin: "
                        f"{key}, bin={index}, nominal={nominal}, up={value}"
                    )
                adjusted_values.append(float(value))
            endpoint_rows.append((source_key, item, tuple(adjusted_values)))

        observed = math.fsum(
            math.fsum(row[2])
            for row in endpoint_rows
            if (row[1]["cell"], row[1]["pair"]) == total_key
        )
        require(
            math.isclose(observed, target, rel_tol=1e-10, abs_tol=1e-7),
            f"Support-preserving W-B endpoint does not close to the alternative pair total: "
            f"{total_key}, {observed} vs {target}",
        )

    input_dir = Path(diagnostics.split_dir_for_args(args))
    nominal_path = input_dir / f"{STUDY['nominal_stem']}.root"
    nominal_file = ROOT.TFile.Open(str(nominal_path), "READ")
    if not nominal_file or nominal_file.IsZombie():
        raise FileNotFoundError(f"Cannot open corrected-Sherpa W-probe source: {nominal_path}")

    prepared = []
    try:
        for _source_key, item, up_values in endpoint_rows:
            hist = histogram(nominal_file, item["path"])
            values, variances = item["nominal"]
            require(hist.GetNbinsX() + 1 == len(values), f"Nominal source array dimension mismatch: {item['path']}")
            for index, (expected, error2) in enumerate(zip(values, variances)):
                actual = float(hist.GetBinContent(index))
                actual_error2 = float(hist.GetBinError(index)) ** 2
                if not math.isclose(actual, expected, rel_tol=2e-8, abs_tol=2e-7):
                    raise RuntimeError(f"Nominal SumW mismatch: {nominal_path}:{item['path']} bin={index}")
                if not math.isclose(actual_error2, error2, rel_tol=2e-7, abs_tol=2e-5):
                    raise RuntimeError(f"Nominal Sumw2 mismatch: {nominal_path}:{item['path']} bin={index}")
            up_hist = hist.Clone()
            up_hist.SetDirectory(0)
            down_hist = hist.Clone()
            down_hist.SetDirectory(0)
            for index, value in enumerate(up_values):
                up_hist.SetBinContent(index, value)
                # The response is a modelling endpoint; preserve nominal Sumw2.
                up_hist.SetBinError(index, hist.GetBinError(index))
            prepared.append((item["path"], up_hist, down_hist, axis_signature(hist)))
    finally:
        nominal_file.Close()

    OUTPUT_ROOT.mkdir(parents=True, exist_ok=False)
    UP_DIR.mkdir(parents=True, exist_ok=False)
    DOWN_DIR.mkdir(parents=True, exist_ok=False)
    for path, rows in ((UP_PATH, 1), (DOWN_PATH, 2)):
        output = ROOT.TFile.Open(str(path), "RECREATE")
        if not output or output.IsZombie():
            raise RuntimeError(f"Cannot create W-response endpoint ROOT file: {path}")
        for key, up_hist, down_hist, _axis in prepared:
            write_hist(output, key, up_hist if rows == 1 else down_hist)
        output.Write()
        output.Close()

    # Reopen and validate keys, exact axes, contents, and retained nominal Sumw2.
    for path, endpoint_index in ((UP_PATH, 1), (DOWN_PATH, 2)):
        check = ROOT.TFile.Open(str(path), "READ")
        if not check or check.IsZombie():
            raise RuntimeError(f"Cannot reopen W-response endpoint ROOT file: {path}")
        try:
            for key, up_hist, down_hist, expected_axis in prepared:
                observed = histogram(check, key)
                expected_hist = up_hist if endpoint_index == 1 else down_hist
                require(axis_signature(observed) == expected_axis, f"Endpoint axis changed: {path}:{key}")
                for index in range(expected_hist.GetNbinsX() + 2):
                    if not math.isclose(
                        float(observed.GetBinContent(index)),
                        float(expected_hist.GetBinContent(index)),
                        rel_tol=2e-8,
                        abs_tol=2e-7,
                    ):
                        raise RuntimeError(f"Endpoint SumW readback failed: {path}:{key} bin={index}")
                    if not math.isclose(
                        float(observed.GetBinError(index)) ** 2,
                        float(expected_hist.GetBinError(index)) ** 2,
                        rel_tol=2e-7,
                        abs_tol=2e-5,
                    ):
                        raise RuntimeError(f"Endpoint Sumw2 readback failed: {path}:{key} bin={index}")
        finally:
            check.Close()

    config_text = BASE_CONFIG.read_text()
    output_directive = re.compile(r"(?m)^  OutputDir:.*$")
    if len(output_directive.findall(config_text)) != 1:
        raise RuntimeError("Expected exactly one OutputDir in the corrected-Sherpa baseline config")
    config_text = output_directive.sub(f"  OutputDir: {OUTPUT_ROOT}", config_text, count=1)
    config_text = set_control_plot_policy(config_text)
    systematics_block = (
        f"\nSystematic: {SYSTEMATIC}\n"
        "  Type: HISTO\n"
        "  Samples: " + ", ".join(samples) + "\n"
        "  Regions: " + ", ".join(wprobe_regions) + "\n"
        f"  NuisanceParameter: {NUISANCE}\n"
        "  IsCorrelated: TRUE\n"
        "  Category: Modelling\n"
        f"  HistoPathUp: {UP_DIR}\n"
        f"  HistoFileUp: {UP_PATH.stem}\n"
        f"  HistoPathDown: {DOWN_DIR}\n"
        f"  HistoFileDown: {DOWN_PATH.stem}\n"
    )
    config_text = config_text.rstrip() + "\n\n" + systematics_block
    OUTPUT_CONFIG.parent.mkdir(parents=True, exist_ok=False)
    OUTPUT_CONFIG.write_text(config_text)

    fields = (
        "w1_pt_low", "w1_pt_high", "w2_pt_low", "w2_pt_high", "pair_flavour",
        "region", "sample", "histogram", "msv_bin_index", "nominal_sumw",
        "raw_WB_sumw", "support_preserving_sumw", "group_rescale_factor", "reason",
    )
    with SUPPORT_AUDIT_PATH.open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(support_rows)

    print(f"Wrote candidate config: {OUTPUT_CONFIG}")
    print(f"Wrote W-B endpoints: {UP_PATH} and {DOWN_PATH}")
    print(
        f"Common-support policy retained {len(support_rows)} unsupported/negative bins "
        f"({support_preserved_sumw:.9g} nominal SumW, "
        f"{support_preserved_sumw / math.fsum(grouped_targets.values()):.6%} of the alternative pair total); "
        f"supported-bin group rescale range={min(group_scales):.6f}..{max(group_scales):.6f}"
    )
    print(f"Wrote bin-level support audit: {SUPPORT_AUDIT_PATH}")
    print(f"Exact scope: {len(prepared)} W-probe histograms, {len(samples)} samples, {len(wprobe_regions)} regions")
    print("Normalization: alternative pair total preserved; nominal tag-state fractions and alternative conditional mSV shapes")
    print("Endpoints: theta=0 nominal, theta=+1 W-B oracle, theta=-1 nominal; Gaussian constraint from TREx HISTO nuisance")


if __name__ == "__main__":
    main()
