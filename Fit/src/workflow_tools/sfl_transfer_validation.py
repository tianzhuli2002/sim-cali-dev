"""Fixed and profiled transfer checks for CDI light-jet scale factors.

This is deliberately a small, ttbar-SL-only workflow. It uses the normal
configuration renderer. The fixed study holds common W-probe normalisations
at one; the profiled study keeps the base settings' shared floating Norm_W
inventory. In both studies the comparison variants differ only in SFl policy
and human-readable output names.
"""

from __future__ import annotations

import argparse
import copy
import csv
import fnmatch
import math
from pathlib import Path
import subprocess
import tempfile

import yaml

from config_tools import arguments_utils, config_audit, fit_paths, line_filler
from config_tools.antisf_policy import parse_antisf_expression
from config_tools.parameter_policy import sf_parameter_name
from plot_tools.readCDI import (
    _resolve_cdi_file_path,
    get_cdi_sf_err_for_light_bin,
    map_light_pt_to_cdi_range,
)


SCENARIOS = (("no_light_sf", "fix_to_constant:1.0", "No light-jet SF"),
             ("cdi_light_sf", "fix_to_cdi", "CDI light-jet SF"))
FIXED_TREX_STEPS = "hw"
PROFILED_TREX_STEPS = "hwfd"


def _atomic_write(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile("w", dir=path.parent, delete=False) as handle:
        handle.write(text)
        temporary = Path(handle.name)
    temporary.replace(path)


def validate_trex_steps(steps: str, *, profiled: bool = False) -> str:
    cleaned = "".join(str(steps).split())
    if not cleaned or (not profiled and "f" in cleaned.lower()):
        raise ValueError("SFl transfer validation is fixed-prediction only: TREx steps must not contain 'f'")
    if profiled and "f" not in cleaned.lower():
        raise ValueError("Profiled SFl comparison requires a TREx fit step 'f'")
    return cleaned


def reject_fit_steps(steps: str) -> str:
    """Retained as the narrow fixed-study validator used by existing callers."""
    return validate_trex_steps(steps, profiled=False)


def _load_base(settings: str):
    parser = arguments_utils.parser_arguments()
    args = arguments_utils.args_from_config(parser.parse_args(["--settings", settings]), parser)
    if args.fit_target != "data":
        raise ValueError(f"SFl transfer validation requires fit.target=data, got {args.fit_target!r}")
    if args.calibration_profile != "ttbar_sl":
        raise ValueError("SFl transfer validation requires fit.profile=ttbar_sl, got "
                         f"{args.calibration_profile!r}")
    return args


def _serialise(blocks) -> str:
    lines = []
    for index, (kind, block) in enumerate(blocks):
        if index:
            lines.append("")
        for key, value in block.items():
            if key == "_kind":
                continue
            if isinstance(value, bool):
                value = "TRUE" if value else "FALSE"
            elif isinstance(value, str) and value in {"True", "False"}:
                value = value.upper()
            lines.append(f"{key if key == kind else '  ' + key}: {value}")
    return "\n".join(lines) + "\n"


def _restrict_to_cl_enhanced(text: str) -> str:
    """Project a rendered ttbar model onto the existing CL mSV templates.

    Projection happens after the canonical renderer has expanded PCBT samples,
    so every retained NormFactor is checked against the actual retained sample
    set rather than a hand-maintained second model.
    """
    blocks = _blocks(text)
    regions = [block for block in blocks if block["_kind"] == "Region" and block["Region"].startswith("CL_ENHANCED_")]
    if not regions:
        raise RuntimeError("No CL_ENHANCED regions were rendered")
    retained_regions = {block["Region"] for block in regions}
    samples = []
    for block in blocks:
        if block["_kind"] != "Sample":
            continue
        names = [item.strip() for item in block.get("Regions", "").split(",") if item.strip()]
        if names and all(name in retained_regions for name in names):
            samples.append(block)
    if not samples:
        raise RuntimeError("No CL_ENHANCED samples were rendered")
    sample_names = {block["Sample"] for block in samples}
    norms = []
    for block in (item for item in blocks if item["_kind"] == "NormFactor"):
        selectors = [item.strip() for item in block.get("Samples", "").split(",") if item.strip()]
        kept = [selector for selector in selectors if any(fnmatch.fnmatch(sample, selector) for sample in sample_names)]
        if not kept:
            continue
        projected = dict(block)
        projected["Samples"] = ", ".join(kept)
        norms.append(projected)
    output = [("Job", block) for block in blocks if block["_kind"] == "Job"]
    output += [("Fit", block) for block in blocks if block["_kind"] == "Fit"]
    output += [("Region", block) for block in regions]
    output += [("Sample", block) for block in samples]
    output += [("NormFactor", block) for block in norms]
    result = _serialise(output)
    config_audit.audit_config_text(result)
    if any(item["Region"].startswith("B_ENHANCED_") for item in _blocks(result) if item["_kind"] == "Region"):
        raise RuntimeError("SFl transfer projection retained a B_ENHANCED region")
    return result


def _render(args) -> str:
    template = yaml.safe_load(Path(args.config_file).read_text())
    job = line_filler.fill_job_block(template["JobBlock"][0], args)
    fit = line_filler.fill_fit_block(template["FitBlock"][0], args)
    regions = line_filler.fill_region_block(template["RegionsBlock"], args)
    samples = line_filler.fill_sample_block(template["SamplesBlock"], args)
    args._generated_sample_blocks = samples
    norms = line_filler.fill_normfa_block_pcbt(template["NormFactorBlock"], args)
    blocks = [("Job", job), ("Fit", fit)] + [("Region", x) for x in regions] + [("Sample", x) for x in samples] + [("NormFactor", x) for x in norms]
    text = _serialise(blocks)
    config_audit.audit_config_text(text)
    return _restrict_to_cl_enhanced(text)


def _blocks(text: str):
    current = None
    result = []
    for raw in text.splitlines():
        if not raw.strip() or raw.lstrip().startswith("#"):
            continue
        key, _, value = raw.strip().partition(":")
        if key in {"Job", "Fit", "Region", "Sample", "NormFactor"}:
            current = {key: value.strip(), "_kind": key}
            result.append(current)
        elif current and _:
            current[key] = value.strip()
    return result


def _norms(text: str):
    return {item["NormFactor"]: item for item in _blocks(text) if item["_kind"] == "NormFactor"}


def _assert_norm_w_fixed(text: str) -> list[str]:
    names = []
    for name, block in _norms(text).items():
        if name.startswith("Norm_W_"):
            if block.get("Nominal") not in {"1.0", "1", "1.000000"} or block.get("Constant") != "TRUE":
                raise RuntimeError(f"Validation NormFactor {name} must be Nominal: 1.0 and Constant: TRUE")
            names.append(name)
    if not names:
        raise RuntimeError("No active Norm_W_* blocks were generated for ttbar SL validation")
    return names


def _assert_norm_w_floating(text: str) -> list[str]:
    names = []
    for name, block in _norms(text).items():
        if not name.startswith("Norm_W_"):
            continue
        if block.get("Constant", "FALSE") == "TRUE":
            raise RuntimeError(f"Profiled validation NormFactor {name} must float")
        names.append(name)
    if not names:
        raise RuntimeError("No active floating Norm_W_* blocks were generated")
    return names


def _assert_only_light_difference(no_text: str, cdi_text: str) -> None:
    no, cdi = _norms(no_text), _norms(cdi_text)
    if set(no) != set(cdi):
        raise RuntimeError("Validation variants have different NormFactor sets")
    for name in no:
        left, right = dict(no[name]), dict(cdi[name])
        for item in (left, right):
            item.pop("Nominal", None)
        if left != right:
            raise RuntimeError(f"Variants differ outside Nominal for NormFactor {name}")
        differs = no[name].get("Nominal") != cdi[name].get("Nominal")
        if differs and not name.startswith("SFl_pcbt"):
            raise RuntimeError(f"Only fundamental SFl_* values may differ; found {name}")
    if [x for x in _blocks(no_text) if x["_kind"] == "Region"] != [x for x in _blocks(cdi_text) if x["_kind"] == "Region"]:
        raise RuntimeError("Validation variants have different generated regions")
    for kind in ("Sample",):
        if [x for x in _blocks(no_text) if x["_kind"] == kind] != [x for x in _blocks(cdi_text) if x["_kind"] == kind]:
            raise RuntimeError(f"Validation variants have different generated {kind.lower()} blocks")


def _light_rows(args):
    rows = []
    for wp in args.working_points["wp"]:
        for pair in args.jet_pt.values():
            lo, hi = map(int, pair[:2])
            value = get_cdi_sf_err_for_light_bin(args, "l", str(wp), lo, hi)
            if value is None:
                raise RuntimeError(f"No CDI mapping for SFl WP={wp}, pT=[{lo},{hi})")
            sf, err = map(float, value)
            if not math.isfinite(sf) or not math.isfinite(err):
                raise RuntimeError(f"Non-finite CDI mapping for SFl WP={wp}, pT=[{lo},{hi})")
            cdi_lo, cdi_hi = map_light_pt_to_cdi_range(lo, hi, "l")
            rows.append({"parameter": sf_parameter_name(args, "l", wp, lo, hi), "wp": str(wp),
                         "analysis_pt": f"{lo}-{hi}", "cdi_pt": f"{cdi_lo}-{cdi_hi}",
                         "cdi_sf": sf, "cdi_uncertainty": err,
                         "strategy": args.cdi_fixing_strategy})
    return rows


def _check_light_and_antisf(text: str, rows, expected_unit: bool) -> None:
    norms = _norms(text)
    for row in rows:
        block = norms.get(row["parameter"])
        if not block or block.get("Constant") != "TRUE":
            raise RuntimeError(f"Missing or floating fundamental light SF {row['parameter']}")
        value = float(block["Nominal"])
        expected = 1.0 if expected_unit else row["cdi_sf"]
        # The canonical renderer serialises fixed values to six significant
        # figures, so compare against the same documented precision.
        if not math.isclose(value, expected, rel_tol=0.0, abs_tol=6e-6):
            raise RuntimeError(f"Incorrect {row['parameter']}={value}; expected {expected}")
    if any(name.startswith("SFl_pcbt100_") for name in norms):
        raise RuntimeError("Unexpected fundamental SFl_pcbt100_* parameter")
    for name, block in norms.items():
        if name.startswith("AntiSFl_") and "Expression" in block:
            parsed = parse_antisf_expression(block["Expression"])
            if expected_unit:
                # For unity tagged SFs the shared expression must evaluate to one.
                numerator = 1.0 - sum(parsed["coefficients"].values())
                if not math.isclose(numerator / parsed["denominator"], 1.0, abs_tol=2e-6):
                    raise RuntimeError(f"Unity anti-SF closure failed for {name}")


def prepare(base_settings: str, output_dir: Path, *, profiled: bool = False):
    base = _load_base(base_settings)
    if output_dir.resolve() == Path(base.fit_dir).resolve():
        raise ValueError("Validation output directory must not collide with the production fit directory")
    rows = _light_rows(base)
    rendered = {}
    for short, policy, _label in SCENARIOS:
        args = copy.deepcopy(base)
        args.fit_name = f"{base.fit_name}_{short}"
        args.config_dir = str(output_dir / "configs")
        args.fit_dir = str(output_dir / short)
        args.parameter_policies = dict(base.parameter_policies)
        args.parameter_policies["SF_l"] = policy
        if not profiled:
            args.parameter_policies["Norm_W"] = "fix_to_constant:1.0"
        rendered[short] = (_render(args), args)
    _assert_only_light_difference(rendered["no_light_sf"][0], rendered["cdi_light_sf"][0])
    for short, text in (("no_light_sf", rendered["no_light_sf"][0]), ("cdi_light_sf", rendered["cdi_light_sf"][0])):
        if profiled:
            _assert_norm_w_floating(text)
        else:
            _assert_norm_w_fixed(text)
        _check_light_and_antisf(text, rows, short == "no_light_sf")
    return base, rows, rendered


def _write_audit(path: Path, rows) -> None:
    fields = ["parameter", "wp", "analysis_pt", "cdi_pt", "cdi_sf", "cdi_uncertainty", "strategy"]
    with tempfile.NamedTemporaryFile("w", newline="", dir=path.parent, delete=False) as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader(); writer.writerows(rows)
        temporary = Path(handle.name)
    temporary.replace(path)


def _print_dry_run(base, rows, rendered, output_dir, *, profiled: bool, steps: str):
    regions = [x["Region"] for x in _blocks(rendered["no_light_sf"][0]) if x["_kind"] == "Region" and x["Region"].startswith("CL_ENHANCED_")]
    print(f"base settings: {base.settings_file}")
    print(f"target/profile: {base.fit_target}/{base.calibration_profile}")
    print(f"tagger/reco/run: {base.zll_tagger}/{base.reco_alg}/{getattr(base, 'run_period', getattr(base, 'run', '<unset>'))}")
    print("regions: " + ", ".join(regions))
    print("observable: jet_bLep_SV_mass (existing template histogram)")
    print("WPs: " + ", ".join(base.working_points["wp"]))
    print("analysis pT: " + ", ".join(row["analysis_pt"] for row in rows[:len(base.jet_pt)]))
    print("CDI file: " + _resolve_cdi_file_path(base, "l", base.working_points["wp"][0]))
    print("CDI mapping (analysis and CDI edges may differ):")
    for row in rows: print("  {parameter}: {analysis_pt} -> {cdi_pt}, {cdi_sf:.6g} +/- {cdi_uncertainty:.6g} ({strategy})".format(**row))
    for short, _policy, _label in SCENARIOS:
        print(f"{short}: config={output_dir / 'configs' / (short + '.config')}; output={output_dir / short}")
        norm_names = (
            _assert_norm_w_floating(rendered[short][0])
            if profiled
            else _assert_norm_w_fixed(rendered[short][0])
        )
        print(f"  {'floating' if profiled else 'fixed'} Norm_W: " + ", ".join(norm_names))
        print(f"  intended: {Path(__file__).resolve().parents[2] / 'trex-fit.sh'} {output_dir / 'configs' / (short + '.config')} {steps}")
    print("CDI light-jet SF central values applied; CDI SF uncertainty not propagated.")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base-settings", required=True)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument(
        "--study",
        choices=("fixed", "profiled"),
        default="fixed",
        help="Fixed rate-transfer check or profiled shared-Norm_W fit comparison.",
    )
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--dry-run", action="store_true")
    mode.add_argument("--run", action="store_true")
    parser.add_argument("--trex-steps")
    ns = parser.parse_args(argv)
    profiled = ns.study == "profiled"
    default_steps = PROFILED_TREX_STEPS if profiled else FIXED_TREX_STEPS
    steps = validate_trex_steps(ns.trex_steps or default_steps, profiled=profiled)
    output_dir = Path(ns.output_dir).resolve()
    base, rows, rendered = prepare(ns.base_settings, output_dir, profiled=profiled)
    _print_dry_run(base, rows, rendered, output_dir, profiled=profiled, steps=steps)
    if ns.dry_run:
        return 0
    for short, _policy, _label in SCENARIOS:
        config = output_dir / "configs" / f"{short}.config"
        _atomic_write(config, rendered[short][0])
    _write_audit(output_dir / "sfl_values.csv", rows)
    wrapper = Path(__file__).resolve().parents[2] / "trex-fit.sh"
    for short, _policy, _label in SCENARIOS:
        subprocess.run([str(wrapper), str(output_dir / "configs" / f"{short}.config"), steps], check=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
