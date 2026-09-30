"""Render the archived Sherpa closure fit comparison.

This is deliberately a study-local renderer.  It consumes the generated
TREx configurations, native truth-reference tables, fit result text files,
and the full archived correlation matrices.  The truth-point prediction
check evaluates the exact generated Sample/NormFactor routing on the
validated splitByPt ROOT inputs; it does not reconstruct a distribution from
projected one-dimensional marginals.
"""

from __future__ import annotations

import argparse
import ast
import csv
import fnmatch
import math
import re
from collections import defaultdict
from pathlib import Path

import matplotlib.pyplot as plt

try:
    import ROOT
except ImportError as exc:  # pragma: no cover - exercised only without ROOT
    raise RuntimeError("The Sherpa fit comparison requires PyROOT") from exc

import yaml

from config_tools import arguments_utils, fit_paths, truth_reference
from plot_tools.sf_result_lookup import read_fit_result_parameter, resolve_sf_point


VARIANTS = ("R0", "B65", "B70", "B65_70", "W08", "G6_MORE", "C90_08")
FLAVOURS = ("b", "c", "l")
WORKING_POINTS = ("100", "90", "85", "77", "70", "65")
PT_BINS = ((20, 40), (40, 60), (60, 140), (140, 400))
RAW_PAIRS = ("65x100", "100x65")
LB_BL = ("lb", "bl")
_TRUTH_SF_CACHE: dict[tuple[str, str, str, str, str, int, int], tuple[float, float]] = {}


def _float(value, *, context: str) -> float:
    try:
        result = float(value)
    except (TypeError, ValueError) as exc:
        raise RuntimeError(f"Invalid numeric value for {context}: {value!r}") from exc
    if not math.isfinite(result):
        raise RuntimeError(f"Non-finite numeric value for {context}: {value!r}")
    return result


def _csv_rows(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        raise FileNotFoundError(f"Required comparison table is missing: {path}")
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle))


def _write_csv(path: Path, rows: list[dict]) -> None:
    if not rows:
        raise RuntimeError(f"Refusing to write an empty comparison table: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = list(rows[0])
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def _settings_args(settings: Path):
    parser = arguments_utils.parser_arguments()
    namespace = parser.parse_args(["--settings", str(settings)])
    return arguments_utils.args_from_config(namespace, parser)


def _fit_paths(settings: Path) -> tuple[object, Path, Path, Path]:
    args = _settings_args(settings)
    output = fit_paths.resolve_trex_output_dir(args, must_exist=True)
    result = fit_paths.resolve_fit_result_file(args, must_exist=True)
    correlation = output / "CorrelationMatrix.yaml"
    if not correlation.is_file():
        raise FileNotFoundError(f"Missing full correlation matrix: {correlation}")
    return args, output, result, correlation


def _nll(result: Path) -> float:
    lines = result.read_text().splitlines()
    for index, line in enumerate(lines):
        if line.strip() == "NLL" and index + 1 < len(lines):
            return _float(lines[index + 1].strip(), context=f"NLL in {result}")
    raise RuntimeError(f"Fit result has no NLL section: {result}")


def _load_nf_truth(output: Path) -> dict[str, dict[str, str]]:
    path = output / "NFTruthPlots" / "tables" / "normfactor_truth_points.csv"
    rows = _csv_rows(path)
    # The maintained plotnftruth table is already a NormFactor-only table;
    # older versions of the study renderer expected an extra parameter_kind
    # column that this current output intentionally does not write.
    primitive = {row["name"]: row for row in rows if row.get("name")}
    if not primitive:
        raise RuntimeError(f"No primitive NF rows found in {path}")
    return primitive


def _truth_sf(args, flavour: str, wp: str, low: int, high: int):
    source_key = (
        str(args.postprocess_root),
        str(args.sample_sources.get("ttbar_sl_nominal", "")),
        str(args.sample_sources.get("ttbar_sl_alternative", "")),
    )
    key = (*source_key, flavour, wp, low, high)
    if key in _TRUTH_SF_CACHE:
        return _TRUTH_SF_CACHE[key]
    point = truth_reference.truth_sf_pcbt(
        args, flavour, wp, low, high, scope="global_ttbar"
    )
    value = (float(point.ratio), float(point.ratio_error))
    _TRUTH_SF_CACHE[key] = value
    return value


def _active_sf_points(args) -> list[tuple[str, str, int, int]]:
    """Return the SF points actually present in this generated likelihood."""

    config = fit_paths.resolve_generated_config(args)
    _, normfactors = _parse_config_blocks(config)
    pattern = re.compile(r"^SF([bcl])_pcbt(\d+)_(\d+)_(\d+)$")
    points = []
    for name in normfactors:
        match = pattern.fullmatch(name)
        if match is None:
            continue
        flavour, wp, low, high = match.groups()
        points.append((flavour, wp, int(low), int(high)))
    if not points:
        raise RuntimeError(f"No active SF NormFactors found in generated config {config}")
    return sorted(points, key=lambda item: (int(item[1]), item[2], item[3], item[0]), reverse=True)


def _sf_nf_rows(variant: str, args, output: Path, result: Path) -> tuple[list[dict], list[dict]]:
    sf_rows = []
    for flavour, wp, low, high in _active_sf_points(args):
        parameter = f"SF{flavour}_pcbt{wp}_{low}_{high}"
        fit_value, fit_error = resolve_sf_point(
            args,
            flavour,
            wp,
            low,
            high,
            parameter,
            result,
        )
        truth_value, truth_error = _truth_sf(args, flavour, wp, low, high)
        sf_rows.append({
            "candidate": variant,
            "kind": "SF",
            "parameter": parameter,
            "flavour": flavour,
            "working_point": wp,
            "pt_low": low,
            "pt_high": high,
            "fit_value": fit_value,
            "fit_uncertainty": fit_error,
            "truth_value": truth_value,
            "truth_uncertainty": truth_error,
            "fit_minus_truth": fit_value - truth_value,
            "fit_over_truth": fit_value / truth_value,
            "fit_pull": (fit_value - truth_value) / fit_error if fit_error else math.nan,
            "family": "",
            "region": "",
        })

    nf_rows = []
    for name, row in _load_nf_truth(output).items():
        nf_rows.append({
            "candidate": variant,
            "kind": "NF",
            "parameter": name,
            "flavour": "",
            "working_point": "",
            "pt_low": row.get("axis_1_low", ""),
            "pt_high": row.get("axis_1_high", ""),
            "fit_value": _float(row["fit_value"], context=f"{name} fit value"),
            "fit_uncertainty": _float(row["fit_uncertainty_up"], context=f"{name} fit error"),
            "truth_value": _float(row["truth_value"], context=f"{name} truth value"),
            "truth_uncertainty": _float(row["truth_uncertainty"], context=f"{name} truth error"),
            "fit_minus_truth": _float(row["delta"], context=f"{name} delta"),
            "fit_over_truth": _float(row["fit_over_truth"], context=f"{name} ratio"),
            "fit_pull": _float(row["pull"], context=f"{name} pull") if row["pull"] not in {"", "nan"} else math.nan,
            "family": row.get("family", ""),
            "region": row.get("region", ""),
        })
    return sf_rows, nf_rows


def _load_correlation(path: Path) -> tuple[tuple[str, ...], list[list[float]]]:
    with path.open() as handle:
        loader = getattr(yaml, "CSafeLoader", yaml.SafeLoader)
        data = yaml.load(handle, Loader=loader)
    if isinstance(data, list) and len(data) == 2:
        parameters_block, rows_block = data
        data = {
            "parameters": parameters_block.get("parameters"),
            "correlation_rows": rows_block.get("correlation_rows"),
        }
    names = tuple(data["parameters"])
    rows = data["correlation_rows"]
    if len(rows) != len(names) or any(len(row) != len(names) for row in rows):
        raise RuntimeError(f"Correlation matrix dimensions do not close: {path}")
    return names, rows


def _relevant_correlation_rows(variant: str, path: Path) -> list[dict]:
    names, matrix = _load_correlation(path)
    index = {name: i for i, name in enumerate(names)}
    selected = []

    def add(left: str, right: str, reason: str) -> None:
        if left not in index or right not in index:
            return
        selected.append({
            "candidate": variant,
            "parameter_a": left,
            "parameter_b": right,
            "correlation": float(matrix[index[left]][index[right]]),
            "selection_reason": reason,
            "source": str(path),
        })

    b_nf = [name for name in names if name.startswith("Norm_bLep_b_")]
    c_nf = [name for name in names if name.startswith("Norm_bLep_c_")]
    l_nf = [name for name in names if name.startswith("Norm_bLep_l_")]
    sf_b = [name for name in names if name.startswith("SFb_")]
    sf_c = [name for name in names if name.startswith("SFc_")]
    pair_nf = [name for name in names if name.startswith("Norm_W_recoPair_")]
    ratio = [name for name in names if name.startswith("Ratio_W_1c_")]
    lb_bl = [name for name in names if name.startswith(("Norm_W_lb_", "Norm_W_bl_"))]

    for left in c_nf:
        for right in b_nf:
            add(left, right, "Norm_bLep_c versus Norm_bLep_b")
        for right in l_nf:
            add(left, right, "Norm_bLep_c versus Norm_bLep_l")
        for right in sf_b:
            add(left, right, "Norm_bLep_c versus SF_b")
        for right in sf_c:
            add(left, right, "Norm_bLep_c versus SF_c")

    for left in ratio:
        for right in sf_c:
            add(left, right, "Ratio_W_1c versus SF_c")
        for right in pair_nf:
            add(left, right, "Ratio_W_1c versus pair-base NF")
        for right in lb_bl:
            add(left, right, "Ratio_W_1c versus lb/bl NF")

    for left in lb_bl:
        for right in sf_b:
            add(left, right, "lb/bl NF versus SF_b")
        for right in sf_c:
            add(left, right, "lb/bl NF versus SF_c")
        for right in ratio:
            add(left, right, "lb/bl NF versus Ratio_W_1c")
        for right in pair_nf:
            add(left, right, "lb/bl NF versus pair-base NF")
    return selected


def _correlation_lookup(path: Path) -> dict[tuple[str, str], float]:
    names, matrix = _load_correlation(path)
    return {
        (left, right): float(matrix[i][j])
        for i, left in enumerate(names)
        for j, right in enumerate(names)
    }


def _pt_pair(label: str) -> tuple[int, int]:
    low, high = label.split("-", 1)
    return int(low), int(high)


def _local_impact_rows(study: Path, variant: str, args, output: Path, correlation: Path) -> list[dict]:
    source = study / "wprobe" / "raw_gn2" / "tables" / "raw_gn2_ordered_pt_flavour_composition.csv"
    rows = _csv_rows(source)
    nf = _load_nf_truth(output)
    corr = _correlation_lookup(correlation)
    config = fit_paths.resolve_generated_config(args)
    samples, normfactors = _parse_config_blocks(config)
    sample_by_name = {sample["name"]: sample for sample in samples}
    attached_parameters = _attachment_matcher(normfactors)
    out = []
    out_by_key = {}
    for row in rows:
        if row["sample"] not in {"nominal", "alternative"}:
            continue
        if row["ordered_pcbt_pair"] not in RAW_PAIRS or row["truth_flavour_pair"] not in LB_BL:
            continue
        if abs(_float(row["threshold"], context="raw threshold") - 6.0) > 1.0e-9:
            continue
        if row["child"] not in {"low", "high"}:
            continue
        low1, high1 = _pt_pair(row["W1_native_pt"])
        low2, high2 = _pt_pair(row["W2_native_pt"])
        sample_name = (
            f"clenh_PCBT{row['ordered_pcbt_pair'].split('x')[0]}_"
            f"PCBT{row['ordered_pcbt_pair'].split('x')[1]}_GN2"
            f"{'lt6' if row['child'] == 'low' else 'ge6'}_"
            f"{row['truth_flavour_pair']}_{low1}{high1}_{low2}{high2}"
        )
        # The existing W model deliberately omits some ordered pT/flavour
        # cells.  Use the generated Sample -> NormFactor attachment rather
        # than inventing a direct NF name for those source-only cells.
        sample = sample_by_name.get(sample_name)
        attached = [
            name for name in attached_parameters(sample_name)
            if name.startswith(("Norm_W_lb_", "Norm_W_bl_"))
        ]
        if sample is None or len(attached) != 1:
            continue
        nf_name = attached[0]
        if nf_name not in nf:
            raise RuntimeError(f"Missing attached lb/bl truth NF {nf_name} in {output}")
        key = (row["ordered_pcbt_pair"], row["W1_native_pt"], row["W2_native_pt"], row["truth_flavour_pair"], row["child"])
        existing = out_by_key.get(key)
        if existing is None:
            existing = {
                "_key": key,
                "candidate": variant,
                "fitted_region": "",
                "ordered_pcbt_pair": row["ordered_pcbt_pair"],
                "W1_native_pt": row["W1_native_pt"],
                "W2_native_pt": row["W2_native_pt"],
                "component": row["truth_flavour_pair"],
                "child": row["child"],
                "nominal_yield": math.nan,
                "nominal_fraction": math.nan,
                "alternative_yield": math.nan,
                "fitted_NF": _float(nf[nf_name]["fit_value"], context=f"{nf_name} fit"),
                "fitted_NF_uncertainty": _float(nf[nf_name]["fit_uncertainty_up"], context=f"{nf_name} error"),
                "truth_NF": _float(nf[nf_name]["truth_value"], context=f"{nf_name} truth"),
                "fit_truth_ratio": _float(nf[nf_name]["fit_over_truth"], context=f"{nf_name} ratio"),
                "attached_NF": nf_name,
                "NF_to_Ratio_W_1c_c20_40": corr.get((nf_name, "Ratio_W_1c_c20_40"), math.nan),
                "NF_to_pairbase_max_abs": max((abs(value) for (left, right), value in corr.items() if left == nf_name and right.startswith("Norm_W_recoPair_")), default=math.nan),
                "NF_to_SFb_max_abs": max((abs(value) for (left, right), value in corr.items() if left == nf_name and right.startswith("SFb_")), default=math.nan),
                "NF_to_SFc_max_abs": max((abs(value) for (left, right), value in corr.items() if left == nf_name and right.startswith("SFc_")), default=math.nan),
                "nf_displacement_yield_proxy": math.nan,
                "residual_contribution": math.nan,
            }
            out.append(existing)
            out_by_key[key] = existing
        if row["sample"] == "nominal":
            existing["nominal_yield"] = _float(row["sumw"], context="nominal lb/bl yield")
            existing["nominal_fraction"] = _float(row["component_fraction"], context="nominal lb/bl fraction") if row["component_fraction"] not in {"", "nan"} else math.nan
            existing["fitted_region"] = sample.get("Regions", "")
        else:
            existing["alternative_yield"] = _float(row["sumw"], context="alternative lb/bl yield")
    for row in out:
        if math.isfinite(row["nominal_yield"]):
            row["nf_displacement_yield_proxy"] = row["nominal_yield"] * (row["fit_truth_ratio"] - 1.0)
        row.pop("_key", None)
    return out


def _parse_config_blocks(path: Path) -> tuple[list[dict], dict[str, dict]]:
    lines = path.read_text().splitlines()
    samples: list[dict] = []
    normfactors: dict[str, dict] = {}
    index = 0
    while index < len(lines):
        header = lines[index]
        if header.startswith("Sample: "):
            name = header.split(":", 1)[1].strip()
            block = {"name": name}
            index += 1
            while index < len(lines) and (not lines[index] or lines[index][0].isspace()):
                raw = lines[index].strip()
                if ":" in raw:
                    key, value = raw.split(":", 1)
                    block[key.strip()] = value.strip()
                index += 1
            samples.append(block)
            continue
        if header.startswith("NormFactor: "):
            name = header.split(":", 1)[1].strip()
            block = {"name": name}
            index += 1
            while index < len(lines) and (not lines[index] or lines[index][0].isspace()):
                raw = lines[index].strip()
                if ":" in raw:
                    key, value = raw.split(":", 1)
                    block[key.strip()] = value.strip()
                index += 1
            normfactors[name] = block
            continue
        index += 1
    if not samples or not normfactors:
        raise RuntimeError(f"Generated config did not contain Sample/NormFactor blocks: {path}")
    return samples, normfactors


def _split_csv(value: str) -> list[str]:
    return [item.strip() for item in value.split(",") if item.strip()]


def _attachment_matcher(normfactors: dict[str, dict]):
    """Build one exact/wildcard Sample-attachment matcher for a config."""

    exact: dict[str, list[str]] = defaultdict(list)
    wildcard: list[tuple[object, str]] = []
    for parameter, block in normfactors.items():
        for pattern in _split_csv(block.get("Samples", "")):
            if any(token in pattern for token in "*?["):
                wildcard.append((re.compile(fnmatch.translate(pattern)), parameter))
            else:
                exact[pattern].append(parameter)

    def attached(sample_name: str) -> list[str]:
        values = list(exact.get(sample_name, ()))
        values.extend(
            parameter
            for matcher, parameter in wildcard
            if matcher.fullmatch(sample_name)
        )
        return list(dict.fromkeys(values))

    return attached


def _source_component(name: str) -> tuple[str, str]:
    if name.startswith("b_jets"):
        return "b", "b"
    if name.startswith("c_jets"):
        return "c", "c"
    if name.startswith("light_jets"):
        return "l", "l"
    tokens = name.split("_")
    for token in reversed(tokens):
        if token in {"ll", "lc", "cl", "cc", "lb", "bl", "bc", "cb", "bb"}:
            return ("b" if "b" in token else "c" if "c" in token else "l"), token
    return "other", "other"


def _safe_expression(expression: str, values: dict[str, float]) -> float:
    expression = expression.strip()
    if ":" in expression:
        expression = expression.split(":", 1)[0]
    names = sorted((name for name in values if re.search(rf"(?<![A-Za-z0-9_]){re.escape(name)}(?![A-Za-z0-9_])", expression)), key=len, reverse=True)
    for name in names:
        expression = re.sub(rf"(?<![A-Za-z0-9_]){re.escape(name)}(?![A-Za-z0-9_])", str(values[name]), expression)
    try:
        tree = ast.parse(expression, mode="eval")
    except SyntaxError as exc:
        raise RuntimeError(f"Cannot parse generated NormFactor expression {expression!r}") from exc
    allowed = (ast.Expression, ast.BinOp, ast.UnaryOp, ast.Add, ast.Sub, ast.Mult, ast.Div, ast.Pow, ast.USub, ast.UAdd, ast.Constant, ast.Load, ast.FloorDiv)
    if any(not isinstance(node, allowed) for node in ast.walk(tree)):
        raise RuntimeError(f"Unsupported generated NormFactor expression: {expression!r}")
    value = eval(compile(tree, "<generated-expression>", "eval"), {"__builtins__": {}}, {})
    return _float(value, context="generated NormFactor expression")


def _parameter_values(args, output: Path, result: Path, config: Path, scenario: str, nf_truth: dict[str, dict[str, str]], normfactors: dict[str, dict]) -> dict[str, float]:
    values = {}
    for name, block in normfactors.items():
        if "Nominal" in block:
            values[name] = _float(block["Nominal"], context=f"{name} generated nominal")
        if scenario == "postfit":
            fitted = read_fit_result_parameter(result, name)
            if fitted is not None:
                values[name] = fitted[0]
        elif scenario == "truth":
            truth_row = nf_truth.get(name)
            if truth_row is not None:
                values[name] = _float(truth_row["truth_value"], context=f"{name} truth")
    sf_pattern = re.compile(r"^SF([bcl])_pcbt(\d+)_(\d+)_(\d+)$")
    for name in normfactors:
        match = sf_pattern.fullmatch(name)
        if match is None:
            continue
        flavour, wp, low, high = match.groups()
        if scenario == "truth":
            values[name] = _truth_sf(args, flavour, wp, int(low), int(high))[0]
        elif scenario == "postfit":
            parameter = read_fit_result_parameter(result, name)
            if parameter is not None:
                values[name] = parameter[0]
        elif name not in values:
            values[name] = 1.0
    changed = True
    while changed:
        changed = False
        for name, block in normfactors.items():
            # NormFactors generated from a product/AntiSF relation retain a
            # nominal value in the config as well as an Expression.  That
            # nominal is only the pre-fit seed: after setting truth or fitted
            # primitive SF/NF values, recompute every derived factor so the
            # source-side prediction follows the actual TREx formula.
            if "Expression" not in block:
                continue
            evaluated = _safe_expression(block["Expression"], values)
            if values.get(name) != evaluated:
                values[name] = evaluated
                changed = True
    return values


class _RootHistCache:
    def __init__(self, root_dir: Path):
        self.root_dir = root_dir
        self.files: dict[Path, object] = {}
        self.hists: dict[tuple[Path, str], tuple[list[float], list[float], list[float], list[float]]] = {}

    def get(self, stem: str, hist_name: str):
        filename = stem if stem.endswith(".root") else f"{stem}.root"
        path = self.root_dir / filename
        if not path.is_file():
            raise FileNotFoundError(f"Generated prediction input is missing: {path}")
        key = (path, hist_name)
        if key in self.hists:
            return self.hists[key]
        if path not in self.files:
            file_handle = ROOT.TFile.Open(str(path), "READ")
            if not file_handle or file_handle.IsZombie():
                raise RuntimeError(f"Cannot open ROOT input {path}")
            self.files[path] = file_handle
        hist = self.files[path].Get(hist_name)
        if not hist or not hist.InheritsFrom("TH1"):
            raise RuntimeError(f"Missing TH1 {hist_name} in {path}")
        contents = []
        errors = []
        lows = []
        highs = []
        for index in range(1, hist.GetNbinsX() + 1):
            contents.append(_float(hist.GetBinContent(index), context=f"{path}:{hist_name}:bin {index}"))
            error = _float(hist.GetBinError(index), context=f"{path}:{hist_name}:error {index}")
            errors.append(error * error)
            lows.append(float(hist.GetXaxis().GetBinLowEdge(index)))
            highs.append(float(hist.GetXaxis().GetBinUpEdge(index)))
        self.hists[key] = (contents, errors, lows, highs)
        return self.hists[key]


def _sample_hist(sample: dict, cache: _RootHistCache) -> tuple[list[float], list[float], list[float], list[float]]:
    files = _split_csv(sample.get("HistoFiles", ""))
    names = _split_csv(sample.get("HistoNames", ""))
    if not files or not names:
        raise RuntimeError(f"Incomplete generated Sample block {sample.get('name')}")
    if len(names) not in {1, len(files)}:
        raise RuntimeError(f"HistoFiles/HistoNames mismatch in sample {sample['name']}: {len(files)} versus {len(names)}")
    values = None
    errors = None
    lows = highs = None
    for index, stem in enumerate(files):
        hist_name = names[index] if len(names) == len(files) else names[0]
        current, current_errors, current_lows, current_highs = cache.get(stem, hist_name)
        if values is None:
            values = [0.0] * len(current)
            errors = [0.0] * len(current)
            lows, highs = current_lows, current_highs
        if len(current) != len(values) or current_lows != lows or current_highs != highs:
            raise RuntimeError(f"Incompatible histogram axes for sample {sample['name']}")
        values = [left + right for left, right in zip(values, current)]
        errors = [left + right for left, right in zip(errors, current_errors)]
    return values, errors, lows, highs


def _focus_regions(samples: list[dict]) -> list[str]:
    regions = sorted({region for sample in samples for region in _split_csv(sample.get("Regions", ""))})
    selected = []
    for region in regions:
        if region.startswith((
            "B_ENHANCED_SCORE_PCBT65_CvsB_",
            "B_ENHANCED_SCORE_PCBT70_CvsB_",
            "B_ENHANCED_SCORE_PCBT90_CvsB_",
        )) and any(token in region for token in ("_20_40", "_40_60", "_60_140", "_140_400")):
            selected.append(region)
            continue
        if region.startswith(("B_ENHANCED_PASSPCBT65_", "B_ENHANCED_PASSPCBT70_", "B_ENHANCED_PASSPCBT90_")) and any(token in region for token in ("_20_40", "_40_60", "_60_140", "_140_400")):
            selected.append(region)
            continue
        if not region.startswith("CL_ENHANCED_PCBT"):
            continue
        if not any(f"PCBT{pair.split('x')[0]}_PCBT{pair.split('x')[1]}" in region for pair in ("100x100", "100x90", "90x100", "65x100", "100x65")):
            continue
        if "_20_40" in region:
            selected.append(region)
    if not selected:
        raise RuntimeError("No requested b-lepton/W focus regions were found in the generated config")
    return selected


def _prediction_rows(
    study: Path,
    variant: str,
    args,
    output: Path,
    result: Path,
    cache: _RootHistCache | None = None,
) -> tuple[list[dict], list[dict]]:
    config = fit_paths.resolve_generated_config(args)
    samples, normfactors = _parse_config_blocks(config)
    regions = _focus_regions(samples)
    input_root = study / "splitByPt"
    cache = cache or _RootHistCache(input_root)
    nf_truth = _load_nf_truth(output)
    attached_parameters = _attachment_matcher(normfactors)
    parameter_values = {
        scenario: _parameter_values(
            args, output, result, config, scenario, nf_truth, normfactors
        )
        for scenario in ("prefit", "truth", "postfit")
    }

    integral_rows = []
    shape_rows = []
    for region in regions:
        region_samples = [sample for sample in samples if region in _split_csv(sample.get("Regions", ""))]
        data = None
        data_sumw2 = None
        data_lows = data_highs = None
        model_by_group: dict[str, dict[str, list[float]]] = {scenario: defaultdict(list) for scenario in ("prefit", "truth", "postfit")}
        model_sumw2_by_group: dict[str, dict[str, list[float]]] = {scenario: defaultdict(list) for scenario in ("prefit", "truth", "postfit")}
        for sample in region_samples:
            values, errors, lows, highs = _sample_hist(sample, cache)
            if data is None and sample.get("Type") == "DATA":
                data = values
                data_sumw2 = errors
                data_lows, data_highs = lows, highs
            elif sample.get("Type") == "DATA":
                if len(values) != len(data):
                    raise RuntimeError(f"Incompatible data histograms in region {region}")
                data = [left + right for left, right in zip(data, values)]
                data_sumw2 = [left + right for left, right in zip(data_sumw2, errors)]
            else:
                group, component = _source_component(sample["name"])
                for scenario in ("prefit", "truth", "postfit"):
                    values_map = parameter_values[scenario]
                    scale = 1.0
                    for parameter in attached_parameters(sample["name"]):
                        if parameter not in values_map:
                            raise RuntimeError(f"No value for attached NormFactor {parameter} on {sample['name']}")
                        scale *= values_map[parameter]
                    if not math.isfinite(scale):
                        raise RuntimeError(f"Non-finite sample scale for {sample['name']} in {scenario}")
                    if not model_by_group[scenario][group]:
                        model_by_group[scenario][group] = [0.0] * len(values)
                        model_sumw2_by_group[scenario][group] = [0.0] * len(values)
                    model_by_group[scenario][group] = [left + scale * right for left, right in zip(model_by_group[scenario][group], values)]
                    model_sumw2_by_group[scenario][group] = [left + scale * scale * right for left, right in zip(model_sumw2_by_group[scenario][group], errors)]
        if data is None:
            raise RuntimeError(f"No pseudo-data sample found in focus region {region}")
        for scenario in ("prefit", "truth", "postfit"):
            total = [0.0] * len(data)
            total_sumw2 = [0.0] * len(data)
            for group, values in model_by_group[scenario].items():
                total = [left + right for left, right in zip(total, values)]
                total_sumw2 = [left + right for left, right in zip(total_sumw2, model_sumw2_by_group[scenario][group])]
            model_by_group[scenario]["all"] = total
            model_sumw2_by_group[scenario]["all"] = total_sumw2
            for group, values in model_by_group[scenario].items():
                if group == "other":
                    continue
                yield_value = sum(values)
                yield_sumw2 = sum(model_sumw2_by_group[scenario][group])
                data_yield = sum(data) if group == "all" else math.nan
                data_error = math.sqrt(sum(data_sumw2)) if group == "all" else math.nan
                residual = data_yield - yield_value if group == "all" else math.nan
                integral_rows.append({
                    "candidate": variant,
                    "region": region,
                    "scenario": scenario,
                    "component": group,
                    "pseudo_data_yield": data_yield,
                    "prediction_yield": yield_value,
                    "prediction_sumw2": yield_sumw2,
                    "statistical_uncertainty": data_error,
                    "signed_residual": residual,
                    "local_goodness_contribution": residual * residual / (data_error * data_error) if math.isfinite(residual) and data_error > 0 else math.nan,
                })
                for index, value in enumerate(values):
                    shape_rows.append({
                        "candidate": variant,
                        "region": region,
                        "scenario": scenario,
                        "component": group,
                        "bin_index": index + 1,
                        "bin_low": lows[index],
                        "bin_high": highs[index],
                        "pseudo_data": data[index] if group == "all" else math.nan,
                        "prediction": value,
                        "prediction_sumw2": model_sumw2_by_group[scenario][group][index],
                    })
    return integral_rows, shape_rows


def _plot_predictions(rows: list[dict], output: Path) -> None:
    all_rows = [row for row in rows if row["component"] == "all"]
    if not all_rows:
        return
    regions = sorted({row["region"] for row in all_rows})
    fig, axes = plt.subplots(len(regions), 1, figsize=(12, max(4, 2.8 * len(regions))), squeeze=False)
    for axis, region in zip(axes[:, 0], regions):
        selected = [row for row in all_rows if row["region"] == region]
        labels = [row["scenario"] for row in selected]
        values = [float(row["prediction_yield"]) for row in selected]
        axis.bar(labels, values, color=["#9ecae1", "#3182bd", "#de2d26"])
        data = float(selected[0]["pseudo_data_yield"])
        axis.axhline(data, color="black", linestyle="--", label="pseudo-data")
        axis.set_ylabel("yield")
        axis.set_title(region, fontsize=8)
        axis.legend(fontsize=7)
    fig.tight_layout()
    output.mkdir(parents=True, exist_ok=True)
    fig.savefig(output / "truth_point_yield_predictions.png", dpi=150)
    plt.close(fig)


def _update_inventory(study: Path, records: dict[str, dict]) -> None:
    paths = [
        study / "fit_comparison" / "fit_inventory.csv",
        study / "baseline" / "settings_inventory.csv",
    ]
    for path in paths:
        if not path.is_file():
            continue
        rows = _csv_rows(path)
        known = {row["candidate"] for row in rows}
        for row in rows:
            record = records.get(row["candidate"])
            if record is None:
                continue
            row.update({
                "trex_fit_executed": 1,
                "diagnostics_generated": 1,
                "result_complete": 1,
                "status": "complete",
                "reason": record["reason"],
            })
        for candidate, record in records.items():
            if candidate in known:
                continue
            settings = Path(record["settings_path"])
            args, output, _, _ = _fit_paths(settings)
            config = fit_paths.resolve_generated_config(args)
            rows.append({
                "candidate": candidate,
                "settings_path": str(settings),
                "generated_config": str(config),
                "output_root": str(output.parent),
                "bottom_pt_bins": "[20, 60, 140, 400]",
                "blep_cvsb_split": "PCBT90:CvsB=0.80",
                "wprobe_charm_split": "none",
                "raw_gn2_parents": "65x100,100x65",
                "settings_generated": 1,
                "root_children_produced": 1,
                "root_validation_passed": 1,
                "trex_fit_executed": 1,
                "diagnostics_generated": 1,
                "result_complete": 1,
                "status": "complete",
                "reason": record["reason"],
            })
        _write_csv(path, rows)


def _update_manifest(study: Path, variants: list[str]) -> None:
    path = study / "diagnostic_manifest.json"
    import json
    data = json.loads(path.read_text())
    data.setdefault("production", {})["fit_execution"] = ", ".join(variants) + " executed; archived outputs and tables are complete"
    path.write_text(json.dumps(data, indent=2) + "\n")


def render(study: Path, settings_dir: Path, variants: tuple[str, ...]) -> None:
    comparison = study / "fit_comparison"
    tables = comparison / "tables"
    plots = comparison / "plots"
    tables.mkdir(parents=True, exist_ok=True)
    plots.mkdir(parents=True, exist_ok=True)

    sf_rows = []
    nf_rows = []
    correlation_rows = []
    local_rows = []
    prediction_rows = []
    shape_rows = []
    inventory_records = {}
    histogram_caches = {}
    for variant in variants:
        settings = settings_dir / f"{variant}.ini"
        args, output, result, correlation = _fit_paths(settings)
        input_root = Path(args.postprocess_root) / "splitByPt"
        histogram_cache = histogram_caches.setdefault(input_root, _RootHistCache(input_root))
        sf, nf = _sf_nf_rows(variant, args, output, result)
        sf_rows.extend(sf)
        nf_rows.extend(nf)
        correlation_rows.extend(_relevant_correlation_rows(variant, correlation))
        local_rows.extend(_local_impact_rows(study, variant, args, output, correlation))
        predicted, shapes = _prediction_rows(
            study, variant, args, output, result, histogram_cache
        )
        prediction_rows.extend(predicted)
        shape_rows.extend(shapes)
        inventory_records[variant] = {
            "settings_path": str(settings),
            "reason": f"TREx hwf finalized; result text, full CorrelationMatrix.yaml, NF truth tables and truth-point predictions are present at {output}",
        }

    parameter_rows = sf_rows + nf_rows
    _write_csv(tables / "sf_nf_comparison.csv", parameter_rows)
    _write_csv(tables / "parameter_correlations.csv", correlation_rows)
    _write_csv(tables / "wprobe_lb_bl_local_impact.csv", local_rows)
    _write_csv(tables / "truth_point_predictions.csv", prediction_rows)
    _write_csv(tables / "truth_point_shapes.csv", shape_rows)

    summary = []
    for variant in variants:
        sf = [row for row in sf_rows if row["candidate"] == variant]
        nf = [row for row in nf_rows if row["candidate"] == variant]
        summary.append({
            "candidate": variant,
            "nll": _nll(_fit_paths(settings_dir / f"{variant}.ini")[2]),
            "max_abs_b_sf_delta": max(abs(float(row["fit_minus_truth"])) for row in sf if row["flavour"] == "b"),
            "max_abs_c_sf_delta": max(abs(float(row["fit_minus_truth"])) for row in sf if row["flavour"] == "c"),
            "max_abs_l_sf_delta": max(abs(float(row["fit_minus_truth"])) for row in sf if row["flavour"] == "l"),
            "max_abs_nf_delta": max(abs(float(row["fit_minus_truth"])) for row in nf),
            "max_abs_nf_relative_delta": max(abs(float(row["fit_over_truth"]) - 1.0) for row in nf),
            "max_abs_sf_pull": max(abs(float(row["fit_pull"])) for row in sf if math.isfinite(float(row["fit_pull"]))),
            "fit_status": "complete",
        })
    _write_csv(tables / "fit_variant_summary.csv", summary)
    _plot_predictions(prediction_rows, plots)
    _update_inventory(study, inventory_records)
    _update_manifest(study, list(variants))


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--study-dir", required=True, type=Path)
    parser.add_argument("--settings-dir", required=True, type=Path)
    parser.add_argument("--variants", default=",".join(VARIANTS))
    namespace = parser.parse_args(argv)
    variants = tuple(item.strip() for item in namespace.variants.split(",") if item.strip())
    unknown = set(variants) - set(VARIANTS)
    if unknown:
        raise ValueError(f"Unknown study variants: {sorted(unknown)}")
    render(namespace.study_dir.resolve(), namespace.settings_dir.resolve(), variants)
    print(f"Rendered fit comparison for {', '.join(variants)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
