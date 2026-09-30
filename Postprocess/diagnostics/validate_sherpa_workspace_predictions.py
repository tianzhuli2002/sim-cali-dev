"""Compare the study's NF/SF prediction extractor with saved TREx workspaces.

The workspace is evaluated in the final Region binning at pre-fit, generator
truth, NF/SF-only post-fit, and full post-fit points. Source predictions are
rebinned from the exact HistoFiles/HistoNames in the generated config. The
NF/SF-only comparison isolates attachment/evaluator correctness from fitted
shape nuisances and per-bin MC-statistical parameters.
"""

from __future__ import annotations

import argparse
import bisect
import csv
import math
import sys
from collections import defaultdict
from pathlib import Path

import ROOT


REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "Fit/src"))
sys.path.insert(0, str(REPO / "Postprocess/diagnostics"))

import render_sherpa_fit_comparison as comparison  # noqa: E402


STUDY = REPO / "Postprocess/diagnostics_output/sherpa_closure_discrimination_22_9"
SETTINGS = REPO / "Fit/20-9-Presentation/settings/alt_mc/sherpa_closure_discrimination_22_9"
VALIDATION_VARIANTS = ("R0", "B65_70", "W08", "G6_MORE", "C90_08")


def _write_csv(path: Path, rows: list[dict]):
    if not rows:
        raise RuntimeError(f"Refusing to write empty validation output: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def _write_truth_point_outputs(study: Path, prediction_rows: list[dict]) -> None:
    """Export exact workspace residuals without relabelling MC components as data."""
    import matplotlib.pyplot as plt

    output = study / "continuation/truth_point"
    totals = [row for row in prediction_rows if row["component"] == "all"]
    if not totals:
        raise RuntimeError("No total workspace prediction rows are available for truth-point tables")
    final_bins = []
    grouped = defaultdict(list)
    for row in totals:
        stat_var = float(row["pseudo_data_sumw2"])
        mc_var = float(row["custom_stat_variance_sumw2"])
        residual = float(row["residual_trex_minus_pseudodata"])
        denom = math.sqrt(max(stat_var + mc_var, 0.0))
        final_bins.append({
            "candidate": row["candidate"], "region": row["region"], "scenario": row["scenario"],
            "fit_bin": row["fit_bin"], "bin_low": row["bin_low"], "bin_high": row["bin_high"],
            "pseudo_data_yield": row["pseudo_data_yield"], "pseudo_data_sumw2": row["pseudo_data_sumw2"],
            "pseudo_data_stat_uncertainty": row["pseudo_data_stat_uncertainty"],
            "prediction": row["trex_prediction"],
            "prediction_mc_stat_uncertainty": row["prediction_mc_stat_uncertainty"],
            "signed_residual_prediction_minus_data": residual,
            "residual_over_data_stat_uncertainty": row["residual_over_data_stat_uncertainty"],
            "residual_over_combined_data_mc_stat_uncertainty": residual / denom if denom > 0 else "",
            "local_poisson_deviance": row["local_poisson_deviance"],
        })
        grouped[(row["candidate"], row["region"], row["scenario"])].append(row)
    _write_csv(output / "final_bin_residuals.csv", final_bins)

    regional = []
    for (candidate, region, scenario), rows in sorted(grouped.items()):
        data = sum(float(row["pseudo_data_yield"]) for row in rows)
        data_var = sum(float(row["pseudo_data_sumw2"]) for row in rows)
        prediction = sum(float(row["trex_prediction"]) for row in rows)
        mc_var = sum(float(row["custom_stat_variance_sumw2"]) for row in rows)
        deviance_cells = [row["local_poisson_deviance"] for row in rows]
        deviance = sum(float(value) for value in deviance_cells) if all(value != "" for value in deviance_cells) else ""
        residual = prediction - data
        regional.append({
            "candidate": candidate, "region": region, "scenario": scenario,
            "pseudo_data_yield": data, "pseudo_data_sumw2": data_var,
            "pseudo_data_stat_uncertainty": math.sqrt(max(data_var, 0.0)),
            "prediction": prediction, "prediction_mc_stat_uncertainty": math.sqrt(max(mc_var, 0.0)),
            "signed_residual_prediction_minus_data": residual,
            "integrated_residual_over_data_stat_uncertainty": residual / math.sqrt(data_var) if data_var > 0 else "",
            "local_poisson_deviance_sum": deviance,
            "poisson_deviance_available_bins": sum(value != "" for value in deviance_cells),
            "fit_bins": len(rows),
        })
    _write_csv(output / "regional_yield_residuals.csv", regional)

    components = defaultdict(dict)
    for row in prediction_rows:
        if row["component"] == "all":
            continue
        key = (row["candidate"], row["region"], row["fit_bin"], row["component"], row["sample"])
        components[key][row["scenario"]] = row
    component_rows = []
    for key, scenarios in sorted(components.items()):
        prefit = scenarios.get("prefit", {})
        truth = scenarios.get("truth", {})
        postfit = scenarios.get("postfit_nfonly", {})
        postfit_full = scenarios.get("postfit_full", {})
        component_rows.append({
            "candidate": key[0], "region": key[1], "fit_bin": key[2],
            "component": key[3], "sample": key[4],
            "bin_low": truth.get("bin_low", prefit.get("bin_low", "")),
            "bin_high": truth.get("bin_high", prefit.get("bin_high", "")),
            "nominal_prediction": prefit.get("trex_prediction", ""),
            "truth_reference_prediction": truth.get("trex_prediction", ""),
            "postfit_nfonly_prediction": postfit.get("trex_prediction", ""),
            "postfit_full_prediction": postfit_full.get("trex_prediction", ""),
            "truth_minus_nominal": (
                float(truth["trex_prediction"]) - float(prefit["trex_prediction"])
                if truth and prefit else ""
            ),
            "postfit_full_minus_truth": (
                float(postfit_full["trex_prediction"]) - float(truth["trex_prediction"])
                if postfit_full and truth else ""
            ),
        })
    _write_csv(output / "flavour_component_predictions.csv", component_rows)

    # One compact diagnostic view: largest truth-point per-bin residuals in
    # combined data and source-MC statistical units. It is not a global fit test.
    truth_bins = [row for row in final_bins if row["scenario"] == "truth"]
    truth_bins.sort(
        key=lambda row: abs(float(row["residual_over_combined_data_mc_stat_uncertainty"]))
        if row["residual_over_combined_data_mc_stat_uncertainty"] != "" else -1.0,
        reverse=True,
    )
    plotted = truth_bins[:40]
    if plotted:
        labels = [f"{row['candidate']} | {row['region']} | bin {row['fit_bin']}" for row in plotted]
        values = [float(row["residual_over_combined_data_mc_stat_uncertainty"]) for row in plotted]
        colors = ["#b2182b" if value >= 0 else "#2166ac" for value in values]
        fig, ax = plt.subplots(figsize=(12, max(6, 0.24 * len(plotted))))
        positions = list(range(len(plotted)))
        ax.barh(positions, values, color=colors)
        ax.set_yticks(positions, labels, fontsize=6)
        ax.invert_yaxis()
        ax.axvline(0.0, color="black", linewidth=0.7)
        ax.set_xlabel("(TREx truth-point prediction − pseudo-data) / combined data+MC stat. uncertainty")
        ax.set_title("Largest selected-region local truth-point residuals; diagnostic, not global goodness-of-fit")
        fig.tight_layout()
        output.mkdir(parents=True, exist_ok=True)
        fig.savefig(output / "truth_point_largest_bin_residuals.png", dpi=160)
        plt.close(fig)
    report = [
        "# Exact TREx truth-point residuals", "",
        "Tables are derived from the saved combined workspace's channel RooRealSumPdf prediction and obsData, not from the independent NF/SF-only evaluator.",
        "Residual convention is prediction minus pseudo-data. `pseudo_data_sumw2` comes from the source data histogram after the exact fit-bin projection; prediction MC uncertainty is the scaled source Sumw2 sum and is a diagnostic approximation to per-sample MC-stat effects.",
        "The local Poisson deviance is written only when the observed bins are consistent with unit-weight integer counts; it is a per-bin contribution and does not account for nuisance profiling or establish global fit quality.",
        "The flavour-component table reports model contributions only: MC truth labels cannot be assigned to observed pseudo-data.",
        "The residual plot shows the 40 largest absolute local residuals in combined statistical units and is a diagnostic ranking, not a hypothesis test.",
        "",
    ]
    (output / "truth_point_report.md").write_text("\n".join(report))


def _regions(config: Path) -> dict[str, list[float]]:
    result: dict[str, list[float]] = {}
    active = None
    for line in config.read_text().splitlines():
        if line.startswith("Region: "):
            active = line.split(":", 1)[1].strip()
            result[active] = []
        elif active and line.strip().startswith("Binning:"):
            result[active] = [float(item.strip()) for item in line.split(":", 1)[1].split(",")]
    invalid = {name: edges for name, edges in result.items() if len(edges) < 2}
    if invalid:
        raise RuntimeError(f"Generated regions have no usable fit binning: {list(invalid)[:5]}")
    return result


def _region_pt_pair(name: str):
    pt_tokens = {
        "20_40": ("20_40", "2040"),
        "40_60": ("40_60", "4060"),
        "60_140": ("60_140", "60140"),
        "140_400": ("140_400", "140400"),
    }
    for first, first_forms in pt_tokens.items():
        for second, second_forms in pt_tokens.items():
            if name.endswith(f"_{first_forms[0]}_{second_forms[0]}") or name.endswith(
                f"_{first_forms[1]}_{second_forms[1]}"
            ):
                return first, second
    return None


def _selected_regions(variant: str, names: list[str]) -> list[str]:
    selected = []
    if variant == "C90_08":
        selected += [
            name for name in names
            if name.startswith("B_ENHANCED_SCORE_PCBT90_CvsB_")
            and any(token in name for token in ("_20_40", "_40_60", "_60_140", "_140_400"))
        ]

    if variant in {"R0", "B65_70"}:
        for parent in ("65", "70", "90"):
            pt_suffixes = ("_20_40", "_40_60", "_60_140", "_140_400") if parent == "90" else ("_20_40", "_40_60", "_60_140")
            selected += [name for name in names if name.startswith(f"B_ENHANCED_PASSPCBT{parent}_")
                         and name.endswith(pt_suffixes)]
        if variant == "B65_70":
            selected += [name for name in names if name.startswith((
                "B_ENHANCED_SCORE_PCBT65_CvsB_", "B_ENHANCED_SCORE_PCBT70_CvsB_"
            )) and name.endswith(("_20_40", "_40_60", "_60_140"))]
        if variant == "R0":
            selected += [name for name in names if name == "B_ENHANCED_SPLIT_PCBT100_mLB_0_60_20_40"]

    if variant in {"R0", "W08"}:
        parent_pairs = ("100x100", "100x90", "90x100")
        if variant == "R0":
            parent_pairs += ("65x100", "100x65", "65x90", "90x65")
        for name in names:
            if not name.startswith("CL_ENHANCED_PCBT"):
                continue
            if not any(f"PCBT{pair.split('x')[0]}_PCBT{pair.split('x')[1]}" in name for pair in parent_pairs):
                continue
            pt_pair = _region_pt_pair(name)
            if pt_pair is None or "20_40" not in pt_pair:
                continue
            if variant == "W08" and "Exact1cVsLl_" not in name:
                continue
            if variant == "R0" and "Exact1cVsLl_" in name:
                continue
            selected.append(name)

    if variant == "G6_MORE":
        raw_pairs = ("65x100", "100x65", "65x90", "90x65", "65x85", "85x65", "65x77", "77x65")
        for name in names:
            if not name.startswith("CL_ENHANCED_PCBT") or "GN2" not in name:
                continue
            if not any(f"PCBT{pair.split('x')[0]}_PCBT{pair.split('x')[1]}" in name for pair in raw_pairs):
                continue
            pt_pair = _region_pt_pair(name)
            if pt_pair is not None and "20_40" in pt_pair:
                selected.append(name)
    selected = list(dict.fromkeys(selected))
    if not selected:
        raise RuntimeError(f"No requested validation regions found for {variant}")
    return selected


def _project(values, variances, lows, highs, edges, context):
    contents = [0.0] * (len(edges) - 1)
    sumw2 = [0.0] * (len(edges) - 1)
    flows = {"underflow_sumw": 0.0, "underflow_sumw2": 0.0, "overflow_sumw": 0.0, "overflow_sumw2": 0.0}
    for value, variance, low, high in zip(values, variances, lows, highs):
        if high <= edges[0] + 1e-8:
            flows["underflow_sumw"] += value
            flows["underflow_sumw2"] += variance
            continue
        if low >= edges[-1] - 1e-8:
            flows["overflow_sumw"] += value
            flows["overflow_sumw2"] += variance
            continue
        matched = [i for i, (edge_low, edge_high) in enumerate(zip(edges[:-1], edges[1:]))
                   if low >= edge_low - 1e-8 and high <= edge_high + 1e-8]
        if len(matched) != 1:
            raise RuntimeError(
                f"Source bin [{low:g},{high:g}] is not wholly contained in one fit bin "
                f"for {context}; fit edges={edges}"
            )
        contents[matched[0]] += value
        sumw2[matched[0]] += variance
    if not all(math.isfinite(value) for value in contents + sumw2):
        raise RuntimeError(f"Non-finite projected bin content for {context}")
    return contents, sumw2, flows


class _FitTemplateCache:
    """Read the exact HistFactory-prepared template, keeping source Sumw signed."""

    def __init__(self, output: Path, result_stem: str):
        self.directory = output / "Histograms"
        self.result_stem = result_stem
        self.files = {}
        self.templates = {}

    def get(self, region: str, sample_name: str, edges: list[float]):
        key = (region, sample_name)
        if key in self.templates:
            return self.templates[key]
        path = self.directory / f"{self.result_stem}_{region}_histos.root"
        if path not in self.files:
            source = ROOT.TFile.Open(str(path), "READ")
            if not source or source.IsZombie():
                raise RuntimeError(f"Cannot open TREx-prepared template file {path}")
            self.files[path] = source
        source = self.files[path]
        prefix = f"{region}_{sample_name}"
        original = source.Get(prefix + "_orig")
        prepared = source.Get(prefix + "_regBin")
        for label, hist in (("_orig", original), ("_regBin", prepared)):
            if not hist or not hist.InheritsFrom("TH1"):
                raise RuntimeError(f"Missing TH1 {prefix + label} in {path}")
            if hist.GetNbinsX() != len(edges) - 1:
                raise RuntimeError(
                    f"TREx template dimension disagrees with {region}/{sample_name} in {path}"
                )
            axis = hist.GetXaxis()
            hist_edges = [float(axis.GetBinLowEdge(1))]
            hist_edges += [float(axis.GetBinUpEdge(i)) for i in range(1, hist.GetNbinsX() + 1)]
            if len(hist_edges) != len(edges) or any(abs(a - b) > 1e-6 for a, b in zip(hist_edges, edges)):
                raise RuntimeError(
                    f"TREx template axis disagrees with {region}/{sample_name}: "
                    f"{hist_edges} versus {edges}"
                )
        original_values = [float(original.GetBinContent(i)) for i in range(1, original.GetNbinsX() + 1)]
        prepared_values = [float(prepared.GetBinContent(i)) for i in range(1, prepared.GetNbinsX() + 1)]
        self.templates[key] = (original_values, prepared_values)
        return self.templates[key]

    def close(self):
        for source in self.files.values():
            source.Close()
        self.files.clear()


def _custom_region(samples, normfactors, cache, fit_templates, region, edges, values):
    attached = comparison._attachment_matcher(normfactors)
    custom = defaultdict(lambda: [0.0] * (len(edges) - 1))
    trex_prepared = defaultdict(lambda: [0.0] * (len(edges) - 1))
    custom_sumw2 = defaultdict(lambda: [0.0] * (len(edges) - 1))
    data = [0.0] * (len(edges) - 1)
    data_sumw2 = [0.0] * (len(edges) - 1)
    source_flows = {}
    selected_samples = [sample for sample in samples if region in comparison._split_csv(sample.get("Regions", ""))]
    if not selected_samples:
        raise RuntimeError(f"No generated Sample block attaches to {region}")
    for sample in selected_samples:
        hist_values, hist_sumw2, lows, highs = comparison._sample_hist(sample, cache)
        projected, projected_sumw2, flows = _project(hist_values, hist_sumw2, lows, highs, edges, f"{sample['name']} / {region}")
        source_flows[sample["name"]] = flows
        if sample.get("Type") == "DATA":
            data = [left + right for left, right in zip(data, projected)]
            data_sumw2 = [left + right for left, right in zip(data_sumw2, projected_sumw2)]
            continue
        scale = 1.0
        for parameter in attached(sample["name"]):
            if parameter not in values:
                raise RuntimeError(f"No central/truth/post-fit value for {parameter} on {sample['name']}")
            scale *= values[parameter]
        group, component = comparison._source_component(sample["name"])
        key = (sample["name"], group, component)
        custom[key] = [left + scale * right for left, right in zip(custom[key], projected)]
        # Do not approximate HistFactory's signed-template repair by clipping:
        # the generated _orig and _regBin histograms expose both the signed
        # input and the exact non-negative likelihood template.
        original_template, prepared_template = fit_templates.get(region, sample["name"], edges)
        source_difference = max(
            (abs(source - original) for source, original in zip(projected, original_template)),
            default=0.0,
        )
        if source_difference > 2e-5 * max(1.0, max(map(abs, projected), default=0.0)):
            raise RuntimeError(
                f"Generated source projection and TREx _orig disagree for {sample['name']} / {region}: "
                f"max abs difference {source_difference:g}"
            )
        source_flows[sample["name"]]["max_source_vs_trex_orig_abs_difference"] = source_difference
        trex_prepared[key] = [scale * value for value in prepared_template]
        custom_sumw2[key] = [left + scale * scale * right for left, right in zip(custom_sumw2[key], projected_sumw2)]
    return selected_samples, dict(custom), dict(custom_sumw2), data, data_sumw2, source_flows, dict(trex_prepared)


def _set_normfactors(workspace, normfactors, values):
    for name, value in values.items():
        if name not in normfactors:
            continue
        variable = workspace.var(name)
        if variable:
            variable.setVal(float(value))


def _set_fit_parameters(workspace, fit_result, *, normfactor_names=None, initial=False):
    parameters = fit_result.floatParsInit() if initial else fit_result.floatParsFinal()
    selected = set(normfactor_names) if normfactor_names is not None else None
    for parameter in parameters:
        if selected is not None and parameter.GetName() not in selected:
            continue
        variable = workspace.var(parameter.GetName())
        if variable:
            variable.setVal(float(parameter.getVal()))


def _workspace_data(workspace, regions: list[str], region_edges):
    dataset = workspace.data("obsData")
    if not dataset:
        raise RuntimeError("Combined TREx workspace has no obsData")
    target = set(regions)
    contents = {region: [0.0] * (len(region_edges[region]) - 1) for region in regions}
    variances = {region: [0.0] * (len(region_edges[region]) - 1) for region in regions}
    found = {region: 0 for region in regions}
    for index in range(dataset.numEntries()):
        row = dataset.get(index)
        category = row.find("channelCat")
        if not category or category.getLabel() not in target:
            continue
        region = category.getLabel()
        xname = "obs_x_" + region
        observable = row.find(xname)
        if not observable:
            raise RuntimeError(f"obsData row for {region} has no {xname}")
        value = float(observable.getVal())
        edges = region_edges[region]
        bin_index = bisect.bisect_right(edges, value) - 1
        if value == edges[-1]:
            bin_index = len(edges) - 2
        if bin_index < 0 or bin_index >= len(edges) - 1:
            raise RuntimeError(f"obsData value is outside the fitted axis for {region}")
        weight = float(dataset.weight())
        contents[region][bin_index] += weight
        try:
            error = float(dataset.weightError(ROOT.RooAbsData.SumW2))
            variances[region][bin_index] += error * error
        except Exception:
            pass
        found[region] += 1
    for region in regions:
        expected = len(region_edges[region]) - 1
        if found[region] != expected:
            raise RuntimeError(f"obsData has {found[region]} entries for {region}, expected {expected} fitted bins")
    return {region: (contents[region], variances[region]) for region in regions}


def _workspace_prediction(workspace, region: str, tag: str):
    pdf = workspace.pdf(region + "_model")
    if not pdf or not pdf.InheritsFrom("RooRealSumPdf"):
        raise RuntimeError(f"Missing channel RooRealSumPdf for {region}")
    variable = workspace.var("obs_x_" + region)
    if not variable:
        raise RuntimeError(f"Missing channel observable for {region}")
    total_hist = pdf.createHistogram(f"prediction_{tag}_{region}", variable)
    total_hist.SetDirectory(0)
    axis = total_hist.GetXaxis()
    edges = [float(axis.GetBinLowEdge(1))]
    edges += [float(axis.GetBinUpEdge(i)) for i in range(1, axis.GetNbins() + 1)]
    total = [float(total_hist.GetBinContent(i)) for i in range(1, axis.GetNbins() + 1)]
    components = {}
    funcs, coefs = pdf.funcList(), pdf.coefList()
    if funcs.getSize() != coefs.getSize():
        raise RuntimeError(f"RooRealSumPdf function/coefficient mismatch for {region}")
    for function, coefficient in zip(funcs, coefs):
        prefix = "_" + region + "_shapes"
        function_name = function.GetName()
        if not function_name.endswith(prefix):
            raise RuntimeError(f"Unexpected TREx shape-function name {function_name}")
        sample_name = function_name[:-len(prefix)]
        hist = function.createHistogram(f"component_{tag}_{sample_name}_{region}", variable)
        hist.SetDirectory(0)
        scale = float(coefficient.getVal())
        components[sample_name] = [float(hist.GetBinContent(i)) * scale for i in range(1, axis.GetNbins() + 1)]
    # The RooRealSumPdf and its explicit sample terms must describe the same
    # final fitted bins before comparing with the independent source reader.
    reconstructed = [sum(values[i] for values in components.values()) for i in range(len(total))]
    component_closure = max((abs(a - b) for a, b in zip(total, reconstructed)), default=0.0)
    if component_closure > 5e-5 * max(1.0, max(map(abs, total), default=0.0)):
        raise RuntimeError(
            f"Sample terms do not close to the TREx channel prediction for {region}: "
            f"max absolute residual {component_closure:g}"
        )
    return pdf, variable, total_hist, edges, total, components


def _set_parameter_override(values, normfactors, parameter, value):
    varied = dict(values)
    varied[parameter] = float(value)
    changed = True
    while changed:
        changed = False
        for name, block in normfactors.items():
            expression = block.get("Expression")
            if not expression or name == parameter:
                continue
            evaluated = comparison._safe_expression(expression, varied)
            if varied.get(name) != evaluated:
                varied[name] = evaluated
                changed = True
    return varied


def _prediction_rows(variant, workspace, fit_result, samples, normfactors, region_edges, cache, fit_templates, args, output, result_path, observations):
    nf_truth = comparison._load_nf_truth(output)
    scenario_values = {
        scenario: comparison._parameter_values(args, output, result_path, comparison.fit_paths.resolve_generated_config(args), scenario, nf_truth, normfactors)
        for scenario in ("prefit", "truth", "postfit")
    }
    normfactor_names = set(normfactors)
    rows = []
    flow_rows = []
    comparison_metrics = defaultdict(lambda: {
        "max_abs_prepared": 0.0,
        "max_rel_prepared": 0.0,
        "max_abs_signed_source": 0.0,
        "count": 0,
    })
    for region in _selected_regions(variant, list(region_edges)):
        fit_edges = region_edges[region]
        region_samples = [sample for sample in samples if region in comparison._split_csv(sample.get("Regions", ""))]
        for scenario in ("prefit", "truth", "postfit_nfonly", "postfit_full"):
            _set_fit_parameters(workspace, fit_result, initial=True)
            if scenario in {"prefit", "truth"}:
                _set_normfactors(workspace, normfactors, scenario_values[scenario])
            elif scenario == "postfit_nfonly":
                _set_normfactors(workspace, normfactors, scenario_values["postfit"])
            else:
                _set_normfactors(workspace, normfactors, scenario_values["prefit"])
                _set_fit_parameters(workspace, fit_result)
            _, _, hist, edges, total, root_components = _workspace_prediction(workspace, region, scenario)
            tolerance = 1e-6
            if len(edges) != len(fit_edges) or any(abs(a - b) > tolerance for a, b in zip(edges, fit_edges)):
                raise RuntimeError(f"TREx fit axis and generated config Binning disagree for {region}: {edges} vs {fit_edges}")
            observed, observed_sumw2 = observations[region]
            custom_values = scenario_values["postfit"] if scenario.startswith("postfit") else scenario_values[scenario]
            _, custom, custom_sumw2, source_data, source_data_sumw2, source_flows, trex_prepared = _custom_region(
                samples, normfactors, cache, fit_templates, region, fit_edges, custom_values
            )
            if scenario == "prefit":
                for sample_name, flows in source_flows.items():
                    flow_rows.append({
                        "candidate": variant, "region": region, "sample": sample_name,
                        **flows,
                        "semantics": "source bins outside exact Region Binning are ROOT flow/out-of-range and are not fitted bins",
                    })
            if any(abs(a - b) > 1e-5 * max(1.0, abs(a), abs(b)) for a, b in zip(observed, source_data)):
                raise RuntimeError(f"Generated pseudo-data source and obsData do not close for {variant}/{region}")
            if scenario == "postfit_full":
                # Use the NF/SF-only custom point to expose the effect of fitted
                # nuisance and gamma-statistic parameters in the full workspace.
                _, custom, custom_sumw2, _, _, _, trex_prepared = _custom_region(
                    samples, normfactors, cache, fit_templates, region, fit_edges, scenario_values["postfit"]
                )
            sample_map = {sample["name"]: sample for sample in region_samples if sample.get("Type") != "DATA"}
            if set(root_components) != set(sample_map):
                raise RuntimeError(
                    f"TREx sample terms disagree with generated Sample blocks in {variant}/{region}: "
                    f"workspace-only={sorted(set(root_components)-set(sample_map))[:3]}, "
                    f"config-only={sorted(set(sample_map)-set(root_components))[:3]}"
                )
            custom_total = [0.0] * len(total)
            prepared_total = [0.0] * len(total)
            custom_var_total = [0.0] * len(total)
            for sample_name, root_bins in root_components.items():
                group, component = comparison._source_component(sample_name)
                key = (sample_name, group, component)
                current = custom[key]
                prepared = trex_prepared[key]
                current_sumw2 = custom_sumw2[key]
                custom_total = [a + b for a, b in zip(custom_total, current)]
                prepared_total = [a + b for a, b in zip(prepared_total, prepared)]
                custom_var_total = [a + b for a, b in zip(custom_var_total, current_sumw2)]
                for i, (root_value, custom_value, prepared_value) in enumerate(zip(root_bins, current, prepared)):
                    signed_difference = root_value - custom_value
                    difference = root_value - prepared_value
                    relative = difference / max(abs(root_value), abs(prepared_value), 1.0)
                    rows.append({
                        "candidate": variant, "region": region, "scenario": scenario,
                        "component": component, "sample": sample_name,
                        "fit_bin": i + 1, "bin_low": fit_edges[i], "bin_high": fit_edges[i + 1],
                        "pseudo_data_yield": observed[i] if component == "all" else "",
                        "pseudo_data_sumw2": observed_sumw2[i] if component == "all" else "",
                        "pseudo_data_stat_uncertainty": math.sqrt(max(observed_sumw2[i], 0.0)) if component == "all" else "",
                        "source_pseudo_data_yield": source_data[i] if component == "all" else "",
                        "trex_prediction": root_value,
                        "signed_source_prediction": custom_value,
                        "trex_prepared_prediction": prepared_value,
                        "signed_prediction_difference_trex_minus_source": signed_difference,
                        "trex_prepared_prediction_difference": difference,
                        "relative_trex_prepared_prediction_difference": relative,
                        "custom_stat_variance_sumw2": current_sumw2[i],
                        "prediction_mc_stat_uncertainty": math.sqrt(max(current_sumw2[i], 0.0)),
                        "residual_trex_minus_pseudodata": root_value - observed[i] if component == "all" else "",
                        "residual_over_data_stat_uncertainty": (
                            (root_value - observed[i]) / math.sqrt(observed_sumw2[i])
                            if component == "all" and observed_sumw2[i] > 0 else ""
                        ),
                        "local_poisson_deviance": (
                            2.0 * (root_value - observed[i] + observed[i] * math.log(observed[i] / root_value))
                            if component == "all" and root_value > 0 and observed[i] > 0
                            and abs(observed[i] - round(observed[i])) < 1e-6
                            and abs(observed_sumw2[i] - observed[i]) < 1e-6 * max(1.0, observed[i])
                            else 2.0 * root_value if component == "all" and root_value > 0
                            and abs(observed[i]) < 1e-12 and abs(observed_sumw2[i]) < 1e-12
                            else ""
                        ),
                    })
                    metric = comparison_metrics[scenario]
                    metric["max_abs_prepared"] = max(metric["max_abs_prepared"], abs(difference))
                    metric["max_rel_prepared"] = max(metric["max_rel_prepared"], abs(relative))
                    metric["max_abs_signed_source"] = max(metric["max_abs_signed_source"], abs(signed_difference))
                    metric["count"] += 1
            for i, (root_value, custom_value, prepared_value) in enumerate(zip(total, custom_total, prepared_total)):
                signed_difference = root_value - custom_value
                difference = root_value - prepared_value
                relative = difference / max(abs(root_value), abs(prepared_value), 1.0)
                rows.append({
                    "candidate": variant, "region": region, "scenario": scenario,
                    "component": "all", "sample": "all fitted samples",
                    "fit_bin": i + 1, "bin_low": fit_edges[i], "bin_high": fit_edges[i + 1],
                    "pseudo_data_yield": observed[i], "source_pseudo_data_yield": source_data[i],
                    "pseudo_data_sumw2": observed_sumw2[i],
                    "pseudo_data_stat_uncertainty": math.sqrt(max(observed_sumw2[i], 0.0)),
                    "trex_prediction": root_value,
                    "signed_source_prediction": custom_value,
                    "trex_prepared_prediction": prepared_value,
                    "signed_prediction_difference_trex_minus_source": signed_difference,
                    "trex_prepared_prediction_difference": difference,
                    "relative_trex_prepared_prediction_difference": relative,
                    "custom_stat_variance_sumw2": custom_var_total[i],
                    "prediction_mc_stat_uncertainty": math.sqrt(max(custom_var_total[i], 0.0)),
                    "residual_trex_minus_pseudodata": root_value - observed[i],
                    "residual_over_data_stat_uncertainty": (
                        (root_value - observed[i]) / math.sqrt(observed_sumw2[i])
                        if observed_sumw2[i] > 0 else ""
                    ),
                    "local_poisson_deviance": (
                        2.0 * (root_value - observed[i] + observed[i] * math.log(observed[i] / root_value))
                        if root_value > 0 and observed[i] > 0
                        and abs(observed[i] - round(observed[i])) < 1e-6
                        and abs(observed_sumw2[i] - observed[i]) < 1e-6 * max(1.0, observed[i])
                        else 2.0 * root_value if root_value > 0 and abs(observed[i]) < 1e-12
                        and abs(observed_sumw2[i]) < 1e-12 else ""
                    ),
                })
                metric = comparison_metrics[scenario]
                metric["max_abs_prepared"] = max(metric["max_abs_prepared"], abs(difference))
                metric["max_rel_prepared"] = max(metric["max_rel_prepared"], abs(relative))
                metric["max_abs_signed_source"] = max(metric["max_abs_signed_source"], abs(signed_difference))
                metric["count"] += 1
    return rows, dict(comparison_metrics), scenario_values, flow_rows


def _derivative_checks(variant, workspace, fit_result, samples, normfactors, region_edges, cache, fit_templates, args, output, result_path):
    config = comparison.fit_paths.resolve_generated_config(args)
    values = comparison._parameter_values(
        args, output, result_path, config, "prefit", comparison._load_nf_truth(output), normfactors
    )
    attached = comparison._attachment_matcher(normfactors)
    requests = [
        ("Norm_bLep_c_20_40", "B_ENHANCED_PASSPCBT65_20_40", "b-lepton c-NF"),
        ("Norm_bLep_b_20_60", "B_ENHANCED_PASSPCBT65_20_40", "b-lepton b-NF merged 20-60"),
        ("SFb_pcbt65_20_40", "B_ENHANCED_PASSPCBT65_20_40", "b-SF pass response"),
        ("SFc_pcbt65_20_40", "B_ENHANCED_PASSPCBT65_20_40", "c-SF pass response"),
        ("Ratio_W_1c_c20_40", "CL_ENHANCED_PCBT100_PCBT100_Exact1cVsLl_low_t0p80_20_40_20_40", "W one-charm NF"),
        ("Norm_W_recoPair_lead20_40_sub20_40", "CL_ENHANCED_PCBT100_PCBT100_2040_2040", "W pair-base NF"),
        ("Norm_W_lb_20_40_20_40", "CL_ENHANCED_PCBT100_PCBT65_GN2lt6_20_40_20_40", "W lb NF"),
        # In the 100x65 orientation the selected bl template is effectively
        # empty; validate bl on the reciprocal 65x100 parent where it is
        # physically populated, preserving the ordered W1/W2 convention.
        ("Norm_W_bl_20_40_20_40", "CL_ENHANCED_PCBT65_PCBT100_GN2lt6_20_40_20_40", "W bl NF"),
        ("SFb_pcbt65_20_40", "CL_ENHANCED_PCBT65_PCBT65_2040_2040", "two-probe fail/AntiSF response"),
    ]
    rows = []
    for parameter, region, meaning in requests:
        if region not in region_edges:
            continue
        if parameter not in normfactors or parameter not in values:
            continue
        region_samples = [sample for sample in samples if region in comparison._split_csv(sample.get("Regions", ""))]
        if not any(parameter in attached(sample["name"]) for sample in region_samples if sample.get("Type") != "DATA"):
            # For the fail-response check, the varied SF may enter through an
            # expression-derived AntiSF factor rather than a direct attachment.
            if not any(
                "Expression" in normfactors.get(attached_name, {})
                and parameter in normfactors[attached_name]["Expression"]
                for sample in region_samples if sample.get("Type") != "DATA"
                for attached_name in attached(sample["name"])
            ):
                continue
        base_values = dict(values)
        _set_fit_parameters(workspace, fit_result, initial=True)
        _set_normfactors(workspace, normfactors, base_values)
        pdf, variable, _, fit_edges, base_total, _ = _workspace_prediction(workspace, region, "derivative_base_" + parameter)
        _, _, _, _, _, _, base_prepared = _custom_region(
            samples, normfactors, cache, fit_templates, region, region_edges[region], base_values
        )
        base_custom_total = [sum(bins[i] for bins in base_prepared.values()) for i in range(len(fit_edges) - 1)]
        direct = workspace.var(parameter)
        if not direct:
            continue
        original = float(direct.getVal())
        step = max(1e-4, abs(original) * 1e-2)
        if direct.hasMin() and direct.hasMax():
            step = min(step, 0.25 * max(0.0, original - float(direct.getMin())))
            step = min(step, 0.25 * max(0.0, float(direct.getMax()) - original))
        if step <= 0.0:
            raise RuntimeError(f"Cannot make a symmetric in-range derivative variation for {parameter}")

        shifted_totals = []
        shifted_custom_totals = []
        for sign in (-1.0, 1.0):
            shifted = original + sign * step
            direct.setVal(shifted)
            shift_hist = pdf.createHistogram(
                f"derivative_{'minus' if sign < 0 else 'plus'}_{region}_{parameter}", variable
            )
            shift_hist.SetDirectory(0)
            shifted_totals.append([
                float(shift_hist.GetBinContent(i)) for i in range(1, shift_hist.GetNbinsX() + 1)
            ])
            shifted_values = _set_parameter_override(base_values, normfactors, parameter, shifted)
            _, _, _, _, _, _, shift_prepared = _custom_region(
                samples, normfactors, cache, fit_templates, region, region_edges[region], shifted_values
            )
            shifted_custom_totals.append([
                sum(bins[i] for bins in shift_prepared.values()) for i in range(len(fit_edges) - 1)
            ])
        direct.setVal(original)
        for i in range(len(base_total)):
            root_derivative = (shifted_totals[1][i] - shifted_totals[0][i]) / (2.0 * step)
            custom_derivative = (shifted_custom_totals[1][i] - shifted_custom_totals[0][i]) / (2.0 * step)
            rows.append({
                "candidate": variant, "parameter": parameter, "response_test": meaning,
                "region": region, "fit_bin": i + 1, "bin_low": fit_edges[i], "bin_high": fit_edges[i + 1],
                "finite_difference_step": step,
                "variation_fraction_of_parameter": step / abs(original) if original else math.nan,
                "trex_derivative": root_derivative,
                "custom_derivative": custom_derivative,
                "signed_difference": root_derivative - custom_derivative,
                "relative_difference": (
                    (root_derivative - custom_derivative) / max(abs(root_derivative), abs(custom_derivative))
                    if max(abs(root_derivative), abs(custom_derivative)) > 1e-3 else ""
                ),
            })
    if not rows:
        raise RuntimeError("No explicit workspace parameter derivatives were testable")
    return rows


def run(study: Path, settings_dir: Path, variants: tuple[str, ...] = VALIDATION_VARIANTS):
    ROOT.gROOT.SetBatch(True)
    ROOT.RooMsgService.instance().setGlobalKillBelow(ROOT.RooFit.WARNING)
    prediction_rows, derivative_rows, reports = [], [], []
    output_dir = study / "continuation/truth_predictor_validation"
    if not variants or set(variants) - set(VALIDATION_VARIANTS):
        raise ValueError(f"Unsupported validation variants: {variants}")
    for variant in variants:
        settings = settings_dir / f"{variant}.ini"
        args = comparison._settings_args(settings)
        output, result_path, correlation_path = comparison._fit_paths(settings)[1:]
        config = comparison.fit_paths.resolve_generated_config(args)
        samples, normfactors = comparison._parse_config_blocks(config)
        region_edges = _regions(config)
        chosen = _selected_regions(variant, list(region_edges))
        if any(name not in region_edges for name in chosen):
            raise RuntimeError(f"Selected validation region missing for {variant}")
        model_path = output / "RooStats" / f"{result_path.stem}_combined_{result_path.stem}_model.root"
        fit_root_path = result_path.with_suffix(".root")
        model_file = ROOT.TFile.Open(str(model_path), "READ")
        fit_file = ROOT.TFile.Open(str(fit_root_path), "READ")
        if not model_file or model_file.IsZombie() or not fit_file or fit_file.IsZombie():
            raise RuntimeError(f"Unreadable generated TREx workspace/result for {variant}")
        workspace = model_file.Get("combined")
        fit_result = fit_file.Get("RooEvaluatorWrapper")
        if not workspace or not fit_result:
            raise RuntimeError(f"Missing combined workspace or RooFitResult for {variant}")
        if int(fit_result.status()) != 0 or int(fit_result.covQual()) != 3:
            raise RuntimeError(f"Archived fit status/covariance invalid for {variant}")
        cache = comparison._RootHistCache(Path(args.postprocess_root) / "splitByPt")
        fit_templates = _FitTemplateCache(output, result_path.stem)
        observations = _workspace_data(workspace, chosen, region_edges)
        rows, metrics, scenario_values, flow_rows = _prediction_rows(
            variant, workspace, fit_result, samples, normfactors, region_edges, cache,
            fit_templates, args, output, result_path, observations
        )
        prediction_rows.extend(rows)
        if variant == variants[0]:
            all_flow_rows = flow_rows
        else:
            all_flow_rows.extend(flow_rows)
        if variant in {"R0", "W08"}:
            derivative_rows.extend(_derivative_checks(
                variant, workspace, fit_result, samples, normfactors, region_edges, cache,
                fit_templates, args, output, result_path
            ))
        for scenario, metric in metrics.items():
            reports.append({
                "candidate": variant, "scenario": scenario,
                "regions": len(chosen), "compared_bins_and_components": metric["count"],
                "maximum_absolute_prepared_prediction_difference": metric["max_abs_prepared"],
                "maximum_relative_prepared_prediction_difference": metric["max_rel_prepared"],
                "maximum_absolute_signed_source_difference": metric["max_abs_signed_source"],
                "fit_status": int(fit_result.status()), "cov_qual": int(fit_result.covQual()),
            })
        cache.files.clear()
        fit_templates.close()
        model_file.Close()
        fit_file.Close()
    _write_csv(output_dir / "prediction_comparison.csv", prediction_rows)
    _write_csv(output_dir / "derivative_comparison.csv", derivative_rows)
    _write_csv(output_dir / "scenario_summary.csv", reports)
    _write_csv(output_dir / "source_flow_audit.csv", all_flow_rows)
    _write_truth_point_outputs(study, prediction_rows)
    exact_scenarios = {"prefit", "truth", "postfit_nfonly"}
    failures = [row for row in reports if row["scenario"] in exact_scenarios and row["maximum_relative_prepared_prediction_difference"] > 2e-5]
    report = [
        "# TREx workspace prediction validation", "",
        "The saved combined workspaces were evaluated through their actual channel",
        "RooRealSumPdf models. The source-side evaluator reads the generated",
        "Sample HistoFiles/HistoNames, applies generated Sample-to-NormFactor",
        "attachments, preserves signed Sumw and Sumw2, and rebins to the exact",
        "Region Binning before comparison. The workspace `obsData` is also",
        "compared with the source pseudo-data in each fit bin.", "",
        "`prefit`, `truth`, and `postfit_nfonly` hold non-NF nuisance parameters",
        "at their workspace central values. `postfit_full` additionally sets all",
        "floating nuisance and MC-statistical parameters to the archived fit",
        "result; differences there diagnose effects absent from the current",
        "NF/SF-only prediction extractor.", "",
        "Signed source predictions remain explicit in the CSV. For each sample",
        "and region, the source projection is checked against the generated",
        "HistFactory `_orig` histogram; a separate prediction uses the exact",
        "generated `_regBin` likelihood template before applying the sample's",
        "SF/NF attachments. Negative signed source yields are never clipped in",
        "the source tables.",
        f"Exact-point maximum relative prepared-prediction agreement threshold: `2e-5`. Exact-point failures: {len(failures)}.",
        "Symmetric finite-difference derivatives (1% parameter steps, bounded",
        "inside the configured range) are evaluated in each final fitted bin for",
        "the selected b-lepton NFs/SFs, W one-charm and pair-base NFs, lb/bl NFs,",
        "and an underlying SF variation in a two-probe PCBT65 fail-category",
        "region (thereby testing the derived AntiSF response). See the numerical",
        "tables for each scenario and bin.", "",
        "## Scenario summary", "",
        "| candidate | scenario | regions | tested terms/bins | max abs prepared diff | max rel prepared diff | max abs signed-source diff |",
        "|---|---|---:|---:|---:|---:|---:|",
    ]
    for row in reports:
        report.append(
            f"| {row['candidate']} | {row['scenario']} | {row['regions']} | "
            f"{row['compared_bins_and_components']} | {row['maximum_absolute_prepared_prediction_difference']:.6g} | "
            f"{row['maximum_relative_prepared_prediction_difference']:.6g} | "
            f"{row['maximum_absolute_signed_source_difference']:.6g} |"
        )
    derivative_relative = [abs(float(row["relative_difference"])) for row in derivative_rows if row["relative_difference"] != ""]
    derivative_absolute = [abs(float(row["signed_difference"])) for row in derivative_rows]
    report += [
        "",
        "Derivative maximum absolute difference: " + f"{max(derivative_absolute):.6g}.",
        "Maximum relative difference where either derivative magnitude exceeds 1e-3: "
        + f"{max(derivative_relative):.6g}.",
        "Relative derivative differences below that response are marked unavailable.",
        "",
    ]
    if failures:
        report += ["The exact NF/SF-point validation FAILED; the provisional truth-point residuals must not be used for physics conclusions until the mismatch is resolved.", ""]
    else:
        report += ["The pre-fit, truth-reference, and NF/SF-only post-fit predictions agree with the actual TREx binned model within tolerance. Full post-fit differences quantify the omitted profiled nuisance/MC-stat response and are not described as predictor agreement.", ""]
    (output_dir / "validation_report.md").write_text("\n".join(report))
    if failures:
        raise RuntimeError(f"Truth-predictor validation failed in {len(failures)} candidate/scenario points; see {output_dir}")
    print(f"Validated saved TREx predictions in {output_dir}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--study-root", type=Path, default=STUDY)
    parser.add_argument("--settings-dir", type=Path, default=SETTINGS)
    parser.add_argument("--variants", default=",".join(VALIDATION_VARIANTS))
    args = parser.parse_args()
    variants = tuple(item.strip() for item in args.variants.split(",") if item.strip())
    run(args.study_root.resolve(), args.settings_dir.resolve(), variants)


if __name__ == "__main__":
    main()
