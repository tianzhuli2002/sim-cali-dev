"""Compare target-parameter covariance from completed Sherpa TREx fits.

The covariance submatrix is extracted from the full RooFitResult, after all
other floating SFs, NFs, nuisance and MC-statistical parameters are profiled.
Positive SF/NF coordinates are transformed to fractional (log-linear)
coordinates before defining the fixed R0 weak direction.
"""

from __future__ import annotations

import argparse
import csv
import math
import re
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import ROOT
import yaml

from config_tools import arguments_utils, fit_paths


REPO = Path(__file__).resolve().parents[2]
DEFAULT_STUDY = REPO / "Postprocess/diagnostics_output/sherpa_closure_discrimination_22_9"
DEFAULT_SETTINGS = REPO / "Fit/20-9-Presentation/settings/alt_mc/sherpa_closure_discrimination_22_9"
VARIANTS = ("R0", "B65", "B70", "B65_70", "W08", "G6_MORE", "C90_08")
SF_PATTERN_PREFIXES = ("SFb_pcbt", "SFc_pcbt")


def _settings_args(path: Path):
    parser = arguments_utils.parser_arguments()
    namespace = parser.parse_args(["--settings", str(path)])
    return arguments_utils.args_from_config(namespace, parser)


def _load_fit(name: str, settings: Path):
    args = _settings_args(settings)
    output = fit_paths.resolve_trex_output_dir(args, must_exist=True)
    result_path = fit_paths.resolve_fit_result_file(args, must_exist=True)
    fit_root = result_path.with_suffix(".root")
    if not fit_root.is_file():
        raise FileNotFoundError(f"Missing RooFitResult file: {fit_root}")
    source = ROOT.TFile.Open(str(fit_root), "READ")
    if not source or source.IsZombie():
        raise RuntimeError(f"Cannot open RooFitResult file: {fit_root}")
    result = source.Get("RooEvaluatorWrapper")
    if not result or not result.InheritsFrom("RooFitResult"):
        raise RuntimeError(f"No RooFitResult named RooEvaluatorWrapper in {fit_root}")
    parameters = result.floatParsFinal()
    names, values, errors = [], [], []
    for parameter in parameters:
        names.append(parameter.GetName())
        values.append(float(parameter.getVal()))
        errors.append(float(parameter.getError()))
    raw_covariance = result.covarianceMatrix()
    covariance = np.array(
        [[float(raw_covariance[i][j]) for j in range(len(names))] for i in range(len(names))],
        dtype=float,
    )
    if covariance.shape != (len(names), len(names)) or not np.all(np.isfinite(covariance)):
        raise RuntimeError(f"Invalid full covariance in {fit_root}")
    correlation_path = output / "CorrelationMatrix.yaml"
    if not correlation_path.is_file():
        raise FileNotFoundError(f"Missing full archived correlation matrix: {correlation_path}")
    with correlation_path.open() as handle:
        archived = yaml.load(handle, Loader=getattr(yaml, "CSafeLoader", yaml.SafeLoader))
    if isinstance(archived, list) and len(archived) == 2:
        archived = {
            "parameters": archived[0]["parameters"],
            "correlation_rows": archived[1]["correlation_rows"],
        }
    archived_names = list(archived["parameters"])
    archived_rows = archived["correlation_rows"]
    def canonical(parameter: str) -> str:
        return parameter.replace("gamma_stat_", "stat_", 1) if parameter.startswith("gamma_stat_") else parameter

    archived_canonical = [canonical(parameter) for parameter in archived_names]
    fit_canonical = [canonical(parameter) for parameter in names]
    if set(archived_canonical) != set(fit_canonical):
        raise RuntimeError(f"Archived correlation parameter inventory disagrees with RooFitResult for {name}")
    if len(archived_rows) != len(names) or any(len(row) != len(names) for row in archived_rows):
        raise RuntimeError(f"Archived correlation matrix has wrong dimensions for {name}")
    raw_correlation = result.correlationMatrix()
    matrix_correlations = np.array(
        [[float(raw_correlation[i][j]) for j in range(len(names))] for i in range(len(names))],
        dtype=float,
    )
    archived_index = {parameter: index for index, parameter in enumerate(archived_canonical)}
    order = [archived_index[parameter] for parameter in fit_canonical]
    archived_correlations = np.asarray(archived_rows, dtype=float)[np.ix_(order, order)]
    max_corr_difference = float(np.max(np.abs(matrix_correlations - archived_correlations)))
    # TREx writes the archived YAML correlations with limited decimal
    # precision; a 6e-4 allowance covers its largest 0.5e-3 rounding.
    if max_corr_difference > 6e-4:
        raise RuntimeError(f"Full RooFitResult/archived correlation mismatch for {name}: {max_corr_difference}")
    return {
        "name": name,
        "settings": settings,
        "output": output,
        "result_path": result_path,
        "fit_root": fit_root,
        "status": int(result.status()),
        "cov_qual": int(result.covQual()),
        "names": names,
        "values": np.asarray(values),
        "errors": np.asarray(errors),
        "covariance": covariance,
        "full_float_count": len(names),
        "max_archived_correlation_difference": max_corr_difference,
    }


def _block_parameters(names: list[str], block: str) -> list[str]:
    if block == "blep_nf_sf":
        return [
            name for name in names
            if name.startswith(("Norm_bLep_b_", "Norm_bLep_c_", "Norm_bLep_l_", *SF_PATTERN_PREFIXES))
        ]
    if block == "wprobe_nf_sf":
        return [
            name for name in names
            if name.startswith((
                "Ratio_W_1c_", "Norm_W_recoPair_", "Norm_W_lb_", "Norm_W_bl_",
                "mu_W_ll_", "mu_W_lc_", "mu_W_cl_", *SF_PATTERN_PREFIXES,
            ))
        ]
    raise ValueError(block)


def _native_pt_parameters(names: list[str], block: str, low: int, high: int) -> list[str]:
    pt = f"{low}_{high}"
    if block == "blep":
        b_nf_pt = "20_60" if low in {20, 40} else pt
        return [
            name for name in names
            if (name.startswith("Norm_bLep_b_") and name.endswith("_" + b_nf_pt))
            or (name.startswith(("Norm_bLep_c_", "Norm_bLep_l_", "SFb_pcbt", "SFc_pcbt")) and name.endswith("_" + pt))
        ]
    if block == "wprobe":
        ratio_pt = "c20_40" if (low, high) == (20, 40) else "c40_140" if (low, high) in {(40, 60), (60, 140)} else "c140_400"
        selected = []
        for name in names:
            if name.startswith(("SFb_pcbt", "SFc_pcbt")) and name.endswith("_" + pt):
                selected.append(name)
            elif name.startswith("Ratio_W_1c_") and name.endswith("_" + ratio_pt):
                selected.append(name)
            elif name.startswith("Norm_W_recoPair_"):
                match = re.search(r"_lead(\d+_\d+)_sub(\d+_\d+)$", name)
                if match and pt in match.groups():
                    selected.append(name)
            elif name.startswith(("Norm_W_lb_", "Norm_W_bl_", "mu_W_ll_", "mu_W_lc_", "mu_W_cl_")):
                match = re.search(r"_(\d+_\d+)_(\d+_\d+)$", name)
                if match and pt in match.groups():
                    selected.append(name)
        return selected
    raise ValueError(block)


def _target_covariance(fit: dict, parameters: list[str]):
    full_index = {name: index for index, name in enumerate(fit["names"])}
    absent = [name for name in parameters if name not in full_index]
    if absent:
        raise RuntimeError(f"{fit['name']} is missing target float parameters: {absent[:5]}")
    indices = [full_index[name] for name in parameters]
    values = fit["values"][indices]
    if np.any(~np.isfinite(values)) or np.any(values <= 0):
        bad = [(name, float(value)) for name, value in zip(parameters, values) if not math.isfinite(value) or value <= 0]
        raise RuntimeError(f"Log-scaled target requires positive finite fit values: {bad[:5]}")
    covariance = fit["covariance"][np.ix_(indices, indices)]
    fractional = covariance / np.outer(values, values)
    return values, covariance, fractional


def _write_csv(path: Path, rows: list[dict], fields: list[str] | None = None):
    if not rows:
        raise RuntimeError(f"Refusing to write empty covariance output: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = fields or list(rows[0])
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def _read_sf_nf_summary(study: Path) -> dict[tuple[str, str], dict[str, str]]:
    path = study / "fit_comparison/tables/sf_nf_comparison.csv"
    with path.open(newline="") as handle:
        rows = csv.DictReader(handle)
        return {(row["candidate"], row["parameter"]): row for row in rows}


def _read_variant_summary(study: Path) -> dict[str, dict[str, str]]:
    path = study / "fit_comparison/tables/fit_variant_summary.csv"
    with path.open(newline="") as handle:
        return {row["candidate"]: row for row in csv.DictReader(handle)}


def _write_heatmap(path: Path, matrix: np.ndarray, labels: list[str], title: str):
    size = len(labels)
    fig, ax = plt.subplots(figsize=(max(9, size * 0.12), max(8, size * 0.12)))
    image = ax.imshow(matrix, cmap="coolwarm", vmin=-1, vmax=1, interpolation="nearest", aspect="auto")
    ax.set_title(title)
    if size <= 45:
        ax.set_xticks(range(size), labels, rotation=90, fontsize=6)
        ax.set_yticks(range(size), labels, fontsize=6)
    else:
        ax.set_xticks([])
        ax.set_yticks([])
    fig.colorbar(image, ax=ax, label="Correlation")
    fig.tight_layout()
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=160)
    plt.close(fig)


def run(study: Path, settings_dir: Path):
    ROOT.gROOT.SetBatch(True)
    ROOT.RooMsgService.instance().setGlobalKillBelow(ROOT.RooFit.WARNING)
    output = study / "continuation/parameter_degeneracies"
    plot_dir = output / "target_correlation_plots"
    fits = {
        name: _load_fit(name, settings_dir / f"{name}.ini")
        for name in VARIANTS
    }
    fit_rows = []
    for fit in fits.values():
        fit_rows.append({
            "candidate": fit["name"], "fit_status": fit["status"],
            "cov_qual": fit["cov_qual"], "full_float_count": fit["full_float_count"],
            "max_archived_correlation_difference": fit["max_archived_correlation_difference"],
            "fit_result": str(fit["fit_root"]),
        })
        if fit["status"] != 0 or fit["cov_qual"] != 3:
            raise RuntimeError(f"Invalid archived fit status for {fit['name']}: {fit['status']}/{fit['cov_qual']}")
    _write_csv(output / "fit_result_validation.csv", fit_rows)

    summary = _read_sf_nf_summary(study)
    covariance_rows, target_rows, direction_rows, metric_rows = [], [], [], []
    native_pt_covariance_rows, native_pt_direction_rows, native_pt_metric_rows = [], [], []
    report_blocks = []
    for block in ("blep_nf_sf", "wprobe_nf_sf"):
        parameters = _block_parameters(fits["R0"]["names"], block)
        if not parameters:
            raise RuntimeError(f"No target parameters identified in block {block}")
        target_parameter_set = set(parameters)
        values0, cov0, frac0 = _target_covariance(fits["R0"], parameters)
        eigvals0, eigvecs0 = np.linalg.eigh(frac0)
        scale = max(float(np.max(np.abs(eigvals0))), 1.0)
        if float(eigvals0[0]) < -1e-8 * scale:
            raise RuntimeError(f"R0 {block} fractional covariance is not positive semidefinite: {eigvals0[0]}")
        weak = eigvecs0[:, -1]
        if weak[np.argmax(np.abs(weak))] < 0:
            weak = -weak
        positive = eigvals0[eigvals0 > 1e-12 * scale]
        condition = float(positive[-1] / positive[0]) if len(positive) else math.inf
        baseline_variance = float(weak @ frac0 @ weak)
        _write_heatmap(plot_dir / f"R0_{block}_correlation.png", frac0 / np.sqrt(np.outer(np.diag(frac0), np.diag(frac0))), parameters, f"R0 {block}: fractional-parameter correlation")

        report_blocks.append(
            f"### {block}\n\n- Target dimension: {len(parameters)} floating parameters.\n"
            f"- All {fits['R0']['full_float_count']} floating fit parameters (including nuisance and MC-stat terms) are present in the source covariance; taking this target submatrix is the marginal/profiled target covariance, not an independent prior.\n"
            f"- Fractional/log-linear covariance condition number on positive eigenvalues: `{condition:.6g}`; largest-eigenvalue baseline weak-direction variance: `{baseline_variance:.6g}`.\n"
        )

        for candidate, fit in fits.items():
            missing = target_parameter_set - set(fit["names"])
            if missing:
                raise RuntimeError(f"{candidate} does not have the same {block} target parameters: {sorted(missing)[:5]}")
            values, covariance, fractional = _target_covariance(fit, parameters)
            eigvals, eigvecs = np.linalg.eigh(fractional)
            eig_scale = max(float(np.max(np.abs(eigvals))), 1.0)
            min_eigen = float(eigvals[0])
            if min_eigen < -1e-8 * eig_scale:
                raise RuntimeError(f"{candidate} {block} covariance is not positive semidefinite: {min_eigen}")
            projected = float(weak @ fractional @ weak)
            candidate_weak = eigvecs[:, -1]
            rotation = math.degrees(math.acos(min(1.0, max(0.0, abs(float(weak @ candidate_weak))))))
            positive_eig = eigvals[eigvals > 1e-12 * eig_scale]
            candidate_condition = float(positive_eig[-1] / positive_eig[0]) if len(positive_eig) else math.inf
            metric_rows.append({
                "candidate": candidate, "block": block,
                "target_dimension": len(parameters),
                "full_float_count": fit["full_float_count"],
                "fixed_R0_weak_direction_sigma": math.sqrt(max(projected, 0.0)),
                "R_weak_vs_R0": math.sqrt(projected / baseline_variance) if baseline_variance > 0 else math.nan,
                "largest_fractional_sigma": math.sqrt(max(float(eigvals[-1]), 0.0)),
                "weak_direction_rotation_deg": rotation,
                "min_fractional_covariance_eigenvalue": min_eigen,
                "fractional_covariance_condition_number": candidate_condition,
                "interpretation": "full-fit profiled covariance on the common fitted alternative sample; observed precision, not generator-bias or Asimov forecast",
            })
            correlation = fractional / np.sqrt(np.outer(np.diag(fractional), np.diag(fractional)))
            for i, left in enumerate(parameters):
                fit_row = summary.get((candidate, left), {})
                target_rows.append({
                    "candidate": candidate, "block": block, "parameter": left,
                    "fit_value": float(values[i]),
                    "fit_uncertainty": float(math.sqrt(max(covariance[i, i], 0.0))),
                    "fractional_uncertainty": float(math.sqrt(max(fractional[i, i], 0.0))),
                    "weak_direction_component": float(weak[i]),
                    "fit_minus_truth": fit_row.get("fit_minus_truth", ""),
                    "fit_over_truth": fit_row.get("fit_over_truth", ""),
                })
                for j, right in enumerate(parameters):
                    covariance_rows.append({
                        "candidate": candidate, "block": block,
                        "parameter_a": left, "parameter_b": right,
                        "covariance": float(covariance[i, j]),
                        "fractional_log_linear_covariance": float(fractional[i, j]),
                        "correlation": float(correlation[i, j]),
                    })
            if candidate == "R0":
                direction_rows.extend({
                    "block": block, "parameter": name,
                    "fractional_weak_direction_component": float(weak[i]),
                    "R0_value": float(values[i]),
                    "R0_fractional_uncertainty": float(math.sqrt(max(fractional[i, i], 0.0))),
                    "R0_fit_minus_truth": summary.get(("R0", name), {}).get("fit_minus_truth", ""),
                    "R0_fit_over_truth": summary.get(("R0", name), {}).get("fit_over_truth", ""),
                } for i, name in enumerate(parameters))
        report_blocks.append("| candidate | `R_weak` | weak-direction rotation | max fractional sigma |\n|---|---:|---:|---:|")
        for row in metric_rows:
            if row["block"] == block:
                report_blocks.append(
                    f"| {row['candidate']} | {row['R_weak_vs_R0']:.4f} | "
                    f"{row['weak_direction_rotation_deg']:.1f}° | {row['largest_fractional_sigma']:.4f} |"
                )
        report_blocks.append("")

    # The global largest-variance vector can be dominated by an unrelated
    # high-pT direction. Repeat the fixed-vector comparison in pT-local target
    # blocks, while retaining the full simultaneous covariance so every other
    # pT, NF, SF, nuisance and MC-statistical term remains profiled.
    for scope in ("blep", "wprobe"):
        for low, high in ((20, 40), (40, 60), (60, 140), (140, 400)):
            parameters = _native_pt_parameters(fits["R0"]["names"], scope, low, high)
            if len(parameters) < 2:
                raise RuntimeError(f"Too few {scope} target parameters in pT {low}-{high}: {parameters}")
            values0, cov0, frac0 = _target_covariance(fits["R0"], parameters)
            eigvals0, eigvecs0 = np.linalg.eigh(frac0)
            scale0 = max(float(np.max(np.abs(eigvals0))), 1.0)
            if float(eigvals0[0]) < -1e-8 * scale0:
                raise RuntimeError(f"R0 {scope} {low}-{high} covariance is not positive semidefinite")
            weak = eigvecs0[:, -1]
            if weak[np.argmax(np.abs(weak))] < 0:
                weak = -weak
            variance0 = float(weak @ frac0 @ weak)
            for i, parameter in enumerate(parameters):
                native_pt_direction_rows.append({
                    "scope": scope, "native_pt": f"{low}-{high}", "parameter": parameter,
                    "fractional_weak_direction_component": float(weak[i]),
                    "R0_value": float(values0[i]),
                    "R0_fractional_uncertainty": float(math.sqrt(max(frac0[i, i], 0.0))),
                })
            for candidate, fit in fits.items():
                values, covariance, fractional = _target_covariance(fit, parameters)
                eigvals = np.linalg.eigvalsh(fractional)
                scale = max(float(np.max(np.abs(eigvals))), 1.0)
                if float(eigvals[0]) < -1e-8 * scale:
                    raise RuntimeError(f"{candidate} {scope} {low}-{high} covariance is not positive semidefinite")
                variance = float(weak @ fractional @ weak)
                correlation = fractional / np.sqrt(np.outer(np.diag(fractional), np.diag(fractional)))
                native_pt_metric_rows.append({
                    "candidate": candidate, "scope": scope, "native_pt": f"{low}-{high}",
                    "target_dimension": len(parameters),
                    "fixed_R0_weak_direction_sigma": math.sqrt(max(variance, 0.0)),
                    "R_weak_vs_R0": math.sqrt(variance / variance0) if variance0 > 0 else math.nan,
                    "largest_fractional_sigma": math.sqrt(max(float(eigvals[-1]), 0.0)),
                    "interpretation": "marginal block of full simultaneous covariance; observed precision, not generator bias or Asimov forecast",
                })
                for i, left in enumerate(parameters):
                    for j, right in enumerate(parameters):
                        native_pt_covariance_rows.append({
                            "candidate": candidate, "scope": scope, "native_pt": f"{low}-{high}",
                            "parameter_a": left, "parameter_b": right,
                            "covariance": float(covariance[i, j]),
                            "fractional_log_linear_covariance": float(fractional[i, j]),
                            "correlation": float(correlation[i, j]),
                        })

    _write_csv(output / "full_covariance.csv", covariance_rows)
    _write_csv(output / "target_blocks.csv", target_rows)
    _write_csv(output / "baseline_weak_directions.csv", direction_rows)
    _write_csv(output / "candidate_profiled_metrics.csv", metric_rows)
    _write_csv(output / "native_pt_target_covariance.csv", native_pt_covariance_rows)
    _write_csv(output / "native_pt_weak_directions.csv", native_pt_direction_rows)
    _write_csv(output / "native_pt_profiled_metrics.csv", native_pt_metric_rows)
    fit_summary = _read_variant_summary(study)
    candidate_metric_rows = []
    for row in native_pt_metric_rows:
        summary_row = fit_summary[row["candidate"]]
        candidate_metric_rows.append({
            **row,
            "fit_status": summary_row["fit_status"],
            "max_abs_b_sf_delta": summary_row["max_abs_b_sf_delta"],
            "max_abs_c_sf_delta": summary_row["max_abs_c_sf_delta"],
            "max_abs_l_sf_delta": summary_row["max_abs_l_sf_delta"],
            "max_abs_sf_pull": summary_row["max_abs_sf_pull"],
            "selection_interpretation": (
                "tested completed fit; compare precision and observed generator closure separately"
            ),
        })
    candidate_dir = study / "continuation/candidate_information/evaluator_validation"
    candidate_dir.mkdir(parents=True, exist_ok=True)
    _write_csv(candidate_dir / "all_candidate_metrics.csv", candidate_metric_rows)
    tested = sorted({row["candidate"] for row in candidate_metric_rows})
    evaluator_report = [
        "# Fit-aware candidate evaluator: validation and limits", "",
        "For these already completed candidate fits, the decision-quality precision evaluator is the target block extracted from the actual archived TREx RooFitResult covariance. Each RooFitResult contains the inverse full-fit Hessian, including all other SF/NF parameters, nuisance parameters and MC-statistical terms; target uncertainties are therefore profiled by the complete likelihood. No baseline covariance is added as an external prior, so baseline event information is not counted twice.",
        "Positive target SF/NF values are compared in fractional/log-linear coordinates. The fixed vector is the largest-variance eigenvector of the R0 pT-local target covariance and is held fixed for all candidates in the same pT scope. `R_weak = sqrt(v^T C_candidate v / v^T C_R0 v)`. Values below one indicate smaller observed fitted uncertainty along that fixed direction.",
        "The outputs are an exact post-fit covariance comparison for the completed likelihoods, not a pre-fit forecast for unrun thresholds. They do not establish generator robustness: closure columns are observed alternative-sample fit deviations, kept separately. `candidate_information/all_candidate_metrics.csv` joins the measured precision metrics with those fit-closure summaries.",
        "No local independent-Poisson Fisher approximation is used to rank score scans. A design-time evaluator for arbitrary scan thresholds and an Asimov covariance cross-check have not been validated, so broad threshold tables remain source-level pre-screens only.",
        "The 1e-8 relative negative-eigenvalue check is diagnostic only; the code does not regularise eigenvalues or use a pseudoinverse. Full covariance/correlation inventories and fixed R0 direction vectors are retained in `parameter_degeneracies/`.",
        "",
        "## Completed candidate inventory", "",
        "| candidate | fitted | candidate regions replaced | covariance source |", "|---|---|---|---|",
    ]
    for candidate in tested:
        inventory_path = study / "fit_comparison/fit_inventory.csv"
        status = "completed archived fit"
        if inventory_path.is_file():
            with inventory_path.open(newline="") as handle:
                inventory = {row["candidate"]: row for row in csv.DictReader(handle)}
            if candidate in inventory:
                status = inventory[candidate].get("status", status)
        evaluator_report.append(
            f"| {candidate} | {status} | see `fit_comparison/fit_inventory.csv` | full profiled RooFitResult covariance |"
        )
    evaluator_report += [
        "",
        "A candidate is not declared a physics improvement from a smaller covariance alone. It must also preserve child statistics, truth-point adequacy and cross-generator response. No generated-but-unfitted candidate is assigned a covariance result.",
        "",
    ]
    (candidate_dir / "validation_report.md").write_text("\n".join(evaluator_report))
    report = [
        "# Sherpa full-fit target covariance comparison", "",
        "Source: archived TREx `RooFitResult` covariance matrices. The tested",
        "fits use the same Sherpa nominal and Pythia alternative pseudo-data",
        "sample. The target covariance is the marginal block of the inverse full",
        "fit Hessian, so every other floating SF/NF, nuisance and MC-statistical",
        "parameter is profiled. No covariance is added as an external prior.", "",
        "All target coordinates are positive SF/NF values and are transformed",
        "linearly in log space (`delta log(theta) ~= delta theta/theta`). For each",
        "target block, the largest-eigenvalue R0 vector is fixed across candidates.",
        "`R_weak = sqrt(v^T C_candidate v / v^T C_R0 v)`. This is observed full-fit",
        "precision under the actual alternative sample, not an expected Asimov",
        "forecast and not a closure metric. Eigenvalues are checked without",
        "regularisation; materially non-positive numerical directions cause failure.", "",
        f"Fit statuses/covariance qualities are in `fit_result_validation.csv`.", "",
        *report_blocks,
    ]
    (output / "parameter_direction_report.md").write_text("\n".join(report) + "\n")
    print(f"Wrote full target covariance comparison to {output}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--study-root", type=Path, default=DEFAULT_STUDY)
    parser.add_argument("--settings-dir", type=Path, default=DEFAULT_SETTINGS)
    args = parser.parse_args()
    run(args.study_root.resolve(), args.settings_dir.resolve())


if __name__ == "__main__":
    main()
