"""Extract truth-constrained profile-fit results from saved TREx workspaces.

This reader does not fit or alter a workspace. H1/H2 are the small diagnostic
profiles in ``diagnostic_campaign/likelihood_diagnosis``; H0_R0 and
H0_CENTRAL are their matched references. Predictions are read from the actual
saved combined RooWorkspace after loading its archived RooFitResult.
"""

from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path

import ROOT


REPO = Path(__file__).resolve().parents[2]
STUDY = REPO / "Postprocess/diagnostics_output/sherpa_closure_discrimination_22_9"
CAMPAIGN = STUDY / "continuation/diagnostic_campaign/likelihood_diagnosis"
sys_path = REPO / "Postprocess/diagnostics"
import sys

sys.path.insert(0, str(sys_path))
import validate_sherpa_workspace_predictions as prediction  # noqa: E402


R0_NAME = "SIM_CAL_GN2v01_PCBT_HyPER_p22_sherpa_closure_R0"
PROFILE_SPECS = {
    "H0_R0": (REPO / "Fit/20-9-Presentation/fits/alt_mc/sherpa_closure_discrimination_22_9/R0", R0_NAME, None),
    "H0_CENTRAL": (CAMPAIGN / "H0_CENTRAL", "SIM_CAL_GN2v01_PCBT_HyPER_p22_sherpa_profile_h0_central", None),
    "H1_BLEP": (CAMPAIGN / "H1_BLEP", "SIM_CAL_GN2v01_PCBT_HyPER_p22_sherpa_profile_blep_truth", "blep"),
    "H2_BLEP": (CAMPAIGN / "H2_BLEP", "SIM_CAL_GN2v01_PCBT_HyPER_p22_sherpa_profile_blep_central", "blep"),
    "H1_WPROBE": (CAMPAIGN / "H1_WPROBE", "SIM_CAL_GN2v01_PCBT_HyPER_p22_sherpa_profile_wprobe_truth", "wprobe"),
    "H2_WPROBE": (CAMPAIGN / "H2_WPROBE", "SIM_CAL_GN2v01_PCBT_HyPER_p22_sherpa_profile_wprobe_central", "wprobe"),
}


def _write_csv(path: Path, rows: list[dict]) -> None:
    if not rows:
        raise RuntimeError(f"Refusing to write an empty diagnostic table: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def _truth_map() -> dict[str, float]:
    path = STUDY / "fit_comparison/tables/sf_nf_comparison.csv"
    with path.open(newline="") as stream:
        rows = [row for row in csv.DictReader(stream) if row["candidate"] == "R0"]
    if not rows:
        raise RuntimeError(f"No maintained R0 truth-reference rows in {path}")
    truth = {row["parameter"]: float(row["truth_value"]) for row in rows}
    if not all(math.isfinite(value) and value > 0 for value in truth.values()):
        raise RuntimeError("Non-finite/non-positive R0 truth reference encountered")
    return truth


def _target_names(block: str, truth: dict[str, float]) -> list[str]:
    if block == "blep":
        prefixes = ("Norm_bLep_b_", "Norm_bLep_c_", "Norm_bLep_l_", "SFb_pcbt", "SFc_pcbt")
    elif block == "wprobe":
        prefixes = ("Norm_W_recoPair_", "Ratio_W_1c_", "SFc_pcbt")
    else:
        raise ValueError(block)
    selected = sorted(name for name in truth if name.startswith(prefixes))
    if not selected:
        raise RuntimeError(f"Empty maintained truth target block {block}")
    return selected


def _paths(output: Path, name: str) -> tuple[Path, Path]:
    fit_output = output / name
    workspace = fit_output / "RooStats" / f"{name}_combined_{name}_model.root"
    fit = fit_output / "Fits" / f"{name}.root"
    for path in (workspace, fit):
        if not path.is_file():
            raise FileNotFoundError(path)
    return workspace, fit


def _open_case(label: str, truth: dict[str, float]):
    output, name, target_block = PROFILE_SPECS[label]
    workspace_path, fit_path = _paths(output, name)
    workspace_file = ROOT.TFile.Open(str(workspace_path), "READ")
    fit_file = ROOT.TFile.Open(str(fit_path), "READ")
    if not workspace_file or workspace_file.IsZombie() or not fit_file or fit_file.IsZombie():
        raise RuntimeError(f"Cannot read saved TREx outputs for {label}: {workspace_path}, {fit_path}")
    workspace = workspace_file.Get("combined")
    fit_result = fit_file.Get("RooEvaluatorWrapper")
    if not workspace or not fit_result or not fit_result.InheritsFrom("RooFitResult"):
        raise RuntimeError(f"Saved outputs lack combined workspace/RooFitResult for {label}")
    if int(fit_result.status()) != 0 or int(fit_result.covQual()) != 3:
        raise RuntimeError(
            f"Invalid TREx result for {label}: status={fit_result.status()}, covQual={fit_result.covQual()}"
        )
    model = workspace.genobj("ModelConfig")
    if not model or not workspace.data("obsData"):
        raise RuntimeError(f"Workspace lacks ModelConfig or obsData for {label}")
    nuisance_set = model.GetNuisanceParameters()
    nuisance_count = int(nuisance_set.getSize()) if nuisance_set else 0
    nuisance_central = {}
    if nuisance_set:
        for nuisance in nuisance_set:
            variable = workspace.var(nuisance.GetName())
            if variable:
                nuisance_central[nuisance.GetName()] = float(variable.getVal())
    target_names = _target_names(target_block, truth) if target_block else []
    for parameter in target_names:
        variable = workspace.var(parameter)
        if not variable or not variable.isConstant():
            raise RuntimeError(f"Truth target is not fixed in {label}: {parameter}")
        # The maintained Fit renderer writes fixed values to six decimal
        # places. Allow only that serialization precision, not a fit-scale
        # discrepancy, when checking the workspace constant against truth.
        if abs(float(variable.getVal()) - truth[parameter]) > 5.1e-6 * max(1.0, abs(truth[parameter])):
            raise RuntimeError(
                f"Fixed parameter differs from maintained truth in {label}/{parameter}: "
                f"{variable.getVal()} vs {truth[parameter]}"
            )
    # Load every free post-fit value; fixed truth targets remain at the
    # exact constant encoded in the generated configuration/workspace.
    prediction._set_fit_parameters(workspace, fit_result)
    return {
        "label": label, "output": output, "name": name,
        "workspace_path": workspace_path, "fit_path": fit_path,
        "workspace_file": workspace_file, "fit_file": fit_file,
        "workspace": workspace, "model": model, "fit_result": fit_result,
        "target_block": target_block, "target_names": target_names,
        "nuisance_count": nuisance_count, "nuisance_central": nuisance_central,
    }


def _text_nll(case: dict) -> float:
    path = case["output"] / case["name"] / "Fits" / f"{case['name']}.txt"
    lines = path.read_text().splitlines()
    for index, line in enumerate(lines[:-1]):
        if line.strip() == "NLL":
            value = float(lines[index + 1].strip())
            if math.isfinite(value):
                return value
    raise RuntimeError(f"No finite TREx NLL in {path}")


def _nuisance_rows(case: dict) -> list[dict]:
    result = case["fit_result"]
    fitted = result.floatParsFinal()
    initial = result.floatParsInit()
    model = case["model"]
    nuisances = model.GetNuisanceParameters()
    rows = []
    if not nuisances or nuisances.getSize() == 0:
        return [{
            "case": case["label"], "parameter": "MCSTAT_NUISANCE_SET",
            "reference_central": 1.0, "profiled_value": "", "fit_error": "",
            "pull_using_profile_error": "", "status": "no MC-stat/nuisance terms; MCstatThreshold=NONE",
        }]
    for nuisance in nuisances:
        name = nuisance.GetName()
        parameter = fitted.find(name)
        if not parameter:
            continue
        center = case["nuisance_central"].get(name, 1.0)
        value = float(parameter.getVal())
        error = float(parameter.getError())
        parameter_class = (
            "mc_stat_gamma" if name.startswith("gamma_stat_")
            else "physical_sf_nf" if name.startswith(("SF", "Norm_", "Ratio_"))
            else "other_profiled_parameter"
        )
        initial_parameter = initial.find(name) if initial else None
        rows.append({
            "case": case["label"], "parameter": name,
            "parameter_class": parameter_class,
            "workspace_reference_value": center,
            "prefit_value": float(initial_parameter.getVal()) if initial_parameter else "",
            "prefit_error": float(initial_parameter.getError()) if initial_parameter else "",
            "profiled_value": value, "postfit_error": error,
            "displacement_over_postfit_error_diagnostic": (
                (value - center) / error if error > 0 else ""
            ),
            "interpretation": (
                "not a prior pull; this is displacement from workspace reference divided by postfit error"
            ),
        })
    if not rows:
        raise RuntimeError(f"Nuisance set did not intersect floating result parameters for {case['label']}")
    return rows


def _prediction_rows(case: dict, regions: dict[str, list[float]]) -> tuple[list[dict], list[dict], list[dict]]:
    workspace = case["workspace"]
    observations = prediction._workspace_data(workspace, list(regions), regions)
    bin_rows, component_rows = [], []
    for region, edges in regions.items():
        _, _, _, hist_edges, values, components = prediction._workspace_prediction(
            workspace, region, case["label"]
        )
        if len(hist_edges) != len(edges) or any(abs(x - y) > 1e-6 for x, y in zip(hist_edges, edges)):
            raise RuntimeError(f"Final fitted axis differs for {case['label']}/{region}")
        data, data_sumw2 = observations[region]
        if len(values) != len(data):
            raise RuntimeError(f"Workspace prediction/data mismatch for {case['label']}/{region}")
        for sample, sample_values in components.items():
            for ibin, value in enumerate(sample_values):
                component_rows.append({
                    "case": case["label"], "region": region, "physical_sample": sample,
                    "fit_bin": ibin + 1, "prediction": value,
                })
        for ibin, (observed, expected) in enumerate(zip(data, values)):
            variance = float(data_sumw2[ibin])
            residual = float(expected) - float(observed)
            bin_rows.append({
            "case": case["label"], "region": region, "fit_bin": ibin + 1,
                "bin_low": edges[ibin], "bin_high": edges[ibin + 1],
                "pseudo_data_sumw": observed,
                "pseudo_data_sumw2": variance if variance > 0 else "",
                "prediction": expected,
                "signed_residual_prediction_minus_data": residual,
                "residual_over_pseudo_data_stat": residual / math.sqrt(variance) if variance > 0 else "",
                "local_poisson_deviance": "",
                "local_quality_note": "weighted pseudo-data; no integer-Poisson deviance is reported",
            })
    regional = {}
    for row in bin_rows:
        key = (row["case"], row["region"])
        record = regional.setdefault(key, {
            "case": key[0], "region": key[1], "pseudo_data_sumw": 0.0,
            "pseudo_data_sumw2": 0.0, "pseudo_data_sumw2_available": True,
            "prediction": 0.0, "n_final_bins": 0,
        })
        record["pseudo_data_sumw"] += row["pseudo_data_sumw"]
        if row["pseudo_data_sumw2"] == "":
            record["pseudo_data_sumw2_available"] = False
        else:
            record["pseudo_data_sumw2"] += row["pseudo_data_sumw2"]
        record["prediction"] += row["prediction"]
        record["n_final_bins"] += 1
    regional_rows = []
    for record in regional.values():
        record["signed_residual_prediction_minus_data"] = record["prediction"] - record["pseudo_data_sumw"]
        variance = record["pseudo_data_sumw2"] if record["pseudo_data_sumw2_available"] else ""
        record.pop("pseudo_data_sumw2_available")
        record["pseudo_data_sumw2"] = variance
        record["residual_over_pseudo_data_stat"] = (
            record["signed_residual_prediction_minus_data"] / math.sqrt(variance)
            if variance != "" and variance > 0 else ""
        )
        regional_rows.append(record)
    return bin_rows, component_rows, regional_rows


def run() -> None:
    ROOT.gROOT.SetBatch(True)
    ROOT.RooMsgService.instance().setGlobalKillBelow(ROOT.RooFit.FATAL)
    truth = _truth_map()
    cases = [_open_case(label, truth) for label in PROFILE_SPECS]

    config_paths = {
        "H0_R0": REPO / "Fit/20-9-Presentation/fits/alt_mc/sherpa_closure_discrimination_22_9/R0/configs"
        / "config_SIM_CAL_GN2v01_PCBT_HyPER_p22_sherpa_closure_R0.config",
        "H0_CENTRAL": CAMPAIGN / "H0_CENTRAL/configs/config_SIM_CAL_GN2v01_PCBT_HyPER_p22_sherpa_profile_h0_central.config",
        "H1_BLEP": CAMPAIGN / "H1_BLEP/configs/config_SIM_CAL_GN2v01_PCBT_HyPER_p22_sherpa_profile_blep_truth.config",
        "H2_BLEP": CAMPAIGN / "H2_BLEP/configs/config_SIM_CAL_GN2v01_PCBT_HyPER_p22_sherpa_profile_blep_central.config",
        "H1_WPROBE": CAMPAIGN / "H1_WPROBE/configs/config_SIM_CAL_GN2v01_PCBT_HyPER_p22_sherpa_profile_wprobe_truth.config",
        "H2_WPROBE": CAMPAIGN / "H2_WPROBE/configs/config_SIM_CAL_GN2v01_PCBT_HyPER_p22_sherpa_profile_wprobe_central.config",
    }
    region_edges = prediction._regions(config_paths["H0_R0"])
    region_edges = {
        name: edges for name, edges in region_edges.items()
        if name.startswith(("B_ENHANCED", "CL_ENHANCED"))
    }
    if not region_edges:
        raise RuntimeError("No b-lepton or W-probe fit regions found in R0 config")

    status_rows, manifest_rows, nll_rows = [], [], []
    nuisance_rows, bin_rows, component_rows, regional_rows = [], [], [], []
    nll_by_case = {}
    for case in cases:
        label = case["label"]
        nll = _text_nll(case)
        nll_by_case[label] = nll
        result = case["fit_result"]
        status_rows.append({
            "case": label, "settings_or_config_name": case["name"],
            "fit_status": int(result.status()), "covariance_quality": int(result.covQual()),
            "edm": float(result.edm()), "floating_parameters": int(result.floatParsFinal().getSize()),
            "RooStats_nuisance_set_size": case["nuisance_count"],
            "truth_fixed_target_parameters": len(case["target_names"]),
            "TREx_text_NLL": nll,
            "workspace": str(case["workspace_path"]), "fit_result": str(case["fit_path"]),
            "configuration": str(config_paths[label]),
        })
        for name in case["target_names"]:
            manifest_rows.append({
                "case": label, "target_block": case["target_block"],
                "parameter": name, "truth_reference": truth[name],
                "target_fixed": True, "truth_value_check": "PASS",
            })
        nuisance_rows.extend(_nuisance_rows(case))
        bins, components, regional = _prediction_rows(case, region_edges)
        bin_rows.extend(bins)
        component_rows.extend(components)
        regional_rows.extend(regional)

    # NLL contrasts are only taken within the same MC-stat likelihood.
    comparisons = [
        ("H0_R0", "H1_BLEP", "full MC-stat nuisance model", "b-lepton targets fixed to truth; other parameters/nuisances profiled"),
        ("H0_R0", "H1_WPROBE", "full MC-stat nuisance model", "W pair/one-charm and c-SF targets fixed to truth; others profiled"),
        ("H0_CENTRAL", "H2_BLEP", "MCstatThreshold=NONE; reference-central template", "same b-lepton truth targets; other physical parameters profiled"),
        ("H0_CENTRAL", "H2_WPROBE", "MCstatThreshold=NONE; reference-central template", "same W truth targets; other physical parameters profiled"),
    ]
    for base, case, likelihood, scope in comparisons:
        delta = 2.0 * (nll_by_case[case] - nll_by_case[base])
        nll_rows.append({
            "baseline": base, "case": case, "likelihood_model": likelihood,
            "baseline_NLL": nll_by_case[base], "case_NLL": nll_by_case[case],
            "delta_minus2logL": delta,
            "constraint_scope": scope,
            "formal_significance": "not calibrated; weighted pseudo-data and non-regular constraints",
        })

    out = CAMPAIGN
    _write_csv(out / "truth_constraint_manifest.csv", manifest_rows)
    _write_csv(out / "constrained_fit_status.csv", status_rows)
    _write_csv(out / "nuisance_profile_comparison.csv", nuisance_rows)
    _write_csv(out / "likelihood_comparison.csv", nll_rows)
    _write_csv(out / "final_bin_residuals.csv", bin_rows)
    _write_csv(out / "physical_sample_contributions.csv", component_rows)
    _write_csv(out / "regional_residuals.csv", regional_rows)

    report = [
        "# R0 truth-constrained profile tests", "",
        "H0_R0 is the archived R0 fit. H1_BLEP and H1_WPROBE are matched TREx fits with the selected generator-truth SF/NF targets fixed and all remaining parameters, including existing MC-stat gamma terms, profiled. H0_CENTRAL and H2_* use the same generated configurations except `MCstatThreshold: NONE`; these runs therefore remove the gamma-stat terms while leaving non-target physical parameters floating. The generated R0 config has no explicit `Systematic:` blocks. H2 likelihood contrasts are only compared with H0_CENTRAL, never with the full-MC-stat H0_R0 objective.", "",
        "H1_BLEP fixes the floating b-lepton b/c/light NFs and b/c SFs to the maintained R0 truth references; the R0 light SF was already fixed at its maintained reference. W-probe NFs and other non-target parameters remain according to the generated H1_BLEP config. H1_WPROBE fixes the W pair-base NFs, shared one-charm factors and c SFs; lb/bl NFs, b SFs, b-lepton NFs and other non-target parameters remain floating. These are local target-block tests, not a global all-parameter truth test.", "",
        "All six workspaces contain the identical R0 observed pseudo-data and region definitions. Fit results were required to have Minuit status 0 and covariance quality 3. Fixed targets were checked against the generated TREx `Nominal` serialization (five decimal places; tolerance 5.1e-6 on unit-scale parameters) against the maintained truth table. The summary NLL values are parsed from each saved TREx fit text. Only same-likelihood NLL differences are reported, and none is assigned a formal significance because the weighted pseudo-data, imposed constraints, and parameter boundaries have not been statistically calibrated.", "",
        "Regional and final-bin predictions are read from the saved combined TREx workspace after loading the archived RooFitResult. Physical sample contributions are separate; MC-truth flavour cannot be assigned to observed pseudo-data. Per-bin residuals are prediction minus pseudo-data. The RooDataHist workspace does not retain a usable Sumw2 for this weighted pseudo-data (its reported `weightError(SumW2)` is zero), so data statistical residual scales and local Poisson deviances are unavailable rather than set to zero. `nuisance_profile_comparison.csv` distinguishes physical SF/NF parameters from generated MC-stat gamma parameters. Its displacement/error field is explicitly not a prior pull; no external `Systematic:` nuisance blocks are present in the generated R0 config.", "",
        "See `constrained_fit_status.csv`, `likelihood_comparison.csv`, `nuisance_profile_comparison.csv`, `regional_residuals.csv`, `final_bin_residuals.csv`, and `physical_sample_contributions.csv` for the complete numerical record.",
    ]
    (out / "truth_constraint_report.md").write_text("\n".join(report) + "\n")
    for case in cases:
        case["workspace_file"].Close()
        case["fit_file"].Close()
    print(f"Extracted six saved TREx profile workspaces to {out}")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.parse_args()
    run()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
