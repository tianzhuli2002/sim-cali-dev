#!/usr/bin/env python3
"""Run focused Asimov recovery checks for the common-support W response.

Run from Fit/ after sourcing setup.sh.  The saved candidate workspace is the
likelihood source.  Generate three Asimov cases at the nominal workspace
point: the W-response nuisance alone, the most affected SFc coordinate alone,
and both together.  The injected SFc displacement is one error from the exact
candidate fit; the W response is injected at its +1 standard-nuisance endpoint.
"""

from __future__ import annotations

import csv
import argparse
import math
import os
from collections import defaultdict
from pathlib import Path

import ROOT


FIT_DIR = Path(__file__).resolve().parents[2]
CAMPAIGN = FIT_DIR / "2026-10-16-corrected-sherpa-closure"
RESULTS = CAMPAIGN / "results"
LOGS = RESULTS / "logs"

STUDIES = {
    "sherpa": {
        "fit_id": "SIM_CAL_GN2v01_PCBT_HyPER_ttbar_sherpa_pythia_bnf3_lcl_C2_SPLIT",
        "output_dir": "ttbar_sherpa_pythia_bnf3_lcl_wconditional_msv_common_support_exact",
        "model_counts": (40, 845, 869),
        "output_prefix": "TTBAR_W_RESPONSE_INJECTION_RECOVERY",
    },
    "herwig": {
        "fit_id": "SIM_CAL_GN2v01_PCBT_HyPER_ttbar_herwig_pythia_alt",
        "output_dir": "ttbar_herwig_pythia_bnf2_lcl_wconditional_msv_common_support_exact",
        "model_counts": (40, 744, 869),
        "output_prefix": "TTBAR_W_RESPONSE_HERWIG_INJECTION_RECOVERY",
    },
}

TARGET_SFC = "SFc_pcbt85_20_40"
W_RESPONSE = "alpha_theta_W_CONDITIONAL_MSV_RESPONSE_COMMON_SUPPORT"
EXPECTED_ASIMOV_ENTRIES = 868


def require(condition: bool, message: str) -> None:
    if not condition:
        raise RuntimeError(message)


def fit_result_from(path: Path):
    root_file = ROOT.TFile.Open(str(path), "READ")
    if not root_file or root_file.IsZombie():
        raise FileNotFoundError(f"Cannot open exact W candidate fit result: {path}")
    try:
        results = []
        for key in root_file.GetListOfKeys():
            obj = root_file.Get(key.GetName())
            if obj and obj.InheritsFrom("RooFitResult"):
                results.append(obj)
        require(len(results) == 1, f"Expected one RooFitResult in {path}; found {len(results)}")
        return results[0].Clone("candidate_fit_result")
    finally:
        root_file.Close()


def active_bin_weights(data) -> dict[tuple[str, float], float]:
    """Read the observable that is active in each RooSimultaneous channel."""
    result: dict[tuple[str, float], float] = defaultdict(float)
    for index in range(int(data.numEntries())):
        row = data.get(index)
        channel = row.find("channelCat")
        require(bool(channel), f"{data.GetName()}: missing channelCat at entry {index}")
        channel_name = str(channel.getLabel())
        observable = row.find(f"obs_x_{channel_name}")
        require(
            bool(observable),
            f"{data.GetName()}: missing active observable for channel {channel_name}",
        )
        value = float(observable.getVal())
        weight = float(data.weight())
        require(
            math.isfinite(value) and math.isfinite(weight) and weight >= 0.0,
            f"{data.GetName()}:{channel_name}: non-finite or negative Asimov bin",
        )
        result[(channel_name, value)] += weight
    return dict(result)


def compare_bin_weights(
    left: dict[tuple[str, float], float],
    right: dict[tuple[str, float], float],
    *,
    context: str,
) -> tuple[float, float]:
    if left.keys() != right.keys():
        missing_left = sorted(right.keys() - left.keys())[:5]
        missing_right = sorted(left.keys() - right.keys())[:5]
        raise RuntimeError(
            f"{context}: Asimov channel/bin keys differ; "
            f"missing_left={missing_left}, missing_right={missing_right}"
        )
    differences = [abs(left[key] - right[key]) for key in left]
    return math.fsum(differences), max(differences, default=0.0)


def workspace_parts(path: Path, expected_counts: tuple[int, int, int]):
    root_file = ROOT.TFile.Open(str(path), "READ")
    if not root_file or root_file.IsZombie():
        raise FileNotFoundError(f"Cannot open exact W candidate workspace: {path}")
    workspace = root_file.Get("combined")
    model = workspace.obj("ModelConfig") if workspace else None
    pdf = workspace.pdf("simPdf") if workspace else None
    stored_asimov = workspace.data("asimovData") if workspace else None
    obs_data = workspace.data("obsData") if workspace else None
    require(bool(workspace and model and pdf), f"Missing combined/ModelConfig/simPdf in {path}")
    require(bool(stored_asimov and obs_data), f"Missing obsData/asimovData in {path}")

    poi_names = sorted(str(obj.GetName()) for obj in model.GetParametersOfInterest())
    nuisance_names = sorted(str(obj.GetName()) for obj in model.GetNuisanceParameters())
    global_names = sorted(str(obj.GetName()) for obj in model.GetGlobalObservables())
    expected_poi_count, expected_nuisance_count, expected_global_count = expected_counts
    require(len(poi_names) == expected_poi_count, f"Unexpected POI count: {len(poi_names)}")
    require(
        len(nuisance_names) == expected_nuisance_count,
        f"Unexpected nuisance count: {len(nuisance_names)}",
    )
    require(
        len(global_names) == expected_global_count,
        f"Unexpected global-observable count: {len(global_names)}",
    )
    require(TARGET_SFC in poi_names, f"Target SFc is absent from POIs: {TARGET_SFC}")
    require(W_RESPONSE in nuisance_names, f"W response nuisance is absent: {W_RESPONSE}")

    parameter_names = poi_names + nuisance_names
    parameter_values = {}
    for name in parameter_names:
        variable = workspace.var(name)
        require(bool(variable), f"Model parameter is not a RooRealVar: {name}")
        parameter_values[name] = float(variable.getVal())
    global_values = {}
    for name in global_names:
        variable = workspace.var(name)
        require(bool(variable), f"Global observable is not a RooRealVar: {name}")
        global_values[name] = float(variable.getVal())

    return (
        root_file,
        workspace,
        model,
        pdf,
        stored_asimov,
        obs_data,
        poi_names,
        nuisance_names,
        global_names,
        parameter_names,
        parameter_values,
        global_values,
    )


def asimov_at_values(
    workspace,
    model,
    parameter_names,
    values,
    global_names,
    global_values,
    name,
    expected_entries: int,
):
    parameters = ROOT.RooArgSet()
    for parameter_name in parameter_names:
        variable = workspace.var(parameter_name)
        variable.setVal(float(values[parameter_name]))
        parameters.add(variable)

    globals_for_generation = ROOT.RooArgSet()
    for global_name in global_names:
        variable = workspace.var(global_name)
        variable.setVal(float(global_values[global_name]))
        globals_for_generation.add(variable)

    data = ROOT.RooStats.AsymptoticCalculator.MakeAsimovData(
        model, parameters, globals_for_generation
    )
    require(bool(data), f"Asimov generation returned null for {name}")
    data.SetName(name)
    data.SetTitle(name)
    require(
        int(data.numEntries()) == expected_entries,
        f"Unexpected Asimov row count for {name}: {data.numEntries()}",
    )
    require(
        math.isfinite(float(data.sumEntries())) and float(data.sumEntries()) > 0.0,
        f"Invalid Asimov total for {name}: {data.sumEntries()}",
    )
    return data


def write_csv(path: Path, rows: list[dict]) -> None:
    require(bool(rows), f"Refusing to write empty result table: {path}")
    with path.open("x", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--study", choices=sorted(STUDIES), default="sherpa")
    args = parser.parse_args()
    study_name = args.study
    study = STUDIES[study_name]
    fit_id = study["fit_id"]
    trex_root = (
        Path("/data/leet/FF/campaign_outputs/sim_cali_fit_16_10")
        / study["output_dir"]
        / "trex"
    )
    workspace_path = trex_root / fit_id / "RooStats" / f"{fit_id}_combined_{fit_id}_model.root"
    fit_result_path = trex_root / fit_id / "Fits" / f"{fit_id}.root"
    summary_path = RESULTS / f"{study['output_prefix']}.csv"
    parameter_path = RESULTS / f"{study['output_prefix']}_PARAMETERS.csv"
    root_path = RESULTS / f"{study['output_prefix']}.root"
    partial_root_path = RESULTS / f"{study['output_prefix']}.partial.root"
    expected_counts = study["model_counts"]
    expected_floating_count = expected_counts[0] + expected_counts[1]

    ROOT.gROOT.SetBatch(True)
    ROOT.RooMsgService.instance().setGlobalKillBelow(ROOT.RooFit.ERROR)
    for path in (workspace_path, fit_result_path):
        require(path.is_file() and path.stat().st_size > 0, f"Required W candidate input is missing: {path}")
    for path in (summary_path, parameter_path, root_path, partial_root_path):
        require(not path.exists(), f"Refusing to overwrite W injection product: {path}")

    candidate_fit = fit_result_from(fit_result_path)
    require(
        candidate_fit.status() == 0 and candidate_fit.covQual() >= 3,
        f"Exact {study_name} common-support W fit is not healthy enough to set an SFc injection scale",
    )
    target_fit_parameter = candidate_fit.floatParsFinal().find(TARGET_SFC)
    require(bool(target_fit_parameter), f"Target SFc is absent from exact W fit: {TARGET_SFC}")
    target_error = float(target_fit_parameter.getError())
    require(math.isfinite(target_error) and target_error > 0.0, f"Invalid fitted SFc error: {target_error}")

    root_path.parent.mkdir(parents=True, exist_ok=True)
    summary_rows = []
    parameter_rows = []
    out_file = ROOT.TFile.Open(str(partial_root_path), "RECREATE")
    require(bool(out_file) and not out_file.IsZombie(), f"Cannot create injection ROOT output: {partial_root_path}")
    scenarios = (
        ("response_only", 1.0, 0.0),
        ("sfc_only", 0.0, 1.0),
        ("response_plus_sfc", 1.0, 1.0),
    )
    reference_bins = None
    baseline_check_l1 = math.nan
    baseline_check_max = math.nan

    try:
        for scenario, response_shift, sfc_error_shift in scenarios:
            print(f"Generating and fitting {scenario}...", flush=True)
            (
                input_file,
                workspace,
                model,
                pdf,
                stored_asimov,
                _obs_data,
                poi_names,
                _nuisance_names,
                global_names,
                parameter_names,
                nominal_values,
                nominal_global_values,
            ) = workspace_parts(workspace_path, expected_counts)
            try:
                require(
                    math.isclose(nominal_values[TARGET_SFC], 1.0, rel_tol=0.0, abs_tol=1e-12),
                    f"Expected nominal target SFc 1.0, found {nominal_values[TARGET_SFC]}",
                )
                require(
                    math.isclose(nominal_values[W_RESPONSE], 0.0, rel_tol=0.0, abs_tol=1e-12),
                    f"Expected nominal W response 0.0, found {nominal_values[W_RESPONSE]}",
                )

                if reference_bins is None:
                    baseline_data = asimov_at_values(
                        workspace,
                        model,
                        parameter_names,
                        nominal_values,
                        global_names,
                        nominal_global_values,
                        "nominal_asimov_validation",
                        EXPECTED_ASIMOV_ENTRIES,
                    )
                    generated_reference = active_bin_weights(baseline_data)
                    stored_reference = active_bin_weights(stored_asimov)
                    baseline_check_l1, baseline_check_max = compare_bin_weights(
                        generated_reference,
                        stored_reference,
                        context="Nominal generated versus saved Asimov data",
                    )
                    require(
                        baseline_check_l1 <= 1e-7 and baseline_check_max <= 1e-7,
                        "Nominal Asimov generation does not reproduce the saved workspace data: "
                        f"L1={baseline_check_l1}, max-bin={baseline_check_max}",
                    )
                    require(
                        math.isclose(
                            float(baseline_data.sumEntries()),
                            float(stored_asimov.sumEntries()),
                            rel_tol=0.0,
                            abs_tol=1e-7,
                        ),
                        "Nominal generated and saved Asimov totals differ",
                    )
                    reference_bins = generated_reference

                injected_values = dict(nominal_values)
                injected_values[W_RESPONSE] = nominal_values[W_RESPONSE] + response_shift
                injected_values[TARGET_SFC] = nominal_values[TARGET_SFC] + target_error * sfc_error_shift
                target_variable = workspace.var(TARGET_SFC)
                require(
                    target_variable.getMin() <= injected_values[TARGET_SFC] <= target_variable.getMax(),
                    f"Injected SFc is outside its configured range: {injected_values[TARGET_SFC]}",
                )
                injected_name = f"asimov_{scenario}"
                injected_data = asimov_at_values(
                    workspace,
                    model,
                    parameter_names,
                    injected_values,
                    global_names,
                    nominal_global_values,
                    injected_name,
                    EXPECTED_ASIMOV_ENTRIES,
                )
                injected_bins = active_bin_weights(injected_data)
                injected_l1, injected_max = compare_bin_weights(
                    injected_bins,
                    reference_bins,
                    context=f"Injected {scenario} versus nominal Asimov data",
                )
                require(
                    injected_l1 > 1e-7 and injected_max > 1e-7,
                    f"Injection {scenario} did not change the active likelihood bins",
                )

                # The generated data has its own values; reset all fit parameters
                # and auxiliary measurements to the saved nominal point before fitting.
                for parameter_name, value in nominal_values.items():
                    workspace.var(parameter_name).setVal(value)
                for global_name, value in nominal_global_values.items():
                    workspace.var(global_name).setVal(value)

                fit_result = pdf.fitTo(
                    injected_data,
                    ROOT.RooFit.Save(True),
                    ROOT.RooFit.Extended(True),
                    ROOT.RooFit.Minimizer("Minuit2", "migrad"),
                    ROOT.RooFit.Strategy(2),
                    ROOT.RooFit.MaxCalls(4_000_000),
                    ROOT.RooFit.Hesse(True),
                    ROOT.RooFit.Offset(True),
                    ROOT.RooFit.NumCPU(1),
                    ROOT.RooFit.PrintLevel(-1),
                    ROOT.RooFit.Verbose(False),
                )
                require(bool(fit_result), f"RooFit returned no result for {scenario}")
                final_parameters = fit_result.floatParsFinal()
                require(
                    int(final_parameters.getSize()) == expected_floating_count,
                    f"Unexpected floating parameter count for {scenario}: {final_parameters.getSize()}",
                )

                fitted = {}
                for name in (W_RESPONSE, *poi_names):
                    variable = final_parameters.find(name)
                    require(bool(variable), f"{scenario}: floated parameter is missing: {name}")
                    value = float(variable.getVal())
                    error = float(variable.getError())
                    require(
                        math.isfinite(value) and math.isfinite(error) and error > 0.0,
                        f"{scenario}:{name}: invalid fitted value/error {value}, {error}",
                    )
                    fitted[name] = (value, error)

                target_recovered, target_fit_error = fitted[TARGET_SFC]
                response_recovered, response_fit_error = fitted[W_RESPONSE]
                target_pull = (target_recovered - injected_values[TARGET_SFC]) / target_fit_error
                response_pull = (response_recovered - injected_values[W_RESPONSE]) / response_fit_error
                other_sf_pulls = [
                    abs((fitted[name][0] - injected_values[name]) / fitted[name][1])
                    for name in poi_names
                    if name != TARGET_SFC
                ]

                status = int(fit_result.status())
                cov_qual = int(fit_result.covQual())
                edm = float(fit_result.edm())
                nll = float(fit_result.minNll())
                print(
                    f"{scenario}: status={status} covQual={cov_qual} EDM={edm:.4g}; "
                    f"{W_RESPONSE}={response_recovered:.6g} +/- {response_fit_error:.3g} "
                    f"(injected {injected_values[W_RESPONSE]:.6g}, pull {response_pull:+.3g}); "
                    f"{TARGET_SFC}={target_recovered:.6g} +/- {target_fit_error:.3g} "
                    f"(injected {injected_values[TARGET_SFC]:.6g}, pull {target_pull:+.3g})",
                    flush=True,
                )

                summary_rows.append({
                    "scenario": scenario,
                    "injected_W_response": injected_values[W_RESPONSE],
                    "injected_SFc": injected_values[TARGET_SFC],
                    "SFc_injection_scale": target_error,
                    "SFc_injection_source": str(fit_result_path),
                    "fit_W_response": response_recovered,
                    "fit_W_response_error": response_fit_error,
                    "W_response_fit_error_pull": response_pull,
                    "fit_SFc": target_recovered,
                    "fit_SFc_error": target_fit_error,
                    "SFc_fit_error_pull": target_pull,
                    "max_abs_other_SF_fit_error_pull": max(other_sf_pulls, default=0.0),
                    "max_abs_other_SF_shift": max(
                        (abs(fitted[name][0] - injected_values[name]) for name in poi_names if name != TARGET_SFC),
                        default=0.0,
                    ),
                    "asimov_entries": int(injected_data.numEntries()),
                    "asimov_sum_weights": float(injected_data.sumEntries()),
                    "asimov_L1_change_from_nominal": injected_l1,
                    "asimov_max_bin_change_from_nominal": injected_max,
                    "floating_parameters": int(final_parameters.getSize()),
                    "fit_status": status,
                    "covQual": cov_qual,
                    "EDM": edm,
                    "NLL": nll,
                })

                for name in (W_RESPONSE, *poi_names):
                    value, error = fitted[name]
                    truth = injected_values[name]
                    parameter_rows.append({
                        "scenario": scenario,
                        "parameter": name,
                        "parameter_kind": "W_response" if name == W_RESPONSE else "SF",
                        "is_injected_coordinate": name in (W_RESPONSE, TARGET_SFC),
                        "injected_value": truth,
                        "fit_start": nominal_values[name],
                        "recovered_value": value,
                        "fit_error": error,
                        "fit_error_pull": (value - truth) / error,
                        "fit_status": status,
                        "covQual": cov_qual,
                        "EDM": edm,
                    })

                out_file.cd()
                require(injected_data.Write(injected_name) > 0, f"Failed to write Asimov data for {scenario}")
                require(fit_result.Write(f"fit_result_{scenario}") > 0, f"Failed to write fit result for {scenario}")
            finally:
                input_file.Close()

        metadata = ROOT.TNamed(
            "injection_metadata",
            f"Exact {study_name} common-support W candidate workspace; RooStats Asimov generation; "
            f"W response +1 sigma; {TARGET_SFC} one exact-candidate fit error; "
            "separate and joint injections; fit starts reset to workspace nominal values.",
        )
        out_file.cd()
        metadata.Write()
        out_file.Write()
    finally:
        out_file.Close()

    # Validate the saved ROOT products before making the final path visible.
    check_file = ROOT.TFile.Open(str(partial_root_path), "READ")
    require(bool(check_file) and not check_file.IsZombie(), f"Cannot reopen {partial_root_path}")
    try:
        for scenario, _response_shift, _sfc_error_shift in scenarios:
            data = check_file.Get(f"asimov_{scenario}")
            fit = check_file.Get(f"fit_result_{scenario}")
            require(bool(data and data.InheritsFrom("RooAbsData")), f"Missing Asimov data for {scenario}")
            require(bool(fit and fit.InheritsFrom("RooFitResult")), f"Missing RooFitResult for {scenario}")
            require(
                int(data.numEntries()) == EXPECTED_ASIMOV_ENTRIES,
                f"Wrong saved Asimov row count for {scenario}",
            )
    finally:
        check_file.Close()

    require(not root_path.exists(), f"Final injection ROOT output appeared during the run: {root_path}")
    os.replace(partial_root_path, root_path)
    write_csv(summary_path, summary_rows)
    write_csv(parameter_path, parameter_rows)

    print(
        "Nominal Asimov validation: "
        f"L1 difference={baseline_check_l1:.3g}, max-bin difference={baseline_check_max:.3g}",
        flush=True,
    )
    print(f"Wrote {summary_path}", flush=True)
    print(f"Wrote {parameter_path}", flush=True)
    print(f"Wrote {root_path}", flush=True)


if __name__ == "__main__":
    main()
