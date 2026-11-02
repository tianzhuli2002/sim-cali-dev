#!/usr/bin/env python3
"""Profile a leading topology-local SF direction in an exact product fit.

This focused identifiability diagnostic reuses serialized reference
workspaces and existing C0/C2/C3 RooFitResults; no templates are made. AZS
and AZSE profile local SFl using the C3/AZS covariance block. AZC profiles
local SFc using the shared C3/AZ SFc covariance as its scale. Run from Fit/
after sourcing setup.sh.
"""
from __future__ import annotations

import csv
import argparse
import importlib.util
import math
from pathlib import Path

import numpy as np
import ROOT


HERE = Path(__file__).resolve().parent
CAMPAIGN = HERE.parent
OUT = HERE / "NOMINAL_LOCAL_SF_PROFILE"
JOINT_PATH = HERE / "roo_joint_exact_stress.py"
RESULTS = {
    "AZS": {
        "reference_fits": {
            "C0": HERE / "roo_joint_azs_full" / "C0_AZS_RooFitResult.root",
            "C2": HERE / "roo_joint_azs_full" / "C2_AZS_RooFitResult.root",
        },
        "stress": HERE / "roo_joint_sfl_split" / "C3_AZS_RooFitResult.root",
        "covariance_prefix": "Zll_SFl_",
        "default_coordinate": "Zll_SFl_pcbt65_20_40",
        "label": "LOCAL_SFL",
        "description": "largest-variance local Z SFl eigenmode from exact C3/AZS covariance",
    },
    "AZSE": {
        "reference_fits": {
            "C0": HERE / "roo_joint_azse_minimal" / "C0_AZSE_RooFitResult.root",
        },
        "stress": HERE / "roo_joint_sfl_split" / "C3_AZS_RooFitResult.root",
        "covariance_prefix": "Zll_SFl_",
        "default_coordinate": "Zll_SFl_pcbt65_20_40",
        "label": "LOCAL_SFL",
        "description": "largest-variance local Z SFl eigenmode from exact C3/AZS covariance, profiled with the AZSE C×V+cEff model",
    },
    "AZC": {
        "reference_fits": {
            "C0": HERE / "roo_joint_azc_sf_share" / "C0_AZC_RooFitResult.root",
        },
        "stress": HERE / "roo_joint_exact_final" / "C3_AZ_RooFitResult.root",
        "covariance_prefix": "SFc_",
        "default_coordinate": "Zll_SFc_pcbt65_140_400",
        "label": "LOCAL_SFC",
        "description": "largest-variance shared SFc eigenmode from exact C3/AZ covariance, applied to local Z SFc",
    },
}


def load_joint():
    spec = importlib.util.spec_from_file_location("roo_joint_exact_stress", JOINT_PATH)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Cannot import exact fitter {JOINT_PATH}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def fit_result(path: Path):
    f = ROOT.TFile.Open(str(path), "READ")
    if not f or f.IsZombie():
        raise OSError(f"Cannot open RooFitResult source {path}")
    result = f.Get("RooFitResult")
    if not result:
        f.Close()
        raise RuntimeError(f"{path}: RooFitResult missing")
    return f, result


def result_values(result) -> dict[str, float]:
    pars = result.floatParsFinal()
    return {str(pars.at(i).GetName()): float(pars.at(i).getVal())
            for i in range(pars.getSize())}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--architecture", choices=tuple(RESULTS), default="AZS")
    parser.add_argument("--scenario", choices=("C0", "C2"), default="C0",
                        help="nominal reference or corrected Sherpa ttbar stress point")
    parser.add_argument("--coordinate", default=None,
                        help="local topology-specific SF coordinate to profile")
    parser.add_argument("--max-function-calls", type=int, default=200000)
    parser.add_argument("--output-dir", type=Path, default=OUT)
    args = parser.parse_args()
    mode_config = RESULTS[args.architecture]
    profile_coordinate = args.coordinate or mode_config["default_coordinate"]
    reference_path = mode_config["reference_fits"].get(args.scenario)
    if reference_path is None:
        raise ValueError(f"No retained {args.scenario}/{args.architecture} fit is available")

    ROOT.gErrorIgnoreLevel = ROOT.kWarning
    ROOT.RooMsgService.instance().setGlobalKillBelow(ROOT.RooFit.WARNING)
    joint = load_joint()
    paths = joint.default_paths()
    truths = joint.load_truths()
    tt = joint.open_model("tt_reference_fit", paths["tt_reference"])
    z = joint.open_model("z_powheg_fit", paths["z_powheg"])
    tt_data = joint.open_model("tt_reference_data", paths["tt_reference"])
    z_data = joint.open_model("z_powheg_data", paths["z_powheg"])
    reference_file, reference_fit = fit_result(reference_path)
    c3_file, c3 = fit_result(mode_config["stress"])
    opened = [tt, z, tt_data, z_data]
    try:
        for model in (*opened,):
            joint.set_reference(model)
        tt_sfs = joint.sf_vars(tt)
        z_sfs = joint.sf_vars(z)
        if set(tt_sfs) != set(z_sfs):
            raise RuntimeError("TT and Z workspaces have different SF coordinates")
        shared = {}
        for name in sorted(tt_sfs):
            lo = max(float(tt_sfs[name].getMin()), float(z_sfs[name].getMin()))
            hi = min(float(tt_sfs[name].getMax()), float(z_sfs[name].getMax()))
            shared[name] = ROOT.RooRealVar(name, name, 1.0, lo, hi)
        joint.prepare_model(tt, shared, args.architecture, True)
        joint.prepare_model(z, shared, args.architecture, False,
                            z_c_eff_truth=truths[1].get("Powheg", {}))

        tt_data_models = {"tt_reference": tt_data}
        data_tt, data_z, _, _ = joint.choose_data(
            args.scenario, tt_data_models, {"z_powheg": z_data}, tt, z)
        nll_tt = joint.make_nll(tt, data_tt)
        nll_z = joint.make_nll(z, data_z)
        nlls = ROOT.RooArgList()
        nlls.add(nll_tt)
        nlls.add(nll_z)
        nll = ROOT.RooAddition(f"joint_profile_{args.scenario}_{args.architecture}",
                               f"{args.scenario} {args.architecture} profile NLL", nlls)

        fit_vars = {}
        for model in (tt, z):
            fit_vars.update(joint.vars_by_name(model["ws"].allVars()))
            fit_vars.update({v.GetName(): v for v in model.get("z_local_sfs", {}).values()})
        fit_vars.update(shared)
        reference_values = result_values(reference_fit)
        missing = sorted(set(reference_values) - set(fit_vars))
        if missing:
            raise RuntimeError(f"Reference result variables absent from profile model: {missing[:10]}")
        for name, value in reference_values.items():
            fit_vars[name].setVal(value)
            fit_vars[name].setConstant(False)
        nll_base = float(nll.getVal())

        # Select the largest-variance SF direction in the retained stress-fit
        # covariance. AZS/AZSE use its local SFl block; AZC uses the shared SFc
        # block as the coordinate scale because no C3/AZC fit is retained.
        pars3 = c3.floatParsFinal()
        names3 = [str(pars3.at(i).GetName()) for i in range(pars3.getSize())]
        ids = [i for i, name in enumerate(names3)
               if name.startswith(mode_config["covariance_prefix"])]
        if len(ids) != 20:
            raise RuntimeError(f"Expected 20 covariance coordinates for {args.architecture}, got {len(ids)}")
        cov3 = c3.covarianceMatrix()
        block = np.asarray([[float(cov3[i][j]) for j in ids] for i in ids], dtype=float)
        eigenvalues, eigenvectors = np.linalg.eigh(block)
        if not np.all(np.isfinite(eigenvalues)) or eigenvalues[-1] <= 0:
            raise RuntimeError(f"{args.architecture} stress covariance has no positive finite mode")
        sigma = math.sqrt(float(eigenvalues[-1]))
        mode = eigenvectors[:, -1]
        mode_rows = [(names3[index], float(mode[k])) for k, index in enumerate(ids)]
        mode_rows.sort(key=lambda pair: abs(pair[1]), reverse=True)
        leading_local_name = (mode_rows[0][0] if mode_rows[0][0].startswith("Zll_")
                              else "Zll_" + mode_rows[0][0])
        if leading_local_name != profile_coordinate or abs(mode_rows[0][1]) < 0.99:
            raise RuntimeError(f"Expected one-coordinate weakest mode; observed {mode_rows[:3]}")

        target = fit_vars.get(profile_coordinate)
        if not target:
            raise RuntimeError(f"Profile coordinate {profile_coordinate} missing")
        center = float(target.getVal())
        outputs = []
        for sign in (-1, 1):
            # Re-seed every point at the retained scenario minimum, then condition on
            # one standard deviation along the selected stress-covariance mode.
            for name, value in reference_values.items():
                fit_vars[name].setVal(value)
                fit_vars[name].setConstant(False)
            target.setVal(center + sign * sigma)
            target.setConstant(True)
            start_nll = float(nll.getVal())
            minimizer = ROOT.RooMinimizer(nll)
            minimizer.setPrintLevel(-1)
            minimizer.setStrategy(1)
            minimizer.setMaxFunctionCalls(args.max_function_calls)
            minimizer.optimizeConst(2)
            status = int(minimizer.minimize("Minuit2", "migrad"))
            profile_nll = float(nll.getVal())
            profile = minimizer.save(f"profile_{'plus' if sign > 0 else 'minus'}_one_sigma",
                                     f"{args.scenario} {args.architecture} local-SF mode profile point")
            result_path = args.output_dir / f"{args.scenario}_{args.architecture}_weakest_{mode_config['label']}_{'plus' if sign > 0 else 'minus'}1sigma.root"
            args.output_dir.mkdir(parents=True, exist_ok=True)
            output_file = ROOT.TFile.Open(str(result_path), "RECREATE")
            if not output_file or output_file.IsZombie():
                raise OSError(f"Cannot create {result_path}")
            profile.Write("RooFitResult")
            output_file.Close()
            outputs.append({
                "method": "EXACT conditional RooFit product-NLL profile",
                "scenario": args.scenario,
                "architecture": args.architecture,
                "profile_mode": mode_config["description"],
                "dominant_coordinate": profile_coordinate,
                "dominant_mode_component": mode_rows[0][1],
                "profile_sigma_SF": sigma,
                "profile_sign": sign,
                "fixed_value": float(target.getVal()),
                "reference_fit_value": center,
                "nll_at_start": start_nll,
                "profile_nll": profile_nll,
                "delta_nll_from_reference_fit": profile_nll - nll_base,
                "migrad_status": status,
                "profile_hesse": "not run for conditional profile points",
                "n_floating_profile_parameters": int(profile.floatParsFinal().getSize()),
                "result": str(result_path),
            })
            print(f"sign={sign:+d} fixed={target.getVal():.6f} NLL={profile_nll:.8f} "
                  f"delta={profile_nll-nll_base:.6f} migrad={status}", flush=True)
        args.output_dir.mkdir(parents=True, exist_ok=True)
        table_path = args.output_dir / f"{args.scenario}_{args.architecture}_WEAK_{mode_config['label']}_PROFILE.csv"
        with table_path.open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(outputs[0]))
            writer.writeheader()
            writer.writerows(outputs)
        mode_path = args.output_dir / f"{args.scenario}_{args.architecture}_WEAK_{mode_config['label']}_PROFILE_MODE.csv"
        with mode_path.open("w", newline="") as stream:
            writer = csv.writer(stream)
            writer.writerow(("fit_parameter_name", "eigenvector_component"))
            writer.writerows(mode_rows)
        print(f"reference NLL={nll_base:.8f}; weak-mode sigma={sigma:.6f}; "
              f"top component={mode_rows[0]}; outputs={args.output_dir}", flush=True)
    finally:
        for model in opened:
            model["file"].Close()
        reference_file.Close()
        c3_file.Close()


if __name__ == "__main__":
    main()
