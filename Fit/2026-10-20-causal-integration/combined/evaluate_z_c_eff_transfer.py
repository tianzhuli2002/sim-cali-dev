#!/usr/bin/env python3
"""Evaluate exact RooFit c-efficiency-transfer fits in their physical basis.

The product-fit score table's ordinary Zll direct-truth pull compares the
shared SFc to a topology-specific direct truth.  With the transfer active,
the predicted Z-side effective SF is shared_SFc * r_source**theta; report both
that effective response against the Z direct truth and the shared SF against
the nominal common-SF target of one.  Fit/truth uncertainties are independent
marginals because their covariance is unavailable.
"""
from __future__ import annotations

import csv
import math
from pathlib import Path

import ROOT

HERE = Path(__file__).resolve().parent
OUT = HERE / "roo_joint_c_eff_transfer"
TRUTH = HERE.parents[1] / "2026-10-18-causal-likelihood-design/results/ZLL_DIRECT_TRUTH_CROSSCHECK.csv"
THETA = "theta_Z_CharmEfficiencyTransfer"
SF_RE_PREFIX = "SFc_pcbt"


def load_truth():
    out = {}
    with TRUTH.open(newline="") as stream:
        for row in csv.DictReader(stream):
            if row["flavour"] != "c":
                continue
            generator = {"Powheg+Pythia8": "Powheg", "MadGraph+Pythia8": "MadGraph"}.get(
                row["generator_alternative"])
            if not generator:
                continue
            wp = row["working_point"]
            if wp.startswith("65 union"):
                wp = "65"
            name = f"SFc_pcbt{wp}_{int(row['pt_low_GeV'])}_{int(row['pt_high_GeV'])}"
            out.setdefault(generator, {})[name] = (
                float(row["independent_direct_truth_sf"]),
                float(row["independent_direct_truth_error"]))
    return out


def evaluate(tag: str, generator: str, truth):
    path = OUT / f"{tag}_RooFitResult.root"
    root_file = ROOT.TFile.Open(str(path), "READ")
    if not root_file or root_file.IsZombie():
        raise OSError(f"cannot open RooFitResult: {path}")
    result = root_file.Get("RooFitResult")
    if not result:
        raise RuntimeError(f"{path}: RooFitResult missing")
    pars = result.floatParsFinal()
    names = [str(pars.at(i).GetName()) for i in range(pars.getSize())]
    index = {name: i for i, name in enumerate(names)}
    values = {str(pars.at(i).GetName()): float(pars.at(i).getVal())
              for i in range(pars.getSize())}
    errors = {str(pars.at(i).GetName()): float(pars.at(i).getError())
              for i in range(pars.getSize())}
    if THETA not in index:
        raise RuntimeError(f"{path}: {THETA} is absent from the fitted parameters")
    theta = values[THETA]
    cov = result.covarianceMatrix()
    rows = []
    physical_pulls = []
    effective_pulls = []
    for name in sorted(n for n in truth[generator] if n.startswith(SF_RE_PREFIX)):
        if name not in index:
            raise RuntimeError(f"{path}: shared coordinate {name} is absent")
        source, source_error = truth[generator][name]
        if source <= 0 or not math.isfinite(source):
            raise RuntimeError(f"{name}: source truth must be positive and finite")
        sf = values[name]
        sf_error = errors[name]
        log_source = math.log(source)
        scale = math.exp(theta * log_source)
        effective = sf * scale
        i, j = index[name], index[THETA]
        var_sf, var_theta = float(cov[i][i]), float(cov[j][j])
        cov_sf_theta = float(cov[i][j])
        var_effective = (scale * scale * var_sf +
                         (effective * log_source) ** 2 * var_theta +
                         2.0 * scale * effective * log_source * cov_sf_theta)
        effective_error = math.sqrt(max(var_effective, 0.0))
        # Propagate the same direct-truth value through both the fitted
        # response and the comparison target, retaining only marginal error.
        deriv_truth = sf * theta * math.exp((theta - 1.0) * log_source) - 1.0
        total_error = math.hypot(effective_error, deriv_truth * source_error)
        shared_pull = (sf - 1.0) / sf_error if sf_error > 0 else math.nan
        effective_pull = (effective - source) / total_error if total_error > 0 else math.nan
        physical_pulls.append(shared_pull)
        effective_pulls.append(effective_pull)
        rows.append({
            "method": "EXACT RooFit product NLL; source-derived topology transfer",
            "scenario": tag.split("_")[0], "generator": generator,
            "parameter": name, "shared_sf": sf, "shared_sf_error": sf_error,
            "shared_sf_pull_vs_unity": shared_pull,
            "theta_Z_cEff": theta, "theta_Z_cEff_error": errors[THETA],
            "direct_truth_sf": source, "direct_truth_error": source_error,
            "effective_z_sf": effective, "effective_z_sf_error_fit_only": effective_error,
            "effective_z_pull_independent_marginal": effective_pull,
            "fit_status": result.status(), "covQual": result.covQual(),
        })
    root_file.Close()
    return rows, {
        "method": "EXACT RooFit product NLL; source-derived topology transfer",
        "scenario": tag.split("_")[0], "generator": generator,
        "theta_Z_cEff": theta, "theta_Z_cEff_error": errors[THETA],
        "theta_pull_vs_source_amplitude_1": (theta - 1.0) / errors[THETA],
        "shared_sf_c_pull_rms_vs_unity": math.sqrt(sum(x*x for x in physical_pulls) / len(physical_pulls)),
        "shared_sf_c_worst_pull_vs_unity": max(physical_pulls, key=abs),
        "effective_z_sf_pull_rms_independent_marginals": math.sqrt(sum(x*x for x in effective_pulls) / len(effective_pulls)),
        "effective_z_sf_worst_pull_independent_marginals": max(effective_pulls, key=abs),
        "n_coordinates": len(rows), "fit_status": result.status(), "covQual": result.covQual(),
    }


def main():
    ROOT.gErrorIgnoreLevel = ROOT.kWarning
    truth = load_truth()
    coordinates = []
    summaries = []
    for tag, generator in (("C3_AZE", "Powheg"), ("C5_AZE", "MadGraph")):
        rows, summary = evaluate(tag, generator, truth)
        coordinates.extend(rows)
        summaries.append(summary)
    for path, rows in ((OUT / "Z_CEFF_TRANSFER_COORDINATES.csv", coordinates),
                       (OUT / "Z_CEFF_TRANSFER_SUMMARY.csv", summaries)):
        with path.open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
    print(f"wrote exact transfer evaluation for {len(coordinates)} coordinates")


if __name__ == "__main__":
    main()
