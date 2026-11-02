#!/usr/bin/env python3
"""Measure AntiSF physical-boundary distance using saved templates and fit covariances.

Run from Fit after sourcing setup.sh. This is a diagnostic only: it does not
change any fit bounds or settings.
"""

import json
import math
from pathlib import Path

import ROOT


FIT_DIR = Path(__file__).resolve().parents[2]
AUDIT_DIR = FIT_DIR / "2026-10-31-research-audit"
VECTORS = AUDIT_DIR / "results/REAL_ANTISF.json"
OUTPUT = AUDIT_DIR / "results/ANTISF_POSTERIOR_SUPPORT.json"
FITS = {
    "C0_AZB": FIT_DIR / "2026-10-22-final-mcmc-closure/exact/combined_zfinal/AZB/C0_AZB_RooFitResult.root",
    "C6_AZB": FIT_DIR / "2026-10-22-final-mcmc-closure/exact/combined_zfinal/AZB/C6_AZB_RooFitResult.root",
    "C7_AZB": FIT_DIR / "2026-10-22-final-mcmc-closure/exact/combined_zfinal/AZB/C7_AZB_RooFitResult.root",
    "C0_AZBG": FIT_DIR / "2026-10-22-final-mcmc-closure/exact/combined_zfinal/AZBG/C0_AZBG_RooFitResult.root",
    "C6_AZBG": FIT_DIR / "2026-10-22-final-mcmc-closure/exact/combined_zfinal/AZBG/C6_AZBG_RooFitResult.root",
    "C7_AZBG": FIT_DIR / "2026-10-22-final-mcmc-closure/exact/combined_zfinal/AZBG/C7_AZBG_RooFitResult.root",
}
WPS = (90, 85, 77, 70, 65)


def extract_fit(path):
    root_file = ROOT.TFile.Open(str(path), "READ")
    if not root_file or root_file.IsZombie():
        raise RuntimeError(f"Cannot open RooFitResult file: {path}")
    result = root_file.Get("RooFitResult")
    if not result or not result.InheritsFrom("RooFitResult"):
        raise RuntimeError(f"Missing RooFitResult object in {path}")
    pars = result.floatParsFinal()
    names = [pars.at(i).GetName() for i in range(pars.getSize())]
    indices = {name: i for i, name in enumerate(names)}
    values = {pars.at(i).GetName(): float(pars.at(i).getVal()) for i in range(pars.getSize())}
    covariance = result.covarianceMatrix()
    if covariance.GetNrows() != len(names) or covariance.GetNcols() != len(names):
        raise RuntimeError(f"Covariance dimension mismatch in {path}")
    return root_file, result, names, indices, values, covariance


def main():
    vectors = json.loads(VECTORS.read_text())
    output = {
        "description": "Gaussian distance from sum(epsilon_pass * SF)=1 using full historical RooFitResult covariance. Diagnostic only; no fit bounds changed.",
        "formula": "Z_boundary=(1-epsilon^T mu)/sqrt(epsilon^T C epsilon); positive means fitted mean is inside the physical region.",
        "pass_state_mapping": "probabilities[1:] mapped in order to SFpcbt90,85,77,70,65",
        "vector_source": str(VECTORS.relative_to(FIT_DIR)),
        "fits": {},
        "missing_fit_files": [],
    }

    for label, path in FITS.items():
        if not path.is_file():
            output["missing_fit_files"].append({"fit": label, "path": str(path)})
            continue
        root_file, result, names, indices, values, covariance = extract_fit(path)
        fit_record = {
            "path": str(path.relative_to(FIT_DIR)),
            "status": int(result.status()),
            "covQual": int(result.covQual()),
            "n_float_parameters": len(names),
            "n_physical_vectors": 0,
            "n_missing_coordinates": 0,
            "vectors": [],
        }
        for item in vectors:
            flav = item["flavour"]
            low, high = int(item["low"]), int(item["high"])
            required = [f"SF{flav}_pcbt{wp}_{low}_{high}" for wp in WPS]
            missing = [name for name in required if name not in indices]
            row = {
                "population": item["population"],
                "flavour": flav,
                "pt_low": low,
                "pt_high": high,
                "epsilon_pass": item["probabilities"][1:],
                "required_parameters": required,
                "missing_parameters": missing,
            }
            if missing:
                fit_record["n_missing_coordinates"] += len(missing)
                row["status"] = "missing_fit_coordinates"
                fit_record["vectors"].append(row)
                continue
            mu = [values[name] for name in required]
            cov = [[float(covariance[indices[a]][indices[b]]) for b in required] for a in required]
            eps = [float(x) for x in row["epsilon_pass"]]
            central_remaining = 1.0 - sum(e * x for e, x in zip(eps, mu))
            variance = sum(eps[i] * cov[i][j] * eps[j] for i in range(5) for j in range(5))
            if variance < -1e-12 or not math.isfinite(variance):
                row["status"] = "invalid_projected_variance"
                row["projected_variance"] = variance
            else:
                sigma = math.sqrt(max(0.0, variance))
                row.update({
                    "status": "ok",
                    "sf_mean": mu,
                    "central_remaining_probability_numerator": central_remaining,
                    "projected_sigma": sigma,
                    "Z_boundary": central_remaining / sigma if sigma > 0 else None,
                    "gaussian_probability_beyond_boundary": (0.5 * math.erfc((central_remaining / sigma) / math.sqrt(2.0))) if sigma > 0 else (0.0 if central_remaining >= 0 else 1.0),
                    "projected_variance": variance,
                })
                fit_record["n_physical_vectors"] += 1
            fit_record["vectors"].append(row)
        root_file.Close()
        output["fits"][label] = fit_record

    OUTPUT.write_text(json.dumps(output, indent=2, sort_keys=True) + "\n")
    print(f"wrote {OUTPUT}")
    for label, fit in output["fits"].items():
        z = [v["Z_boundary"] for v in fit["vectors"] if v.get("status") == "ok"]
        print(f"{label}: status={fit['status']} covQual={fit['covQual']} physical={len(z)}/{len(vectors)} missing_coordinates={fit['n_missing_coordinates']}")
        if z:
            print(f"  Z_boundary min/median/max={min(z):.4g}/{sorted(z)[len(z)//2]:.4g}/{max(z):.4g}; Z<0={sum(x < 0 for x in z)}; Z<3={sum(x < 3 for x in z)}")


if __name__ == "__main__":
    main()
