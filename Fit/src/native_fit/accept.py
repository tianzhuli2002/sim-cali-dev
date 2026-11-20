"""Accepted result of a native refit, written in the TREx result format inside the TREx job.

Usage (Fit environment): python -m native_fit.accept JOBDIR FITROOT

Inputs (JOBDIR/NativeRefit/): native_refit.{json,root} (native RooFit/Minuit2 refit), clone.pkl (exact clone fit).
Acceptance: the refit passes the TREx rule (status <= 1, EDM <= 1e-4) and every non-gamma native value equals the clone
optimum within 0.01 clone sigma.

Accepted values are the native values. Accepted covariance: the non-gamma block is the clone's profile covariance (the
native HESSE errors can be up to 37 % low, the clone errors equal profile-likelihood scans); the gamma rows keep the
native conditional structure, V_gg' = R + B C B^T and V_gt = B C with B = V_gt^nat (V_tt^nat)^-1 and
R = V_gg^nat - B V_tg^nat, which is positive definite whenever the native covariance is.

Writes JOBDIR/Fits/<tag>.root (RooFitResult 'RooEvaluatorWrapper', as TREx), JOBDIR/Fits/<tag>.txt (TREx text format),
JOBDIR/CorrelationMatrix.yaml (TREx layout), JOBDIR/NativeRefit/{accepted.json,native_check.csv} and
FITROOT/configs/ACCEPTED_RESULT ('trex-output/<tag>/Fits/<tag>.root native_refit'). Refuses to overwrite.
"""
from __future__ import annotations

import csv
import json
import pickle
import sys
from pathlib import Path

import numpy as np

MAX_NATIVE_CLONE_SIGMA = 0.01


def accepted_covariance(names, V_native, clone_names, C_clone):
    """Full covariance with the non-gamma block replaced by the clone's profile covariance (see module docstring)."""
    index = {n: i for i, n in enumerate(names)}
    t = np.array([index[n] for n in clone_names])
    g = np.array([i for i, n in enumerate(names) if n.startswith("gamma_stat_")])
    if len(t) + len(g) != len(names):
        raise SystemExit("native floating parameters are neither clone non-gamma parameters nor gammas")
    Vtt, Vgt, Vgg = V_native[np.ix_(t, t)], V_native[np.ix_(g, t)], V_native[np.ix_(g, g)]
    B = np.linalg.solve(Vtt, Vgt.T).T
    R = Vgg - B @ Vgt.T
    V = np.zeros_like(V_native)
    V[np.ix_(t, t)] = C_clone
    V[np.ix_(g, t)] = B @ C_clone
    V[np.ix_(t, g)] = (B @ C_clone).T
    V[np.ix_(g, g)] = R + B @ C_clone @ B.T
    V = 0.5 * (V + V.T)
    if np.linalg.eigvalsh(V / np.sqrt(np.outer(np.diag(V), np.diag(V)))).min() <= 0:
        raise SystemExit("accepted covariance is not positive definite")
    return V


def write_text(path: Path, names, values, V, nll):
    sd = np.sqrt(np.diag(V))
    corr = V / np.outer(sd, sd)
    with open(path, "x") as t:
        t.write("NUISANCE_PARAMETERS\n")
        for n, v, e in zip(names, values, sd):
            t.write(f"{n}  {v:.6g} +{e:.6g} -{e:.6g}\n")
        t.write("\n\nCORRELATION_MATRIX\n")
        t.write(f"{len(names)}   {len(names)}\n")
        for row in corr:
            t.write("   ".join(f"{x:.6g}" for x in row) + "   \n")
        t.write("\n\nNLL\n")
        t.write(f"{nll:.5f}\n")


def write_correlation_yaml(path: Path, names, V):
    sd = np.sqrt(np.diag(V))
    corr = V / np.outer(sd, sd)
    with open(path, "x") as y:
        y.write("- parameters:\n")
        for n in names:
            y.write(f"    - {n.replace('gamma_stat_', 'stat_', 1)}\n")
        y.write("- correlation_rows:\n")
        for row in corr:
            y.write("    - [" + ", ".join(f"{x:.2e}" for x in row) + "]\n")


def main(jobdir: str, fitroot: str) -> None:
    import ROOT

    ROOT.gROOT.SetBatch(True)
    job, root = Path(jobdir).resolve(), Path(fitroot).resolve()
    tag = job.name
    if job.parent != root / "trex-output":
        raise SystemExit(f"{job} is not the TREx job of fit directory {root}")
    native = job / "NativeRefit"
    record = json.loads((native / "native_refit.json").read_text())
    if not record["accepted_by_trex_rule"]:
        raise SystemExit("native refit not accepted by the TREx rule (status <= 1, EDM <= 1e-4)")
    last = record["tries"][-1]
    f = ROOT.TFile.Open(str(native / "native_refit.root"))
    r = f.Get(f"fit_s{last['strategy']}")
    if not r or r.status() != last["status"] or abs(r.edm() - last["edm"]) > 1e-12:
        raise SystemExit("saved RooFitResult does not match native_refit.json")
    clone = pickle.load(open(native / "clone.pkl", "rb"))
    pars = list(r.floatParsFinal())
    names = [p.GetName() for p in pars]
    values = np.array([p.getVal() for p in pars])
    hesse = np.array([p.getError() for p in pars])
    n = len(names)
    cov = r.covarianceMatrix()
    Vn = np.frombuffer(cov.GetMatrixArray(), dtype=np.float64, count=n * n).reshape(n, n).copy()
    rows = []
    for name in clone["cov_names"]:
        i = names.index(name)
        rows.append(dict(parameter=name, clone=clone["val"][name], clone_error=clone["err"][name], native=values[i],
                         native_hesse_error=hesse[i], diff_in_clone_sigma=(values[i] - clone["val"][name]) / clone["err"][name],
                         error_ratio_native_over_clone=hesse[i] / clone["err"][name]))
    worst = max(abs(row["diff_in_clone_sigma"]) for row in rows)
    if worst > MAX_NATIVE_CLONE_SIGMA:
        raise SystemExit(f"native and clone optima differ by {worst:.3g} clone sigma")
    V = accepted_covariance(names, Vn, clone["cov_names"], clone["cov"])
    fits = job / "Fits"
    fits.mkdir(exist_ok=True)
    targets = [fits / f"{tag}.root", fits / f"{tag}.txt", job / "CorrelationMatrix.yaml", root / "configs" / "ACCEPTED_RESULT"]
    existing = [str(p) for p in targets if p.exists()]
    if existing:
        raise SystemExit("accepted result exists, not overwritten:\n  " + "\n  ".join(existing))
    with open(native / "native_check.csv", "w", newline="") as h:
        w = csv.DictWriter(h, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    accepted = r.Clone("RooEvaluatorWrapper")
    M = ROOT.TMatrixDSym(n)
    flat = np.ascontiguousarray(V, dtype=np.float64).ravel()
    M.SetMatrixArray(flat)
    accepted.setCovarianceMatrix(M)  # stores the matrix; the parameter errors are set separately
    for parameter, error in zip(accepted.floatParsFinal(), np.sqrt(np.diag(V))):
        parameter.setError(float(error))
    check = np.array([p.getError() for p in accepted.floatParsFinal()])
    if not np.allclose(check, np.sqrt(np.diag(V)), rtol=1e-9):
        raise SystemExit("RooFitResult errors do not follow the accepted covariance")
    out = ROOT.TFile(str(fits / f"{tag}.root"), "CREATE")
    accepted.Write("RooEvaluatorWrapper")
    out.Close()
    write_text(fits / f"{tag}.txt", names, values, V, r.minNll())
    write_correlation_yaml(job / "CorrelationMatrix.yaml", names, V)
    ratio = np.array([row["error_ratio_native_over_clone"] for row in rows])
    summary = dict(
        tag=tag, kind="native_refit", workspace=record["workspace"], strategy=last["strategy"], status=r.status(),
        covQual=r.covQual(), edm=r.edm(), minNll=r.minNll(), n_float=n, tries=record["tries"],
        clone=dict(nll=clone["nll"], edm=clone["edm"], min_eig_corr_hessian=clone["min_eig"],
                   clone_vs_roofit=clone.get("clone_vs_roofit")),
        native_minus_clone_max_sigma=worst,
        native_hesse_over_clone_error=dict(min=float(ratio.min()), median=float(np.median(ratio)), max=float(ratio.max())),
        covariance="non-gamma block: clone profile covariance; gamma rows: native conditional structure (native_fit.accept)",
    )
    (native / "accepted.json").write_text(json.dumps(summary, indent=1) + "\n")
    (root / "configs" / "ACCEPTED_RESULT").write_text(f"trex-output/{tag}/Fits/{tag}.root native_refit\n")
    print(f"accepted {tag}: status {r.status()} covQual {r.covQual()} edm {r.edm():.2e} native-clone {worst:.1e} sigma, "
          f"HESSE/clone errors {ratio.min():.3f}-{ratio.max():.3f}")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        raise SystemExit(__doc__)
    main(*sys.argv[1:])
