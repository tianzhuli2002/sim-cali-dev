"""Profile covariance of an accepted ordinary TREx fit, as a companion of its result.

Usage (Fit environment): python -m native_fit.profile_covariance --settings S [--postprocess-root D] [--output-root D]
(`runfit --profile-covariance` runs it as the last stage).

The exact clone of the fit's workspace (checked against the RooFit expectations) is minimised from the saved TREx
result. The inverse Hessian of the NLL with the MC-stat gammas profiled is the covariance of the non-gamma parameters
(SFs, NFs, conditional responses). It is written with the clone minimum and its provenance to
trex-output/<tag>/Fits/<tag>_profile_covariance.json, and only if the clone and TREx minima agree. The TREx result
itself is not changed. It does not cover the gamma parameters: postfit prediction bands keep the full TREx
covariance. The plotting commands select it with [plotting] covariance (auto: when present).
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

from config_tools import fit_paths, settings as settings_module
from native_fit.clone_fit import check_against_roofit, dump_workspace, fit, load_clone, profile_covariance

SUFFIX = "_profile_covariance.json"
MAX_SHIFT = 0.05   # largest |clone - TREx| central value accepted, in TREx standard deviations


def companion_path(settings) -> Path:
    result = fit_paths.resolve_fit_result_file(settings)
    return result.with_name(result.stem + SUFFIX)


def sha256(path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 22), b""):
            h.update(chunk)
    return h.hexdigest()


def trex_minimum(result: Path) -> dict:
    import ROOT

    handle = ROOT.TFile.Open(str(result))
    (r,) = [handle.Get(k.GetName()) for k in handle.GetListOfKeys() if k.GetClassName() == "RooFitResult"]
    values = {p.GetName(): (p.getVal(), p.getError()) for p in r.floatParsFinal()}
    handle.Close()
    return values


def main(argv=None) -> int:
    parser = settings_module.add_arguments(argparse.ArgumentParser(description=__doc__,
                                                                    formatter_class=argparse.RawDescriptionHelpFormatter))
    args = settings_module.from_arguments(parser.parse_args(argv))
    job = Path(fit_paths.resolve_trex_output_dir(args, must_exist=True))
    config = Path(fit_paths.resolve_generated_config(args))
    workspace = Path(fit_paths.resolve_workspace_file(args, must_exist=True))
    result = fit_paths.resolve_fit_result_file(args, must_exist=False).with_suffix(".root")
    if not result.is_file():
        raise SystemExit(f"no fit result {result}")
    out = job / "NativeRefit"
    out.mkdir(exist_ok=True)
    M, _ = load_clone(config, dump_workspace(workspace, out / "dump.pkl"))
    worst = check_against_roofit(M)
    trex = trex_minimum(result)
    missing = [n for n in M.names if not n.startswith("gamma_stat") and n not in trex]
    if missing:
        raise SystemExit(f"{result} lacks floating parameters of the workspace: {missing[:5]}")
    start = np.array([trex[n][0] if n in trex else 1.0 for n in M.names])
    theta, nll, edm = fit(M, start)
    names, covariance, min_eig = profile_covariance(M, theta)
    shift = max(abs(theta[M.pidx[n]] - trex[n][0]) / trex[n][1] for n in names)
    if not shift <= MAX_SHIFT:
        raise SystemExit(f"clone and TREx minima differ by {shift:.3g} sigma (> {MAX_SHIFT}): no profile covariance")
    errors = np.sqrt(np.diag(covariance))
    record = dict(
        method="exact-clone profile covariance",
        basis="non-gamma parameters; MC-stat gammas profiled (not for prediction bands)",
        fit_result=str(result.relative_to(job.parent)), fit_result_sha256=sha256(result),
        workspace_sha256=sha256(workspace), clone_vs_roofit=worst, clone_edm=edm,
        max_central_shift_sigma=float(shift), min_eigenvalue_correlation_hessian=min_eig,
        names=names, values=[float(theta[M.pidx[n]]) for n in names],
        trex_errors=[float(trex[n][1]) for n in names], errors=[float(e) for e in errors],
        covariance=[[float(x) for x in row] for row in covariance])
    target = companion_path(args)
    tmp = target.with_name(target.name + ".tmp")
    tmp.write_text(json.dumps(record) + "\n")
    tmp.replace(target)
    ratio = np.array(record["trex_errors"]) / errors
    print(f"{target}: {len(names)} parameters, clone-TREx shift {shift:.2g} sigma, TREx/profile error ratio "
          f"{ratio.min():.3f}-{ratio.max():.3f}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
