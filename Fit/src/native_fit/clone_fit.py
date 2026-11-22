"""Exact clone fit of one TREx job's workspace (all gammas floating), its profile covariance and derived quantities.

Usage (Fit environment): python -m native_fit.clone_fit JOBDIR WORKSPACE CONFIG
Reads the TREx workspace and obtains the external Tau constraints from CONFIG.
Writes the fit start and non-gamma profile covariance under JOBDIR/NativeRefit/.
The clone is checked against the RooFit evaluations in the dump before it is fitted.
"""
from __future__ import annotations

import os
import pickle
import subprocess
import sys
from pathlib import Path

import numpy as np

from config_tools.fit_yield_contract import _parse_config_blocks
from native_fit.likeclone import Clone

CLONE_TOLERANCE = 1e-6  # relative agreement of clone and RooFit bin expectations


def dump_workspace(workspace: Path, out: Path) -> Path:
    if out.exists():
        return out
    prefit = out.with_name("prefit.root")
    tmp = out.with_name(out.name + ".tmp")
    with open(out.with_name("dump.log"), "w") as log:
        for module, arguments in (("native_fit.prefit_result", [workspace, prefit]), ("native_fit.extract_ws", [workspace, prefit, tmp])):
            subprocess.run([sys.executable, "-m", module, *map(str, arguments)], check=True, stdout=log, stderr=subprocess.STDOUT)
    d = pickle.load(open(tmp, "rb"))
    d["fit"]["const"] = {n: v["val"] for n, v in d["params"].items() if v["const"]}
    pickle.dump(d, open(tmp, "wb"), protocol=4)
    os.replace(tmp, out)
    return out


def fit_parameters(config: Path) -> tuple[set[str], dict[str, float]]:
    names = set()
    tau = {}
    for block in _parse_config_blocks(config.read_text()):
        if block["_kind"] != "NormFactor":
            continue
        name = block["NormFactor"]
        if "Tau" in block:
            tau[name] = float(block["Tau"])
        if not ({"Expression", "Formula"} & block.keys()) and block.get("Constant", "").lower() not in ("true", "1"):
            names.add(name)
    return names, tau


def load_clone(config: Path, dump: Path):
    floating, tau = fit_parameters(config)
    M = Clone(str(dump), tau=tau)
    constant = int(((M.g_param < 0) & np.isfinite(M.sigma) & (M.sigma > 0)).sum())
    if constant:
        raise SystemExit(f"{constant} bins with an MC error have a constant gamma: not an all-gamma workspace")
    non_gamma = {M.names[k] for k in M.ng}
    if floating != non_gamma:
        raise SystemExit(f"floating set differs from TREx config: only csv {sorted(floating - non_gamma)[:5]}, "
                         f"only workspace {sorted(non_gamma - floating)[:5]}")
    return M, tau


def check_against_roofit(M) -> float:
    """Largest relative difference between clone and RooFit bin expectations at the dump's reference points."""
    worst = 0.0
    for ref in M.d["refs"]:
        th = M.theta_fit.copy()
        for name, value in ref["theta"].items():
            th[M.pidx[name]] = value
        nu = M.nu(th)
        roofit = np.concatenate([np.asarray(ref["nu"][c]) for c in M.chan_names])
        scale = np.maximum(np.abs(roofit), 1e-9)
        worst = max(worst, float(np.max(np.abs(nu - roofit) / scale)))
    if worst > CLONE_TOLERANCE:
        raise SystemExit(f"clone differs from RooFit by {worst:.2e} (relative) at a reference point")
    return worst


def fit(M, start):
    th, f, info = M.minimise(th0=start.copy(), obs=M.obs, maxit=800)
    if info["edm"] > 1e-7:
        th, f, info = M.minimise(th0=th, obs=M.obs, maxit=2000, tol=1e-10)
    return th, f, info["edm"]


def profile_covariance(M, th):
    H = M.hessian_ng(th, M.obs)
    names = [M.names[k] for k in M.ng]
    scaled = H / np.sqrt(np.outer(np.diag(H), np.diag(H)))
    return names, np.linalg.inv(H), float(np.linalg.eigvalsh(scaled).min())


def main(jobdir: str, workspace: str, config: str) -> None:
    out = Path(jobdir).resolve() / "NativeRefit"
    out.mkdir(exist_ok=True)
    dump = dump_workspace(Path(workspace), out / "dump.pkl")
    M, _ = load_clone(Path(config), dump)
    worst = check_against_roofit(M)
    init = dict(zip(M.d["fit"]["names"], M.d["fit"]["init"]))
    start = np.array([1.0 if n.startswith("gamma_stat") else init[n] for n in M.names])
    th, nll, edm = fit(M, start)
    names, C, min_eig = profile_covariance(M, th)
    print(f"clone: bins {M.nb} gammas {int((M.g_param >= 0).sum())} non-gamma {len(M.ng)} nll {nll:.4f} edm {edm:.1e} "
          f"min eig(corr H) {min_eig:.2e} clone-RooFit {worst:.1e}", flush=True)
    record = dict(
        cov_names=names, cov=C,
        val={n: float(th[M.pidx[n]]) for n in names},
        err=dict(zip(names, map(float, np.sqrt(np.diag(C))))),
    )
    tmp = out / "clone.pkl.tmp"
    pickle.dump(record, open(tmp, "wb"), protocol=4)
    os.replace(tmp, out / "clone.pkl")
    np.savez(out / "clone_start.npz", names=np.array(list(M.names)), theta=np.array(th))


if __name__ == "__main__":
    if len(sys.argv) != 4:
        raise SystemExit(__doc__)
    main(*sys.argv[1:])
