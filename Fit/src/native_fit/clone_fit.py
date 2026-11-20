"""Exact clone fit of one TREx job's workspace (all gammas floating), its profile covariance and derived quantities.

Usage (Fit environment): python -m native_fit.clone_fit JOBDIR
Reads JOBDIR/RooStats/*_combined_*_model.root and JOBDIR/PARAMETERS.csv (TREx tau constraints are applied at fit
time and are not in the workspace). Writes JOBDIR/NativeRefit/:
    dump.pkl         workspace dump (extract_ws) with RooFit reference evaluations
    clone.pkl        values, profile covariance of the non-gamma parameters, cumulative bottom WPs, AntiSFs, nll, edm
    clone_start.npz  clone optimum, start point of the native refit
The clone is checked against the RooFit evaluations in the dump before it is fitted.
"""
from __future__ import annotations

import csv
import os
import pickle
import re
import subprocess
import sys
from pathlib import Path

import numpy as np

from native_fit.likeclone import Clone

PTS = ["20_40", "40_60", "60_140", "140_400"]
WPS = ["90", "85", "77", "70", "65"]
CUMULATIVE = {"90": WPS, "85": WPS[1:], "77": WPS[2:], "70": WPS[3:], "65": WPS[4:]}
BLEP_BOTTOM = re.compile(
    r"^b_jets_(?:pass_pcbt(\d+)(?:_CvsB_\w+?)?|fail_split_mLB_\w+?)_(\d+_\d+)_WMax2_lt_WP90(?:__Db[LMH])?$"
)
CLONE_TOLERANCE = 1e-6  # relative agreement of clone and RooFit bin expectations


def workspace_of(jobdir: Path) -> Path:
    found = sorted((jobdir / "RooStats").glob("*_combined_*_model.root"))
    if len(found) != 1:
        raise SystemExit(f"expected one combined workspace in {jobdir / 'RooStats'}, found {len(found)}")
    return found[0]


def dump_workspace(jobdir: Path, out: Path) -> Path:
    if out.exists():
        return out
    ws = workspace_of(jobdir)
    prefit = out.with_name("prefit.root")
    tmp = out.with_name(out.name + ".tmp")
    with open(out.with_name("dump.log"), "w") as log:
        for module, arguments in (("native_fit.prefit_result", [ws, prefit]), ("native_fit.extract_ws", [ws, prefit, tmp])):
            subprocess.run([sys.executable, "-m", module, *map(str, arguments)], check=True, stdout=log, stderr=subprocess.STDOUT)
    d = pickle.load(open(tmp, "rb"))
    d["fit"]["const"] = {n: v["val"] for n, v in d["params"].items() if v["const"]}
    pickle.dump(d, open(tmp, "wb"), protocol=4)
    os.replace(tmp, out)
    return out


def load_clone(jobdir: Path, dump: Path):
    rows = list(csv.DictReader(open(jobdir / "PARAMETERS.csv")))
    tau = {r["name"]: float(r["tau"]) for r in rows if r.get("tau")}
    M = Clone(str(dump), tau=tau)
    constant = int(((M.g_param < 0) & np.isfinite(M.sigma) & (M.sigma > 0)).sum())
    if constant:
        raise SystemExit(f"{constant} bins with an MC error have a constant gamma: not an all-gamma workspace")
    floating = {r["name"] for r in rows if r["kind"] in ("floating", "Gaussian-constrained")}
    non_gamma = {M.names[k] for k in M.ng}
    if floating != non_gamma:
        raise SystemExit(f"floating set differs from PARAMETERS.csv: only csv {sorted(floating - non_gamma)[:5]}, "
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


def bottom_blep_yields(M):
    """Nominal bLep W-tag-lt bottom template yields per pT and PCBT interval (cumulative-WP weights)."""
    yields = {p: {} for p in PTS}
    for channel in M.d["channels"]:
        for sample in channel["samples"]:
            m = BLEP_BOTTOM.match(sample["name"])
            if m:
                wp = m[1] or "100"
                yields[m[2]][wp] = yields[m[2]].get(wp, 0.0) + float(np.sum(sample["T"]))
    return yields


def derived_values(M, th, yields):
    factors = M.factors(th)
    out = {v: float(factors[k]) for k, (kind, v) in enumerate(M.fkeys) if kind == "f" and "AntiSF" in v}
    for p in PTS:
        if not yields[p]:
            continue
        for wp, members in CUMULATIVE.items():
            out[f"cumSFb_wp{wp}_{p}"] = (sum(yields[p][k] * th[M.pidx[f"SFb_pcbt{k}_{p}"]] for k in members)
                                         / sum(yields[p][k] for k in members))
    return out


def main(jobdir: str) -> None:
    job = Path(jobdir).resolve()
    out = job / "NativeRefit"
    out.mkdir(exist_ok=True)
    dump = dump_workspace(job, out / "dump.pkl")
    M, tau = load_clone(job, dump)
    worst = check_against_roofit(M)
    init = dict(zip(M.d["fit"]["names"], M.d["fit"]["init"]))
    start = np.array([1.0 if n.startswith("gamma_stat") else init[n] for n in M.names])
    th, nll, edm = fit(M, start)
    names, C, min_eig = profile_covariance(M, th)
    print(f"clone: bins {M.nb} gammas {int((M.g_param >= 0).sum())} non-gamma {len(M.ng)} nll {nll:.4f} edm {edm:.1e} "
          f"min eig(corr H) {min_eig:.2e} clone-RooFit {worst:.1e}", flush=True)
    yields = bottom_blep_yields(M)
    dv = derived_values(M, th, yields)
    keys = sorted(dv)
    J = np.zeros((len(keys), len(names)))
    for i, n in enumerate(names):
        if not n.startswith("SF"):
            continue
        a, b = th.copy(), th.copy()
        a[M.pidx[n]] += 1e-5
        b[M.pidx[n]] -= 1e-5
        da, db = derived_values(M, a, yields), derived_values(M, b, yields)
        J[:, i] = [(da[k] - db[k]) / 2e-5 for k in keys]
    DV = J @ C @ J.T
    record = dict(
        jobdir=str(job), names=list(M.names), theta=dict(zip(M.names, map(float, th))), nll=float(nll), edm=float(edm),
        cov_names=names, cov=C, val={n: float(th[M.pidx[n]]) for n in names},
        err=dict(zip(names, map(float, np.sqrt(np.diag(C))))), tau=tau,
        derived={k: (dv[k], float(np.sqrt(max(DV[i, i], 0.0)))) for i, k in enumerate(keys)}, derived_names=keys,
        derived_cov=DV, eff_b_blep_lt={p: {k: v / sum(yields[p].values()) for k, v in yields[p].items()} for p in PTS if yields[p]},
        nbins=M.nb, min_eig=min_eig, clone_vs_roofit=worst,
    )
    tmp = out / "clone.pkl.tmp"
    pickle.dump(record, open(tmp, "wb"), protocol=4)
    os.replace(tmp, out / "clone.pkl")
    np.savez(out / "clone_start.npz", names=np.array(list(M.names)), theta=np.array(th))


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit(__doc__)
    main(sys.argv[1])
