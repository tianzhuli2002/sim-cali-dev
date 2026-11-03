#!/usr/bin/env python3
"""E2/E4/E8: all-SF Fisher of the real combined TREx model (ttbar + Z hybrid).

Asimov at nominal Py8/MG-yield x Sherpa-shape.  Gaussian MC-stat gammas profiled
analytically (TREx MCstatThreshold).  thetaA added as a parent-conserving W
ll <-> lc+cl mode (all W regions, per pT pair fraction) for the fixed/free test.

Inputs: explicit campaign symlink directory /data/leet/FFTutorial/identifiability_2026_11_02
(1_10 ttbar + 16_10 Z split files; HIER3 children have unverified raw provenance).
"""
from __future__ import annotations

import json
import re
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
import trex_like as T  # noqa: E402

CAMP = Path(__file__).resolve().parents[1]
CFG = CAMP / "generated_combined" / "combined_identifiability.config"
OUT = CAMP / "results"
VIRTUAL = {"Zll_Z_jets_SherpaShape_MadGraphYield_run3":
           {"shape": "Zll_Z_jets_Sherpa_run3", "yield": "Zll_Z_jets_MadGraph_run3"}}
SF_RE = re.compile(r"^SF([bcl])_pcbt(90|85|77|70|65)_(\d+_\d+)$")


def topology_of_region(r: str) -> str:
    if r.startswith("Zll"):
        return "Z"
    if r.startswith("B_ENHANCED"):
        return "electron_bLep"
    if "PCBT100" in r:
        return "W_untagged"   # at least one W jet in 100-90
    return "W_tagged"


def region_masks(m):
    masks = {}
    for r in m.regions:
        t = topology_of_region(r)
        a = m.offset[r]
        b = a + len(m.edges[r]) - 1
        masks.setdefault(t, np.zeros(m.nbins, bool))[a:b] = True
    return masks


def profiled_cov(I, keep):
    sub = I[np.ix_(keep, keep)]
    return np.linalg.pinv(sub, rcond=1e-13)


def main():
    t0 = time.time()
    m = T.load(CFG, virtual=VIRTUAL, skip_data=True)
    m.add_theta_mode("thetaA")
    print(f"loaded {len(m.mc)} MC blocks, {m.nbins} bins, {m.n} free, hybrid {m.hc.hybrid_log} in {time.time()-t0:.0f}s", flush=True)
    p0 = m.p0.copy()
    mu = m.mu(p0)
    V = m.variance(mu, mu)
    W = np.where((V > 0) & (mu > 0), 1.0 / np.where(V > 0, V, 1), 0.0)
    J = m.jacobian(p0)
    prior = m.prior_precision()
    masks = region_masks(m)
    I_lik = J.T @ (W[:, None] * J)
    I = I_lik + np.diag(prior)
    names = m.free
    th = m.index["thetaA"]
    sf = [i for i, n in enumerate(names) if SF_RE.match(n)]
    sfc = [i for i in sf if names[i].startswith("SFc")]
    out = {"config": str(CFG), "n_bins": int(m.nbins), "n_free": int(m.n), "hybrid_log": m.hc.hybrid_log,
           "negative_mu_bins": int((mu < 0).sum()), "zero_mu_bins": int((mu == 0).sum()), "theta_fractions": m.theta_fractions}

    def scenario(Imat, fixed_theta: bool, label: str, active=None):
        keep = [i for i in range(m.n) if not (fixed_theta and i == th)]
        if active is not None:
            keep = [i for i in keep if active[i]]
        C = profiled_cov(Imat, keep)
        pos = {i: k for k, i in enumerate(keep)}
        sig = {names[i]: float(np.sqrt(max(C[pos[i], pos[i]], 0))) for i in keep}
        return keep, C, pos, sig

    # ---- full combined, theta fixed (central candidate) and free
    keep_fx, C_fx, pos_fx, sig_fx = scenario(I, True, "combined_fixed")
    keep_fr, C_fr, pos_fr, sig_fr = scenario(I, False, "combined_free")
    out["sigma_combined_theta_fixed"] = {names[i]: sig_fx[names[i]] for i in sf}
    out["sigma_combined_theta_free"] = {names[i]: sig_fr[names[i]] for i in sf + [th]}
    out["E4_combined_sfc_ratio_free_over_fixed"] = {names[i]: sig_fr[names[i]] / sig_fx[names[i]] for i in sfc}
    out["E4_combined_rho_theta_sfc"] = {names[i]: float(C_fr[pos_fr[th], pos_fr[i]] / np.sqrt(C_fr[pos_fr[th], pos_fr[th]] * C_fr[pos_fr[i], pos_fr[i]])) for i in sfc}

    # ---- ttbar-only: drop Z bins; deactivate Z-only parameters (zero information)
    Wt = W * (~masks["Z"])
    I_tt = J.T @ (Wt[:, None] * J) + np.diag(prior)
    active = np.diag(I_tt) > 1e-12 * np.diag(I).max()
    for nm in names:
        if nm.startswith(("Norm_Zll", "SFl")):
            pass
    _, C_tfx, p_tfx, s_tfx = scenario(I_tt, True, "tt_fixed", active)
    _, C_tfr, p_tfr, s_tfr = scenario(I_tt, False, "tt_free", active)
    out["E4_ttbar_only_sigma_theta"] = s_tfr.get("thetaA")
    out["E4_combined_sigma_theta"] = sig_fr["thetaA"]
    out["E4_ttbar_only_sfc_ratio_free_over_fixed"] = {names[i]: s_tfr[names[i]] / s_tfx[names[i]] for i in sfc if names[i] in s_tfx}

    # ---- SF block of central (theta fixed) model: correlations, spectrum
    sf_pos = [pos_fx[i] for i in sf]
    Csf = C_fx[np.ix_(sf_pos, sf_pos)]
    d = np.sqrt(np.diag(Csf))
    R = Csf / np.outer(d, d)
    ev, evec = np.linalg.eigh(R)
    out["sf_names"] = [names[i] for i in sf]
    out["sf_correlation"] = R.tolist()
    out["sf_corr_eigenvalues"] = ev.tolist()
    out["sf_corr_condition_number"] = float(ev[-1] / ev[0])
    weakest = []
    for k in range(3):
        v = evec[:, k]
        top = np.argsort(-np.abs(v))[:6]
        weakest.append({"eigenvalue": float(ev[k]), "loadings": {names[sf[j]]: float(v[j]) for j in top}})
    out["weakest_sf_modes"] = weakest
    # SF-nuisance correlations (largest per SF)
    nuis = [i for i in keep_fx if i not in sf]
    big = []
    for i in sf:
        a = pos_fx[i]
        rr = [(abs(C_fx[a, pos_fx[j]] / np.sqrt(C_fx[a, a] * C_fx[pos_fx[j], pos_fx[j]])), names[j]) for j in nuis]
        big.append((names[i], sorted(rr, reverse=True)[:2]))
    out["sf_largest_nuisance_correlations"] = big

    # ---- information decomposition: leave-one-topology-out sigma ratio, and prior share
    loo = {}
    for t, mk in masks.items():
        Wl = W * (~mk)
        Il = J.T @ (Wl[:, None] * J) + np.diag(prior)
        act = np.diag(Il) > 1e-12 * np.diag(I).max()
        _, _, _, sl = scenario(Il, True, "loo", act)
        loo[t] = {names[i]: (sl[names[i]] / sig_fx[names[i]] if names[i] in sl else float("inf")) for i in sf}
    out["leave_one_topology_out_sigma_ratio"] = loo
    # unprofiled diagonal Fisher shares
    share = {}
    for t, mk in masks.items():
        Wl = W * mk
        Il = np.einsum("ba,b,ba->a", J, Wl, J)
        share[t] = {names[i]: float(Il[i] / I[i, i]) for i in sf}
    share["prior"] = {names[i]: float(prior[i] / I[i, i]) for i in sf}
    out["diagonal_information_share"] = share
    # SFl65 prior dominance: sigma without prior vs with prior
    I_np = I_lik.copy()
    _, _, _, s_np = scenario(I_np + 1e-12 * np.eye(m.n), True, "noprior")
    out["sfl65_sigma_with_prior"] = {n: sig_fx[n] for n in sig_fx if n.startswith("SFl_pcbt65")}
    out["sfl65_sigma_without_prior"] = {n: s_np[n] for n in s_np if n.startswith("SFl_pcbt65")}
    out["sfl65_prior_variance_share"] = {n: float(1 - sig_fx[n] ** 2 / s_np[n] ** 2) if s_np[n] > 0 else None
                                          for n in out["sfl65_sigma_with_prior"]}

    # ---- rate-NF compression audit: SF sigma change when each rate NF is fixed
    rates = [i for i in keep_fx if names[i].startswith("Norm_")]
    comp = {}
    sig_sf_fx = np.array([sig_fx[names[i]] for i in sf])
    for r in rates:
        kp = [i for i in keep_fx if i != r]
        Cr = profiled_cov(I, kp)
        pr = {i: k for k, i in enumerate(kp)}
        s = np.array([np.sqrt(Cr[pr[i], pr[i]]) for i in sf])
        comp[names[r]] = {"sigma_rate": sig_fx[names[r]], "max_sf_sigma_gain_if_fixed": float(1 - (s / sig_sf_fx).min()),
                          "median_sf_gain": float(np.median(1 - s / sig_sf_fx))}
    out["rate_nf_compression"] = comp

    # ---- E8 AntiSF boundary distance at nominal (complement value / sigma)
    bd = {}
    for name, (code, deps) in m.derived.items():
        if not name.startswith("AntiSF"):
            continue
        v0 = m.nf_values(p0)[name]
        g = np.zeros(m.n)
        for dname in deps:
            if dname in m.index:
                dp = p0.copy(); dp[m.index[dname]] += 1e-5
                dm = p0.copy(); dm[m.index[dname]] -= 1e-5
                g[m.index[dname]] = (m.nf_values(dp)[name] - m.nf_values(dm)[name]) / 2e-5
        gk = g[keep_fx]
        s = float(np.sqrt(gk @ C_fx @ gk))
        bd[name] = {"value": v0, "sigma": s, "Z_boundary": v0 / s if s > 0 else None}
    out["antisf_boundary"] = bd
    (OUT / "COMBINED_FISHER.json").write_text(json.dumps(out, indent=1))
    print(f"done {time.time()-t0:.0f}s", flush=True)


if __name__ == "__main__":
    main()
