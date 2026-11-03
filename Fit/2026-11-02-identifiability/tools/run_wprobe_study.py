#!/usr/bin/env python3
"""E3/E4/E6 W-probe study: Fisher geometry + exact Asimov MC->MC fits.

Run from Fit/ after `source setup.sh`:
    python3 2026-11-02-identifiability/tools/run_wprobe_study.py
"""
from __future__ import annotations

import itertools
import json
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
import wprobe_identifiability as W  # noqa: E402

RES = Path(__file__).resolve().parents[1] / "results"
SAMPLES = {"Py8": "ttbar_nonallhad", "Herwig": "ttbar_nonallhad_Herwig", "Sherpa": "ttbar_nonallhad_Sherpa"}

# External information emulating what bLep (SFb) and Z (SFl, SFc) supply in the
# joint likelihood.  Widths are proxies, not measured posteriors.
EXTERNAL = {
    "none": (None, None, None),
    "bl": (0.10, None, 0.03),        # Z light ~10%, bLep b ~3%
    "blc": (0.10, 0.10, 0.03),       # + Z HIER3 charm ~10%
}
KAPPA = {"default": (0.05, 0.20, 0.02), "loose": (0.20, 0.50, 0.10), "free": (None, None, None)}


def load(sample, sv_mode, groups):
    return W.load_groups(RES / f"W_SV_{sample}_run3.npz", sv_mode, groups)


def build(cfg, cache):
    key = (cfg.sv_mode, cfg.groups)
    if key not in cache:
        cache[key] = {g: load(s, cfg.sv_mode, cfg.groups) for g, s in SAMPLES.items()}
        cache[key]["st"] = load("single_top", cfg.sv_mode, cfg.groups)
    d = cache[key]
    t, t2, el, eh, pre = d["Py8"]
    st, st2 = d["st"][0], d["st"][1]
    return W.WModel(cfg, t, t2, el, eh, st, st2), d


def idx(model, prefix):
    return [a for a, n in enumerate(model.names) if n.startswith(prefix)]


def theta_summary(model, I):
    """sigma(theta), SFc degradation from floating theta, max |rho(theta,SFc)|."""
    th = idx(model, "thetaA")
    sfc = idx(model, "SFc_")
    cov = np.linalg.pinv(I, rcond=1e-14)
    keep = [a for a in range(model.n) if a not in th]
    cov_fix = np.linalg.pinv(I[np.ix_(keep, keep)], rcond=1e-14)
    pos = {a: b for b, a in enumerate(keep)}
    s_free = np.sqrt(np.diag(cov))
    out = {"sigma_theta": [float(s_free[a]) for a in th]}
    if sfc:
        s_fix = np.array([np.sqrt(cov_fix[pos[a], pos[a]]) for a in sfc])
        ratio = s_free[sfc] / s_fix
        rho = np.array([[cov[a, b] / np.sqrt(cov[a, a] * cov[b, b]) for b in sfc] for a in th])
        out["sfc_sigma_ratio_free_over_fixed"] = {model.names[a]: float(r) for a, r in zip(sfc, ratio)}
        out["sfc_sigma_ratio_max"] = float(ratio.max())
        out["sfc_sigma_ratio_median"] = float(np.median(ratio))
        out["max_abs_rho_theta_sfc"] = float(np.abs(rho).max())
        out["sfc_sigma_free"] = {model.names[a]: float(s_free[a]) for a in sfc}
        # coherent charm direction: the linear combination of SFc most correlated with theta
        if th:
            a = th[0]
            v = cov[np.ix_(sfc, [a])][:, 0]
            Csub = cov[np.ix_(sfc, sfc)]
            # R^2 of theta regressed on all SFc (multiple correlation)
            r2 = float(v @ np.linalg.pinv(Csub) @ v / cov[a, a])
            out["theta_multiple_corr_with_all_SFc_R2"] = r2
    # tangent-angle cosine between d mu/d theta and d mu/d SFc (65-0, 60-140) in Fisher metric
    return out


def tangent_cosine(model, J, Wt, a, b):
    va, vb = J[:, a], J[:, b]
    return float((va * Wt * vb).sum() / np.sqrt((va * Wt * va).sum() * (vb * Wt * vb).sum()))


def fisher_grid(cache):
    rows = []
    for groups, sv, other in itertools.product([(0,), (0, 1, 2)], ["prod", "collapsed"], ["fixed", "free"]):
        base = W.Config(name="base", groups=groups, sv_mode=sv, other_rates=other)
        model, _ = build(base, cache)
        t0 = time.time()
        I0, J, Wt = W.fisher(model)
        prior0 = np.diag(model.prior_precision())
        Ilik = I0 - prior0
        th = idx(model, "thetaA")[0]
        c66 = model.names.index("SFc_65-0_pt60-140")
        cos = tangent_cosine(model, J, Wt, th, c66)
        # coherent charm-scale direction: all SFc moved by (eps_c - eps_l)/eps_c pattern is
        # approximated by a uniform scaling of explicit SFc
        for kap, ext in itertools.product(KAPPA, EXTERNAL):
            cfg = W.Config(name="", groups=groups, sv_mode=sv, other_rates=other,
                           kappa_prior=KAPPA[kap], sf_prior=EXTERNAL[ext])
            model.cfg = cfg
            model._build_params()
            I = Ilik + np.diag(model.prior_precision())
            s = theta_summary(model, I)
            rows.append({"groups": "G" + "".join(map(str, groups)), "sv": sv, "other_rates": other,
                         "kappa_prior": kap, "external": ext, "n_cells": int((model.mu(model.p0) > 0).sum()),
                         "n_par": model.n, "tangent_cos_theta_SFc65_60_140_unprofiled": cos, **s})
        print(f"fisher {groups} {sv} {other}: {time.time()-t0:.1f}s", flush=True)
    return rows


def closure(cache, cfg_kw, label):
    """Exact Asimov fits of the Py8 model to Herwig/Sherpa pseudo-data."""
    cfg = W.Config(name=label, **cfg_kw)
    model, d = build(cfg, cache)
    out = {"label": label, "config": {k: (list(v) if isinstance(v, tuple) else v) for k, v in cfg_kw.items()}}
    pre_nom = d["Py8"][4]
    for gen in ("Herwig", "Sherpa"):
        ta, ta2, el, eh, pre = d[gen]
        alt_model = W.WModel(W.Config(name="alt", groups=cfg.groups, sv_mode=cfg.sv_mode, theta="fixed"),
                             ta, ta2, el, eh, d["st"][0], d["st"][1])
        data = alt_model.mu(alt_model.p0)          # alt ttbar + nominal single top
        r_role, r_pool, th_g, th_ij, rate_t, kap_t = W.truth_targets(model, ta, el, eh, pre_nom, pre)
        # prior centre for SF_b / SF_l: direct pooled W response (oracle external information)
        centre = model.p0.copy()
        for a, k in enumerate(model.kind):
            if k[0] == "sf":
                centre[a] = r_pool[k[1], k[3], k[2]]
        th = idx(model, "thetaA")
        variants = {
            "profiled_theta_free": {},
            "profiled_theta_nominal": {a: 0.0 for a in th},
            "profiled_theta_truth": {a: th_g for a in th},
            "oracle_all_nonSF_truth": {**{a: th_g for a in th}, **rate_t, **kap_t},
        }
        res = {"truth_theta_global": th_g, "truth_theta_by_pt_pair": th_ij.tolist()}
        for vn, fixed in variants.items():
            # external priors (if configured) are centred on the direct pooled W
            # response: "the other topologies agree with W" oracle external info.
            p, cov, chi2, nit = W.fit(model, data, fixed=fixed, prior_centre=centre)
            sf = {}
            for a, k in enumerate(model.kind):
                if k[0] == "sf":
                    f, s, kk = k[1], k[2], k[3]
                    sf[model.names[a]] = {
                        "fit": float(p[a]), "sigma": float(np.sqrt(cov[a, a])),
                        "r_W1": float(r_role[0, f, kk, s]), "r_W2": float(r_role[1, f, kk, s]),
                        "r_W_pooled": float(r_pool[f, kk, s])}
            res[vn] = {"chi2": chi2, "n_cells": int((data > 0).sum()), "iterations": nit,
                       "theta": [float(p[a]) for a in th], "sf": sf}
        out[gen] = res
    return out


def summarise_closure(c):
    lines = []
    for gen in ("Herwig", "Sherpa"):
        r = c[gen]
        lines.append(f"  {gen}: truth theta={r['truth_theta_global']:+.4f}")
        for vn in ("oracle_all_nonSF_truth", "profiled_theta_truth", "profiled_theta_nominal", "profiled_theta_free"):
            v = r[vn]
            sfc = {k: x for k, x in v["sf"].items() if k.startswith("SFc_")}
            dev = np.array([x["fit"] - x["r_W_pooled"] for x in sfc.values()])
            sig = np.array([x["sigma"] for x in sfc.values()])
            lines.append(f"    {vn:24s} chi2={v['chi2']:9.1f}/{v['n_cells']} theta={v['theta']}"
                         f"  SFc-r_W: rms={np.sqrt((dev**2).mean()):.4f} rms(pull)={np.sqrt(((dev/sig)**2).mean()):.2f}"
                         f" risk={np.sqrt((dev**2 + sig**2).mean()):.4f}")
    return "\n".join(lines)


def main():
    cache = {}
    t0 = time.time()
    rows = fisher_grid(cache)
    (RES / "W_FISHER_GRID.json").write_text(json.dumps(rows, indent=1))
    print(f"grid done {time.time()-t0:.0f}s", flush=True)
    closures = []
    for groups in [(0,), (0, 1, 2)]:
        for sv in ("prod", "collapsed"):
            for other in ("fixed", "free"):
                for ext in ("bl", "blc"):
                    if sv == "collapsed" and ext != "bl":
                        continue
                    kw = dict(groups=groups, sv_mode=sv, other_rates=other, sf_prior=EXTERNAL[ext])
                    lab = f"G{''.join(map(str, groups))}_{sv}_{other}_{ext}"
                    c = closure(cache, kw, lab)
                    closures.append(c)
                    print(lab); print(summarise_closure(c), flush=True)
    (RES / "W_CLOSURE.json").write_text(json.dumps(closures, indent=1))
    print(f"done {time.time()-t0:.0f}s")


if __name__ == "__main__":
    main()
