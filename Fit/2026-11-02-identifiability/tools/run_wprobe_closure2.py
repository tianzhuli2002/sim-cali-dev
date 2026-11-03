#!/usr/bin/env python3
"""W closure round 2: alt-MC variance included; role-specific vs historical pooled AntiSF."""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
import wprobe_identifiability as W  # noqa: E402
from run_wprobe_study import EXTERNAL, RES, SAMPLES, load  # noqa: E402

HIST_CFG = "/home/leet/FF/sim_cali_test/Fit/ttbar/fits/trex/configs/config_SIM_CAL_GN2v01_PCBT_HyPER_ttbar_herwig_pythia_alt.config"


def main():
    pooled = W.pooled_eps_from_trex_config(HIST_CFG)
    out = []
    for groups in [(0,), (0, 1, 2)]:
        d = {g: load(s, "prod", groups) for g, s in SAMPLES.items()}
        st = load("single_top", "prod", groups)
        for ext in ("bl", "blc"):
            for resp in ("role_specific", "pooled_historical"):
                cfg = W.Config(name="", groups=groups, sv_mode="prod", other_rates="free", sf_prior=EXTERNAL[ext])
                t, t2, el, eh, pre_nom = d["Py8"]
                model = W.WModel(cfg, t, t2, el, eh, st[0], st[1],
                                 eps_override=None if resp == "role_specific" else pooled)
                for gen in ("Herwig", "Sherpa"):
                    ta, ta2, ela, eha, pre = d[gen]
                    alt = W.WModel(W.Config(name="a", groups=groups, sv_mode="prod", theta="fixed"),
                                   ta, ta2, ela, eha, st[0], st[1])
                    data = alt.mu(alt.p0)
                    alt_var = alt.mc_var() - st[1].sum(axis=(-1, -2, -3)).reshape(-1)
                    r_role, r_pool, th_g, th_ij, rate_t, kap_t = W.truth_targets(model, ta, ela, eha, pre_nom, pre)
                    centre = model.p0.copy()
                    for a, k in enumerate(model.kind):
                        if k[0] == "sf":
                            centre[a] = r_pool[k[1], k[3], k[2]]
                    th = [a for a, n in enumerate(model.names) if n.startswith("thetaA")]
                    for vn, fixed in {"theta_free": {}, "theta_nominal": {a: 0.0 for a in th},
                                      "oracle": {**{a: th_g for a in th}, **rate_t, **kap_t}}.items():
                        p, cov, chi2, nit = W.fit(model, data, fixed=fixed, prior_centre=centre, extra_var=alt_var)
                        sfc = [(a, k) for a, k in enumerate(model.kind) if k[0] == "sf" and k[1] == 1]
                        dev = np.array([p[a] - r_pool[1, k[3], k[2]] for a, k in sfc])
                        sig = np.array([np.sqrt(cov[a, a]) for a, k in sfc])
                        rec = {"groups": "G" + "".join(map(str, groups)), "external": ext, "response": resp,
                               "generator": gen, "variant": vn, "chi2": chi2, "ndf_cells": int((data > 0).sum()),
                               "truth_theta": th_g, "fit_theta": [float(p[a]) for a in th],
                               "sigma_theta": [float(np.sqrt(cov[a, a])) for a in th if np.isfinite(cov[a, a])],
                               "sfc_bias_rms": float(np.sqrt((dev**2).mean())),
                               "sfc_pull_rms": float(np.sqrt(((dev / sig) ** 2).mean())),
                               "sfc_risk_rms": float(np.sqrt((dev**2 + sig**2).mean())),
                               "sfc_worst_pull": float(np.abs(dev / sig).max())}
                        out.append(rec)
                        print(f"{rec['groups']} {ext:3s} {resp:17s} {gen:6s} {vn:13s} chi2={chi2:8.1f}/{rec['ndf_cells']}"
                              f" theta fit={rec['fit_theta']} truth={th_g:+.3f}  SFc bias rms={rec['sfc_bias_rms']:.4f}"
                              f" pull rms={rec['sfc_pull_rms']:.2f} worst={rec['sfc_worst_pull']:.1f} risk={rec['sfc_risk_rms']:.4f}",
                              flush=True)
    (RES / "W_CLOSURE2.json").write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
