#!/usr/bin/env python3
"""Validate trex_like against an actual TRExFitter fit (historical ttbar Herwig job).

Compares (1) Hesse uncertainties at the TREx best-fit point and (2) an independent
best fit, for every free NormFactor, under both Tau conventions.
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
import trex_like as T  # noqa: E402

JOB = "SIM_CAL_GN2v01_PCBT_HyPER_ttbar_herwig_pythia_alt"
BASE = Path("/home/leet/FF/sim_cali_test/Fit/ttbar/fits/trex")
CFG = BASE / "configs" / f"config_{JOB}.config"
FIT = BASE / JOB / "Fits" / f"{JOB}.txt"
OUT = Path(__file__).resolve().parents[1] / "results" / "TREX_LIKE_VALIDATION.json"


def read_trex_fit(path):
    vals = {}
    sec = None
    for line in path.read_text().splitlines():
        s = line.strip()
        if s in ("NUISANCE_PARAMETERS", "CORRELATION_MATRIX", "NLL"):
            sec = s
            continue
        if sec == "NUISANCE_PARAMETERS" and s:
            parts = s.split()
            if len(parts) == 4:
                vals[parts[0]] = (float(parts[1]), float(parts[2]), -float(parts[3]))
        if sec == "NLL" and s:
            vals["__NLL__"] = float(s.split()[0])
    return vals


def main():
    t0 = time.time()
    trex = read_trex_fit(FIT)
    out = {"job": JOB, "config": str(CFG), "fit": str(FIT)}
    m = T.load(CFG)
    for conv in ("inv_tau", "inv_sqrt2tau"):
        m.tau_sigma = conv
        if conv == "inv_tau":
            print(f"loaded {len(m.mc)} MC blocks, {m.nbins} bins, {m.n} free NFs, "
                  f"{int(m.gamma_on.sum())} gamma bins, {len(m.derived)} expressions in {time.time()-t0:.0f}s", flush=True)
        missing = [n for n in m.free if n not in trex]
        if missing:
            raise KeyError(f"free NFs absent from TREx fit result: {missing[:5]}")
        p_trex = np.array([trex[n][0] for n in m.free])
        I, J, W = m.fisher(p_trex, data=m.data)
        cov = np.linalg.pinv(I, rcond=1e-15)
        sig = np.sqrt(np.diag(cov))
        ratio = np.array([s / trex[n][1] for s, n in zip(sig, m.free)])
        rec = {"hesse_ratio_ours_over_trex": {n: float(r) for n, r in zip(m.free, ratio)},
               "hesse_ratio_median": float(np.median(ratio)),
               "hesse_ratio_p05_p95": [float(np.percentile(ratio, 5)), float(np.percentile(ratio, 95))],
               "worst": sorted(((abs(r - 1), n, float(r)) for n, r in zip(m.free, ratio)), reverse=True)[:8]}
        tau_names = list(m.tau)
        rec["tau_ratio"] = {n: float(ratio[m.index[n]]) for n in tau_names}
        out[conv] = rec
        print(conv, "median sigma ratio", rec["hesse_ratio_median"], "p05/p95", rec["hesse_ratio_p05_p95"],
              "tau-param ratios", np.round(list(rec["tau_ratio"].values()), 3), flush=True)
        if conv == "inv_tau":
            p_fit, cov_fit, chi2, nit = m.fit(m.data, verbose=False)
            dv = np.array([(p_fit[m.index[n]] - trex[n][0]) / trex[n][1] for n in m.free])
            out["independent_fit"] = {
                "iterations": nit, "chi2": chi2,
                "max_abs_delta_over_trex_sigma": float(np.abs(dv).max()),
                "median_abs_delta_over_trex_sigma": float(np.median(np.abs(dv))),
                "worst": sorted(((abs(d), n) for n, d in zip(m.free, dv)), reverse=True)[:8]}
            print("independent fit: max |delta|/sigma_TREx", out["independent_fit"]["max_abs_delta_over_trex_sigma"],
                  "median", out["independent_fit"]["median_abs_delta_over_trex_sigma"], flush=True)
    OUT.write_text(json.dumps(out, indent=1))
    print(f"done {time.time()-t0:.0f}s")


if __name__ == "__main__":
    main()
