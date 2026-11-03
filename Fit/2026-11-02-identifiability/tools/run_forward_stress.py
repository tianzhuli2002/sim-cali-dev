#!/usr/bin/env python3
"""Forward generator stresses in the real combined model (Py8 model -> alt ttbar pseudo-data)."""
import copy, json, sys, time
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).parent))
import trex_like as T
from run_combined_fisher import CFG, VIRTUAL, SF_RE, OUT

ALTS = {"Herwig": "ttbar_nonallhad_Herwig_run3", "SherpaSL_Py8DL": "ttbar_nonallhad_SherpaSL_PPy8DL_run3"}

def swapped(spec, new):
    sp = copy.deepcopy(spec)
    n = 0
    for s in sp["samples"]:
        files = [x.strip() for x in s["HistoFiles"].split(",")]
        if "ttbar_nonallhad_run3" in files:
            s["HistoFiles"] = ",".join(new if f == "ttbar_nonallhad_run3" else f for f in files); n += 1
    if n == 0:
        raise RuntimeError("no ttbar nominal samples to swap")
    return sp

def main():
    t0 = time.time()
    spec = T.parse_trex_config(CFG)
    m = T.TrexModel(spec, virtual=VIRTUAL, skip_data=True); m.add_theta_mode()
    out = {}
    for gen, f in ALTS.items():
        a = T.TrexModel(swapped(spec, f), virtual=VIRTUAL, skip_data=True)
        data = a.mu(a.p0); alt_var = a.nominal_sumw2
        res = {}
        for vn, fixed in (("theta_fixed", {"thetaA": 0.0}), ("theta_free", {})):
            p, cov, chi2, nit = m.fit(data, fixed=fixed, extra_var=alt_var)
            sf = {n: (float(p[i]), float(np.sqrt(cov[i, i]))) for n, i in m.index.items() if SF_RE.match(n)}
            res[vn] = {"chi2": chi2, "nbins": int((data > 0).sum()), "iterations": nit,
                       "thetaA": [float(p[m.index['thetaA']]), float(np.sqrt(cov[m.index['thetaA'], m.index['thetaA']])) if vn == "theta_free" else 0.0],
                       "sf": sf}
            dev = np.array([(v - 1) / s for v, s in sf.values()])
            print(f"{gen:15s} {vn:12s} chi2={chi2:8.1f}/{res[vn]['nbins']} theta={res[vn]['thetaA'][0]:+.4f} "
                  f"|SF-1|/sigma rms={np.sqrt((dev**2).mean()):.2f} max={np.abs(dev).max():.1f} ({time.time()-t0:.0f}s)", flush=True)
        out[gen] = res
    (OUT / "FORWARD_STRESS.json").write_text(json.dumps(out, indent=1))
    print("done", flush=True)

if __name__ == "__main__":
    main()
