#!/usr/bin/env python3
"""Build leave-one-generator-out coherent c/l topology-transfer templates.

v_i = delta_i * max(0, 1 - e_i^2/delta_i^2)   (per-coordinate Wiener shrinkage)
with delta = log t_Z(g/Sherpa) - log t_tt(Py8/Sherpa) and e its MC error.
Only SFc/SFl coordinates carry a transfer; SFb is frozen (b-side, P5).
SFl pcbt70/pcbt65 carry none: ttbar-only sigma(SFl) there is 0.5-1.9 (C3/AZS),
so a light transfer in those cells is unidentifiable and Zll alone sets them.
The template from generator g is used to fit pseudo-data of the *other* Z
generator, so closure is never scored on the template's source generator.
Endpoint semantics: Z SF = shared SF * exp(theta * v), theta ~ N(0,1).
"""
import csv, math
from pathlib import Path
from truth_compatibility import COORDS, load_tt, load_z
OUT = Path(__file__).resolve().parents[1] / "results"
tt = load_tt()["sherpa"]; z, _ = load_z()
for src in ("powheg", "madgraph"):
    rows = []
    for c in COORDS:
        d = math.log(z[src][c][0]) - math.log(tt[c][0])
        e = math.hypot(z[src][c][1] / z[src][c][0], tt[c][1] / tt[c][0])
        shrink = max(0.0, 1.0 - (e * e) / (d * d)) if d != 0 else 0.0
        tight_light = c[2] == "l" and ("pcbt70" in c or "pcbt65" in c)
        v = d * shrink if c[2] in "cl" and not tight_light else 0.0
        rows.append({"parameter": c, "delta": d, "delta_error": e, "shrink": shrink, "log_transfer": v})
    path = OUT / f"TRANSFER_TEMPLATE_from_{src}.csv"
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    big = sorted(rows, key=lambda r: -abs(r["log_transfer"]))[:8]
    print(src, "nonzero:", sum(r["log_transfer"] != 0 for r in rows), "largest:", ", ".join(f"{r['parameter']}:{r['log_transfer']:+.3f}" for r in big))
