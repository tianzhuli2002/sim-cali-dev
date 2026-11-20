"""Profile-likelihood check of the accepted (clone profile-Hessian) errors of one fit.

Usage (Fit environment): python -m native_fit.profile_check JOBDIR [PARAMETER ...]
Each parameter is fixed at its optimum +- 1 accepted sigma and every other parameter (gammas included) is refitted with
the exact clone; q = 2 Delta NLL is 1 for a parabolic profile and sigma_profile = sigma / sqrt(q).
Default parameters: the four charm 65-0 SFs, bottom 90-85 at 20-40 GeV, and the three parameters whose native HESSE
error departs most from the accepted error (NativeRefit/native_check.csv).
Writes JOBDIR/NativeRefit/profile_check.csv.
"""
from __future__ import annotations

import csv
import math
import pickle
import sys
from pathlib import Path

import numpy as np

from native_fit.likeclone import Clone


def default_parameters(job: Path):
    names = [f"SFc_pcbt65_{p}" for p in ("20_40", "40_60", "60_140", "140_400")] + ["SFb_pcbt90_20_40"]
    rows = list(csv.DictReader(open(job / "NativeRefit" / "native_check.csv")))
    rows.sort(key=lambda r: -abs(math.log(float(r["error_ratio_native_over_clone"]))))
    names += [r["parameter"] for r in rows if r["parameter"] not in names][:3]
    return names


def main(jobdir, parameters):
    job = Path(jobdir).resolve()
    native = job / "NativeRefit"
    tau = {r["name"]: float(r["tau"]) for r in csv.DictReader(open(job / "PARAMETERS.csv")) if r.get("tau")}
    C = Clone(pickle.load(open(native / "dump.pkl", "rb")), tau=tau)
    ref = pickle.load(open(native / "clone.pkl", "rb"))
    th = np.array([ref["theta"][n] for n in C.names])
    f0 = C.nll(th)
    rows = []
    for n in parameters or default_parameters(job):
        row = dict(parameter=n, value=ref["val"][n], accepted_error=ref["err"][n])
        for sign, label in ((+1, "up"), (-1, "down")):
            t = th.copy()
            t[C.pidx[n]] = ref["val"][n] + sign * ref["err"][n]
            t, f, info = C.minimise(t, tol=1e-9, maxit=1500, fixed=[C.pidx[n]])
            q = 2 * (f - f0)
            row[f"q_{label}"] = q
            row[f"profile_error_{label}"] = ref["err"][n] / math.sqrt(q) if q > 0 else float("nan")
            row[f"edm_{label}"] = info["edm"]
        rows.append(row)
        print(f"{n:24s} {row['value']:.5f} +- {row['accepted_error']:.5f} | q(+1s) {row['q_up']:.3f} q(-1s) {row['q_down']:.3f}", flush=True)
    with open(native / "profile_check.csv", "w", newline="") as h:
        w = csv.DictWriter(h, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    if len(sys.argv) < 2:
        raise SystemExit(__doc__)
    main(sys.argv[1], sys.argv[2:])
