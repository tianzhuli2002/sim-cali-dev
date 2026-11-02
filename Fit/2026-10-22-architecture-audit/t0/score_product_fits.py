#!/usr/bin/env python3
"""Score exact product-NLL RooFitResults against the T0 direct-truth tables.

Unlike roo_joint_exact_stress.extract_fit, this uses one truth source for all
scenarios (t0/truth_compatibility.py loaders), so ttbar SFl is scored for the
Sherpa and Herwig stresses as well.  Local Zll SFs (Zll_SF*) are scored against
the Zll truth; shared SFs are scored against both truths.

Usage (from Fit/ after source setup.sh):
  python 2026-10-22-architecture-audit/t0/score_product_fits.py RESULT.root[:SCENARIO] ...
"""
from __future__ import annotations

import csv
import math
import re
import sys
from pathlib import Path

import ROOT

sys.path.insert(0, str(Path(__file__).resolve().parent))
from truth_compatibility import COORDS, load_tt, load_z  # noqa: E402

OUT = Path(__file__).resolve().parents[1] / "results"
TRUTH_KIND = {"C0": ("nominal", "nominal"), "C1": ("herwig", "nominal"), "C2": ("sherpa", "nominal"),
              "C3": ("nominal", "powheg"), "C4": ("herwig", "powheg"), "C5": ("nominal", "madgraph"),
              "C6": ("sherpa", "powheg"), "C7": ("sherpa", "madgraph")}
NUISANCES = ("alpha_Zll_CharmCV_PowhegLogit", "theta_Z_CharmEfficiencyTransfer",
             "theta_Z_LightTransfer", "theta_W_B_CORRECTED_ALLFILES", "theta_Z_CoherentTransfer")
TOPO = "theta_Z_CoherentTransfer"


def transfer_template(result_path: Path) -> dict[str, float]:
    """AZT: read the template recorded in RUN_INFO (Z SF = mu * exp(theta * v))."""
    info = result_path.with_name(result_path.name.replace("_RooFitResult.root", "_RUN_INFO.txt")).read_text()
    template_path = Path(info.split("transfer_template=")[1].split()[0])
    if not template_path.is_absolute():
        template_path = Path(__file__).resolve().parents[2] / template_path
    with template_path.open() as stream:
        return {r["parameter"]: float(r["log_transfer"]) for r in csv.DictReader(stream)}


def truth_maps():
    tt = load_tt()
    z, _ = load_z()
    one = {c: (1.0, 0.0) for c in COORDS}
    return ({"nominal": one, "sherpa": tt["sherpa"], "herwig": tt["herwig"]},
            {"nominal": one, "powheg": z["powheg"], "madgraph": z["madgraph"]})


def main(args: list[str]) -> None:
    tt_truth, z_truth = truth_maps()
    points, summary, nuis = [], [], []
    for arg in args:
        path_s, _, scen = arg.partition(":")
        path = Path(path_s)
        tag = path.name.removesuffix("_RooFitResult.root")
        scen = scen or tag.split("_")[0]
        arch = tag.split("_", 1)[1]
        f = ROOT.TFile.Open(str(path))
        fr = f.Get("RooFitResult")
        if not fr:
            raise RuntimeError(f"{path}: no RooFitResult")
        pars = fr.floatParsFinal()
        names = [pars.at(i).GetName() for i in range(pars.getSize())]
        val = {n: pars.at(i).getVal() for i, n in enumerate(names)}
        err = {n: pars.at(i).getError() for i, n in enumerate(names)}
        cor = fr.correlationMatrix()
        idx = {n: i for i, n in enumerate(names)}
        tk, zk = TRUTH_KIND[scen]
        template = transfer_template(path) if TOPO in val else {}
        for c in COORDS:
            for scope, truth in (("ttbar", tt_truth[tk]), ("zll", z_truth[zk])):
                fit_name = f"Zll_{c}" if scope == "zll" and f"Zll_{c}" in val else c
                if fit_name not in val:
                    raise RuntimeError(f"{tag}: {fit_name} not floating")
                t, te = truth[c]
                v, e = val[fit_name], err[fit_name]
                if scope == "zll" and template.get(c, 0.0) != 0.0:
                    # Effective Zll SF and its error from the (mu, theta) covariance.
                    tv, mu = template[c], val[fit_name]
                    rho = cor[idx[fit_name]][idx[TOPO]]
                    rel2 = (e / mu) ** 2 + (tv * err[TOPO]) ** 2 + 2 * tv * rho * err[TOPO] * e / mu
                    v = mu * math.exp(val[TOPO] * tv)
                    e = v * math.sqrt(rel2)
                at_limit = v <= 0.5 + 1e-3 or v >= 5.0 - 1e-3
                points.append({"scenario": scen, "architecture": arch, "scope": scope, "parameter": c,
                               "fit_parameter": fit_name, "fit_value": v, "fit_error": e, "truth": t,
                               "truth_error": te, "pull_fit": (v - t) / e if e > 0 else math.nan,
                               "pull_independent": (v - t) / math.hypot(e, te) if e > 0 else math.nan,
                               "at_range_limit": at_limit})
        for scope in ("ttbar", "zll"):
            for fl in "bcl":
                sel = [p for p in points if p["scenario"] == scen and p["architecture"] == arch
                       and p["scope"] == scope and p["parameter"][2] == fl]
                pf = [p["pull_fit"] for p in sel]
                pi = [p["pull_independent"] for p in sel]
                w = max(sel, key=lambda p: abs(p["pull_independent"]))
                summary.append({"scenario": scen, "architecture": arch, "status": fr.status(),
                                "covQual": fr.covQual(), "edm": fr.edm(), "scope": scope,
                                "truth_kind": tk if scope == "ttbar" else zk, "flavour": fl,
                                "rms_fit": math.sqrt(sum(x * x for x in pf) / len(pf)),
                                "rms_independent": math.sqrt(sum(x * x for x in pi) / len(pi)),
                                "worst_independent": w["pull_independent"], "worst_parameter": w["parameter"],
                                "n_at_limit": sum(p["at_range_limit"] for p in sel)})
        for n in NUISANCES:
            if n in val:
                rho = max(((abs(cor[idx[n]][idx[m]]), m) for m in names if re.match(r"^(Zll_)?SF[bcl]_", m)))
                nuis.append({"scenario": scen, "architecture": arch, "nuisance": n, "value": val[n],
                             "error": err[n], "max_abs_rho_sf": rho[0], "max_rho_parameter": rho[1]})
        f.Close()
    stem = "PRODUCT_FIT_SCORES"
    for suffix, data in (("COORDINATES", points), ("SUMMARY", summary), ("NUISANCES", nuis)):
        if not data:
            continue
        with (OUT / f"{stem}_{suffix}.csv").open("w", newline="") as stream:
            wr = csv.DictWriter(stream, fieldnames=list(data[0]))
            wr.writeheader()
            wr.writerows(data)
    for s in summary:
        print(f"{s['scenario']} {s['architecture']:5s} cq={s['covQual']} {s['scope']:5s} {s['truth_kind']:8s} "
              f"{s['flavour']} rmsF={s['rms_fit']:5.2f} rmsI={s['rms_independent']:5.2f} "
              f"worst={s['worst_independent']:+5.1f} {s['worst_parameter']} lim={s['n_at_limit']}")
    for n in nuis:
        print(f"{n['scenario']} {n['architecture']} {n['nuisance']} = {n['value']:.3f} ± {n['error']:.3f}"
              f"  max|rho_SF|={n['max_abs_rho_sf']:.2f} ({n['max_rho_parameter']})")


if __name__ == "__main__":
    main(sys.argv[1:])
