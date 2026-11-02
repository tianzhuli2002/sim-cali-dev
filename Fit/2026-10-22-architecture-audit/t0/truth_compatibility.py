#!/usr/bin/env python3
"""T0: direct-truth topology compatibility of generator effective SFs.

For every SF coordinate (flavour x PCBT interval x pT) compare the direct
generator truth ratio P_data/P_model in ttbar and in Zll:

    Delta = log t_Z - log t_tt

Two families of comparison are made.

* COHERENT: the same generator swap in both topologies.  The product-NLL model
  is Sherpa in both topologies (tt_sh_bnf3 and the Sherpa Zll model), so the
  coherent data world is Pythia8-showered in both: Powheg+Py8 ttbar with
  Powheg+Py8 or MG+Py8 Zll.
* STRESS: the exact mixed truth pairs used by C1..C5, where the unstressed
  topology has truth 1 exactly.  For these the shared fit is forced to
  compromise; the lower bound on the pair pull RMS is |Delta|/(2 sigma_fit).

Truth inputs (all data/model, Sumw2 MC errors, independent samples):
  ttbar b,c : 2026-10-16 TTBAR_GENERATOR_TRUTH.csv (corrected Sherpa SL + fixed PPDL)
  ttbar l   : 2026-10-16 light_topology_u0_gn2flip[_ttbar_herwig] W probe
              (full Sherpa nonallhad; no SL/PPDL correction is available there)
  Zll       : 2026-10-18 ZLL_DIRECT_TRUTH_CROSSCHECK.csv (Powheg, MadGraph)
"""
from __future__ import annotations

import csv
import math
from pathlib import Path

FIT = Path(__file__).resolve().parents[2]
OUT = Path(__file__).resolve().parents[1] / "results"
TT_BC = FIT / "2026-10-16-corrected-sherpa-closure/results/TTBAR_GENERATOR_TRUTH.csv"
TT_L = {"sherpa": FIT / "2026-10-16-corrected-sherpa-closure/results/light_topology_u0_gn2flip/tagger_process_sf_points.csv",
        "herwig": FIT / "2026-10-16-corrected-sherpa-closure/results/light_topology_u0_gn2flip_ttbar_herwig/tagger_process_sf_points.csv"}
Z_TRUTH = FIT / "2026-10-18-causal-likelihood-design/results/ZLL_DIRECT_TRUTH_CROSSCHECK.csv"
STRESS = FIT / "2026-10-20-causal-integration/combined/COMBINED_STRESS_MATRIX.csv"

WPS = (90, 85, 77, 70, 65)
PTS = ((20, 40), (40, 60), (60, 140), (140, 400))
INTERVAL_TO_WP = {"90-85": 90, "85-77": 85, "77-70": 77, "70-65": 70, "65-0": 65}
COORDS = [f"SF{f}_pcbt{wp}_{lo}_{hi}" for f in "bcl" for wp in WPS for lo, hi in PTS]


def load_tt() -> dict[str, dict[str, tuple[float, float]]]:
    out: dict[str, dict[str, tuple[float, float]]] = {"sherpa": {}, "herwig": {}}
    key = {"Sherpa_SL_to_Pythia_SL": "sherpa", "Herwig_full_to_Pythia_full": "herwig"}
    for r in csv.DictReader(TT_BC.open()):
        name = f"SF{r['flavour']}_pcbt{r['working_point']}_{r['pt_low']}_{r['pt_high']}"
        out[key[r["generator_comparison"]]][name] = (
            float(r["truth_sf_alt_over_nominal"]), float(r["truth_sf_error_independent_mc"]))
    for gen, path in TT_L.items():
        for r in csv.DictReader(path.open()):
            if r["process"] != "ttbar" or r["probe"] != "W" or r["flavour_token"] != "l":
                continue
            if r["pcbt_interval"] not in INTERVAL_TO_WP:
                continue
            if r["status"] != "ok":
                raise RuntimeError(f"{path}: non-ok truth row {r['pcbt_interval']} {r['pt_low']}")
            name = f"SFl_pcbt{INTERVAL_TO_WP[r['pcbt_interval']]}_{r['pt_low']}_{r['pt_high']}"
            out[gen][name] = (float(r["truth_sf"]), float(r["truth_sf_error"]))
    for gen in out:
        missing = set(COORDS) - set(out[gen])
        if missing:
            raise RuntimeError(f"ttbar {gen}: missing truth coordinates {sorted(missing)}")
    return out


def load_z() -> tuple[dict, dict]:
    truth: dict[str, dict[str, tuple[float, float]]] = {"powheg": {}, "madgraph": {}}
    alt_eff: dict[str, dict[str, tuple[float, float]]] = {"powheg": {}, "madgraph": {}}
    key = {"Powheg+Pythia8": "powheg", "MadGraph+Pythia8": "madgraph"}
    for r in csv.DictReader(Z_TRUTH.open()):
        gen = key.get(r["generator_alternative"])
        if gen is None:
            continue
        wp = "65" if r["working_point"].startswith("65 union") else r["working_point"]
        name = f"SF{r['flavour']}_pcbt{wp}_{r['pt_low_GeV']}_{r['pt_high_GeV']}"
        if r["status"] != "PASS":
            raise RuntimeError(f"Z truth {gen} {name}: status {r['status']}")
        truth[gen][name] = (float(r["independent_direct_truth_sf"]), float(r["independent_direct_truth_error"]))
        alt_eff[gen][name] = (float(r["alternative_efficiency"]), float(r["alternative_efficiency_error"]))
    for gen in truth:
        if set(truth[gen]) != set(COORDS):
            raise RuntimeError(f"Z {gen}: truth coordinates incomplete")
    return truth, alt_eff


def log_delta(a: tuple[float, float], b: tuple[float, float]) -> tuple[float, float]:
    """log(a) - log(b) and its independent error."""
    if a[0] <= 0 or b[0] <= 0:
        raise ValueError(f"non-positive truth ratio {a} {b}")
    return math.log(a[0]) - math.log(b[0]), math.hypot(a[1] / a[0], b[1] / b[0])


def load_stress_errors() -> dict[tuple[str, str], dict[str, float]]:
    """Shared-SF fit errors per (scenario, architecture) for the forced-compromise bound."""
    out: dict[tuple[str, str], dict[str, float]] = {}
    for r in csv.DictReader(STRESS.open()):
        if r["covQual"] != "3" or r["scope"] != "ttbar":
            continue
        if r["fit_parameter_name"] not in ("", r["parameter"]):
            continue
        out.setdefault((r["scenario"], r["architecture"]), {})[r["parameter"]] = float(r["fit_error"])
    return out


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    tt, = (load_tt(),)
    z, z_alt = load_z()
    one = {c: (1.0, 0.0) for c in COORDS}

    comparisons = {
        # label: (ttbar truth, Zll truth, class)
        "COH_tt_Py8/Sh_vs_Z_PowhegPy8/Sh": (tt["sherpa"], z["powheg"], "coherent"),
        "COH_tt_Py8/Sh_vs_Z_MGPy8/Sh": (tt["sherpa"], z["madgraph"], "coherent"),
        "C1_tt_Py8/Hw_vs_Z_nominal": (tt["herwig"], one, "stress"),
        "C2_tt_Py8/Sh_vs_Z_nominal": (tt["sherpa"], one, "stress"),
        "C3_tt_nominal_vs_Z_Powheg/Sh": (one, z["powheg"], "stress"),
        "C4_tt_Py8/Hw_vs_Z_Powheg/Sh": (tt["herwig"], z["powheg"], "stress"),
        "C5_tt_nominal_vs_Z_MG/Sh": (one, z["madgraph"], "stress"),
    }
    rows, summary = [], []
    for label, (t_tt, t_z, kind) in comparisons.items():
        per_flavour: dict[str, list[float]] = {f: [] for f in "bcl"}
        for c in COORDS:
            d, e = log_delta(t_z[c], t_tt[c])
            sig = d / e if e > 0 else math.nan
            per_flavour[c[2]].append(sig)
            rows.append({"comparison": label, "class": kind, "parameter": c,
                         "truth_tt": t_tt[c][0], "truth_tt_error": t_tt[c][1],
                         "truth_z": t_z[c][0], "truth_z_error": t_z[c][1],
                         "log_delta_z_minus_tt": d, "log_delta_error": e, "significance": sig})
        allsig = [s for f in "bcl" for s in per_flavour[f]]
        for f, sigs in list(per_flavour.items()) + [("all", allsig)]:
            chi2 = sum(s * s for s in sigs)
            summary.append({"comparison": label, "class": kind, "flavour": f, "ndf": len(sigs),
                            "chi2": chi2, "chi2_per_ndf": chi2 / len(sigs),
                            "max_abs_significance": max(abs(s) for s in sigs),
                            "worst_parameter": [c for c in COORDS if (f == "all" or c[2] == f)][
                                max(range(len(sigs)), key=lambda i: abs(sigs[i]))]})

    # Same-shower Zll ME comparison: Powheg vs MadGraph (common Sherpa denominator cancels).
    zz = []
    for c in COORDS:
        d, e = log_delta(z_alt["powheg"][c], z_alt["madgraph"][c])
        zz.append({"parameter": c, "log_powheg_over_mg": d, "error": e, "significance": d / e})
    for f in "bcl":
        sigs = [r["significance"] for r in zz if r["parameter"][2] == f]
        summary.append({"comparison": "Z_PowhegPy8_vs_MGPy8 (same shower)", "class": "Z-internal",
                        "flavour": f, "ndf": len(sigs), "chi2": sum(s * s for s in sigs),
                        "chi2_per_ndf": sum(s * s for s in sigs) / len(sigs),
                        "max_abs_significance": max(abs(s) for s in sigs),
                        "worst_parameter": [r["parameter"] for r in zz if r["parameter"][2] == f][
                            max(range(len(sigs)), key=lambda i: abs(sigs[i]))]})

    # Forced-compromise bound for shared SFs: min over mu of the two pulls -> |Delta_lin|/(2 sigma).
    errors = load_stress_errors()
    bound = []
    for (scen, arch), errs in sorted(errors.items()):
        label = next((k for k in comparisons if k.startswith(scen + "_")), None)
        if label is None:
            continue
        t_tt, t_z, _ = comparisons[label]
        for f in "bcl":
            vals = []
            for c in COORDS:
                if c[2] != f or c not in errs:
                    continue
                if arch in ("AZS",) and f == "l" or arch == "AZCS" and f in "cl":
                    continue  # not shared in this architecture
                vals.append(abs(t_z[c][0] - t_tt[c][0]) / (2.0 * errs[c]))
            if vals:
                bound.append({"scenario": scen, "architecture": arch, "flavour": f,
                              "min_pair_pull_rms_lower_bound": math.sqrt(sum(v * v for v in vals) / len(vals)),
                              "max_coordinate_bound": max(vals), "n": len(vals)})

    for name, data in (("T0_TRUTH_COMPATIBILITY_COORDINATES.csv", rows),
                       ("T0_TRUTH_COMPATIBILITY_SUMMARY.csv", summary),
                       ("T0_Z_POWHEG_VS_MG_SAME_SHOWER.csv", zz),
                       ("T0_SHARED_FIT_FORCED_COMPROMISE_BOUND.csv", bound)):
        with (OUT / name).open("w", newline="") as stream:
            w = csv.DictWriter(stream, fieldnames=list(data[0]))
            w.writeheader()
            w.writerows(data)
    for s in summary:
        print(f"{s['comparison']:40s} {s['flavour']:4s} chi2/ndf={s['chi2']:8.1f}/{s['ndf']:2d}"
              f"  max|z|={s['max_abs_significance']:5.1f} ({s['worst_parameter']})")
    print()
    for b in bound:
        print(f"{b['scenario']} {b['architecture']:5s} {b['flavour']} forced pair-pull RMS >= "
              f"{b['min_pair_pull_rms_lower_bound']:.2f} (max {b['max_coordinate_bound']:.1f})")


if __name__ == "__main__":
    main()
