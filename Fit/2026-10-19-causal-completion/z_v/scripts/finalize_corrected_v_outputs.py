#!/usr/bin/env python3
import csv, json, sys
from pathlib import Path
import ROOT
import numpy as np

BASE = Path(__file__).resolve().parents[1] / "validated_candidate"
RESULTS, LOGS, FIT, MODEL = (BASE / "results", BASE / "logs", BASE / "exact_fits", BASE / "inputs/model")
old = RESULTS / "ZLL_V_LOGIT_COMMON_MODE_EXACT_FIT_STATUS.csv"
if old.exists():
    old.rename(RESULTS / "ZLL_V_LOGIT_COMMON_MODE_EXACT_FIT_STATUS.partial_writer_error.csv")

def write_csv(path, rows):
    with path.open("x", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

fit_paths = sorted(FIT.glob("*/trex/*/Fits/*.root"))
if len(fit_paths) != 6:
    raise RuntimeError(f"Expected 6 fit ROOT outputs, found {len(fit_paths)}")
rows = []
for path in fit_paths:
    label = path.parents[2].name
    f = ROOT.TFile.Open(str(path), "READ")
    if not f or f.IsZombie():
        raise RuntimeError(f"Cannot open fit result: {path}")
    fits = []
    for key in f.GetListOfKeys():
        obj = key.ReadObj()
        if obj and obj.InheritsFrom("RooFitResult"):
            fits.append(obj)
    if len(fits) != 1:
        raise RuntimeError(f"Expected one RooFitResult in {path}: {len(fits)}")
    fit = fits[0]
    pars = {}
    for i in range(fit.floatParsFinal().getSize()):
        p = fit.floatParsFinal().at(i)
        pars[str(p.GetName())] = (float(p.getVal()), float(p.getError()))
    v = [(n, x) for n, x in pars.items() if "VLogitCommon" in n]
    if len(v) != 1:
        raise RuntimeError(f"Missing unique V parameter: {path}, {v}")
    vname, (vval, verr) = v[0]
    rho = max(abs(float(fit.correlation(vname, n))) for n in pars if n.startswith("SFl_pcbt"))
    injection = label.startswith("injection_")
    row = {
        "fit_label": label,
        "generator": "MadGraph" if injection or "madgraph" in label else "Powheg",
        "fit_status": int(fit.status()), "covQual": int(fit.covQual()), "edm": float(fit.edm()),
        "initial_V_value": 0.0 if injection else (0.8 if "madgraph" in label else -0.8),
        "V_name": vname, "V_value": vval, "V_error": verr,
        "max_abs_rho_V_normal_SFl": rho,
        "fixed_heavy_flavour_sf": 1.0 if injection else "",
        "fit_root": str(path), "model_overlay": str(MODEL),
    }
    rows.append(row)
    if row["fit_status"] != 0 or row["covQual"] != 3:
        raise RuntimeError(f"Bad fit status: {label}, {row}")
    f.Close()
write_csv(RESULTS / "ZLL_V_LOGIT_COMMON_MODE_EXACT_FIT_STATUS.csv", rows)

missing = [str(p) for p in LOGS.glob("*.log") if "Cannot find histogram" in p.read_text(errors="replace")]
if missing:
    raise RuntimeError(f"Missing histogram diagnostics found: {missing}")

campaign = Path("/home/leet/FF/sim_cali_test/Fit/2026-10-18-causal-physics-next")
sys.path.insert(0, str(campaign / "tools"))
import analyze_zll_causal_oracles as oracle
samples = (oracle.PRIMARY["Sherpa"], *oracle.COMMON)
endpoint_count = 0
for sample in samples:
    path = MODEL / f"{sample}_run3.root"
    f = ROOT.TFile.Open(str(path), "READ")
    if not f or f.IsZombie():
        raise RuntimeError(f"Cannot open overlay input: {path}")
    for region in oracle.REGIONS:
        if region.kind != "normal":
            continue
        for flavour in oracle.FLAVOURS:
            for low, high in oracle.PT_BINS:
                hist = oracle.hist_path(region, flavour, low, high)
                nominal = oracle.read_hist(f, hist, f"{sample}/{hist}")
                endpoints = [
                    oracle.read_hist(f, hist + suffix, f"{sample}/{hist}{suffix}")
                    for suffix in ("__Zll_CV_VLogitCommonUp", "__Zll_CV_VLogitCommonDown")
                ]
                for yields, variances in endpoints:
                    if np.any(~np.isfinite(yields)) or np.any(~np.isfinite(variances)):
                        raise RuntimeError(f"Non-finite systematic endpoint: {sample}/{hist}")
                    if sample != oracle.PRIMARY["Sherpa"]:
                        if not np.allclose(yields, nominal[0]) or not np.allclose(variances, nominal[1]):
                            raise RuntimeError(f"Common-file endpoint is not neutral: {sample}/{hist}")
                endpoint_count += 2
    f.Close()

provenance = {
    "physical_mode": "one bounded usable-SV logit mode; C-child parent totals and conditional valid-mSV distributions held fixed",
    "source_expected_amplitudes": {"MadGraph": 1.0577082191836222, "Powheg": 0.9422917808163778},
    "candidate_fit_status": rows,
    "missing_histogram_diagnostic_count": 0,
    "verified_systematic_endpoint_histograms": endpoint_count,
    "endpoint_scope": "Sherpa Z+jets carries the V response; each of six common HistoFiles carries exact nominal Up/Down endpoints",
    "workspace_scans": str(RESULTS / "ZLL_V_LOGIT_COMMON_MODE_WORKSPACE_SCAN.csv"),
    "closure_summary": str(RESULTS / "ZLL_V_LOGIT_COMMON_MODE_EXACT_SUMMARY.csv"),
    "injection_summary": str(RESULTS / "ZLL_V_LOGIT_COMMON_MODE_EXACT_INJECTIONS.csv"),
    "output_write_note": "All six fits completed. Status rows were reconstructed from RooFitResult files after the original writer rejected heterogeneous closure and injection dict fields.",
    "source_historical_result_invalid": "Prior V-logit result wrote endpoints only to Sherpa Z+jets although TREx summed seven HistoFiles per sample; NOCRASH allowed missing histograms.",
}
with (RESULTS / "ZLL_V_LOGIT_COMMON_MODE_EXACT_PROVENANCE.json").open("x") as f:
    json.dump(provenance, f, indent=2, sort_keys=True)
    f.write("\n")
print(f"validated_endpoints={endpoint_count}; fit_outputs={len(rows)}; missing_histogram_logs=0")
