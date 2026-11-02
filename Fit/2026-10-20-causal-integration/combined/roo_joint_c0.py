#!/usr/bin/env python3
"""Read-only RooFit product-likelihood C0 smoke test.

This combines the existing corrected-Sherpa ttbar and Powheg-logit MadGraph
Zll workspaces in memory.  It shares same-named physical SF variables using
RooCustomizer, keeps all other variables local to their source workspace,
uses the stored nominal pseudo-data from each source workspace and minimizes the summed
exact RooFit NLL.  It never writes to either source workspace or runs TREx.
"""
from __future__ import annotations

import argparse
import csv
import re
from pathlib import Path

import ROOT

HERE = Path(__file__).resolve().parent
REF = Path("/data/leet/FF/campaign_outputs/sim_cali_reference_2026_10_20")
ZCAMPAIGN = Path("/data/leet/FF/campaign_outputs/causal_integration_20_10/z_charm_cv_powheg_logit")
TT_JOB = "tt_sh_bnf3"
TT_TAG = f"SIM_CAL_GN2v01_PCBT_HyPER_{TT_JOB}"
Z_JOB_PREFIX = "zll_causal_sherpa_"
SF_RE = re.compile(r"^SF[bc l]_pcbt\d+_\d+_\d+$".replace(" ", ""))
TT_TRUTH_CSV = HERE.parents[1] / "2026-10-16-corrected-sherpa-closure/results/TTBAR_MODEL_COMPARISON.csv"
Z_TRUTH_CSV = HERE.parents[1] / "2026-10-18-causal-physics-next/results/ZLL_SYMMETRIC_START_CLOSURE.csv"


def inputs(z_generator: str):
    tt = REF / TT_JOB / "trex" / TT_TAG / "RooStats" / f"{TT_TAG}_combined_{TT_TAG}_model.root"
    if z_generator not in {"madgraph", "powheg"}:
        raise ValueError(f"unsupported Z generator {z_generator!r}")
    z_job = f"{Z_JOB_PREFIX}{z_generator}_cvslall_hier3_sf65_start_1p0"
    z_tag = f"SIM_CAL_GN2v01_PCBT_HyPER_{z_job}"
    z = (ZCAMPAIGN / f"exact_{z_generator}_rate_linear_root637_copy2" / "trex" /
         z_tag / "RooStats" / f"{z_tag}_combined_{z_tag}_model.root")
    return {"ttbar": tt, "zll": z}


def open_model(label: str, path: Path):
    f = ROOT.TFile.Open(str(path))
    if not f or f.IsZombie():
        raise FileNotFoundError(path)
    ws = f.Get("combined")
    if not ws or not ws.InheritsFrom("RooWorkspace"):
        raise RuntimeError(f"{path}: missing RooWorkspace 'combined'")
    mc = ws.obj("ModelConfig")
    pdf = mc.GetPdf() if mc else None
    data = ws.data("obsData")
    if not pdf or not data:
        raise RuntimeError(f"{path}: missing ModelConfig PDF or obsData")
    return {"label": label, "path": path, "file": f, "ws": ws, "mc": mc,
            "pdf": pdf, "obsdata": data}


def get_sf_variables(model):
    return {v.GetName(): v for v in model["ws"].allVars() if SF_RE.fullmatch(v.GetName())}


def set_reference(model):
    ws, mc = model["ws"], model["mc"]
    observables = mc.GetObservables()
    observable_names = {obj.GetName() for obj in observables} if observables else set()
    for var in ws.allVars():
        if var.GetName() in observable_names:
            continue
        if SF_RE.fullmatch(var.GetName()):
            var.setVal(1.0)
            var.setConstant(True)
        elif var.GetName() == "alpha_Zll_CharmCV_PowhegLogit":
            var.setVal(0.0)
            var.setConstant(True)
        else:
            # C0 is an exact POI-sharing smoke test: source-local nuisances
            # remain in each likelihood at their configured nominal points.
            var.setConstant(True)
    # Source workspace model variables are read at their configured nominal
    # points; only the known physical reference coordinates are reset here.


def constraints_for_nll(model):
    """Keep ModelConfig external constraints and add only unembedded constraints."""
    ws, mc, pdf = model["ws"], model["mc"], model["pdf"]
    result = ROOT.RooArgSet()
    ext = mc.GetExternalConstraints()
    external_names = set()
    if ext:
        for obj in ext:
            result.add(obj)
            external_names.add(obj.GetName())
    components = pdf.getComponents()
    component_names = {obj.GetName() for obj in components}
    added = []
    for obj in ws.allPdfs():
        if not obj.GetName().endswith("Constraint"):
            continue
        if obj.GetName() in external_names or obj.GetName() in component_names:
            continue
        result.add(obj)
        added.append(obj.GetName())
    model["constraint_set"] = result
    model["added_constraints"] = added
    model["external_constraints"] = sorted(external_names)
    model["embedded_constraint_names"] = sorted(
        obj.GetName() for obj in ws.allPdfs()
        if obj.GetName().endswith("Constraint") and obj.GetName() in component_names
    )
    return result


def build_reference_asimov(model):
    """Build expected data channel-wise to avoid simultaneous Cartesian expansion."""
    pdf, schema = model["pdf"], model["obsdata"]
    observables = pdf.getObservables(schema)
    if not observables or observables.getSize() == 0:
        raise RuntimeError(f"{model['label']}: source obsData has no model observables")
    data_names = {obj.GetName() for obj in schema.get()}
    model_names = {obj.GetName() for obj in observables}
    if data_names != model_names:
        raise RuntimeError(
            f"{model['label']}: obsData/model observable mismatch: "
            f"data-only={sorted(data_names-model_names)}, model-only={sorted(model_names-data_names)}"
        )
    dataset_vars = ROOT.RooArgSet(schema.get())
    weight_var = ROOT.RooRealVar(f"asimovWeight_{model['label']}", "Asimov event weight", 1.0)
    dataset_vars.add(weight_var)
    asimov = ROOT.RooDataSet(f"referenceAsimov_{model['label']}",
                             f"channel-wise reference Asimov {model['label']}", dataset_vars,
                             ROOT.RooFit.WeightVar(weight_var.GetName()))
    channel_cat_name = pdf.indexCat().GetName()
    channel_totals = {}
    channel_expected = {}
    for entry in range(schema.numEntries()):
        row = schema.get(entry)
        channel = row.getCatLabel(channel_cat_name)
        channel_pdf = pdf.getPdf(channel)
        if not channel_pdf:
            raise RuntimeError(f"{model['label']}: obsData category {channel} has no channel PDF")
        channel_obs = channel_pdf.getObservables(schema)
        if not channel_obs or channel_obs.getSize() != 1:
            raise RuntimeError(f"{model['label']}:{channel}: expected exactly one active observable")
        observable = channel_obs.first()
        value = row.getRealValue(observable.GetName())
        observable_set = ROOT.RooArgSet(observable)
        expected = float(channel_pdf.expectedEvents(observable_set))
        if channel in channel_expected and abs(channel_expected[channel] - expected) > 1e-10 * max(1.0, abs(expected)):
            raise RuntimeError(f"{model['label']}:{channel}: expected event yield changed across bins")
        channel_expected[channel] = expected
        bin_number = int(observable.getBinning().binNumber(value))
        width = float(observable.getBinning().binWidth(bin_number))
        density = float(channel_pdf.getVal(observable_set))
        weight = expected * density * width
        if not (weight >= 0.0 and weight < float("inf")):
            raise RuntimeError(f"{model['label']}:{channel}: invalid Asimov bin weight {weight}")
        asimov.add(row, weight)
        channel_totals[channel] = channel_totals.get(channel, 0.0) + weight
    expected_channels = int(pdf.indexCat().numTypes())
    if len(channel_totals) != expected_channels:
        raise RuntimeError(f"{model['label']}: Asimov covers {len(channel_totals)} / {expected_channels} channels")
    if not asimov.isWeighted() or asimov.sumEntries() <= 0.0:
        raise RuntimeError(f"{model['label']}: Asimov dataset did not retain its expected bin weights")
    for channel, total in channel_totals.items():
        relative = abs(total - channel_expected[channel]) / max(abs(channel_expected[channel]), 1e-12)
        if relative > 1e-5:
            raise RuntimeError(f"{model['label']}:{channel}: binned expectation does not close: rel diff={relative:.3g}")
    model["fitdata"] = asimov
    model["asimov_channel_totals"] = channel_totals
    return asimov


def customise_sf(model, shared):
    customizer = ROOT.RooCustomizer(model["pdf"], f"sharedSF_{model['label']}")
    old = get_sf_variables(model)
    if set(old) != set(shared):
        raise RuntimeError(f"{model['label']}: SF coordinates differ: missing={set(shared)-set(old)}, extra={set(old)-set(shared)}")
    for name, new in shared.items():
        customizer.replaceArg(old[name], new)
    pdf = customizer.build()
    if not pdf:
        raise RuntimeError(f"{model['label']}: RooCustomizer failed to build PDF")
    model["customizer"] = customizer
    model["shared_pdf"] = pdf
    for name, var in shared.items():
        if not pdf.dependsOn(var):
            raise RuntimeError(f"{model['label']}: customized PDF does not depend on shared {name}")
    return pdf


def make_nll(model):
    opts = [ROOT.RooFit.Extended(True), ROOT.RooFit.Offset(True)]
    constraints = model["constraint_set"]
    if constraints and constraints.getSize():
        opts.append(ROOT.RooFit.ExternalConstraints(constraints))
    globals_ = model["mc"].GetGlobalObservables()
    if globals_ and globals_.getSize():
        opts.append(ROOT.RooFit.GlobalObservables(globals_))
    nll = model["shared_pdf"].createNLL(model["fitdata"], *opts)
    if not nll:
        raise RuntimeError(f"{model['label']}: failed to create exact RooFit NLL")
    model["nll"] = nll
    return nll


def write_direct_truth_comparison(path, shared_fit, z_generator):
    """Compare each common fit coordinate to its topology-local direct truth."""
    with TT_TRUTH_CSV.open(newline="") as stream:
        tt_truth = {row["parameter"]: row for row in csv.DictReader(stream)
                    if row["fit_id"] == "ttbar_sherpa_pythia_bnf3_lcl"}
    with Z_TRUTH_CSV.open(newline="") as stream:
        z_truth = {row["parameter"]: row for row in csv.DictReader(stream)
                   if row["fit_id"] == f"{Z_JOB_PREFIX}{z_generator}_cvslall_hier3_sf65_start_1p0"}
    fields = ["parameter", "shared_fit_value", "shared_fit_error", "tt_direct_truth",
              "tt_truth_error_independent_mc", "fit_minus_tt_truth",
              "pull_fit_and_tt_truth_independent", "z_direct_truth", "z_direct_truth_error",
              "fit_minus_z_truth", "pull_fit_and_z_truth_independent", "fit_truth_covariance"]
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        for name, fit_var in sorted(shared_fit.items()):
            value, error = fit_var.getVal(), fit_var.getError()
            row = {"parameter": name, "shared_fit_value": value, "shared_fit_error": error,
                   "fit_truth_covariance": "unavailable; marginal independent-MC errors only"}
            if name in tt_truth:
                truth = float(tt_truth[name]["direct_truth_sf"])
                truth_error = float(tt_truth[name]["direct_truth_error_independent_mc"])
                row.update(tt_direct_truth=truth, tt_truth_error_independent_mc=truth_error,
                           fit_minus_tt_truth=value-truth,
                           pull_fit_and_tt_truth_independent=(value-truth)/(error**2+truth_error**2)**0.5)
            if name in z_truth:
                truth = float(z_truth[name]["direct_truth_sf"])
                truth_error = float(z_truth[name]["direct_truth_error"])
                row.update(z_direct_truth=truth, z_direct_truth_error=truth_error,
                           fit_minus_z_truth=value-truth,
                           pull_fit_and_z_truth_independent=(value-truth)/(error**2+truth_error**2)**0.5)
            writer.writerow(row)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=HERE / "roo_joint_c0_reference")
    parser.add_argument("--z-generator", choices=("madgraph", "powheg"), default="madgraph")
    args = parser.parse_args()
    ROOT.gErrorIgnoreLevel = ROOT.kWarning
    ROOT.RooMsgService.instance().setGlobalKillBelow(ROOT.RooFit.WARNING)
    models = [open_model(label, path) for label, path in inputs(args.z_generator).items()]
    try:
        for model in models:
            set_reference(model)
        sf_maps = {m["label"]: get_sf_variables(m) for m in models}
        reference_names = set(sf_maps[models[0]["label"]])
        if any(set(s) != reference_names for s in sf_maps.values()):
            raise RuntimeError("C0 source workspaces do not expose identical SF coordinates")
        shared = {}
        for name in sorted(reference_names):
            a, b = (sf_maps[m["label"]][name] for m in models)
            lo, hi = max(a.getMin(), b.getMin()), min(a.getMax(), b.getMax())
            if not (lo < 1.0 < hi):
                raise RuntimeError(f"shared SF {name} has no common physical range containing 1: tt/z=({a.getMin()},{a.getMax()})/({b.getMin()},{b.getMax()})")
            shared[name] = ROOT.RooRealVar(name, name, 1.0, lo, hi)
        for model in models:
            constraints_for_nll(model)
            build_reference_asimov(model)
            customise_sf(model, shared)
            make_nll(model)
        nll_list = ROOT.RooArgList()
        for model in models:
            nll_list.add(model["nll"])
        joint_nll = ROOT.RooAddition("joint_nll_C0", "ttbar+Zll product NLL", nll_list)
        if not joint_nll:
            raise RuntimeError("failed to build joint NLL sum")
        nll_start = float(joint_nll.getVal())
        minimizer = ROOT.RooMinimizer(joint_nll)
        minimizer.setPrintLevel(-1)
        minimizer.setStrategy(0)
        minimizer.optimizeConst(2)
        status = int(minimizer.minimize("Minuit2", "migrad"))
        nll_final = float(joint_nll.getVal())
        fit = minimizer.save("joint_C0_fit", "joint C0 in-memory RooFit result")
        if not fit:
            raise RuntimeError("RooMinimizer did not return a RooFitResult")

        args.output_dir.mkdir(parents=True, exist_ok=True)
        with (args.output_dir / "C0_SHARED_SF_CHECK.csv").open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=["parameter", "start", "fit_value", "fit_error"])
            writer.writeheader()
            final = fit.floatParsFinal()
            final_by_name = {final.at(i).GetName(): final.at(i) for i in range(final.getSize())}
            for name, var in shared.items():
                fitted = final_by_name.get(name)
                if not fitted:
                    raise RuntimeError(f"fit result missing shared SF {name}")
                writer.writerow({"parameter": name, "start": 1.0, "fit_value": fitted.getVal(),
                                 "fit_error": fitted.getError()})
        with (args.output_dir / "C0_RUN_INFO.txt").open("w") as stream:
            stream.write("method=exact RooFit product NLL; fit_kind=EXACT mechanics smoke\n")
            stream.write("data=channel-wise expected reference Asimov from source nominal PDFs at SF=1 and candidate theta=0\n")
            stream.write("local_nuisances=fixed at source workspace nominal values; shared SFs float\n")
            stream.write("local_nuisances=fixed at source workspace nominal values; shared SFs float\n")
            stream.write("C0 is a nominal-reference Asimov mechanics/closure check; full local-NP profiling remains separate\n")
            stream.write(f"minimize_status={status}; covQual={fit.covQual()}; nll_start={nll_start:.12g}; nll_final={nll_final:.12g}\n")
            for model in models:
                stream.write(f"{model['label']}_workspace={model['path']}\n")
                stream.write(f"{model['label']}_nchannels={model['pdf'].indexCat().numTypes()}; {model['label']}_nAsimov={model['fitdata'].numEntries()}; expected_yield={model['fitdata'].sumEntries():.12g}\n")
                stream.write(f"{model['label']}_external_constraints={model['external_constraints']}\n")
                stream.write(f"{model['label']}_added_unembedded_constraints={model['added_constraints']}\n")
                stream.write(f"{model['label']}_embedded_constraints={model['embedded_constraint_names']}\n")
        print(f"C0 reference Asimov product NLL: status={status}, covQual={fit.covQual()}, nSF={len(shared)}, nll {nll_start:.8g}->{nll_final:.8g}")
        write_direct_truth_comparison(args.output_dir / "C0_SHARED_SF_DIRECT_TRUTH_COMPARISON.csv", shared,
                                      args.z_generator)
    finally:
        for model in models:
            model["file"].Close()


if __name__ == "__main__":
    main()
