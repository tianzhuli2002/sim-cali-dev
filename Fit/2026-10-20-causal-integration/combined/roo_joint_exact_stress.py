#!/usr/bin/env python3
"""Exact RooFit product-likelihood stresses for shared ttbar+Zll scale factors.

The script reuses serialized TREx workspaces and their generator-stress
``obsData``.  It replaces the 60 same-named SF variables by shared nodes,
leaves topology-local nuisance parameters independent, and profiles the
selected W/Z response coefficients under their workspace constraints.
Nominal C0 data use HistFactory's stored ``asimovData`` in each workspace,
with explicit channel and bin-support validation.

Run from Fit/ with the pinned ROOT runtime.  The output labels every point as
an exact RooFit product-NLL fit, not a TREx combined config fit.
"""
from __future__ import annotations

import argparse
import sys
import csv
import math
import re
from pathlib import Path

import ROOT

HERE = Path(__file__).resolve().parent
CAMPAIGN = Path("/data/leet/FF/campaign_outputs/causal_integration_20_10")
REFERENCE = Path("/data/leet/FF/campaign_outputs/sim_cali_reference_2026_10_20")
TT_TAG = "SIM_CAL_GN2v01_PCBT_HyPER_tt_sh_bnf3"
WB_TAG = "SIM_CAL_GN2v01_PCBT_HyPER_tt_hw_bnf3_wb"
Z_PW_TAG = "SIM_CAL_GN2v01_PCBT_HyPER_zll_causal_sherpa_powheg_cvslall_hier3_sf65_start_1p0"
Z_MG_TAG = "SIM_CAL_GN2v01_PCBT_HyPER_zll_causal_sherpa_madgraph_cvslall_hier3_sf65_start_1p0"
Z_DIR = CAMPAIGN / "z_charm_cv_powheg_logit"
Z_CANDIDATE = "exact_powheg_rate_linear_root637_copy2"
Z_MG_CANDIDATE = "exact_madgraph_rate_linear_root637_copy2"
SF_RE = re.compile(r"^SF([bcl])_pcbt(\d+)_(\d+)_(\d+)$")
THETA_W = "theta_W_B_CORRECTED_ALLFILES"
THETA_Z = "alpha_Zll_CharmCV_PowhegLogit"
THETA_Z_CEFF = "theta_Z_CharmEfficiencyTransfer"
THETA_Z_LIGHT = "theta_Z_LightTransfer"
# One prior-constrained coherent c/l topology transfer (2026-10-22 audit, AZT).
THETA_Z_TOPO = "theta_Z_CoherentTransfer"
# Zll b child x SV response in the 65-0 (HIER3) interval (2026-10-22 final MC->MC
# closure, AZB/AZBG). Implementation lives in the campaign's tools/zmods.py.
THETA_Z_B65 = "alpha_Zll_BottomCV65_PowhegLogit"
FINAL_TOOLS = HERE.parents[1] / "2026-10-22-final-mcmc-closure" / "tools"
AZBG_SFL65_LOG_WIDTH = 0.2


def default_paths() -> dict[str, Path]:
    tt_dir = REFERENCE / "tt_sh_bnf3" / "trex" / TT_TAG
    tt_hw_tag = "SIM_CAL_GN2v01_PCBT_HyPER_tt_hw_bnf3"
    tt_hw_dir = REFERENCE / "tt_hw_bnf3" / "trex" / tt_hw_tag
    wb_dir = CAMPAIGN / "tt_hw_bnf3_wb" / "trex" / WB_TAG
    zpw_dir = Z_DIR / Z_CANDIDATE / "trex" / Z_PW_TAG
    zmg_dir = Z_DIR / Z_MG_CANDIDATE / "trex" / Z_MG_TAG
    return {
        "tt_reference": tt_dir / "RooStats" / f"{TT_TAG}_combined_{TT_TAG}_model.root",
        "tt_herwig_data": tt_hw_dir / "RooStats" / f"{tt_hw_tag}_combined_{tt_hw_tag}_model.root",
        "tt_wb": wb_dir / "RooStats" / f"{WB_TAG}_combined_{WB_TAG}_model.root",
        "z_powheg": zpw_dir / "RooStats" / f"{Z_PW_TAG}_combined_{Z_PW_TAG}_model.root",
        "z_madgraph": zmg_dir / "RooStats" / f"{Z_MG_TAG}_combined_{Z_MG_TAG}_model.root",
    }


def open_model(label: str, path: Path) -> dict:
    f = ROOT.TFile.Open(str(path), "READ")
    if not f or f.IsZombie():
        raise FileNotFoundError(f"Cannot open {label} workspace: {path}")
    ws = f.Get("combined")
    if not ws or not ws.InheritsFrom("RooWorkspace"):
        f.Close()
        raise RuntimeError(f"{path}: missing RooWorkspace 'combined'")
    mc = ws.obj("ModelConfig")
    pdf = mc.GetPdf() if mc else None
    data = ws.data("obsData")
    if not mc or not pdf or not data:
        f.Close()
        raise RuntimeError(f"{path}: ModelConfig, PDF, or obsData missing")
    return {"label": label, "path": path, "file": f, "ws": ws,
            "mc": mc, "pdf": pdf, "obsdata": data}


def vars_by_name(argset) -> dict[str, object]:
    if not argset:
        return {}
    return {obj.GetName(): obj for obj in argset}


def sf_vars(model) -> dict[str, object]:
    return {v.GetName(): v for v in model["ws"].allVars()
            if SF_RE.fullmatch(v.GetName())}


def observable_names(model) -> set[str]:
    obs = model["mc"].GetObservables()
    return set(vars_by_name(obs))


def set_reference(model) -> None:
    """Set physical POIs and new response coefficients to their reference point."""
    obs = observable_names(model)
    globals_ = vars_by_name(model["mc"].GetGlobalObservables())
    for var in model["ws"].allVars():
        name = var.GetName()
        if name in obs or name in globals_:
            continue
        if SF_RE.fullmatch(name):
            if not (var.getMin() <= 1.0 <= var.getMax()):
                raise RuntimeError(f"{model['label']}:{name}: reference SF=1 outside range")
            var.setVal(1.0)
        elif name in (THETA_W, THETA_Z, THETA_Z_CEFF, THETA_Z_LIGHT, THETA_Z_TOPO, THETA_Z_B65):
            var.setVal(0.0)
    for var in model.get("z_local_sfs", {}).values():
        if not (var.getMin() <= 1.0 <= var.getMax()):
            raise RuntimeError(f"{model['label']}:{var.GetName()}: reference SF=1 outside range")
        var.setVal(1.0)


def channel_schema(model, data, label: str) -> dict[str, tuple[tuple[str, ...], tuple[tuple[str, float], ...]]]:
    """Return active observable/bin support for each channel in a RooAbsData."""
    pdf = model["pdf"]
    cname = pdf.indexCat().GetName()
    weight_name = None
    if data.isWeighted():
        weight_var = data.weightVar()
        if not weight_var:
            raise RuntimeError(f"{label}: weighted RooAbsData has no weight variable")
        weight_name = weight_var.GetName()
    rows: dict[str, list[tuple[str, float]]] = {}
    observables: dict[str, set[str]] = {}
    for i in range(data.numEntries()):
        row = data.get(i)
        category = row.find(cname)
        if not category or not category.InheritsFrom("RooCategory"):
            raise RuntimeError(f"{label}: row {i} has no channel category {cname}")
        channel = str(row.getCatLabel(cname))
        chpdf = pdf.getPdf(channel)
        if not chpdf:
            raise RuntimeError(f"{label}:{channel}: channel PDF missing")
        active = chpdf.getObservables(data)
        real_names = tuple(sorted(obj.GetName() for obj in active
                                  if obj.InheritsFrom("RooRealVar") and obj.GetName() != weight_name))
        if len(real_names) != 1:
            raise RuntimeError(f"{label}:{channel}: expected one observable column, got {real_names}")
        obsname = real_names[0]
        value = float(row.getRealValue(obsname))
        rows.setdefault(channel, []).append((obsname, value))
        observables.setdefault(channel, set()).add(obsname)
    out = {}
    for channel, entries in rows.items():
        names = tuple(sorted(observables[channel]))
        if len(names) != 1:
            raise RuntimeError(f"{label}:{channel}: inconsistent observable names {names}")
        out[channel] = (names, tuple(entries))
    return out


def validate_data_support(model, data, data_label: str) -> None:
    expected = channel_schema(model, model["obsdata"], f"{model['label']} model schema")
    observed = channel_schema(model, data, data_label)
    if set(expected) != set(observed):
        raise RuntimeError(f"{model['label']} vs {data_label}: channel mismatch; "
                           f"model-only={sorted(set(expected)-set(observed))}, "
                           f"data-only={sorted(set(observed)-set(expected))}")
    for channel in expected:
        if expected[channel] != observed[channel]:
            raise RuntimeError(f"{model['label']} vs {data_label}:{channel}: observable/bin support differs")


def make_asimov(model) -> object:
    """Generate the reference Asimov data without changing a requested fit start.

    C0 data are generated at SF=1 and response theta=0 even when a caller asks
    the subsequent fit to start from an alternate SF point. Keep all workspace
    values and constancy flags intact around generation so alternate-start
    checks compare fits to the same pseudo-data.
    """
    variables = vars_by_name(model["ws"].allVars())
    variables.update({var.GetName(): var for var in model.get("z_local_sfs", {}).values()})
    state = {name: (float(var.getVal()), bool(var.isConstant()))
             for name, var in variables.items()}
    set_reference(model)
    try:
        return _make_asimov_at_current_point(model)
    finally:
        for name, (value, constant) in state.items():
            var = variables[name]
            var.setVal(value)
            var.setConstant(constant)


def _make_asimov_at_current_point(model) -> object:
    """Regenerate a weighted Asimov dataset at SF=1 and response theta=0.

    TREx serializes ``asimovData`` at the workspace's saved POI values. Those
    values can be post-fit and are not necessarily the nominal calibration
    point. Keep its exact channel/bin support, but replace each row weight by
    the channel PDF's expected bin content at the explicit reference point.
    """
    stored = model["ws"].data("asimovData")
    if not stored:
        raise RuntimeError(f"{model['label']}: workspace has no stored asimovData")
    if stored.numEntries() <= 0 or not math.isfinite(float(stored.sumEntries())) or stored.sumEntries() <= 0:
        raise RuntimeError(f"{model['label']}: stored asimovData is empty or non-finite")
    validate_data_support(model, stored, f"{model['label']}/asimovData")
    weight_var = stored.weightVar()
    if not stored.isWeighted() or not weight_var:
        raise RuntimeError(f"{model['label']}: stored Asimov data must carry its explicit weight variable")

    category = model["pdf"].indexCat().GetName()
    stored_schema = channel_schema(model, stored, f"{model['label']}/stored asimovData")
    expected_weights: dict[tuple[str, float], float] = {}
    channel_totals: dict[str, float] = {}
    channel_expected: dict[str, float] = {}
    for channel, (observable_names, entries) in stored_schema.items():
        if len(observable_names) != 1:
            raise RuntimeError(f"{model['label']}:{channel}: expected exactly one active observable")
        observable_name = observable_names[0]
        channel_pdf = model["pdf"].getPdf(channel)
        observable = model["ws"].var(observable_name)
        if not channel_pdf or not observable:
            raise RuntimeError(f"{model['label']}:{channel}: PDF or observable {observable_name} is missing")
        generated = channel_pdf.generateBinned(
            ROOT.RooArgSet(observable), ROOT.RooFit.ExpectedData(True))
        if not generated:
            raise RuntimeError(f"{model['label']}:{channel}: reference Asimov generation failed")
        bins: dict[float, float] = {}
        for index in range(generated.numEntries()):
            row = generated.get(index)
            coordinate = float(row.getRealValue(observable_name))
            weight = float(generated.weight())
            if not math.isfinite(weight) or weight < 0:
                raise RuntimeError(f"{model['label']}:{channel}:{coordinate}: invalid expected bin {weight}")
            if coordinate in bins:
                raise RuntimeError(f"{model['label']}:{channel}:{coordinate}: duplicate generated Asimov bin")
            bins[coordinate] = weight
        stored_bins = {coordinate for _, coordinate in entries}
        if stored_bins != set(bins):
            raise RuntimeError(f"{model['label']}:{channel}: reference Asimov bin support differs; "
                               f"stored-only={sorted(stored_bins-set(bins))}, "
                               f"generated-only={sorted(set(bins)-stored_bins)}")
        for coordinate, weight in bins.items():
            expected_weights[(channel, coordinate)] = weight
        total = sum(bins.values())
        expected = float(channel_pdf.expectedEvents(ROOT.RooArgSet(observable)))
        relative = abs(total - expected) / max(abs(expected), 1e-12)
        if relative > 1e-8:
            raise RuntimeError(f"{model['label']}:{channel}: generated Asimov yield closure {relative:.3g}")
        channel_totals[channel] = total
        channel_expected[channel] = expected
    if len(channel_totals) != int(model["pdf"].indexCat().numTypes()):
        raise RuntimeError(f"{model['label']}: generated Asimov does not cover every model channel")

    variables = ROOT.RooArgSet(stored.get())
    variables.add(weight_var)
    output = ROOT.RooDataSet(
        f"asimov_sf1_{model['label']}", f"reference-point Asimov for {model['label']}",
        variables, ROOT.RooFit.WeightVar(weight_var))
    for index in range(stored.numEntries()):
        row = stored.get(index)
        channel = str(row.getCatLabel(category))
        observable_names = stored_schema[channel][0]
        coordinate = float(row.getRealValue(observable_names[0]))
        key = (channel, coordinate)
        if key not in expected_weights:
            raise RuntimeError(f"{model['label']}:{channel}:{coordinate}: generated Asimov bin missing")
        # Preserve HistFactory's zero-error Asimov semantics (sumw2 = 0).
        output.add(row, expected_weights[key], 0.0)
    validate_data_support(model, output, f"{model['label']}/reference Asimov SF=1")
    if output.numEntries() != stored.numEntries():
        raise RuntimeError(f"{model['label']}: regenerated Asimov entry count changed")
    model["asimov_channel_totals"] = channel_totals
    model["asimov_channel_expected"] = channel_expected
    return output


def build_constraints(model) -> tuple[object, list[str]]:
    constraints = ROOT.RooArgSet()
    mc = model["mc"]
    external = mc.GetExternalConstraints()
    external_names = set()
    if external:
        for pdf in external:
            constraints.add(pdf)
            external_names.add(pdf.GetName())
    components = model["pdf"].getComponents()
    component_names = {pdf.GetName() for pdf in components}
    included = []
    for pdf in model["ws"].allPdfs():
        if not pdf.GetName().endswith("Constraint"):
            continue
        if pdf.GetName() in external_names:
            continue
        # Constraints already multiply the channel PDFs and must not be added twice.
        if pdf.GetName() in component_names:
            included.append(pdf.GetName())
            continue
        constraints.add(pdf)
        included.append(pdf.GetName())
    model["constraints"] = constraints
    model["constraint_names"] = sorted(set(included) | external_names)
    model["embedded_constraint_names"] = sorted(n for n in included if n in component_names)
    return constraints, model["constraint_names"]


def make_nll(model, data):
    opts = [ROOT.RooFit.Extended(True), ROOT.RooFit.Offset(True)]
    constraints = model["constraints"]
    if constraints and constraints.getSize():
        opts.append(ROOT.RooFit.ExternalConstraints(constraints))
    globals_ = model["mc"].GetGlobalObservables()
    if globals_ and globals_.getSize():
        opts.append(ROOT.RooFit.GlobalObservables(globals_))
    nll = model["joint_pdf"].createNLL(data, *opts)
    if not nll:
        raise RuntimeError(f"{model['label']}: failed to create NLL")
    model["nll"] = nll
    return nll


def prepare_model(model, shared, architecture: str, tt_model: bool,
                  has_w_response: bool = False,
                  z_c_eff_truth: dict[str, tuple[float, float]] | None = None,
                  z_transfer: dict[str, float] | None = None) -> None:
    old = sf_vars(model)
    if set(old) != set(shared):
        raise RuntimeError(f"{model['label']}: SF set mismatch; missing={sorted(set(shared)-set(old))}; "
                           f"extra={sorted(set(old)-set(shared))}")
    poi_names = set(vars_by_name(model["mc"].GetParametersOfInterest()))
    nuisance_names = set(vars_by_name(model["mc"].GetNuisanceParameters()))
    global_names = set(vars_by_name(model["mc"].GetGlobalObservables()))
    for name in poi_names | nuisance_names:
        var = model["ws"].var(name)
        if not var:
            raise RuntimeError(f"{model['label']}: ModelConfig parameter missing: {name}")
        if name in poi_names:
            if not SF_RE.fullmatch(name):
                raise RuntimeError(f"{model['label']}: unexpected POI {name}")
            var.setVal(1.0)
            var.setConstant(False)
        else:
            var.setConstant(False)
    if not tt_model and architecture in ("AZE", "AWZE", "AZSE", "AZL", "AWZL"):
        transfer_name = THETA_Z_CEFF if architecture in ("AZE", "AWZE", "AZSE") else THETA_Z_LIGHT
        theta = ROOT.RooRealVar(transfer_name, transfer_name, 0.0, -5.0, 5.0)
        getattr(model["ws"], "import")(theta)
        key = "theta_z_ceff" if transfer_name == THETA_Z_CEFF else "theta_z_light"
        model[key] = model["ws"].var(transfer_name)
        model[key].setVal(0.0)
        model[key].setConstant(False)
    if not tt_model and architecture == "AZT":
        if not z_transfer:
            raise RuntimeError(f"{model['label']}: AZT requires --transfer-template")
        theta = ROOT.RooRealVar(THETA_Z_TOPO, THETA_Z_TOPO, 0.0, -5.0, 5.0)
        getattr(model["ws"], "import")(theta)
        model["theta_z_topo"] = model["ws"].var(THETA_Z_TOPO)
        model["theta_z_topo"].setConstant(False)

    for name in (THETA_W, THETA_Z, THETA_Z_CEFF, THETA_Z_LIGHT):
        var = model["ws"].var(name)
        if not var:
            if name == THETA_W:
                if not tt_model or not has_w_response:
                    continue
            elif name == THETA_Z and tt_model:
                continue
            elif name == THETA_Z_CEFF and (tt_model or architecture not in ("AZE", "AWZE", "AZSE")):
                continue
            elif name == THETA_Z_LIGHT and (tt_model or architecture not in ("AZL", "AWZL")):
                continue
            raise RuntimeError(f"{model['label']}: selected response nuisance missing: {name}")
        float_this = ((name == THETA_W and architecture in ("AW", "AWZ", "AWZE", "AWZL", "AWZS", "AWZCS")) or
                      (name == THETA_Z and architecture in ("AZB", "AZBG", "AZSL", "AZT", "AZ", "AWZ", "AZE", "AWZE", "AZSE", "AZL", "AWZL", "AZC", "AZS", "AWZS", "AZCS", "AWZCS")) or
                      (name == THETA_Z_CEFF and not tt_model and architecture in ("AZE", "AWZE", "AZSE")) or
                      (name == THETA_Z_LIGHT and not tt_model and architecture in ("AZL", "AWZL")))
        var.setVal(0.0)
        var.setConstant(not float_this)
    model["poi_names"] = poi_names
    model["nuisance_names"] = nuisance_names
    model["global_names"] = global_names
    customizer = ROOT.RooCustomizer(model["pdf"], f"joint_{model['label']}_{architecture}")
    z_local_sfs = {}
    split_flavours = ("cl" if architecture in ("AZCS", "AWZCS") else
                      "c" if architecture == "AZC" else
                      "l" if architecture in ("AZS", "AWZS", "AZSE", "AZSL") else "")
    for name, shared_var in shared.items():
        replacement = shared_var
        loose_only_ok = architecture != "AZSL" or name.startswith(("SFl_pcbt90_", "SFl_pcbt85_", "SFl_pcbt77_"))
        if (not tt_model and split_flavours and loose_only_ok and
                name.startswith(tuple(f"SF{flavour}_" for flavour in split_flavours))):
            local_name = f"Zll_{name}"
            local_var = ROOT.RooRealVar(local_name, local_name, 1.0,
                                        float(shared_var.getMin()), float(shared_var.getMax()))
            z_local_sfs[name] = local_var
            replacement = local_var
        transfer_name = None
        transfer_key = None
        if not tt_model and architecture in ("AZE", "AWZE", "AZSE") and name.startswith("SFc_"):
            transfer_name, transfer_key = THETA_Z_CEFF, "theta_z_ceff"
        elif not tt_model and architecture in ("AZL", "AWZL") and name.startswith("SFl_"):
            transfer_name, transfer_key = THETA_Z_LIGHT, "theta_z_light"
        if not tt_model and architecture == "AZT" and name.startswith(("SFc_", "SFl_")):
            if name not in z_transfer:
                raise RuntimeError(f"{model['label']}:{name}: missing from transfer template")
            if z_transfer[name] != 0.0:
                formula_name = f"{THETA_Z_TOPO}_{name}"
                formula = ROOT.RooFormulaVar(
                    formula_name, formula_name, f"@0*exp(@1*({z_transfer[name]:.17g}))",
                    ROOT.RooArgList(shared_var, model["theta_z_topo"]))
                model.setdefault("z_transfer_formulas", []).append(formula)
                replacement = formula
        if transfer_name:
            if z_c_eff_truth is None or name not in z_c_eff_truth:
                raise RuntimeError(f"{model['label']}:{name}: source direct-truth transfer is missing")
            ratio = float(z_c_eff_truth[name][0])
            if not math.isfinite(ratio) or ratio <= 0:
                raise RuntimeError(f"{model['label']}:{name}: invalid source transfer ratio {ratio}")
            log_ratio = math.log(ratio)
            args = ROOT.RooArgList(shared_var, model[transfer_key])
            formula_name = f"{transfer_name}_{name}"
            formula = ROOT.RooFormulaVar(
                formula_name, formula_name,
                f"@0*exp(@1*({log_ratio:.17g}))", args)
            model.setdefault("z_transfer_formulas", []).append(formula)
            replacement = formula
        customizer.replaceArg(old[name], replacement)
    if z_local_sfs:
        model["z_local_sfs"] = z_local_sfs
    joint_pdf = customizer.build()
    if not joint_pdf:
        raise RuntimeError(f"{model['label']}: RooCustomizer failed")
    for name, var in shared.items():
        if name in z_local_sfs:
            continue
        if not joint_pdf.dependsOn(var):
            raise RuntimeError(f"{model['label']}: shared PDF lost dependency {name}")
    model["customizer"] = customizer
    model["joint_pdf"] = joint_pdf
    constraints, constraint_names = build_constraints(model)
    if not tt_model and architecture in ("AZE", "AWZE", "AZSE", "AZL", "AWZL"):
        transfer_name = THETA_Z_CEFF if architecture in ("AZE", "AWZE", "AZSE") else THETA_Z_LIGHT
        transfer_key = "theta_z_ceff" if transfer_name == THETA_Z_CEFF else "theta_z_light"
        mean = ROOT.RooConstVar(f"{transfer_name}_mean", "source-transfer mean", 0.0)
        sigma = ROOT.RooConstVar(f"{transfer_name}_sigma", "source-transfer width", 1.0)
        constraint = ROOT.RooGaussian(
            f"{transfer_name}Constraint", "unit Gaussian on source-derived topology transfer",
            model[transfer_key], mean, sigma)
        constraints.add(constraint)
        model["constraint_names"] = sorted(set(constraint_names) | {constraint.GetName()})
        model.setdefault("owned_constraints", []).extend((mean, sigma, constraint))
    if not tt_model and architecture == "AZT":
        mean = ROOT.RooConstVar(f"{THETA_Z_TOPO}_mean", "coherent-transfer mean", 0.0)
        sigma = ROOT.RooConstVar(f"{THETA_Z_TOPO}_sigma", "coherent-transfer width", 1.0)
        constraint = ROOT.RooGaussian(
            f"{THETA_Z_TOPO}Constraint", "unit Gaussian on generator-derived topology transfer",
            model["theta_z_topo"], mean, sigma)
        constraints.add(constraint)
        model["constraint_names"] = sorted(set(model["constraint_names"]) | {constraint.GetName()})
        model.setdefault("owned_constraints", []).extend((mean, sigma, constraint))
    if not tt_model and architecture in ("AZB", "AZBG"):
        constraints.add(model["b65_constraint"])
        names = {model["b65_constraint"].GetName()}
        if architecture == "AZBG":
            import zmods
            sfl65, keep = zmods.sfl65_log_constraints(shared, AZBG_SFL65_LOG_WIDTH)
            for c in sfl65:
                constraints.add(c)
                names.add(c.GetName())
            model.setdefault("owned_constraints", []).extend(keep)
        model["constraint_names"] = sorted(set(model["constraint_names"]) | names)


def open_paths(paths: dict[str, Path]) -> dict[str, dict]:
    return {name: open_model(name, path) for name, path in paths.items() if path is not None}


def load_truths() -> tuple[dict[str, dict[str, tuple[float, float]]], dict[str, dict[str, tuple[float, float]]]]:
    base = HERE.parents[1]
    tt_path = base / "2026-10-16-corrected-sherpa-closure/results/TTBAR_MODEL_COMPARISON.csv"
    z_path = base / "2026-10-18-causal-likelihood-design/results/ZLL_DIRECT_TRUTH_CROSSCHECK.csv"
    tt: dict[str, dict[str, tuple[float, float]]] = {}
    with tt_path.open(newline="") as stream:
        for row in csv.DictReader(stream):
            if row["fit_id"] not in ("ttbar_herwig_pythia_bnf3_lcl_bridge", "ttbar_sherpa_pythia_bnf3_lcl"):
                continue
            tt.setdefault(row["fit_id"], {})[row["parameter"]] = (
                float(row["direct_truth_sf"]), float(row["direct_truth_error_independent_mc"]))
    z: dict[str, dict[str, tuple[float, float]]] = {}
    with z_path.open(newline="") as stream:
        for row in csv.DictReader(stream):
            zkey = {"Powheg+Pythia8": "Powheg", "MadGraph+Pythia8": "MadGraph"}.get(
                row["generator_alternative"])
            if zkey is None:
                continue
            wp = row["working_point"]
            if wp.startswith("65 union"):
                wp = "65"
            low, high = int(row["pt_low_GeV"]), int(row["pt_high_GeV"])
            flavour = row["flavour"]
            sfname = f"SF{flavour}_pcbt{wp}_{low}_{high}"
            z.setdefault(zkey, {})[sfname] = (
                float(row["independent_direct_truth_sf"]),
                float(row["independent_direct_truth_error"]))
    expected_z = {f"SF{flavour}_pcbt{wp}_{low}_{high}"
                  for flavour in "bcl" for wp in (90, 85, 77, 70, 65)
                  for low, high in ((20, 40), (40, 60), (60, 140), (140, 400))}
    for generator in ("MadGraph", "Powheg"):
        if set(z.get(generator, {})) != expected_z:
            raise RuntimeError(f"{generator}: direct Z truth table does not cover all 60 SF coordinates")
    return tt, z


def load_transfer_template(path: Path | None) -> dict[str, float]:
    """Per-coordinate log transfer v for AZT: Z SF = shared SF * exp(theta * v)."""
    if path is None:
        raise RuntimeError("AZT requires --transfer-template")
    template = {}
    with path.open(newline="") as stream:
        for row in csv.DictReader(stream):
            value = float(row["log_transfer"])
            if not math.isfinite(value):
                raise RuntimeError(f"{path}:{row['parameter']}: non-finite transfer")
            template[row["parameter"]] = value
    expected = {f"SF{f}_pcbt{wp}_{lo}_{hi}" for f in "bcl" for wp in (90, 85, 77, 70, 65)
                for lo, hi in ((20, 40), (40, 60), (60, 140), (140, 400))}
    if set(template) != expected:
        raise RuntimeError(f"{path}: transfer template does not cover exactly the 60 SF coordinates")
    if any(template[n] != 0.0 for n in template if n.startswith("SFb_")):
        raise RuntimeError(f"{path}: AZT carries no SFb transfer")
    return template


def load_sf_start_values(path: Path | None) -> dict[str, float]:
    if path is None:
        return {}
    starts: dict[str, float] = {}
    with path.open(newline="") as stream:
        for row in csv.DictReader(stream):
            name = row.get("fit_parameter_name", "")
            if not (SF_RE.fullmatch(name) or name.startswith("Zll_SF")):
                continue
            value = float(row["fit_value"])
            if name in starts and not math.isclose(starts[name], value, rel_tol=0.0, abs_tol=1e-10):
                raise RuntimeError(f"{path}: inconsistent duplicate start value for {name}")
            starts[name] = value
    if not starts:
        raise RuntimeError(f"{path}: no SF start coordinates were found")
    return starts


def reextract_existing(outdir: Path, tt_truths, z_truths) -> list[dict]:
    """Refresh derived pull/correlation tables from completed RooFitResults."""
    rows = []
    for result_path in sorted(outdir.glob("*_RooFitResult.root")):
        tag = result_path.name.removesuffix("_RooFitResult.root")
        info_path = outdir / f"{tag}_RUN_INFO.txt"
        if not info_path.is_file():
            raise FileNotFoundError(f"{result_path}: missing run provenance {info_path}")
        info = info_path.read_text()
        match = re.search(r"scenario=(C\d+); architecture=(A\w+)", info)
        truth_match = re.search(r"ttbar_data_truth=([^;]+); zll_data_truth=([^\n]+)", info)
        if not match or not truth_match:
            raise RuntimeError(f"{info_path}: cannot recover scenario/closure truth")
        scenario, architecture = match.groups()
        tt_kind, z_kind = truth_match.groups()
        f = ROOT.TFile.Open(str(result_path), "READ")
        if not f or f.IsZombie():
            raise OSError(f"Cannot open RooFitResult: {result_path}")
        result = f.Get("RooFitResult")
        if not result:
            f.Close()
            raise RuntimeError(f"{result_path}: RooFitResult object is missing")
        shared = {str(result.floatParsFinal().at(i).GetName()): None
                  for i in range(result.floatParsFinal().getSize())
                  if SF_RE.fullmatch(str(result.floatParsFinal().at(i).GetName()))}
        point_rows, summary_rows, corr_rows, nuisance_rows = extract_fit(
            result, shared, tt_kind, z_kind, tt_truths, z_truths,
            (z_local_sf_map("cl") if architecture in ("AZCS", "AWZCS") else
             z_local_sf_map("c") if architecture == "AZC" else
             z_local_sfl_map() if architecture in ("AZS", "AWZS", "AZSE") else None))
        fit_status, cov_qual = int(result.status()), int(result.covQual())
        f.Close()
        write_rows(outdir / f"{tag}_SF_COORDINATES.csv", point_rows)
        write_rows(outdir / f"{tag}_SF_SUMMARY.csv", summary_rows)
        write_rows(outdir / f"{tag}_CORRELATIONS.csv", corr_rows)
        write_rows(outdir / f"{tag}_NUISANCES.csv", nuisance_rows)
        rows.append({"scenario": scenario, "architecture": architecture,
                     "method": "EXACT RooFit product NLL", "fit_status": fit_status,
                     "hesse_status": "saved in RUN_INFO", "covQual": cov_qual})
    write_rows(outdir / "RUN_INDEX.csv", rows)
    return rows


def get_data(model):
    return model["obsdata"]


def choose_data(scenario: str, tt_models: dict, z_models: dict, tt_model, z_model):
    if scenario in ("C0",):
        tt_data = make_asimov(tt_models["tt_reference"])
        z_data = make_asimov(z_model)
        tt_truth = "nominal"
        z_truth = "nominal"
    elif scenario == "C1":
        tt_data = get_data(tt_models["tt_herwig_data"])
        z_data = make_asimov(z_model)
        tt_truth, z_truth = "herwig", "nominal"
    elif scenario == "C2":
        tt_data = get_data(tt_models["tt_reference"])
        z_data = make_asimov(z_model)
        tt_truth, z_truth = "sherpa", "nominal"
    elif scenario == "C3":
        tt_data = make_asimov(tt_models["tt_reference"])
        z_data = get_data(z_models["z_powheg"])
        tt_truth, z_truth = "nominal", "powheg"
    elif scenario == "C4":
        tt_data = get_data(tt_models["tt_herwig_data"])
        z_data = get_data(z_models["z_powheg"])
        tt_truth, z_truth = "herwig", "powheg"
    elif scenario == "C5":
        tt_data = make_asimov(tt_models["tt_reference"])
        z_data = get_data(z_models["z_madgraph"])
        tt_truth, z_truth = "nominal", "madgraph"
    elif scenario == "C6":
        # Coherent generator swap: Sherpa models, Pythia8-showered data in both topologies.
        tt_data = get_data(tt_models["tt_reference"])
        z_data = get_data(z_models["z_powheg"])
        tt_truth, z_truth = "sherpa", "powheg"
    elif scenario == "C7":
        tt_data = get_data(tt_models["tt_reference"])
        z_data = get_data(z_models["z_madgraph"])
        tt_truth, z_truth = "sherpa", "madgraph"
    else:
        raise ValueError(scenario)
    validate_data_support(tt_model, tt_data, f"{scenario}/ttbar")
    validate_data_support(z_model, z_data, f"{scenario}/zll")
    return tt_data, z_data, tt_truth, z_truth


def sf_coordinate(name: str) -> tuple[str, int, int, int]:
    m = SF_RE.fullmatch(name)
    if not m:
        raise ValueError(name)
    return m.group(1), int(m.group(2)), int(m.group(3)), int(m.group(4))


def z_local_sfl_map() -> dict[str, str]:
    return {f"SFl_pcbt{wp}_{low}_{high}": f"Zll_SFl_pcbt{wp}_{low}_{high}"
            for wp in (90, 85, 77, 70, 65)
            for low, high in ((20, 40), (40, 60), (60, 140), (140, 400))}


def z_local_sf_map(flavours: str) -> dict[str, str]:
    return {f"SF{flavour}_pcbt{wp}_{low}_{high}":
            f"Zll_SF{flavour}_pcbt{wp}_{low}_{high}"
            for flavour in flavours
            for wp in (90, 85, 77, 70, 65)
            for low, high in ((20, 40), (40, 60), (60, 140), (140, 400))}


def max_pair_corr(fr, names_a, names_b):
    pars = fr.floatParsFinal()
    names = [pars.at(i).GetName() for i in range(pars.getSize())]
    cov = fr.covarianceMatrix()
    best = (0.0, "", "")
    for a in names_a:
        if a not in names:
            continue
        i = names.index(a)
        for b in names_b:
            if b not in names:
                continue
            j = names.index(b)
            den = math.sqrt(max(float(cov[i][i]) * float(cov[j][j]), 0.0))
            rho = float(cov[i][j]) / den if den > 0 else 0.0
            if abs(rho) > abs(best[0]):
                best = (rho, a, b)
    return best


def extract_fit(fr, shared, tt_truth_kind: str, z_truth_kind: str, tt_truths, z_truths,
                z_local_sfs: dict[str, str] | None = None,
                include_scopes: tuple[str, ...] = ("ttbar", "zll")):
    pars = fr.floatParsFinal()
    names = [str(pars.at(i).GetName()) for i in range(pars.getSize())]
    values = {str(pars.at(i).GetName()): float(pars.at(i).getVal()) for i in range(pars.getSize())}
    errors = {str(pars.at(i).GetName()): float(pars.at(i).getError()) for i in range(pars.getSize())}
    z_local_sfs = z_local_sfs or {}
    corr_rows = []
    for flavour_a in "bcl":
        for flavour_b in "bcl":
            if flavour_a >= flavour_b:
                continue
            sa = [n for n in shared if sf_coordinate(n)[0] == flavour_a]
            sb = [n for n in shared if sf_coordinate(n)[0] == flavour_b]
            rho, a, b = max_pair_corr(fr, sa, sb)
            corr_rows.append({"parameter_pair": f"SF{flavour_a}-SF{flavour_b}",
                              "max_abs_correlation": abs(rho), "signed_correlation": rho,
                              "coordinate_a": a, "coordinate_b": b})
    nuisance_names = [n for n in names if n in (THETA_W, THETA_Z, THETA_Z_CEFF, THETA_Z_LIGHT, THETA_Z_TOPO, THETA_Z_B65)]
    for n in nuisance_names:
        for flavour in "bcl":
            sf_names = [sf for sf in shared if sf_coordinate(sf)[0] == flavour]
            rho, _, sf_name = max_pair_corr(fr, [n], sf_names)
            corr_rows.append({"parameter_pair": f"{n}-SF{flavour}",
                              "max_abs_correlation": abs(rho),
                              "signed_correlation": rho,
                              "coordinate_a": n, "coordinate_b": sf_name})
        rho, _, sf_name = max_pair_corr(fr, [n], list(shared))
        corr_rows.append({"parameter_pair": f"{n}-SF_all",
                          "max_abs_correlation": abs(rho),
                          "signed_correlation": rho,
                          "coordinate_a": n, "coordinate_b": sf_name})
    if THETA_W in names and THETA_Z in names:
        rho, _, _ = max_pair_corr(fr, [THETA_W], [THETA_Z])
        corr_rows.append({"parameter_pair": "theta_W-theta_Z", "max_abs_correlation": abs(rho),
                          "signed_correlation": rho, "coordinate_a": THETA_W, "coordinate_b": THETA_Z})
    for first, second, label in (
            (THETA_Z, THETA_Z_CEFF, "theta_ZCV-theta_ZcEff"),
            (THETA_W, THETA_Z_CEFF, "theta_W-theta_ZcEff"),
            (THETA_Z, THETA_Z_LIGHT, "theta_ZCV-theta_Zlight"),
            (THETA_W, THETA_Z_LIGHT, "theta_W-theta_Zlight")):
        if first in names and second in names:
            rho, _, _ = max_pair_corr(fr, [first], [second])
            corr_rows.append({"parameter_pair": label, "max_abs_correlation": abs(rho),
                              "signed_correlation": rho, "coordinate_a": first, "coordinate_b": second})

    for flavour in "cl":
        local_names = [z_local_sfs[name] for name in z_local_sfs
                       if sf_coordinate(name)[0] == flavour]
        if local_names and all(local in names for local in local_names):
            for other in "bcl":
                shared_names = [name for name in shared if sf_coordinate(name)[0] == other]
                if not shared_names:
                    continue
                rho, _, _ = max_pair_corr(fr, local_names, shared_names)
                corr_rows.append({"parameter_pair": f"SF{flavour}_Zll-SF{other}_shared",
                                  "max_abs_correlation": abs(rho), "signed_correlation": rho,
                                  "coordinate_a": f"Zll_SF{flavour}_*", "coordinate_b": f"SF{other}_*"})
            for nuisance in (THETA_W, THETA_Z, THETA_Z_CEFF, THETA_Z_LIGHT):
                if nuisance not in names:
                    continue
                rho, _, local_name = max_pair_corr(fr, [nuisance], local_names)
                corr_rows.append({"parameter_pair": f"{nuisance}-Zll_SF{flavour}",
                                  "max_abs_correlation": abs(rho), "signed_correlation": rho,
                                  "coordinate_a": nuisance, "coordinate_b": local_name})
    local_by_flavour = {
        flavour: [z_local_sfs[name] for name in z_local_sfs
                  if sf_coordinate(name)[0] == flavour and z_local_sfs[name] in names]
        for flavour in "cl"
    }
    for flavour_a, flavour_b in (("c", "l"),):
        if local_by_flavour[flavour_a] and local_by_flavour[flavour_b]:
            rho, name_a, name_b = max_pair_corr(
                fr, local_by_flavour[flavour_a], local_by_flavour[flavour_b])
            corr_rows.append({"parameter_pair": f"Zll_SFc-Zll_SFl",
                              "max_abs_correlation": abs(rho), "signed_correlation": rho,
                              "coordinate_a": name_a, "coordinate_b": name_b})

    point_rows = []
    summary_rows = []
    for flavour in "bcl":
        sf_names = [n for n in shared if sf_coordinate(n)[0] == flavour]
        for scope, truth_kind, truth_map in (
                ("ttbar", tt_truth_kind, tt_truths), ("zll", z_truth_kind, z_truths)):
            if scope not in include_scopes:
                continue
            if truth_kind == "nominal":
                truths = {n: (1.0, 0.0) for n in sf_names}
            elif scope == "ttbar" and truth_kind == "herwig":
                truths = tt_truths.get("ttbar_herwig_pythia_bnf3_lcl_bridge", {})
            elif scope == "ttbar" and truth_kind == "sherpa":
                truths = tt_truths.get("ttbar_sherpa_pythia_bnf3_lcl", {})
            elif scope == "zll" and truth_kind == "powheg":
                truths = z_truths.get("Powheg", {})
            elif scope == "zll" and truth_kind == "madgraph":
                truths = z_truths.get("MadGraph", {})
            else:
                truths = {}
            pulls, pulls_independent = [], []
            pull_parameters = []
            for name in sf_names:
                fit_name = z_local_sfs.get(name, name) if scope == "zll" else name
                if name not in truths or fit_name not in values:
                    continue
                truth, truth_error = truths[name]
                error = errors[fit_name]
                pull = (values[fit_name] - truth) / error if error > 0 else math.nan
                pull_ind = (values[fit_name] - truth) / math.hypot(error, truth_error) if error > 0 or truth_error > 0 else math.nan
                pulls.append(pull)
                pulls_independent.append(pull_ind)
                pull_parameters.append(name)
                pt = sf_coordinate(name)
                point_rows.append({"parameter": name, "scope": scope, "truth_kind": truth_kind,
                                   "fit_parameter_name": fit_name,
                                   "fit_value": values[fit_name], "fit_error": error,
                                   "direct_truth": truth, "independent_truth_error": truth_error,
                                   "pull_fit_error_only": pull,
                                   "pull_independent_marginal_errors": pull_ind,
                                   "fit_truth_covariance": "unavailable; independent marginal errors only",
                                   "flavour": pt[0], "working_point": pt[1],
                                   "pt_low_GeV": pt[2], "pt_high_GeV": pt[3]})
            if pulls:
                imax = max(range(len(pulls)), key=lambda i: abs(pulls[i]))
                iind = max(range(len(pulls_independent)), key=lambda i: abs(pulls_independent[i]))
                summary_rows.append({"scope": scope, "truth_kind": truth_kind, "flavour": flavour,
                                     "pull_rms_fit_error_only": math.sqrt(sum(x*x for x in pulls)/len(pulls)),
                                     "worst_pull_fit_error_only": pulls[imax],
                                     "worst_parameter_fit_error_only": pull_parameters[imax],
                                     "pull_rms_independent_marginal_errors": math.sqrt(sum(x*x for x in pulls_independent)/len(pulls_independent)),
                                     "worst_pull_independent_marginal_errors": pulls_independent[iind],
                                     "worst_parameter_independent_marginal_errors": pull_parameters[iind],
                                     "n_coordinates": len(pulls)})
    nuisance_rows = []
    for name in (THETA_W, THETA_Z, THETA_Z_CEFF, THETA_Z_LIGHT, THETA_Z_TOPO, THETA_Z_B65):
        if name in values:
            nuisance_rows.append({"nuisance": name, "value": values[name], "error": errors[name],
                                  "free_in_fit": True})
    return point_rows, summary_rows, corr_rows, nuisance_rows


def write_rows(path: Path, rows: list[dict]) -> None:
    if not rows:
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def run_point(scenario, architecture, paths, outdir, truths, max_calls, minimizer_strategy=1,
              fit_topology="both", start_sf_values: dict[str, float] | None = None,
              start_sf_path: Path | None = None, transfer_path: Path | None = None):
    # The combined reference fit (tt_sh) has Sherpa as its nominal PDF and
    # Pythia as obsData. The Herwig closure config has Herwig as its nominal
    # PDF and the same Pythia target as obsData. For C1/C4 the TT model must
    # therefore be the Herwig workspace; using its obsData with the Sherpa
    # PDF silently turns the requested Herwig stress into Pythia data.
    w_architectures = ("AW", "AWZ", "AWZE", "AWZL", "AWZS", "AWZCS")
    use_w = architecture in w_architectures
    if use_w and scenario not in ("C1", "C4"):
        raise ValueError(f"{scenario}/{architecture}: W response is defined for Herwig C1/C4 stresses")
    if use_w and paths["tt_wb"] is None:
        raise RuntimeError(f"{scenario}/{architecture} requires the completed corrected W-B workspace")
    herwig_stress = scenario in ("C1", "C4")
    tt_model_path = (paths["tt_wb"] if use_w else
                     paths["tt_herwig_data"] if herwig_stress else
                     paths["tt_reference"])
    print(f"{scenario}/{architecture}: opening workspaces", flush=True)
    tt_model = open_model("ttbar_model", tt_model_path)
    z_model = open_model("zll_model", paths["z_powheg"])
    # Separate workspace files supply observed stress data, and remain alive
    # through the fit so RooData objects are valid.
    tt_data_models = {
        "tt_reference": open_model("ttbar_reference_data", paths["tt_reference"]),
        "tt_herwig_data": open_model("ttbar_herwig_data", paths["tt_herwig_data"]),
    }
    if use_w:
        tt_data_models["tt_wb"] = open_model("ttbar_herwig_data", paths["tt_wb"])
    z_data_models = {
        "z_powheg": open_model("zll_powheg_data", paths["z_powheg"]),
        "z_madgraph": open_model("zll_madgraph_data", paths["z_madgraph"]),
    }
    open_files = [tt_model, z_model, *tt_data_models.values(), *z_data_models.values()]
    try:
        print(f"{scenario}/{architecture}: setting reference values and building shared SFs", flush=True)
        set_reference(tt_model)
        set_reference(z_model)
        for data_model in (*tt_data_models.values(), *z_data_models.values()):
            set_reference(data_model)
        # Store exact source references and release only parameters listed by
        # each ModelConfig. Same-named nuisances are not shared across blocks.
        tt_sfs, z_sfs = sf_vars(tt_model), sf_vars(z_model)
        if set(tt_sfs) != set(z_sfs):
            raise RuntimeError("ttbar and Zll workspaces do not have identical SF coordinates")
        shared = {}
        for name in sorted(tt_sfs):
            lo = max(float(tt_sfs[name].getMin()), float(z_sfs[name].getMin()))
            hi = min(float(tt_sfs[name].getMax()), float(z_sfs[name].getMax()))
            if not lo < 1.0 < hi:
                raise RuntimeError(f"{name}: no common SF range containing 1 ({lo},{hi})")
            shared[name] = ROOT.RooRealVar(name, name, 1.0, lo, hi)
        z_c_eff_truth = truths[1].get("Powheg", {})
        if architecture in ("AZB", "AZBG"):
            # b child x SV response on the Zll b 65-0 templates, before SF sharing.
            sys.path.insert(0, str(FINAL_TOOLS))
            import zcommon
            import zmods
            T, B = zcommon.load_templates()
            rel = zmods.bcv65_relative(T, B, "Powheg")
            pdf, beta, cons, keep = zmods.apply_bcv65(z_model["ws"], z_model["pdf"], rel)
            z_model["pdf"] = pdf
            z_model["b65_beta"] = beta
            z_model["b65_constraint"] = cons
            z_model["b65_keep"] = keep
        prepare_model(tt_model, shared, architecture, True, use_w)
        z_transfer = load_transfer_template(transfer_path) if architecture == "AZT" else None
        prepare_model(z_model, shared, architecture, False,
                      z_c_eff_truth=z_c_eff_truth, z_transfer=z_transfer)
        if start_sf_values:
            fit_vars = {}
            for model in (tt_model, z_model):
                fit_vars.update(vars_by_name(model["ws"].allVars()))
                fit_vars.update({var.GetName(): var for var in model.get("z_local_sfs", {}).values()})
            fit_vars.update(shared)
            for name, value in start_sf_values.items():
                var = fit_vars.get(name)
                if not var:
                    raise RuntimeError(f"{scenario}/{architecture}: start coordinate {name} is absent")
                if value < var.getMin() or value > var.getMax():
                    raise RuntimeError(f"{scenario}/{architecture}: start {name}={value} outside [{var.getMin()},{var.getMax()}]")
                var.setVal(value)
        print(f"{scenario}/{architecture}: generating/validating input data", flush=True)
        tt_data, z_data, tt_truth_kind, z_truth_kind = choose_data(
            scenario, tt_data_models, z_data_models, tt_model, z_model)
        print(f"{scenario}/{architecture}: creating topology NLLs", flush=True)
        tt_nll, z_nll = make_nll(tt_model, tt_data), make_nll(z_model, z_data)
        nlls = ROOT.RooArgList()
        if fit_topology in ("both", "ttbar"):
            nlls.add(tt_nll)
        if fit_topology in ("both", "zll"):
            nlls.add(z_nll)
        joint_nll = ROOT.RooAddition(f"joint_nll_{scenario}_{architecture}",
                                     f"ttbar+Zll exact product NLL {scenario}/{architecture}", nlls)
        start_nll = float(joint_nll.getVal())
        print(f"{scenario}/{architecture}: starting minimisation with {len(shared)} shared SFs", flush=True)
        minimizer = ROOT.RooMinimizer(joint_nll)
        minimizer.setPrintLevel(-1)
        minimizer.setStrategy(minimizer_strategy)
        minimizer.setMaxFunctionCalls(max_calls)
        minimizer.optimizeConst(2)
        status = int(minimizer.minimize("Minuit2", "migrad"))
        print(f"{scenario}/{architecture}: migrad returned {status}; running Hesse", flush=True)
        hesse_status = int(minimizer.hesse())
        print(f"{scenario}/{architecture}: Hesse returned {hesse_status}", flush=True)
        final_nll = float(joint_nll.getVal())
        result = minimizer.save(f"fit_{scenario}_{architecture}",
                                f"exact RooFit product-NLL {scenario}/{architecture}")
        if not result:
            raise RuntimeError(f"{scenario}/{architecture}: no RooFitResult")
        point_rows, summary_rows, corr_rows, nuisance_rows = extract_fit(
            result, shared, tt_truth_kind, z_truth_kind, truths[0], truths[1],
            {name: var.GetName() for name, var in z_model.get("z_local_sfs", {}).items()},
            ("ttbar", "zll") if fit_topology == "both" else (fit_topology,))
        tag = f"{scenario}_{architecture}"
        outdir.mkdir(parents=True, exist_ok=True)
        result_path = outdir / f"{tag}_RooFitResult.root"
        rf = ROOT.TFile.Open(str(result_path), "RECREATE")
        if not rf or rf.IsZombie():
            raise OSError(f"Cannot create {result_path}")
        result.Write("RooFitResult")
        rf.Close()
        write_rows(outdir / f"{tag}_SF_COORDINATES.csv", point_rows)
        write_rows(outdir / f"{tag}_SF_SUMMARY.csv", summary_rows)
        write_rows(outdir / f"{tag}_CORRELATIONS.csv", corr_rows)
        write_rows(outdir / f"{tag}_NUISANCES.csv", nuisance_rows)
        run_info = [
            "method=exact RooFit product NLL from serialized TREx workspaces",
            f"scenario={scenario}; architecture={architecture}",
            f"fit_topology={fit_topology}",
            f"minimize_status={status}; hesse_status={hesse_status}; covQual={result.covQual()}; edm={result.edm():.8g}",
            f"minimizer_strategy={minimizer_strategy}",
            f"start_sf_coordinates={start_sf_path if start_sf_values else 'nominal SF=1'}",
            f"nll_start={start_nll:.12g}; nll_final={final_nll:.12g}",
            f"ttbar_model={tt_model_path}",
            f"ttbar_data_route={'Herwig workspace obsData (Pythia alternative)' if herwig_stress else 'reference workspace Asimov/obsData'}",
            f"zll_model={paths['z_powheg']}",
            f"ttbar_data_truth={tt_truth_kind}; zll_data_truth={z_truth_kind}",
            f"ttbar_channels={tt_model['pdf'].indexCat().numTypes()}; ttbar_data_entries={tt_data.numEntries()}; ttbar_weighted={tt_data.isWeighted()}",
            f"zll_channels={z_model['pdf'].indexCat().numTypes()}; zll_data_entries={z_data.numEntries()}; zll_weighted={z_data.isWeighted()}",
            f"shared_sf_coordinates={len(shared)}",
            f"ttbar_POIs={len(tt_model['poi_names'])}; ttbar_NPs={len(tt_model['nuisance_names'])}",
            f"zll_POIs={len(z_model['poi_names'])}; zll_NPs={len(z_model['nuisance_names'])}",
            f"ttbar_constraints={tt_model['constraint_names']}",
            f"zll_constraints={z_model['constraint_names']}",
            f"ttbar_new_W_theta_free={architecture in ('AW','AWZ','AWZE','AWZL','AWZS','AWZCS')}; zll_new_Z_CV_theta_free={architecture in ('AZ','AWZ','AZE','AWZE','AZSE','AZL','AWZL','AZC','AZS','AWZS','AZCS','AWZCS','AZT','AZSL')}; zll_coherent_transfer_theta_free={architecture == 'AZT'}; zll_new_Z_cEff_theta_free={architecture in ('AZE','AWZE','AZSE')}; zll_new_Z_light_transfer_theta_free={architecture in ('AZL','AWZL')}; zll_topology_split_flavours={('cl' if architecture in ('AZCS','AWZCS') else 'c' if architecture == 'AZC' else 'l' if architecture in ('AZS','AWZS','AZSE') else 'l(pcbt90/85/77 only)' if architecture == 'AZSL' else 'none')}",
            "fit_truth_covariance=unavailable; independent marginal truth errors are reported separately",
            f"transfer_template={transfer_path if architecture == 'AZT' else 'none'}",
            f"zll_bottom_cv65_free={architecture in ('AZB', 'AZBG')}; sfl65_log_prior_width={AZBG_SFL65_LOG_WIDTH if architecture == 'AZBG' else 'none'}",
        ]
        (outdir / f"{tag}_RUN_INFO.txt").write_text("\n".join(run_info) + "\n")
        print(f"{tag}: status={status}, hesse={hesse_status}, covQual={result.covQual()}, "
              f"floating={result.floatParsFinal().getSize()}, NLL {start_nll:.7g}->{final_nll:.7g}")
        return status, hesse_status, int(result.covQual())
    finally:
        for model in open_files:
            model["file"].Close()


def main():
    defaults = default_paths()
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tt-reference", type=Path, default=defaults["tt_reference"])
    parser.add_argument("--tt-herwig-data", type=Path, default=defaults["tt_herwig_data"])
    parser.add_argument("--tt-wb", type=Path, default=defaults["tt_wb"])
    parser.add_argument("--z-powheg", type=Path, default=defaults["z_powheg"])
    parser.add_argument("--z-madgraph", type=Path, default=defaults["z_madgraph"])
    parser.add_argument("--scenarios", default="C0,C1,C2,C3,C4,C5")
    parser.add_argument("--architectures", default="A0,AW,AZ,AWZ")
    parser.add_argument("--output-dir", type=Path, default=HERE / "roo_joint_exact")
    parser.add_argument("--max-function-calls", type=int, default=500000)
    parser.add_argument("--minimizer-strategy", type=int, choices=(0, 1, 2), default=1)
    parser.add_argument("--fit-topology", choices=("both", "ttbar", "zll"), default="both",
                        help="fit both topology NLLs or one component for product-likelihood validation")
    parser.add_argument("--start-sf-coordinates", type=Path, default=None,
                        help="optional fitted SF coordinate CSV used only as an alternate POI start")
    parser.add_argument("--transfer-template", type=Path, default=None,
                        help="AZT only: CSV with parameter,log_transfer for the coherent c/l transfer")
    parser.add_argument("--reextract-existing", action="store_true",
                        help="refresh closure tables from completed RooFitResults without fitting")
    args = parser.parse_args()
    paths = {"tt_reference": args.tt_reference,
             "tt_herwig_data": args.tt_herwig_data,
             "tt_wb": args.tt_wb if args.tt_wb.is_file() else None,
             "z_powheg": args.z_powheg,
             "z_madgraph": args.z_madgraph}
    if not paths["z_powheg"].is_file() or not paths["z_madgraph"].is_file():
        raise FileNotFoundError("Both selected exact Z candidate workspaces are required")
    scenarios = [s.strip() for s in args.scenarios.split(",") if s.strip()]
    architectures = [a.strip() for a in args.architectures.split(",") if a.strip()]
    allowed_s = {"C0", "C1", "C2", "C3", "C4", "C5", "C6", "C7"}
    allowed_a = {"A0", "AW", "AZ", "AWZ", "AZE", "AWZE", "AZSE", "AZL", "AWZL", "AZC", "AZS", "AWZS", "AZCS", "AWZCS", "AZT", "AZSL",
                 "AZB", "AZBG"}
    if set(scenarios) - allowed_s or set(architectures) - allowed_a:
        raise ValueError(f"Unknown scenario/architecture: {set(scenarios)-allowed_s}, {set(architectures)-allowed_a}")
    ROOT.gErrorIgnoreLevel = ROOT.kWarning
    ROOT.RooMsgService.instance().setGlobalKillBelow(ROOT.RooFit.WARNING)
    truths = load_truths()
    start_sf_values = load_sf_start_values(args.start_sf_coordinates)
    if args.reextract_existing:
        rows = reextract_existing(args.output_dir, truths[0], truths[1])
        print(f"re-extracted {len(rows)} completed RooFitResults in {args.output_dir}", flush=True)
        return
    rows = []
    for scenario in scenarios:
        for architecture in architectures:
            status, hesse_status, cov_qual = run_point(
                scenario, architecture, paths, args.output_dir, truths, args.max_function_calls,
                args.minimizer_strategy, args.fit_topology, start_sf_values,
                args.start_sf_coordinates, args.transfer_template)
            rows.append({"scenario": scenario, "architecture": architecture,
                         "method": "EXACT RooFit product NLL", "fit_status": status,
                         "hesse_status": hesse_status, "covQual": cov_qual})
    write_rows(args.output_dir / "RUN_INDEX.csv", rows)


if __name__ == "__main__":
    main()
