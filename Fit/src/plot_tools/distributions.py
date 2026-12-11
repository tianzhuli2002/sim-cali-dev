"""Fitted-model distributions (plotdistributions fit | conditional | numbers) and the region helpers shared with the
input diagnostics (axis decoding, histogram reading, labels)."""
from __future__ import annotations

import argparse
import csv
from collections import defaultdict
import json
from dataclasses import replace
from contextlib import ExitStack
from pathlib import Path
import subprocess
import sys
import tempfile
import time

import numpy as np

from config_tools import fit_paths, settings as settings_module
from config_tools.efficiency import check_mapped_product
from config_tools.model import build_model
from template_mapping import MappedTemplate
from config_tools.trex_config import parse_config, region_blocks, render, sample_blocks
from . import scientific_style as ss
from . import distribution_style as st
from .distribution_render import (Distribution, log_scale, prefit_line, read_numbers, save_comparison, save_grid,
                                  save_overlay, save_pair, write_numbers)

VERBOSE = False         # --verbose: every written file
PCBTS = {"100": "100–90", "90": "90–85", "85": "85–77", "77": "77–70", "70": "70–65", "65": "65–0"}


def entries(block, name):
    return [value.strip() for value in block[name].split(",")]


def axis(region):
    """Decode only the known SV encodings. Keep other axes in generated units."""
    edges = np.array(entries(region, "Binning"), float)
    name = region["Region"]
    if len(edges) == 2:
        return {"labels": ["Inclusive"]}, ""
    if name.startswith("CL_ENHANCED") and list(edges) == [-1000, 0, 10000, 26000]:
        return {"labels": ["No SV", "Both SVs", "One SV"]}, "W-pair SV state"
    if edges[0] == -1000 and edges[1] == 0 and not name.startswith("CL_ENHANCED"):
        labels = ["No SV"] + [f"{lo / 1000:g}–{hi / 1000:g}" for lo, hi in zip(edges[1:-1], edges[2:])]
        return {"labels": labels}, "SV mass [GeV]"
    return {"edges": edges}, region.get("VariableTitle", "")


FAMILY = {"blep": "b-enhanced", "wprobe": "W probes", "zll": "Z+jets"}
# Display names of the primary MC sources; a mapped product is named after its template (shape) owner.
# (Sherpa ttbar is the Sherpa semileptonic + Powheg+Pythia8 dileptonic sum; the construction stays in the provenance.)
GENERATOR = {"ttbar_nonallhad": "Powheg+Pythia8", "ttbar_nonallhad_Herwig": "Herwig",
             "ttbar_nonallhad_Sherpa": "Sherpa", "ttbar_nonallhad_SherpaSL_PPy8DL": "Sherpa",
             "Zll_Z_jets_Sherpa": "Sherpa", "Zll_Z_jets_MadGraph": "MadGraph",
             "Zll_Z_jets_Powheg_Pythia": "Powheg+Pythia8"}
TEMPLATE_OWNER = {"Sherpa": "Sherpa", "MadGraph": "MadGraph", "Herwig": "Herwig", "Powheg+Pythia8": "Powheg+Pythia8"}


def generator_label(sources, source="nominal"):
    """Concise generator name of the nominal (or alternative) source of one topology (Sources of the settings)."""
    mapping, stem = ((sources.mapped_nominal, sources.nominal) if source == "nominal"
                     else (sources.mapped_alternative, sources.alternative))
    if mapping:
        return (f"{TEMPLATE_OWNER[GENERATOR[mapping.templates]]} templates × "
                f"{TEMPLATE_OWNER[GENERATOR[mapping.yields]]} yields")
    if stem not in GENERATOR:
        raise ValueError(f"No display name for the {source} source {stem!r}")
    return GENERATOR[stem]


def selection_note(region):
    """Short physical selection of one model region: population, pT, PCBT interval and conditional child."""
    def pt_text(pt):
        return f"{pt[0]}–{pt[1]} GeV"

    if region.family == "wprobe":
        parts = [FAMILY["wprobe"], "W1 " + pt_text(region.pt[0]) + ", W2 " + pt_text(region.pt[1]),
                 "PCBT " + " × ".join(PCBTS[code] for code in region.pcbt)]
    else:
        parts = [FAMILY[region.family], pt_text(region.pt), "PCBT " + PCBTS[region.pcbt[0]]]
    child = region.child
    if child and child != "INCL":
        parts.append(child_label(child).replace("\n", ", ")
                     if not child.startswith("mLB_") else
                     "$m_{\\ell b}$ " + child.removeprefix("mLB_").replace("_inf", "+").replace("_", "–") + " GeV")
    head = " · ".join(parts[:2])
    tail = " · ".join(parts[2:])
    return f"{head}\n{tail}"


def component(sample):
    """Group by the physical flavour class carried by the model's probes."""
    return "light" if sample.flavours == "l" else sample.flavours


def open_root(stack, path):
    import ROOT

    if not Path(path).is_file():
        raise FileNotFoundError(f"no input file {path}")
    handle = ROOT.TFile.Open(str(path), "READ")
    if not handle or handle.IsZombie():
        raise OSError(f"Cannot read {path}")
    stack.callback(handle.Close)
    return handle


def template(handle, path, edges):
    hist = handle.Get(path)
    source = f"{handle.GetName()}:{path}"
    if not hist:
        raise FileNotFoundError(f"no histogram {source}")
    if not hist.InheritsFrom("TH1") or hist.GetDimension() != 1:
        raise ValueError(f"Expected a one-dimensional histogram at {source}")
    n = hist.GetNbinsX()
    axis = hist.GetXaxis()
    available = [axis.GetBinLowEdge(i) for i in range(1, n + 2)]
    if any(edge not in available for edge in edges):
        raise ValueError(f"Requested edges {edges} unavailable at {source}")
    indices = [available.index(edge) + 1 for edge in edges]
    values = np.array([hist.GetBinContent(i) for i in range(n + 2)])
    variances = np.array([hist.GetBinError(i) ** 2 for i in range(n + 2)])
    if not (np.isfinite(values).all() and np.isfinite(variances).all()):
        raise ValueError(f"Non-finite histogram at {source}")
    if hist.GetSumw2N() == 0 and np.any(values):
        raise ValueError(f"Missing SumW2 at {source}")
    outside = np.r_[0:indices[0], indices[-1]:n + 2]
    if np.any(values[outside]) or np.any(variances[outside]):
        print(f"{source}: visible bins only, excluded SumW {values[outside].sum():g}, "
              f"SumW2 {variances[outside].sum():g}")
    return tuple(np.array([x[lo:hi].sum() for lo, hi in zip(indices, indices[1:])])
                 for x in (values, variances))


def fraction(values, variances):
    """Unit-area shape and marginal variances including the fluctuating integral."""
    total = values.sum()
    if total <= 0:
        raise ValueError("Unit-area shape requires positive total yield")
    p = values / total
    derivative = (np.eye(len(p)) - p[:, None]) / total
    return p, (derivative**2) @ variances


HIER3_NAME = {"RAW_HIGH": "H1", "RAW_LOW_C_HIGH": "H2", "RAW_LOW_C_LOW": "H3"}


def child_order(child):
    """Physical order of conditional children: m_lb and D_b ascending, CvsLight high before low, H1-H3."""
    if child.startswith("mLB_"):
        return (0, float(child.split("_")[1]))
    return (1, {"DbL": 0, "DbM": 1, "DbH": 2, "GN2lt6": 0, "GN2ge6": 1, "C_high_t0p90": 0, "C_low_t0p90": 1,
                "RAW_HIGH": 0, "RAW_LOW_C_HIGH": 1, "RAW_LOW_C_LOW": 2}.get(child, 9), child)


def child_text(child):
    """Category label of a conditional child (H1-H3 named, m_lb with its unit)."""
    if child.startswith("mLB_"):
        return "$m_{\\ell b}$ " + child.removeprefix("mLB_").replace("_inf", "+").replace("_", "–") + " GeV"
    text = child_label(child)
    return f"{HIER3_NAME[child]}\n{text}" if child in HIER3_NAME else text


def aggregate_definitions(exact):
    """Exact fitted aggregates of physically related regions: (title, stem, family, [(label, [regions])]).

    The PCBT distribution of each b-enhanced and Z+jets pT cell (children summed into their parent interval) and the
    conditional children of every parent (m_lb, D_b, CvsLight, H1-H3, W tagged-jet D_b)."""
    order = {code: i for i, code in enumerate(("100", "90", "85", "77", "70", "65"))}
    by_cell, by_parent = defaultdict(lambda: defaultdict(list)), defaultdict(list)
    for name, (member, _, _) in exact.items():
        if member.family != "wprobe":
            by_cell[member.family, member.pt][member.pcbt[0]].append(name)
        if member.child and member.child != "INCL":
            by_parent[member.family, member.pt, member.pcbt].append((member.child, name))
    out = []
    for (family, pt), parents in by_cell.items():
        if len(parents) > 1:
            categories = [(PCBTS[code], parents[code]) for code in sorted(parents, key=order.get)]
            out.append((f"{FAMILY[family]} · {pt[0]}–{pt[1]} GeV · PCBT intervals", f"pcbt_{pt[0]}_{pt[1]}", family,
                        categories))
    for (family, pt, pcbt), children in by_parent.items():
        if len(children) > 1:
            children.sort(key=lambda item: child_order(item[0]))
            head = selection_note(next(m for m, _, _ in (exact[n] for _, n in children))).split("\n")
            note = " · ".join(head[:1] + [part for part in head[1].split(" · ") if part.startswith("PCBT")])
            tag = "_".join(pcbt) + "_" + "_".join(str(x) for x in (pt if family != "wprobe" else (*pt[0], *pt[1])))
            out.append((note, f"children_PCBT{tag}", family, [(child_text(c), [n]) for c, n in children]))
    return out


def aggregate_entry(exact, entry):
    """(region, local bin indices) of one aggregate entry: a region name (all bins) or (region, bin index)."""
    name, index = entry if isinstance(entry, tuple) else (entry, None)
    n = len(exact[name][1])
    return name, (np.arange(n) if index is None else np.array([index]))


SV_STATE_LABELS = ("No SV", "Both SVs", "One SV")


def aggregate_unit(figure, family, stem):
    """Counted unit of an aggregate: W-pair regions count pairs, their W1/W2 PCBT projections count jets."""
    if figure != "integrated" or family != "wprobe":
        return "events"
    return "jets" if stem.startswith(("w1_", "w2_")) else "pairs"


def integrated_aggregate_definitions(exact, bin_labels=None):
    """Exact fitted aggregates summed over every calibrated pT cell (same fitted bins, A V A^T bands):
    the PCBT distribution of b-enhanced and Z+jets, every conditional-child partition, the W1 and W2 PCBT projections
    of the W-pair regions (each pair once per jet), the W SV states of the pairs with an untagged jet, and the SV-mass
    categories of every SV-binned parent (bin k summed over the pT cells)."""
    order = {code: i for i, code in enumerate(("100", "90", "85", "77", "70", "65"))}
    by_pcbt, by_child, by_bin = defaultdict(lambda: defaultdict(list)), defaultdict(lambda: defaultdict(list)), \
        defaultdict(lambda: defaultdict(list))
    w_proj = {0: defaultdict(list), 1: defaultdict(list)}
    w_states = defaultdict(list)
    for name, (member, bins, _) in exact.items():
        family = member.family
        if family == "wprobe":
            for jet in (0, 1):
                w_proj[jet][member.pcbt[jet]].append(name)
            if len(bins) == 3 and "100" in member.pcbt:
                for k in range(3):
                    w_states[k].append((name, k))
        else:
            by_pcbt[family][member.pcbt[0]].append(name)
        if member.child and member.child != "INCL":
            by_child[family, member.pcbt][member.child].append(name)
        if len(bins) > 1 and family != "wprobe":
            for k in range(len(bins)):
                by_bin[family, member.pcbt, member.child][k].append((name, k))
    edges = [edge for member, _, _ in exact.values()
             for edge in (np.ravel(member.pt) if member.family == "wprobe" else member.pt)]
    span = f"{min(edges, default=0):g}–{max(edges, default=0):g} GeV"
    out = []
    for family, parents in by_pcbt.items():
        categories = [(PCBTS[code], parents[code]) for code in sorted(parents, key=order.get)]
        out.append((f"{FAMILY[family]} · {span} · PCBT intervals", "pcbt", family, categories))
    for (family, pcbt), children in by_child.items():
        if len(children) > 1:
            names = sorted(children, key=child_order)
            label = " × ".join(PCBTS[code] for code in pcbt)
            out.append((f"{FAMILY[family]} · {span} · PCBT {label}", f"children_PCBT{'_'.join(pcbt)}", family,
                        [(child_text(c), children[c]) for c in names]))
    tight_untagged = [by_child.get(("wprobe", pair)) for pair in (("65", "100"), ("100", "65"))]
    if all(tight_untagged) and set(tight_untagged[0]) == set(tight_untagged[1]):
        names = sorted(tight_untagged[0], key=child_order)
        out.append((f"{FAMILY['wprobe']} · {span} · PCBT 65–0 × 100–90 and 100–90 × 65–0 · tagged-jet $D_b$",
                    "children_tight_untagged_both_orders", "wprobe",
                    [(child_text(c), tight_untagged[0][c] + tight_untagged[1][c]) for c in names]))
    if w_proj[0]:
        for jet in (0, 1):
            cats = [(PCBTS[code], w_proj[jet][code]) for code in sorted(w_proj[jet], key=order.get)]
            out.append((f"{FAMILY['wprobe']} · {span} · W{jet + 1} PCBT interval (all W{2 - jet} intervals)",
                        f"w{jet + 1}_pcbt", "wprobe", cats))
    if w_states:
        out.append((f"{FAMILY['wprobe']} · {span} · pairs with an untagged (100–90) W jet", "sv_states_untagged_pairs",
                    "wprobe", [(SV_STATE_LABELS[k], w_states[k]) for k in sorted(w_states)]))
    for (family, pcbt, child), bins in by_bin.items():
        first_name = bins[0][0][0]
        first = exact[first_name][0]
        labels = (bin_labels or {}).get(first_name) or [f"bin {k + 1}" for k in sorted(bins)]
        labels = [label if label == "No SV" or not label[0].isdigit() else f"{label} GeV" for label in labels]
        if any((bin_labels or {}).get(name) != (bin_labels or {}).get(first_name) for name, _ in bins[0]):
            raise ValueError(f"{family} {pcbt} {child}: pT cells with different bin categories")
        tag = pcbt[0] + (f"_{child}" if child and child != "INCL" else "")
        note = selection_note(replace(first, pt=(20, 400))).replace("\n", " · ")
        out.append((note, f"sv_PCBT{tag}", family, [(labels[k], bins[k]) for k in sorted(bins)]))
    out += grouped_aggregates(out, span)
    return out


def grouped_aggregates(definitions, span):
    """Parents of the same observable side by side with separators: the SV-mass categories of the SV-binned
    b-enhanced tagged parents without children (90-85 ... 70-65 when restored) and the Z+jets CvsLight children of
    the intermediate intervals. Each is the same exact aggregate as its single-parent figure."""
    order = ("100", "90", "85", "77", "70", "65")
    out = []
    for family, prefix, title, stem in (
            ("blep", "sv_PCBT", f"{FAMILY['blep']} · {span} · tagged intervals · SV mass", "sv_tagged_grouped"),
            ("zll", "children_PCBT", f"{FAMILY['zll']} · {span} · CvsLight children", "cvslight_grouped")):
        parents = []
        for title_, stem_, family_, categories in definitions:
            code = stem_.removeprefix(prefix)
            if family_ == family and stem_.startswith(prefix) and code in order[1:5]:
                parents.append((code, categories))
        if len(parents) < 2:
            continue
        parents.sort(key=lambda item: order.index(item[0]))
        categories, groups = [], []
        for code, cats in parents:
            groups.append((f"PCBT {PCBTS[code]}", len(categories), len(categories) + len(cats) - 1))
            categories += [(label.replace("\n", " "), entries) for label, entries in cats]
        out.append((title, stem, family, categories, groups))
    return out


def child_label(child):
    return {
        "DbL": "$D_b$ < 3.5",
        "DbM": "3.5 ≤ $D_b$ < 6",
        "DbH": "$D_b$ ≥ 6",
        "GN2lt6": "$D_b$ < 6",
        "GN2ge6": "$D_b$ ≥ 6",
        "RAW_HIGH": "$D_b$ ≥ 3.5",
        "RAW_LOW_C_HIGH": "$D_b$ < 3.5\nCvsLight ≥ 0.90",
        "RAW_LOW_C_LOW": "$D_b$ < 3.5\nCvsLight < 0.90",
        "C_low_t0p90": "CvsLight < 0.90",
        "C_high_t0p90": "CvsLight ≥ 0.90",
    }.get(child, child.replace("mLB_", "").replace("_", "–").replace("inf", "∞"))


def covariance_band(grad, covariance):
    var = np.einsum("ij,jk,ik->i", grad, covariance, grad)
    if not np.isfinite(var).all() or np.any(var < -1e-8):
        raise ValueError(f"Invalid propagated variance: {var}")
    return np.sqrt(np.maximum(var, 0))


def native_prediction(args, model, points, covariance, prior, regions, samples):
    """Every entry's yield and gradient at `points` with the fit covariance and prior widths
    (plot_tools.fit_projection), described by the fitted region metadata."""
    from .fit_projection import NativePrediction

    if set(model.chan_names) != set(samples):
        raise ValueError("a native prediction needs every fitted region (select them all)")
    described, meanings = [], {}
    for name in model.chan_names:
        route = samples[name]
        member = next(iter(route.values())).region
        axis_args, xlabel = axis(regions[name])
        described.append(dict(name=name, family=member.family, pt=member.pt, pcbt=list(member.pcbt),
                              child=member.child, xlabel=xlabel, labels=axis_args.get("labels"),
                              edges=None if "edges" not in axis_args else [float(e) for e in axis_args["edges"]],
                              binning=[float(e) for e in entries(regions[name], "Binning")]))
        meanings.update({(name, key): component(sample) for key, sample in route.items()})
    provenance = dict(workspace=str(args.workspace.resolve()), result=str(args.result.resolve()),
                      config=str(args.config.resolve()),
                      covariance="TREx fit covariance, full parameter basis incl. MC-stat gammas",
                      prefit="nominal parameter values, gammas 1; band from constrained parameters only",
                      sf_only="prefit point with the SFb/SFc/SFl parameters at their postfit values; band from the "
                              "SF block of the fit covariance")
    return NativePrediction.from_model(model, points, covariance, prior, described, meanings, provenance)


def export_native(args, model, points, covariance, prior, regions, samples, bin_gradients):
    """native_predictions.npz (+ .json): every entry's prefit/postfit yield and gradient, observed counts, fit
    covariance and prior widths (plot_tools.fit_projection), for exact projections without the workspace."""
    import scipy.sparse as sps

    native = native_prediction(args, model, points, covariance, prior, regions, samples)
    # the export reproduces the model's bin yields and bin gradients exactly
    summed = sps.csr_matrix((np.ones(len(native.ent_bin)), (native.ent_bin, np.arange(len(native.ent_bin)))),
                            shape=(model.nb, len(native.ent_bin)))
    for stage, point in points.items():
        if not np.allclose(native.bin_totals(stage), model.nu(point), rtol=1e-10, atol=1e-12):
            raise ValueError(f"exported {stage} entries do not sum to the model prediction")
        if stage in bin_gradients and not np.allclose((summed @ native.gradients[stage]).toarray(), bin_gradients[stage], rtol=1e-9, atol=1e-9):
            raise ValueError(f"exported {stage} entry gradients do not sum to the bin gradients")
    native.save(args.output / "native_predictions.npz")
    if VERBOSE:
        print(f"Saved -> {args.output / 'native_predictions.npz'} ({len(native.ent_bin)} entries, {model.nb} bins)")


def load_fit(workspace, result, tag):
    """The accepted fit result of one TREx job and its workspace model (checked against RooFit) and covariance."""
    from root_tools.workspace_model import WorkspaceModel, check_against_roofit

    if (result.stem != tag or not workspace.name.startswith(tag + "_")
            or result.resolve().parents[1] != workspace.resolve().parents[1]):
        raise ValueError(f"Select the workspace and result of generated job {tag}")
    with tempfile.TemporaryDirectory() as folder:
        path = Path(folder) / "workspace.pkl"
        subprocess.run([sys.executable, "-m", "root_tools.workspace_model", str(workspace), str(result), str(path)],
                       check=True)
        model = WorkspaceModel(str(path))
    check_against_roofit(model)
    fit = model.fit
    if fit["status"] not in (0, 1) or not 0 <= fit["edm"] <= 1e-4 or fit["covqual"] != 3:
        raise ValueError(f"{result}: unaccepted fit (status {fit['status']}, covQual {fit['covqual']}, "
                         f"EDM {fit['edm']})")
    covariance = np.asarray(fit["cov"])
    n = len(model.theta_fit)
    if (covariance.shape != (n, n) or not np.isfinite(covariance).all()
            or not np.allclose(covariance, covariance.T, rtol=1e-9, atol=1e-12)):
        raise ValueError(f"{result}: invalid fit covariance")
    try:
        np.linalg.cholesky(covariance)
    except np.linalg.LinAlgError as error:
        raise ValueError(f"{result}: fit covariance is not positive definite") from error
    return model, covariance


def bin_gradient(model, point):
    """Bin expectations and their gradient in the full parameter basis (MC-stat gammas included) at `point`."""
    unscaled, weights = model.nu_tilde(point)
    gammas = model.gammas(point)
    grad = np.zeros((len(unscaled), len(point)))
    grad[:, model.ng] = model.jac_ng(point) * gammas[:, None]
    gamma_bins = np.flatnonzero(model.g_param >= 0)
    grad[gamma_bins, model.g_param[gamma_bins]] = unscaled[gamma_bins]
    return unscaled * gammas, weights, gammas, grad


def compared_fit(args, model):
    """The workspace model and covariance of a second fit of the same observations (--compare), or None."""
    if not args.compare:
        return None
    other = settings_module.read_settings(args.compare, postprocess_root=args.postprocess_root)
    tag = parse_config(Path(fit_paths.resolve_generated_config(other)).read_text())[0]["Job"]
    compared, covariance = load_fit(Path(fit_paths.resolve_workspace_file(other, must_exist=True)),
                                    fit_paths.resolve_fit_result_file(other, must_exist=True).with_suffix(".root"),
                                    tag)
    if (compared.chan_names != model.chan_names or not np.array_equal(compared.obs, model.obs)
            or any(not np.array_equal(a["edges"], b["edges"])
                   for a, b in zip(compared.d["channels"], model.d["channels"]))):
        raise ValueError(f"{args.compare}: the compared fit does not fit the same observations")
    return compared, covariance


def comparison_fit(args, model):
    """Postfit bin expectations and gradients of a second fit of the same observations (--compare), or None."""
    fit = compared_fit(args, model)
    if fit is None:
        return None
    compared, covariance = fit
    total, _, _, grad = bin_gradient(compared, compared.theta_fit)
    return total, grad, covariance


def fit_points(args, model):
    """Prefit point (nominal values, gammas 1), postfit point and prior variances (Gaussian NormFactor priors and
    MC-stat gammas; 0 for free parameters)."""
    # Gaussian NormFactor priors (TREx Tau) are applied by TREx at fit time and are not part of the workspace.
    tau = {block["NormFactor"]: float(block["Tau"]) for block in parse_config(args.config.read_text())
           if block["_kind"] == "NormFactor" and "Tau" in block}
    pre = np.array([1. if name.startswith("gamma_stat") else model.d["params"][name]["val"]
                    for name in model.names])
    prior = np.zeros(len(pre))
    for parameter, precision in tau.items():
        if parameter in model.pidx:             # a constant NormFactor is not a fit parameter
            prior[model.pidx[parameter]] = 1 / precision**2
    gamma_bins = np.flatnonzero(model.g_param >= 0)
    prior[model.g_param[gamma_bins]] = model.sigma[gamma_bins] ** 2
    return pre, model.theta_fit, prior


def sf_only_point(model, pre, post):
    """Prefit point with the physical SFs (SFb_, SFc_, SFl_) at their fitted values: NFs, response factors and
    MC-stat gammas stay nominal; AntiSFs and tied SFs follow through their formulas."""
    return np.where(sf_parameters(model), post, pre)


def sf_parameters(model):
    return np.array([name.startswith(("SFb_", "SFc_", "SFl_")) for name in model.names])


STATE_LABEL = {"prefit": "Prefit", "postfit": "Postfit", "sf_only": "Fitted SFs only"}
STATE_RATIO = {"prefit": "prefit", "postfit": "postfit", "sf_only": "fitted SFs only"}
STATE_COLOUR = {"prefit": ss.PREFIT_COLOUR, "postfit": ss.INK, "sf_only": ss.SF_ONLY_COLOUR}


def deviance(observed, expected):
    """Poisson deviance terms 2 [nu - n + n log(n / nu)] of native likelihood bins (n = 0: 2 nu)."""
    with np.errstate(divide="ignore", invalid="ignore"):
        log_term = np.where(observed > 0, observed * np.log(observed / expected), 0.0)
    return 2 * (expected - observed + log_term)


def write_quality(path, model, regions, states, weighted, formats=("pdf", "png")):
    """Native-bin fit quality of every selected region and state: Poisson deviance, Pearson chi2 and the largest
    signed deviance residual, per region, per family and in total. Each likelihood bin counts once (a W-pair bin is
    one observation; W1/W2 projections are not used). Descriptive: no p-value is attached (the fitted parameters,
    the MC-stat constraints and, for pseudo-data, weighted observations change the reference distribution)."""
    rows, ranked = [], []
    groups, label = defaultdict(list), {}
    for name, (family, bins) in regions.items():
        for group in (name, f"family:{family}", "total"):
            groups[group].extend(bins)
        label.update({b: f"{name}[{k}]" for k, b in enumerate(bins)})
    every = np.array(groups["total"])
    for stage, total in states.items():
        if np.any(total[every] <= 0):
            raise ValueError(f"{stage}: non-positive native expectation in a selected bin")
        q = np.zeros(len(total))
        q[every] = deviance(model.obs[every], total[every])
        residual = np.sign(model.obs - total) * np.sqrt(np.maximum(q, 0))
        for group, bins in groups.items():
            bins = np.asarray(bins)
            worst = bins[np.argmax(np.abs(residual[bins]))]
            rows.append(dict(state=stage, group=group, bins=len(bins), deviance=q[bins].sum(),
                             pearson_chi2=((model.obs[bins] - total[bins]) ** 2 / total[bins]).sum(),
                             max_abs_residual=abs(residual[worst]), worst_bin=label[worst]))
        ranked += [dict(state=stage, bin=label[b], observed=model.obs[b], expected=total[b], deviance=q[b],
                        signed_residual=residual[b]) for b in every]
    path.mkdir(parents=True, exist_ok=True)
    for stem, table in (("summary", rows), ("bins", ranked)):
        with (path / f"{stem}.csv").open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(table[0]))
            writer.writeheader()
            writer.writerows(sorted(table, key=lambda r: -abs(r["signed_residual"])) if stem == "bins" else table)
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(6.4, 4.4))
    ss.open_axes(ax)
    edges = np.linspace(-5, 5, 41)
    for stage in states:
        values = np.clip([r["signed_residual"] for r in ranked if r["state"] == stage], -4.999, 4.999)
        ax.stairs(np.histogram(values, edges)[0], edges, lw=1.5, label=f"{STATE_LABEL.get(stage, stage)}",
                  color=STATE_COLOUR.get(stage, ss.COMPARISON_COLOUR))
    x = np.linspace(-5, 5, 201)
    ax.plot(x, len(every) * np.diff(edges)[0] * np.exp(-x**2 / 2) / np.sqrt(2 * np.pi), color=ss.GUIDE, lw=1.0,
            ls="--", label="Unit Gaussian")
    ax.set_xlabel("Signed deviance residual (outer bins include overflow)")
    ax.set_ylabel("Native bins")
    ax.legend(frameon=False, fontsize=9)
    ss.save(fig, path / "residuals", formats)
    note = "weighted pseudo-data: the deviance is descriptive" if weighted else "Poisson deviance of the data"
    if VERBOSE:
        print(f"fit quality -> {path} ({note})")
    return rows


def write_composition(path, title, labels, stages, formats, family, stem):
    """Flavour (or W-pair) composition of one exact aggregate at every state: yields, fractions of the summed
    components and the postfit / prefit yield ratio (CSV), and the fraction bars of the prefit and postfit states.
    W1 / W2 projections (stems w1_*, w2_*) are reduced to the flavour of that jet: one entry per jet, so they are
    jet-level marginals, not event counts. Fractions are drawn without uncertainties."""
    from .input_composition import composition_figure, jet_marginal

    def marginal(pieces):
        if family != "wprobe" or not stem.startswith(("w1_", "w2_")):
            return pieces
        return jet_marginal(pieces, 0 if stem.startswith("w1_") else 1)

    pieces = {stage: marginal(d.components) for stage, d in stages.items()}
    keys = st.class_order({k for p in pieces.values() for k in p})
    fractions = {stage: np.array([[p.get(k, np.zeros(len(labels)))[i] for k in keys] for i in range(len(labels))])
                 for stage, p in pieces.items()}
    for stage in fractions:
        sums = fractions[stage].sum(axis=1, keepdims=True)
        fractions[stage] = np.divide(fractions[stage], sums, out=np.full_like(fractions[stage], np.nan),
                                     where=sums > 0)
    path.mkdir(parents=True, exist_ok=True)
    with (path / f"{stem}.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["category", "component", *(f"{s}_yield" for s in pieces), *(f"{s}_fraction" for s in pieces),
                         "postfit_over_prefit"])
        for i, label in enumerate(labels):
            for j, key in enumerate(keys):
                yields = [pieces[s].get(key, np.zeros(len(labels)))[i] for s in pieces]
                pre, post = pieces["prefit"].get(key, np.zeros(len(labels)))[i], pieces["postfit"].get(
                    key, np.zeros(len(labels)))[i]
                writer.writerow([label.replace("\n", " "), key, *map(repr, map(float, yields)),
                                 *(repr(float(fractions[s][i, j])) for s in pieces),
                                 repr(float(post / pre)) if pre else ""])
    styles = {k: st.class_style(k) for k in keys}
    for stage in ("prefit", "postfit"):
        composition_figure(labels, fractions[stage], path / f"{stem}_{stage}",
                           title=f"{title} · {STATE_LABEL[stage]}", keys=keys,
                           colours={k: s["color"] for k, s in styles.items()},
                           names={k: s["label"] for k, s in styles.items()}, rotate=len(labels) > 8,
                           formats=formats)


def plot_fit(args, job, regions, samples, settings):
    """Prefit and postfit distributions of the selected regions from the saved workspace and fit result.

    Prediction states: prefit (nominal parameters, gammas 1; band from the NF priors and the MC-stat constraints),
    postfit (band from the fit covariance, gammas included), sf_only (sf_only_point; band from the SF block of the
    fit covariance) and compare (the postfit of --compare; its own covariance). `--stack` names the stacked state,
    `--overlay` the states drawn as lines in overlay/."""
    formats = settings.plotting.formats
    print("[plotdistributions] Extracting native predictions", flush=True)
    begin = time.monotonic()
    model, covariance = load_fit(args.workspace, args.result, job["Job"])
    if set(model.chan_names) != regions.keys():
        raise ValueError("Workspace and generated config have different regions")
    pre, post, prior = fit_points(args, model)
    points = {"prefit": pre, "postfit": post}
    wanted = {args.stack, *args.overlay}
    if "sf_only" in wanted or "export" in args.figures:
        points["sf_only"] = sf_only_point(model, pre, post)
    compared = comparison_fit(args, model)
    if "compare" in wanted and compared is None:
        raise ValueError("--overlay compare needs --compare SETTINGS")
    args.output.mkdir(parents=True, exist_ok=True)
    # Per state, the bin yields and their gradients in the full parameter basis for every likelihood bin; a
    # region slices them and an aggregate A sums them (bands from A G, i.e. V_aggregate = A V A^T).
    stages = {stage: bin_gradient(model, point) for stage, point in points.items()}
    sf_block = sf_parameters(model)
    extracted = time.monotonic()

    def band(stage, grad):
        if stage == "postfit":
            return covariance_band(grad, covariance)
        if stage == "sf_only":
            return covariance_band(np.where(sf_block, grad, 0.0), covariance)
        band = np.sqrt((grad**2) @ prior)
        if not np.isfinite(band).all():
            raise ValueError("non-finite prefit uncertainty")
        return band

    if "export" in set(args.figures):
        export_native(args, model, points, covariance, prior, regions, samples,
                      {stage: values[3] for stage, values in stages.items()})

    data_label = "Data" if settings.fit_target == "data" else "Pseudo-data"
    ratio_label = f"{data_label} / pred."
    figures = set(args.figures)

    def overlay(dists, rows, note, xlabel, destination, **kw):
        """The --stack state with the --overlay states as lines (rows: likelihood-bin groups of the drawn bins)."""
        lines = []
        for state in args.overlay:
            if state == args.stack:
                continue
            if state == "compare":
                lines.append(comparison_line(args, compared, rows))
            elif state == "prefit":
                lines.append(prefit_line(dists["prefit"]))
            else:
                lines.append(dict(label=STATE_LABEL[state], ratio_label=STATE_RATIO[state],
                                  total=dists[state].total, color=STATE_COLOUR[state], linestyle="--"))
        save_overlay(dists[args.stack], lines, note, xlabel, destination, ratio_label, formats,
                     band_label=f"{STATE_LABEL[args.stack]} unc.", stack_label=STATE_RATIO[args.stack],
                     ratio=args.ratio, **kw)

    def numbers(path, dists, rows, **meta):
        """Every drawn state (and the compared fit's total and band) per bin, with what a redraw needs."""
        out = dict(dists)
        if compared:
            line = comparison_line(args, compared, rows)
            out["compare"] = replace(dists["postfit"], total=line["total"], components={}, band=line["band"])
        d = dists["postfit"]
        write_numbers(path, out, dict(meta, unit=d.unit, data_label=data_label, compare_label=args.compare_label,
                                      groups=d.groups))

    draw_overlays = bool(compared) or args.overlay != ["prefit"] or args.stack != "postfit"
    channels = {ch["name"]: ch for ch in model.d["channels"]}
    cells = defaultdict(list)          # one observable over its pT cells: the b-enhanced and Z+jets grids
    exact = {}                         # region -> (member, bins, {stage: {component: yields}})
    bin_labels = {}                    # region -> category labels of its bins (SV encodings), else None
    for name in args.region:
        region = regions[name]
        lo, hi = model.chan_slices[name]
        bins = np.arange(lo, hi)
        axis_args, xlabel = axis(region)
        configured_edges = np.array(entries(region, "Binning"), float)
        workspace_edges = channels[name]["edges"]
        # TREx can remap the axis to integer bins. The bin order then stays
        # the config order, and the count must still match.
        if (not np.array_equal(configured_edges, workspace_edges)
                and not np.array_equal(np.arange(len(configured_edges)), workspace_edges)):
            raise ValueError(f"{name}: workspace and generated config have incompatible axes: {workspace_edges}")
        model_samples = {key for key, channel in zip(model.s_name, model.s_chan) if channel == name}
        route = samples[name]
        meanings = {key: component(route[key]) for key in model_samples}
        ent = (model.ent_b >= lo) & (model.ent_b < hi)
        local = model.ent_b[ent] - lo
        keys = np.array([meanings[model.s_name[i]] for i in model.ent_s[ent]])
        dists, pieces_by_stage = {}, {}
        for stage, (total, weights, gammas, grad) in stages.items():
            pieces = {key: np.bincount(local[keys == key], weights=weights[ent][keys == key]
                                      * gammas[bins][local[keys == key]], minlength=len(bins))
                      for key in sorted(set(meanings.values()))}
            pieces_by_stage[stage] = pieces
            dists[stage] = Distribution(total[bins], pieces, data=model.obs[bins], band=band(stage, grad[bins]),
                                        band_label=f"{STATE_LABEL[stage]} uncertainty", data_label=data_label,
                                        unit="pairs" if name.startswith("CL_ENHANCED") else "events", **axis_args)
        rendered = [dists["prefit"], dists["postfit"]]
        member = next(iter(route.values())).region
        exact[name] = (member, bins, pieces_by_stage)
        bin_labels[name] = axis_args.get("labels")
        note = args.label or selection_note(member)
        for stage, d, other in zip(("prefit", "postfit"), rendered, reversed(rendered)):
            d.other = other.total
            if "stages" in figures:
                save_comparison(d, f"{note}\n{stage.capitalize()}", xlabel,
                                args.output / stage / member.family / name, ratio_label, formats)
        # a one-bin pair adds nothing to the two stage figures; the 340 W pT-pair cells keep their stage figures only
        if "paired" in figures and len(bins) > 1 and member.family != "wprobe":
            save_pair(*rendered, note, xlabel, args.output / "prefit_postfit" / member.family / name, ratio_label,
                      formats)
        if draw_overlays and {"stages", "paired"} & figures:          # per-region figures; aggregates below
            overlay(dists, [[b] for b in bins], note, xlabel, args.output / "overlay" / member.family / name)
        if member.family != "wprobe" and len(bins) > 1:
            cells[member.family, member.pcbt, member.child, xlabel].append((member, rendered))
        numbers(args.output / "numbers" / member.family / f"{name}.csv", dists, [[b] for b in bins], note=note,
                xlabel=xlabel)
    if "quality" in figures:
        selected = {name: (exact[name][0].family, exact[name][1]) for name in args.region}
        states = {stage: values[0] for stage, values in stages.items()}
        if compared:
            states["compare"] = compared[0]
        write_quality(args.output / "quality", model, selected, states, settings.fit_target != "data", formats)
    if "grids" in figures:
        for (family, pcbt, child, xlabel), members in cells.items():
            if len(members) < 2:
                continue
            members.sort(key=lambda item: item[0].pt)
            first = members[0][0]
            note = " · ".join(part for part in selection_note(first).replace("\n", " · ").split(" · ")
                              if not part.endswith("GeV") or part.startswith("$m"))
            cut = first.name.rfind(f"_{first.pt[0]}_{first.pt[1]}")
            stem = first.name[:cut] + first.name[cut + len(f"_{first.pt[0]}_{first.pt[1]}"):]
            for index, stage in enumerate(("prefit", "postfit")):
                panels = [(f"{member.pt[0]}–{member.pt[1]} GeV", rendered[index]) for member, rendered in members]
                save_grid(panels, f"{note} · {stage.capitalize()}", xlabel,
                          args.output / "grids" / family / stage / stem, ratio_label, formats)
    families = {"aggregates": (aggregate_definitions, "aggregates"),
                "integrated": (lambda found: integrated_aggregate_definitions(found, bin_labels),
                               "aggregates_pt_integrated")}
    for figure, (definitions, folder) in families.items():
        if figure not in figures:
            continue
        for title, stem, family, categories, *grouping in definitions(exact):
            dists = {}
            # an entry is a region (all its bins) or (region, bin index); A sums the selected likelihood bins
            parts = [[aggregate_entry(exact, entry) for entry in entries_] for _, entries_ in categories]
            rows = [np.concatenate([exact[name][1][local] for name, local in part]) for part in parts]
            matrix_by_stage = {}
            for stage, (total, weights, gammas, grad) in stages.items():
                keys = sorted({k for part in parts for name, _ in part for k in exact[name][2][stage]})
                pieces = {k: np.array([sum(exact[name][2][stage].get(k, np.zeros(len(exact[name][1])))[local].sum()
                                           for name, local in part) for part in parts]) for k in keys}
                matrix = np.array([grad[rows_i].sum(axis=0) for rows_i in rows])
                dists[stage] = Distribution(np.array([total[r].sum() for r in rows]), pieces,
                                            data=np.array([model.obs[r].sum() for r in rows]),
                                            band=band(stage, matrix), band_label=f"{STATE_LABEL[stage]} uncertainty",
                                            data_label=data_label, unit=aggregate_unit(figure, family, stem),
                                            labels=[label for label, _ in categories],
                                            groups=grouping[0] if grouping else None)
            dists["prefit"].other, dists["postfit"].other = dists["postfit"].total, dists["prefit"].total
            out = args.output / folder / family
            log = log_scale(dists["prefit"], dists["postfit"])   # minority flavours of small categories stay visible
            for stage in ("prefit", "postfit"):
                save_comparison(dists[stage], f"{title}\n{stage.capitalize()}", "", out / stage / stem, ratio_label,
                                formats, log=log)
            save_pair(dists["prefit"], dists["postfit"], title, "", out / "prefit_postfit" / stem, ratio_label,
                      formats, log=log)
            if draw_overlays:
                overlay(dists, rows, title, "", out / "overlay" / stem, log=log, groups=dists["postfit"].groups)
            if "composition" in figures:
                write_composition(out / "composition", title, [label for label, _ in categories], dists, formats,
                                  family, stem)
            numbers(out / "numbers" / f"{stem}.csv", dists, rows, note=title, xlabel="", log=log)
    print(f"[plotdistributions] Completed: {args.output} (extraction {extracted - begin:.0f} s, figures "
          f"{time.monotonic() - extracted:.0f} s)", flush=True)


def comparison_line(args, compared, rows):
    """The compared fit's postfit totals and band over the likelihood-bin groups `rows` (one entry per drawn bin).
    The band propagates the compared fit's own covariance: parameters it keeps fixed (e.g. SFs fixed to the CDI)
    contribute no uncertainty."""
    total, grad, covariance = compared
    matrix = np.array([grad[r].sum(axis=0) for r in rows])
    return dict(label=args.compare_label, ratio_label=args.compare_label, color=ss.COMPARISON_COLOUR,
                total=np.array([total[r].sum() for r in rows]), band=covariance_band(matrix, covariance))


def plot_numbers(args):
    """Redraw saved numbers/ companions (write_numbers and its .json) of fit figures and of the input-diagnostic
    comparisons: no workspace or ROOT file is read, so the style, the format, the log scale or the drawn states change
    without recomputing. Only the saved values and marginal bands are available: a new aggregation of bins needs
    `--figures export` (native_predictions.npz), a new selection a new extraction."""
    paths = []
    for path in args.companions:
        paths += sorted(path.rglob("*.csv")) if path.is_dir() else [path]
    paths = [path for path in paths if path.with_suffix(".json").is_file() or "numbers" in path.parts]
    if not paths:
        raise ValueError("no numbers companion (CSV with its .json) found")
    for path in paths:
        meta_path = path.with_suffix(".json")
        if not meta_path.is_file():
            raise FileNotFoundError(f"{meta_path}: missing companion metadata (rewrite it with the current version)")
        meta = json.loads(meta_path.read_text())
        stem = args.output / (path.relative_to(args.companions[0]).with_suffix("") if args.companions[0].is_dir()
                              else Path(path.stem))
        log = {"auto": meta.get("log", False), "yes": True, "no": False}[getattr(args, "log", "auto")]
        if meta.get("kind") == "comparison":                  # one saved stage drawn as it was (no states)
            redraw_comparison(path, meta, stem, args.formats, log)
            print(f"redrawn {path} -> {stem}")
            continue
        factor = np.asarray(meta.get("display_factor", 1.0), float)
        dists = {stage: replace(d, total=d.total * factor, data=None if d.data is None else d.data * factor,
                                data_err=None if d.data_err is None else d.data_err * factor,
                                band=None if d.band is None else d.band * factor,
                                components={k: v * factor for k, v in d.components.items()},
                                unit=meta["unit"], data_label=meta.get("data_label", "Data"),
                                groups=meta.get("groups"))
                 for stage, d in read_numbers(path).items()}
        missing = {args.stack, *args.overlay} - dists.keys()
        if missing:
            raise ValueError(f"{path}: no saved state {sorted(missing)}")
        lines = []
        for state in args.overlay:
            if state == args.stack:
                continue
            d = dists[state]
            if state == "prefit":
                lines.append(prefit_line(d))
            elif state == "compare":
                label = meta.get("compare_label", "Compared fit")
                lines.append(dict(label=label, ratio_label=label, color=ss.COMPARISON_COLOUR, total=d.total,
                                  band=d.band))
            else:
                lines.append(dict(label=STATE_LABEL[state], ratio_label=STATE_RATIO[state], total=d.total,
                                  color=STATE_COLOUR[state], linestyle="--"))
        data_label = meta.get("data_label", "Data")
        save_overlay(dists[args.stack], lines, meta.get("note", ""), meta.get("xlabel", ""), stem,
                     f"{data_label} / pred.", band_label=meta.get("band_label", f"{STATE_LABEL[args.stack]} unc."),
                     stack_label=STATE_RATIO[args.stack], ratio=args.ratio, sv_slot=meta.get("sv_slot", False),
                     groups=meta.get("groups"), log=log, formats=args.formats)
        print(f"redrawn {path} -> {stem}")


def redraw_comparison(path, meta, stem, formats, log):
    """save_comparison of one saved comparison companion (input controls and generator templates)."""
    (d,) = read_numbers(path).values()
    keep = {key: meta[key] for key in ("data_label", "nominal_label", "band_label", "unit", "comparison_curve")
            if key in meta}
    d = replace(d, **keep)
    save_comparison(d, meta.get("note", ""), meta.get("xlabel", ""), stem, meta.get("ratio_label", "Ratio"), formats,
                    log=log)


def template_owner(settings, handle, stem):
    """The ordinary source of the within-cell shapes of one fit-input file: itself, or the template owner named by a
    mapped product's template_mapping record (provenance checked)."""
    record = handle.Get("template_mapping")
    if not record:
        return stem
    owner = Path(json.loads(str(record.GetString().Data()))["templates"]).stem
    mapping = next(filter(None, (MappedTemplate.from_stem(stem.removesuffix(f"_{settings.run_period}"), topology)
                                 for topology in ("zll", "ttbar"))), None)
    if mapping is None or settings.stem(mapping.templates) != owner:
        raise ValueError(f"{stem}: template_mapping record names {owner}, not a registered template owner")
    check_mapped_product(settings, mapping, handle, settings.split_dir)
    return owner


def conditional_inputs(settings, model, regions, samples, native):
    """Per family the parent files (shape owners of the MC fit inputs, observed files) and, per mapped fit-input file,
    its own fit-input yield and its template owner's per native cell (the owner keyed)."""
    bins = {r["name"]: np.flatnonzero(native.bin_region == i) for i, r in enumerate(native.regions)}
    files = defaultdict(lambda: {"mc": [], "data": []})
    mapped, owner_inputs, owners = defaultdict(lambda: defaultdict(float)), defaultdict(lambda: defaultdict(float)), {}
    with ExitStack() as stack:
        handles = {}

        def handle(stem):
            if stem not in handles:
                handles[stem] = open_root(stack, Path(settings.split_dir) / f"{stem}.root")
            return handles[stem]

        for sample in model.samples:
            family = sample.region.family
            if sample.is_data:
                if any(template_owner(settings, handle(stem), stem) != stem for stem in sample.files):
                    raise ValueError("conditional projections need ordinary observed parents (no mapped observation)")
                files[family]["data"] += [stem for stem in sample.files if stem not in files[family]["data"]]
                continue
            name = sample.region.name
            for stem in sample.files:
                owner = owners.setdefault(stem, template_owner(settings, handle(stem), stem))
                if owner not in files[family]["mc"]:
                    files[family]["mc"].append(owner)
                if owner == stem:
                    continue
                edges = list(map(float, entries(regions[name], "Binning")))
                for target, source in ((mapped[owner], stem), (owner_inputs[owner], owner)):
                    values = sum(template(handle(source), path, edges)[0] for path in sample.histograms)
                    for b, value in zip(bins[name], values):
                        target[int(b), component(sample)] += value
    if {stem for stem, owner in owners.items() if owner == stem} & set(mapped):
        raise ValueError("a template owner is also an ordinary fit input of the same fit")
    return dict(files), {k: dict(v) for k, v in mapped.items()}, {k: dict(v) for k, v in owner_inputs.items()}


def plot_conditional(args, config_model, regions, samples, settings, job):
    """Conditional prefit/postfit projections (plot_tools.conditional) of the native prediction of the fit."""
    from .conditional import run

    model, covariance = load_fit(args.workspace, args.result, job["Job"])
    pre, post, prior = fit_points(args, model)
    native = native_prediction(args, model, {"prefit": pre, "postfit": post}, covariance, prior, regions, samples)
    compared = compared_fit(args, model)
    if compared is not None:
        other, other_covariance = compared
        compared = native_prediction(args, other, {"prefit": fit_points(args, other)[0], "postfit": other.theta_fit},
                                     other_covariance, np.zeros(len(other.names)), regions, samples)
    inputs = conditional_inputs(settings, config_model, regions, samples, native)
    parents = args.parents or Path(settings.postprocess_root) / "all"
    run(native, compared, settings, parents, inputs, args.output, args.family or ("blep", "wprobe", "zll"),
        args.observable, args.view, args.compare_label, settings.plotting.formats)


def representative_regions(model, family):
    """Representative unsplit SV and conditional regions at one configured pT cell."""
    regions = [region for region in model.regions if region.family == family]
    if not regions:
        raise ValueError(f"The settings have no {family} regions")
    pt_cells = list(dict.fromkeys(region.pt for region in regions))
    cell = pt_cells[min(1, len(pt_cells) - 1)]
    selected = []
    for region in regions:
        if region.pt != cell:
            continue
        if family == "wprobe":
            include = region.child is not None or region.pcbt == ("100", "100")
        elif family == "blep":
            include = region.child is not None or region.pcbt in (("90",), ("100",))
        else:
            include = region.pcbt in (("90",), ("100",), ("65",))
        if include:
            selected.append(region.name)
    return selected


def settings_blocks(settings, model):
    """The Job (name, HistoPath), Region and Sample blocks of the settings' fit as genconfig writes them, built in
    memory (rendered and parsed like the generated config): no generated config and no ROOT input are needed."""
    job = {"Job": getattr(settings, "fit_tag", "inputs"), "HistoPath": settings.split_dir}
    return parse_config(render([job, *region_blocks(settings, model), *sample_blocks(model)]))


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    subs = parser.add_subparsers(dest="mode", required=True)
    fit = subs.add_parser("fit", help="Prefit, postfit and fitted-SFs-only predictions from the saved workspace and "
                          "fit result")
    settings_module.add_arguments(fit)
    fit.add_argument("--output", required=True, type=Path)
    fit.add_argument("--label", help="Display label for a single region")
    selection = fit.add_mutually_exclusive_group(required=True)
    selection.add_argument("--region", action="append", help="Exact fitted region, repeatable")
    selection.add_argument("--family", choices=("blep", "wprobe", "zll"),
                           help="Representative fitted regions of one family (every region of it with "
                                "--figures integrated)")
    fit.add_argument("--config", type=Path, help="explicit generated config for the same settings")
    fit.add_argument("--figures", default="stages,paired,grids,aggregates",
                     type=lambda value: [item.strip() for item in value.split(",") if item.strip()],
                     help="figure families (comma-separated): stages (prefit/, postfit/), paired (multi-bin "
                          "prefit_postfit/), grids (pT grids), aggregates (exact PCBT and conditional-child sums), "
                          "integrated (the same and the W1/W2 PCBT, W SV-state and SV-mass categories summed over "
                          "all pT cells, aggregates_pt_integrated/), export (native_predictions.npz: every entry's prefit/postfit "
                          "yield and gradient with the fit covariance, for plot_tools.fit_projection; needs all regions); "
                          "quality (native-bin Poisson deviance and signed residuals of every state, quality/), "
                          "composition (component yields and fractions of every aggregate, <aggregates>/composition/); "
                          "numbers/ is always written")
    numbers = subs.add_parser("numbers", help="Redraw saved numbers/ companions of fit and input-diagnostic figures "
                              "(no workspace, no ROOT)")
    numbers.add_argument("companions", nargs="+", type=Path, help="numbers/*.csv files or directories of them")
    numbers.add_argument("--output", required=True, type=Path)
    numbers.add_argument("--formats", type=lambda value: tuple(v.strip() for v in value.split(",")),
                         default=("pdf", "png"))
    numbers.add_argument("--log", choices=("auto", "yes", "no"), default="auto",
                         help="logarithmic y axis: as saved (auto), always, never")
    for command in (fit, numbers):
        command.add_argument("--stack", choices=("prefit", "postfit", "sf_only"), default="postfit",
                             help="prediction state drawn as the stacked components in overlay/ (default postfit)")
        command.add_argument("--overlay", type=lambda value: [item.strip() for item in value.split(",") if item.strip()],
                             help="prediction states drawn as lines: prefit, postfit, sf_only (fitted SFs only, every "
                                  "other parameter nominal), compare (the --compare fit); default prefit[,compare]")
        command.add_argument("--ratio", choices=("data", "stack"), default="data",
                             help="ratio panel: data / every state, or every line / the stacked state")
    conditional = subs.add_parser(
        "conditional", help="Prefit and postfit of continuous observables inside the fitted cells: each fitted entry "
        "spread with the within-cell shape of its merged source parents (K = H/D per cell), bands from the fit "
        "covariance with fixed within-cell shapes (fine-shape MC statistics not included)")
    settings_module.add_arguments(conditional)
    conditional.add_argument("--config", type=Path, help="explicit generated config for the same settings")
    conditional.add_argument("--output", required=True, type=Path)
    conditional.add_argument("--family", action="append", choices=("blep", "wprobe", "zll"),
                             help="restrict to these families (repeatable); default all")
    conditional.add_argument("--observable", action="append",
                             help="restrict to these observables (repeatable): blep pt, sv_mass, mlb; wprobe pt, "
                                  "pt_w1, pt_w2, sv_state, sv_mean, sv_single; zll pt, sv_mass, cvslight, db")
    conditional.add_argument("--view", action="append",
                             help="restrict to these views (repeatable): all, pcbt100 ... pcbt65 (the PCBT interval of "
                                  "the probe, of a W jet, or of the W jet with the only SV), untagged_jet (W pairs "
                                  "with a 100-90 jet)")
    conditional.add_argument("--parents", type=Path, help="merged Postprocess parents (default <postprocess root>/all)")
    conditional.add_argument("--workspace", type=Path)
    conditional.add_argument("--result", type=Path)
    for command in (fit, conditional):
        command.add_argument("--compare", metavar="SETTINGS",
                             help="also draw the postfit prediction of a second fit of the same observations (e.g. "
                                  "with the SFs fixed to the CDI) beside prefit and postfit, in compare/ (same "
                                  "--postprocess-root)")
        command.add_argument("--compare-label", default="CDI-fixed postfit", help="legend label of the --compare fit")
    fit.add_argument("--workspace", type=Path)
    fit.add_argument("--result", type=Path)
    args = parser.parse_args(argv)
    global VERBOSE
    VERBOSE = bool(getattr(args, "verbose", False))
    if args.mode == "numbers":
        args.overlay = args.overlay or ["prefit"]
        return plot_numbers(args)
    if not set(args.figures if args.mode == "fit" else ()) <= {"stages", "paired", "grids", "aggregates", "integrated",
                                                                "export", "quality", "composition"}:
        parser.error(f"--figures: unknown family in {args.figures}")
    if args.mode == "fit":
        args.overlay = args.overlay or ["prefit"] + (["compare"] if args.compare else [])
        if not set(args.overlay) <= {"prefit", "postfit", "sf_only", "compare"}:
            parser.error(f"--overlay: unknown state in {args.overlay}")
    settings = settings_module.from_arguments(args)
    model = build_model(settings)
    # the workspace's generated config must match the settings
    origin = args.config = args.config or fit_paths.resolve_generated_config(settings)
    if not args.config.is_file():
        parser.error(f"{args.config} does not exist: run genconfig with the same settings (and --output-root) first")
    blocks = parse_config(args.config.read_text())
    regions = {b["Region"]: b for b in blocks if b["_kind"] == "Region"}
    if args.mode == "conditional":
        selected = [region.name for region in model.regions]       # the native prediction needs every region
    elif args.region:
        selected = args.region
    elif "export" in args.figures:                                # the native prediction needs every region
        selected = [region.name for region in model.regions]
    elif "integrated" in args.figures:                            # sums over every pT cell and PCBT pair of the family
        selected = [region.name for region in model.regions if region.family == args.family]
    else:
        selected = representative_regions(model, args.family)
    if set(selected) - regions.keys():
        parser.error(f"Unknown fitted region(s): {sorted(set(selected) - regions.keys())}")
    if getattr(args, "label", None) and len(selected) != 1:
        parser.error("--label requires a single fitted region")
    samples, job = fitted_routes(origin, blocks, model, selected, settings)
    args.workspace = args.workspace or fit_paths.resolve_workspace_file(settings, must_exist=True)
    args.result = args.result or fit_paths.resolve_fit_result_file(settings, must_exist=True).with_suffix(".root")
    if args.mode == "conditional":
        plot_conditional(args, model, regions, samples, settings, job)
        return
    args.region = selected
    plot_fit(args, job, regions, samples, settings)


def fitted_routes(origin, blocks, model, selected, layout):
    """{region: {sample: Sample}} of the selected regions and the Job block, after checking that the config blocks
    (generated, or settings_blocks) route exactly the model's samples and inputs."""
    samples = {name: {} for name in selected}
    actual = {b["Sample"]: b for b in blocks if b["_kind"] == "Sample" and b["Type"] != "DATA"}
    for sample in model.mc():
        name = sample.region.name
        if name not in samples:
            continue
        block = actual.get(sample.name)
        if (block is None or entries(block, "HistoFiles") != list(sample.files)
                or entries(block, "HistoNames") != list(sample.histograms)
                or entries(block, "Regions") != [name]):
            raise ValueError(f"{origin}: template route for {sample.name} differs from the requested settings")
        samples[name][sample.name] = sample
    for name, members in samples.items():
        if not members or members.keys() != {n for n, b in actual.items() if name in entries(b, "Regions")}:
            raise ValueError(f"{origin}: fitted sample inventory for {name} differs from the requested settings")
    job, = (b for b in blocks if b["_kind"] == "Job")
    if Path(job["HistoPath"]).resolve() != Path(layout.split_dir).resolve() or (
            hasattr(layout, "fit_tag") and job["Job"] != layout.fit_tag):
        raise ValueError(f"{origin}: job or input directory differs from the requested settings")
    return samples, job


if __name__ == "__main__":
    main()
