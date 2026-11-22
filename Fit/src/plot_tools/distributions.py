"""Plot selected fitted regions or compare their source templates."""
from __future__ import annotations

import argparse
from contextlib import ExitStack
from pathlib import Path
import re
import subprocess
import sys
import tempfile

import numpy as np

from config_tools.fit_yield_contract import _parse_config_blocks
from .distribution_render import Distribution, save_comparison


def entries(block, name):
    return [value.strip() for value in block[name].split(",")]


def axis(region):
    """Decode only the known SV encodings. Keep other axes in generated units."""
    edges = np.array(entries(region, "Binning"), float)
    name = region["Region"]
    if name.startswith("CL_ENHANCED") and list(edges) == [-1000, 0, 10000, 26000]:
        return {"labels": ["No SV", "Both W jets", "One W jet"]}, "W-pair SV state"
    if edges[0] == -1000 and edges[1] == 0 and not name.startswith("CL_ENHANCED"):
        labels = ["No SV"] + [f"{lo / 1000:g}–{hi / 1000:g}" for lo, hi in zip(edges[1:-1], edges[2:])]
        return {"labels": labels}, "SV mass [GeV]"
    if len(edges) == 2:
        return {"labels": ["Inclusive"]}, ""
    return {"edges": edges}, region.get("VariableTitle", "")


def region_label(region):
    label = region.get("Label", region["Region"])
    for old, new in (("RAW_LOW_C_HIGH", "Dᵦ < 3.5, CvsLight ≥ 0.90"),
                     ("RAW_LOW_C_LOW", "Dᵦ < 3.5, CvsLight < 0.90"),
                     ("RAW_HIGH", "Dᵦ ≥ 3.5"), (" HIER3", ""),
                     (" INCL", " inclusive"), ("GN2lt6", "Dᵦ < 6"),
                     ("GN2ge6", "Dᵦ ≥ 6"), ("mLB_", "mℓb ")):
        label = label.replace(old, new)
    label = label.replace("Z->ll.", "Z+jets").replace("_inf", "+ GeV")
    if not region["Region"].startswith("CL_ENHANCED"):
        intervals = {"100": "100–90", "90": "90–85", "85": "85–77", "77": "77–70", "70": "70–65", "65": "65–0"}
        label = re.sub(r"PCBT(100|90|85|77|70|65)\b", lambda m: f"PCBT {intervals[m[1]]}", label)
    return label


def component(sample):
    """Read truth labels from the histogram routes of the generated sample."""
    labels = set()
    for hist in entries(sample, "HistoNames"):
        name = hist.rsplit("/", 1)[-1]
        pair = re.search(r"_([bcl]{2})$", name)
        flavour = re.search(r"_([bcl])(?:_WMax[^/]+)?(?:_Db[LMH])?$", name)
        if pair:
            labels.add(pair[1])
        elif flavour:
            labels.add({"b": "b", "c": "c", "l": "light"}[flavour[1]])
    if len(labels) != 1:
        raise ValueError(f"Missing or ambiguous truth label in {sample['Sample']}: {sample['HistoNames']}")
    return labels.pop()


def open_root(stack, path):
    import ROOT

    handle = ROOT.TFile.Open(str(path), "READ")
    if not handle or handle.IsZombie():
        raise OSError(f"Cannot read {path}")
    stack.callback(handle.Close)
    return handle


def template(handle, path, edges):
    hist = handle.Get(path)
    source = f"{handle.GetName()}:{path}"
    if not hist or not hist.InheritsFrom("TH1") or hist.GetDimension() != 1:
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


def plot_templates(args, job, region, samples):
    nominal_name = args.nominal.stem
    if not args.nominal.is_absolute():
        raise ValueError("Provide the exact absolute nominal template file")
    if args.nominal.parent.resolve() != Path(job["HistoPath"]).resolve():
        raise ValueError(f"Nominal file must belong to the generated config's HistoPath: {job['HistoPath']}")
    axis_args, xlabel = axis(region)
    edges = list(map(float, entries(region, "Binning")))
    predictions = {}
    with ExitStack() as ownership:
        handles = [open_root(ownership, path) for path in (args.nominal, args.alternative)]
        for sample in samples.values():
            if nominal_name not in entries(sample, "HistoFiles"):
                continue
            key = component(sample)
            paths = entries(sample, "HistoNames")
            if key not in predictions:
                predictions[key] = [np.zeros((2, len(edges) - 1)) for _ in handles]
            for accumulated, handle in zip(predictions[key], handles):
                for path in paths:
                    accumulated += template(handle, path, edges)
    if not predictions:
        raise ValueError(f"{nominal_name} supplies no samples in {region['Region']}")
    for key, ((nom, nv), (alt, av)) in predictions.items():
        for shape in (False, True):
            if shape and (nom.sum() <= 0 or alt.sum() <= 0):
                print(f"{region['Region']} {key}: shape omitted because the integral is non-positive")
                continue
            x, xv = fraction(nom, nv) if shape else (nom, nv)
            y, yv = fraction(alt, av) if shape else (alt, av)
            mode = "shape" if shape else "yield"
            d = Distribution(x, {}, data=y, band=np.sqrt(xv), data_err=np.sqrt(yv),
                             data_label=args.alternative_label, band_label="Nominal MC stat.",
                             unit="fraction" if shape else "pairs" if len(key) == 2 else "events", **axis_args)
            title = f"{args.label} · {key}\n{args.nominal_label} → {args.alternative_label}"
            folder = args.output / "comparisons" / region["Region"]
            save_comparison(d, title, xlabel, folder / f"{key}_{mode}", "Alt. / nominal")


def covariance_band(grad, covariance):
    var = np.einsum("ij,jk,ik->i", grad, covariance, grad)
    if not np.isfinite(var).all() or np.any(var < -1e-8):
        raise ValueError(f"Invalid propagated variance: {var}")
    return np.sqrt(np.maximum(var, 0))


def plot_fit(args, job, regions, samples):
    from native_fit.clone_fit import check_against_roofit, fit_parameters
    from native_fit.likeclone import Clone

    tag = job["Job"]
    if (args.result.stem != tag or not args.workspace.name.startswith(tag + "_")
            or args.result.resolve().parents[1] != args.workspace.resolve().parents[1]):
        raise ValueError(f"Select the workspace and result of generated job {tag}")
    # Reuse the existing workspace reader with the actual saved RooFit result.
    # No external dump or arbitrary pickle path is accepted.
    with tempfile.TemporaryDirectory() as folder:
        path = Path(folder) / "workspace.pkl"
        subprocess.run([sys.executable, "-m", "native_fit.extract_ws",
                        str(args.workspace), str(args.result), str(path)], check=True)
        _, tau = fit_parameters(args.config)
        model = Clone(str(path), tau=tau)
    if set(model.chan_names) != regions.keys():
        raise ValueError("Workspace and generated config have different regions")
    check_against_roofit(model)
    pre = np.array([1. if name.startswith("gamma_stat") else model.d["params"][name]["val"]
                    for name in model.names])
    post = model.theta_fit
    covariance = np.asarray(model.fit["cov"])
    if covariance.shape != (len(post), len(post)) or not np.isfinite(covariance).all():
        raise ValueError("Invalid saved fit covariance")
    points = []
    for stage, point in (("prefit", pre), ("postfit", post)):
        unscaled, weights = model.nu_tilde(point)
        points.append((stage, unscaled, weights, model.gammas(point), model.jac_ng(point)))
    channels = {ch["name"]: ch for ch in model.d["channels"]}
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
        rendered = []
        for stage, unscaled, weights, gammas, jacobian in points:
            total = (unscaled * gammas)[bins]
            pieces = {key: np.bincount(local[keys == key], weights=weights[ent][keys == key]
                                      * gammas[bins][local[keys == key]], minlength=len(bins))
                      for key in sorted(set(meanings.values()))}
            grad = np.zeros((len(bins), len(post)))
            grad[:, model.ng] = jacobian[bins] * gammas[bins, None]
            active = model.g_param[bins] >= 0
            grad[np.flatnonzero(active), model.g_param[bins][active]] = unscaled[bins][active]
            if stage == "prefit":
                prior = np.zeros(len(post))
                for parameter, precision in tau.items():
                    prior[model.pidx[parameter]] = 1 / precision**2
                prior[model.g_param[bins][active]] = model.sigma[bins][active] ** 2
                band = np.sqrt((grad**2) @ prior)
            else:
                band = covariance_band(grad, covariance)
            rendered.append(Distribution(total, pieces, data=model.obs[bins], band=band,
                                         band_label=f"{stage.capitalize()} unc.",
                                         data_label="Pseudo-data" if args.pseudo_data else "Data",
                                         unit="pairs" if name.startswith("CL_ENHANCED") else "events", **axis_args))
        for stage, d, other in zip(("prefit", "postfit"), rendered, reversed(rendered)):
            d.other = other.total
            family = "zll" if name.startswith("Zll") else "wprobe" if name.startswith("CL_ENHANCED") else "blep"
            title = f"{args.label or region_label(region)}\n{stage.capitalize()}"
            save_comparison(d, title, xlabel, args.output / stage / family / name,
                            f"{d.data_label} / pred.")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    subs = parser.add_subparsers(dest="mode", required=True)
    fit = subs.add_parser("fit", help="Use a saved workspace and fit result")
    sources = subs.add_parser("templates", help="Compare the same fitted histogram routes in two ROOT files")
    for command in (fit, sources):
        command.add_argument("--config", required=True, type=Path)
        command.add_argument("--output", required=True, type=Path)
        command.add_argument("--label", help="Display label for a single region")
    fit.add_argument("--region", action="append", required=True)
    fit.add_argument("--workspace", type=Path, required=True)
    fit.add_argument("--result", type=Path, required=True)
    fit.add_argument("--pseudo-data", action="store_true")
    sources.add_argument("--region", required=True)
    sources.add_argument("--nominal", type=Path, required=True)
    sources.add_argument("--alternative", type=Path, required=True)
    sources.add_argument("--nominal-label", required=True)
    sources.add_argument("--alternative-label", required=True)
    args = parser.parse_args(argv)
    blocks = _parse_config_blocks(args.config.read_text())
    regions = {b["Region"]: b for b in blocks if b["_kind"] == "Region"}
    selected = args.region if args.mode == "fit" else [args.region]
    if set(selected) - regions.keys():
        parser.error(f"Unknown fitted region(s): {sorted(set(selected) - regions.keys())}")
    if args.mode == "fit" and args.label and len(selected) != 1:
        parser.error("--label requires a single fitted region")
    samples = {name: {} for name in selected}
    for block in blocks:
        if block["_kind"] == "Sample" and block["Type"] != "DATA":
            for name in set(entries(block, "Regions")) & samples.keys():
                samples[name][block["Sample"]] = block
    job, = (b for b in blocks if b["_kind"] == "Job")
    if args.mode == "fit":
        plot_fit(args, job, regions, samples)
    else:
        args.label = args.label or region_label(regions[args.region])
        plot_templates(args, job, regions[args.region], samples[args.region])


if __name__ == "__main__":
    main()
