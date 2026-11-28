"""Plot selected fitted regions or compare their source templates."""
from __future__ import annotations

import argparse
from collections import defaultdict
from contextlib import ExitStack
from pathlib import Path
import re
import subprocess
import sys
import tempfile

import numpy as np

from config_tools import fit_paths, settings as settings_module
from config_tools.efficiency import check_mapped_product
from config_tools.model import build_model
from sample_naming import is_mapped_primary_stem
from template_mapping import MappedTemplate
from config_tools.trex_config import parse_config
from .distribution_render import Distribution, save_comparison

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
        return {"labels": ["No SV", "Both W jets", "One W jet"]}, "W-pair SV state"
    if edges[0] == -1000 and edges[1] == 0 and not name.startswith("CL_ENHANCED"):
        labels = ["No SV"] + [f"{lo / 1000:g}–{hi / 1000:g}" for lo, hi in zip(edges[1:-1], edges[2:])]
        return {"labels": labels}, "SV mass [GeV]"
    return {"edges": edges}, region.get("VariableTitle", "")


def region_label(region):
    label = region.get("Label", region["Region"])
    for old, new in (("RAW_LOW_C_HIGH", "$D_b$ < 3.5, CvsLight ≥ 0.90"),
                     ("RAW_LOW_C_LOW", "$D_b$ < 3.5, CvsLight < 0.90"),
                     ("RAW_HIGH", "$D_b$ ≥ 3.5"), (" HIER3", ""),
                     (" INCL", " inclusive"), ("C_low_t0p90", "CvsLight < 0.90"),
                     ("C_high_t0p90", "CvsLight ≥ 0.90"), ("D_b child L", "$D_b$ < 3.5"),
                     ("D_b child M", "3.5 ≤ $D_b$ < 6"), ("D_b child H", "$D_b$ ≥ 6"),
                     ("GN2lt6", "$D_b$ < 6"),
                     ("GN2ge6", "$D_b$ ≥ 6"), ("mLB_", "$m_{\\ell b}$ ")):
        label = label.replace(old, new)
    label = label.replace("Z->ll.", "Z+jets").replace("_inf", "+ GeV")
    if not region["Region"].startswith("CL_ENHANCED"):
        intervals = PCBTS
        label = re.sub(r"PCBT(100|90|85|77|70|65)\b", lambda m: f"PCBT {intervals[m[1]]}", label)
    return label


def component(sample):
    """Group by the physical flavour class carried by the model's probes."""
    return "light" if sample.flavours == "l" else sample.flavours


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


def template_predictions(nominal_name, handles, region, samples):
    edges = list(map(float, entries(region, "Binning")))
    predictions = {}
    for sample in samples.values():
        if nominal_name not in sample.files:
            continue
        key = component(sample)
        if key not in predictions:
            predictions[key] = np.zeros((len(handles), 2, len(edges) - 1))
        for accumulated, handle in zip(predictions[key], handles):
            for path in sample.histograms:
                accumulated += template(handle, path, edges)
    if not predictions:
        raise ValueError(f"{nominal_name} supplies no samples in {region['Region']}")
    return predictions


def render_templates(args, predictions, axis_args, xlabel, label, folder):
    for key, ((nom, nv), (alt, av)) in predictions.items():
        for shape in (False, True):
            if shape and (nom.sum() <= 0 or alt.sum() <= 0):
                print(f"{folder.name} {key}: shape omitted because the integral is non-positive")
                continue
            x, xv = fraction(nom, nv) if shape else (nom, nv)
            y, yv = fraction(alt, av) if shape else (alt, av)
            mode = "shape" if shape else "yield"
            d = Distribution(x, {}, data=y, band=np.sqrt(xv), data_err=np.sqrt(yv),
                             data_label=args.alternative_label, band_label="Nominal MC stat.", comparison_curve=True,
                             unit="fraction" if shape else "pairs" if len(key) == 2 else "events", **axis_args)
            title = f"{label} · {key}\n{args.nominal_label} → {args.alternative_label}"
            save_comparison(d, title, xlabel, folder / f"{key}_{mode}", "Alt. / nominal")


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


def plot_templates(args, job, regions, samples, settings):
    if not args.nominal.is_absolute():
        raise ValueError("Provide the exact absolute nominal template file")
    if args.nominal.parent.resolve() != Path(job["HistoPath"]).resolve():
        raise ValueError(f"Nominal file must belong to the generated config's HistoPath: {job['HistoPath']}")
    members = {name: next(iter(items.values())).region for name, items in samples.items()}
    topologies = {"zll" if region.family == "zll" else "ttbar" for region in members.values()}
    if len(topologies) != 1:
        raise ValueError("Compare ttbar and Zll templates in separate calls")
    topology, = topologies
    nominal_name = args.nominal.stem
    folder = args.output / "comparisons"
    partitions = defaultdict(list)
    with ExitStack() as ownership:
        handles = [open_root(ownership, path) for path in (args.nominal, args.alternative)]
        for path, handle in zip((args.nominal, args.alternative), handles):
            owner_stem = path.stem.removesuffix(f"_{settings.run_period}")
            mapping = MappedTemplate.from_stem(owner_stem, topology)
            if mapping:
                check_mapped_product(settings, mapping, handle, path.parent)
            elif is_mapped_primary_stem(owner_stem, "zll") or is_mapped_primary_stem(owner_stem, "ttbar"):
                raise ValueError(f"Unknown mapped template for the {topology} {settings.run_period} comparison: {path}")
        for name, member in members.items():
            region = regions[name]
            predictions = template_predictions(nominal_name, handles, region, samples[name])
            axis_args, xlabel = axis(region)
            render_templates(args, predictions, axis_args, xlabel, args.label or region_label(region), folder / name)
            if args.family and member.child and member.child != "INCL":
                partitions[(member.family, member.pt, member.pcbt)].append((member, predictions))
    for (family, pt, pcbt), children in partitions.items():
        if len(children) < 2:
            continue
        labels = [child_label(member.child) for member, _ in children]
        predictions = {key: np.stack([p[key].sum(axis=2) for _, p in children], axis=2)
                       for key in children[0][1]}
        pt_text = (" / ".join(f"{lo}–{hi}" for lo, hi in pt) if family == "wprobe"
                   else f"{pt[0]}–{pt[1]}")
        intervals = " × ".join(PCBTS[code] for code in pcbt)
        group = folder / f"{family}_PCBT{'_'.join(pcbt)}_children"
        title = f"{family} · PCBT {intervals} · {pt_text} GeV"
        render_templates(args, predictions, {"labels": labels}, "", title, group)


def covariance_band(grad, covariance):
    var = np.einsum("ij,jk,ik->i", grad, covariance, grad)
    if not np.isfinite(var).all() or np.any(var < -1e-8):
        raise ValueError(f"Invalid propagated variance: {var}")
    return np.sqrt(np.maximum(var, 0))


def plot_fit(args, job, regions, samples, settings):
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
    fit = model.fit
    marker = Path(settings.output_root) / "configs" / "ACCEPTED_RESULT"
    native_covariance = False
    if marker.is_file():
        fields = marker.read_text().split()
        native_covariance = (len(fields) == 2 and fields[1] == "native_refit"
                             and (marker.parent.parent / fields[0]).resolve() == args.result.resolve())
    # RooFit sets covQual to -1 when accept.py installs the validated profile covariance.
    if (fit["status"] not in (0, 1) or not 0 <= fit["edm"] <= 1e-4
            or (fit["covqual"] < 2 and not native_covariance)):
        raise ValueError(f"Fit result has unreliable covariance or minimisation: status {fit['status']}, "
                         f"covQual {fit['covqual']}, EDM {fit['edm']}")
    covariance = np.asarray(fit["cov"])
    if covariance.shape != (len(post), len(post)) or not np.isfinite(covariance).all():
        raise ValueError("Invalid saved fit covariance")
    if not np.allclose(covariance, covariance.T, rtol=1e-9, atol=1e-12):
        raise ValueError("Saved fit covariance is not symmetric")
    try:
        np.linalg.cholesky(covariance)
    except np.linalg.LinAlgError as error:
        raise ValueError("Saved fit covariance is not positive definite") from error
    # Prediction bands need every floating parameter, MC-stat gammas included: the saved full covariance of the
    # result, never the reduced profile covariance of the SF/NF outputs ([plotting] covariance does not apply).
    args.output.mkdir(parents=True, exist_ok=True)
    (args.output / "COVARIANCE_SOURCE.txt").write_text(
        ("native refit, installed profile covariance" if native_covariance else "TREx HESSE")
        + f", full parameter basis incl. MC-stat gammas ({args.result.name}); postfit bands only\n")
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
                                         data_label="Data" if settings.fit_target == "data" else "Pseudo-data",
                                         unit="pairs" if name.startswith("CL_ENHANCED") else "events", **axis_args))
        for stage, d, other in zip(("prefit", "postfit"), rendered, reversed(rendered)):
            d.other = other.total
            family = "zll" if name.startswith("Zll") else "wprobe" if name.startswith("CL_ENHANCED") else "blep"
            title = f"{args.label or region_label(region)}\n{stage.capitalize()}"
            save_comparison(d, title, xlabel, args.output / stage / family / name,
                            f"{d.data_label} / pred.")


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


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    subs = parser.add_subparsers(dest="mode", required=True)
    fit = subs.add_parser("fit", help="Use a saved workspace and fit result")
    sources = subs.add_parser("templates", help="Compare the same fitted histogram routes in two ROOT files")
    for command in (fit, sources):
        settings_module.add_arguments(command)
        command.add_argument("--config", type=Path, help="explicit generated config for the same settings")
        command.add_argument("--output", required=True, type=Path)
        command.add_argument("--label", help="Display label for a single region")
        selection = command.add_mutually_exclusive_group(required=True)
        selection.add_argument("--region", action="append", help="Exact fitted region, repeatable")
        selection.add_argument("--family", choices=("blep", "wprobe", "zll"),
                               help="Representative fitted regions in one family")
    composition = subs.add_parser("composition", help="Input-level flavour composition of every fitted region "
                                  "(nominal MC templates, no fit)")
    settings_module.add_arguments(composition)
    composition.add_argument("--config", type=Path, help="explicit generated config for the same settings")
    composition.add_argument("--output", required=True, type=Path)
    composition.add_argument("--family", action="append", choices=("blep", "wprobe", "zll"),
                             help="restrict to these families (repeatable); default all")
    fit.add_argument("--workspace", type=Path)
    fit.add_argument("--result", type=Path)
    sources.add_argument("--nominal", type=Path, required=True)
    sources.add_argument("--alternative", type=Path, required=True)
    sources.add_argument("--nominal-label", required=True)
    sources.add_argument("--alternative-label", required=True)
    args = parser.parse_args(argv)
    settings = settings_module.from_arguments(args)
    args.config = args.config or fit_paths.resolve_generated_config(settings)
    blocks = parse_config(args.config.read_text())
    regions = {b["Region"]: b for b in blocks if b["_kind"] == "Region"}
    model = build_model(settings)
    if args.mode == "composition":
        selected = [region.name for region in model.regions if not args.family or region.family in args.family]
    else:
        selected = args.region if args.region else representative_regions(model, args.family)
    if set(selected) - regions.keys():
        parser.error(f"Unknown fitted region(s): {sorted(set(selected) - regions.keys())}")
    if getattr(args, "label", None) and len(selected) != 1:
        parser.error("--label requires a single fitted region")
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
            raise ValueError(f"{args.config}: template route for {sample.name} differs from the requested settings")
        samples[name][sample.name] = sample
    for name, members in samples.items():
        if not members or members.keys() != {n for n, b in actual.items() if name in entries(b, "Regions")}:
            raise ValueError(f"{args.config}: fitted sample inventory for {name} differs from the requested settings")
    job, = (b for b in blocks if b["_kind"] == "Job")
    if job["Job"] != settings.fit_tag or Path(job["HistoPath"]).resolve() != Path(settings.split_dir).resolve():
        raise ValueError(f"{args.config}: job or input directory differs from the requested settings")
    if args.mode == "composition":
        from .input_composition import run as composition_run

        composition_run(args, regions, samples, model.regions, job, settings.plotting.formats)
    elif args.mode == "fit":
        args.workspace = args.workspace or fit_paths.resolve_workspace_file(settings, must_exist=True)
        args.result = args.result or fit_paths.resolve_fit_result_file(settings, must_exist=True).with_suffix(".root")
        args.region = selected
        plot_fit(args, job, regions, samples, settings)
    else:
        plot_templates(args, job, regions, samples, settings)


if __name__ == "__main__":
    main()
