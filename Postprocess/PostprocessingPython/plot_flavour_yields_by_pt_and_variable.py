from __future__ import annotations

import argparse
from pathlib import Path
import sys

try:
    from .plotting_utils import (
        draw_ratio_compare,
        get_histogram,
        open_root_file,
        project_x_in_y_bin,
        rebin_hist,
    )
except ImportError:
    from plotting_utils import (  # type: ignore
        draw_ratio_compare,
        get_histogram,
        open_root_file,
        project_x_in_y_bin,
        rebin_hist,
    )


PT_BINS = [20, 50, 100, 150, 300]

YVAR_BINS = {
    "jet1_eta": [(0.0, 0.8), (0.8, 1.6), (1.6, 2.5)],
    "pTZ": [(0, 50), (50, 100), (100, 150), (150, 300)],
    "mll": [(80, 90), (90, 100), (100, 105)],
    "deltaR_ll": [(0.0, 1.0), (1.0, 2.0), (2.0, 3.0), (3.0, 5.0)],
    "nJets": [(1, 2), (2, 3), (3, 4), (4, 10)],
}

FLAVOURS = {
    "inclusive": "",
    "b": "_b",
    "c": "_c",
    "light": "_l",
}

CHANNELS = {
    "inclusive": "",
    "ee": "_ee",
    "mumu": "_mumu",
}


def build_hist_path(region_name, yvar):
    return f"NOSYS/{region_name}/jet1_pt_vs_{yvar}_{region_name}"


def project_pt_from_sv_pt_abs_eta(th3, eta_min, eta_max):
    """Project the maintained (SV mass, pT, |eta|) template onto pT."""
    if not th3.InheritsFrom("TH3"):
        raise RuntimeError(f"Expected TH3 pT x eta source, got {th3.ClassName()}")
    eta_axis = th3.GetZaxis()
    title = eta_axis.GetTitle() or ""
    if eta_axis.GetXmin() < -1e-9 or ("|" not in title and "abs" not in title.lower()):
        raise RuntimeError(
            f"Expected an explicit absolute-eta Z axis, got title={title!r}, "
            f"range=[{eta_axis.GetXmin()}, {eta_axis.GetXmax()}]"
        )
    first = eta_axis.FindFixBin(eta_min + 1e-7)
    last = eta_axis.FindFixBin(eta_max - 1e-7)
    if abs(eta_axis.GetBinLowEdge(first) - eta_min) > 1e-6 or abs(eta_axis.GetBinUpEdge(last) - eta_max) > 1e-6:
        raise RuntimeError(
            f"Requested |eta| interval [{eta_min}, {eta_max}) is not aligned to source axis edges"
        )
    projection = th3.ProjectionY(
        f"{th3.GetName()}_pt_eta_{first}_{last}",
        1,
        th3.GetNbinsX(),
        first,
        last,
        "e",
    )
    projection.SetDirectory(0)
    return projection


def plot_flavour_yields_by_pt(
    nominal_path,
    alt_path,
    out_name,
    pt_bins,
    flavour,
    channel,
    yvar,
    y_range,
):
    nominal_file = open_root_file(nominal_path, "nominal")
    alt_file = open_root_file(alt_path, "alternative")

    try:
        channel_suffix = CHANNELS[channel]
        flavour_suffix = FLAVOURS[flavour]
        region_name = f"Zll_basic_final{channel_suffix}{flavour_suffix}"
        if yvar == "none":
            hist_path = f"NOSYS/{region_name}/jet1_pt_{region_name}"
            h_nom = get_histogram(nominal_file, hist_path)
            h_alt = get_histogram(alt_file, hist_path)
        elif yvar == "jet1_eta":
            hist_path = (
                f"NOSYS/{region_name}/jet1_SV_mass_vs_jet1_pt_vs_jet1_abs_eta_{region_name}"
            )
            h3_nom = get_histogram(nominal_file, hist_path)
            h3_alt = get_histogram(alt_file, hist_path)
            h_nom = project_pt_from_sv_pt_abs_eta(h3_nom, y_range[0], y_range[1])
            h_alt = project_pt_from_sv_pt_abs_eta(h3_alt, y_range[0], y_range[1])
        else:
            hist_path = build_hist_path(region_name, yvar)
            h2_nom = get_histogram(nominal_file, hist_path)
            h2_alt = get_histogram(alt_file, hist_path)
            h_nom = project_x_in_y_bin(h2_nom, y_range[0], y_range[1])
            h_alt = project_x_in_y_bin(h2_alt, y_range[0], y_range[1])

        h_nom = rebin_hist(h_nom, pt_bins)
        h_alt = rebin_hist(h_alt, pt_bins)

        y_min, y_max = y_range
        flav_label = "Inclusive flavour jets" if flavour == "inclusive" else f"{flavour} jets"
        if channel == "ee":
            chan_label = "ee channel"
        elif channel == "mumu":
            chan_label = "#mu#mu channel"
        else:
            chan_label = "All channels"

        y_axis_titles = {
            "jet1_eta": "|#eta| (jet_{1})",
            "pTZ": "p_{T}^{Z} [GeV]",
            "mll": "m_{ll} [GeV]",
            "deltaR_ll": "#DeltaR(l,l)",
            "nJets": "nJets",
            "none": "",
        }
        y_title = y_axis_titles.get(yvar, yvar)
        title = f"{chan_label}, {flav_label}"
        if yvar != "none":
            title += f", {y_min} < {y_title} < {y_max}"
        h_nom.SetTitle(title)

        draw_ratio_compare(h_nom, h_alt, out_name, title, "Leading jet p_{T} [GeV]")
    finally:
        nominal_file.Close()
        alt_file.Close()


def build_parser():
    parser = argparse.ArgumentParser(
        description="Plot Zll flavour yields in leading-jet pT, optionally sliced by another variable."
    )
    parser.add_argument("--nominal", required=True)
    parser.add_argument("--alt", required=True)
    parser.add_argument("--outdir", required=True)
    parser.add_argument(
        "--yvar",
        default="jet1_eta",
        choices=["jet1_eta", "pTZ", "mll", "deltaR_ll", "nJets", "none"],
    )
    parser.add_argument("--channel", default="inclusive", choices=["inclusive", "ee", "mumu"])
    return parser


def main(argv=None):
    argv = sys.argv[1:] if argv is None else list(argv)
    args = build_parser().parse_args(argv)
    output_dir = Path(args.outdir)
    output_dir.mkdir(parents=True, exist_ok=True)

    for flavour in FLAVOURS:
        if args.yvar == "none":
            out_name = output_dir / f"leading_jet_pt_{args.channel}_{flavour}.png"
            plot_flavour_yields_by_pt(
                args.nominal, args.alt, out_name, PT_BINS, flavour, args.channel, "none", (0, 0)
            )
            continue

        for y_min, y_max in YVAR_BINS[args.yvar]:
            y_label = f"{str(y_min).replace('.', 'p')}to{str(y_max).replace('.', 'p')}"
            out_name = output_dir / f"leading_jet_pt_vs_{args.yvar}_{args.channel}_{flavour}_{y_label}.png"
            plot_flavour_yields_by_pt(
                args.nominal,
                args.alt,
                out_name,
                PT_BINS,
                flavour,
                args.channel,
                args.yvar,
                (y_min, y_max),
            )


if __name__ == "__main__":
    main()
