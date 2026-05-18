import ROOT
import os
import argparse

from plot_utils import (
    draw_ratio_compare,
    get_histogram,
    open_root_file,
    project_x_in_abs_eta_bin,
    project_x_in_y_bin,
    rebin_hist,
)

ROOT.gROOT.SetBatch(True)
ROOT.gStyle.SetOptStat(0)

# ==========================
# USER CONFIG
# ==========================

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


# ==========================
# HELPERS
# ==========================

def project_pt_in_abs_eta_bin(th2, eta_min, eta_max):
    return project_x_in_abs_eta_bin(th2, eta_min, eta_max)

# ==========================
# MAIN PLOT FUNCTION
# ==========================

def plot_leading_jet_pt(
    nominal_path,
    alt_path,
    out_name,
    pt_bins,
    flavour,
    channel,
    yvar,
    y_range
):

    nominal_file = open_root_file(nominal_path, "nominal")
    alt_file = open_root_file(alt_path, "alternative")

    # Build region name: Zll_basic_final[_channel][_flavour]
    channel_suffix = CHANNELS[channel]
    flavour_suffix = FLAVOURS[flavour]
    region_name = f"Zll_basic_final{channel_suffix}{flavour_suffix}"
    if yvar == "none":
        hist_path = f"NOSYS/{region_name}/jet1_pt_{region_name}"
        h_nom = get_histogram(nominal_file, hist_path)
        h_alt = get_histogram(alt_file, hist_path)
    else:
        hist_path = build_hist_path(region_name, yvar)
        h2_nom = get_histogram(nominal_file, hist_path)
        h2_alt = get_histogram(alt_file, hist_path)

    if yvar == "none":
        pass  # already 1D
    elif yvar == "jet1_eta":
        h_nom = project_pt_in_abs_eta_bin(h2_nom, y_range[0], y_range[1])
        h_alt = project_pt_in_abs_eta_bin(h2_alt, y_range[0], y_range[1])
    else:
        h_nom = project_x_in_y_bin(h2_nom, y_range[0], y_range[1])
        h_alt = project_x_in_y_bin(h2_alt, y_range[0], y_range[1])
        
    h_nom = rebin_hist(h_nom, pt_bins)
    h_alt = rebin_hist(h_alt, pt_bins)

    y_min, y_max = y_range

    # Build title components
    if flavour == "inclusive":
        flav_label = "Inclusive flavour jets"
    else:
        flav_label = f"{flavour} jets"
    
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
    }
    y_title = y_axis_titles.get(yvar, yvar)
    title = f"{chan_label}, {flav_label}, {y_min} < {y_title} < {y_max}"
    h_nom.SetTitle(title)

    draw_ratio_compare(h_nom, h_alt, out_name, title, "Leading jet p_{T} [GeV]")

    nominal_file.Close()
    alt_file.Close()


# ==========================
# DRIVER
# ==========================

if __name__ == "__main__":

    parser = argparse.ArgumentParser()
    parser.add_argument("--nominal", required=True)
    parser.add_argument("--alt", required=True)
    parser.add_argument("--outdir", required=True)
    parser.add_argument("--yvar", default="jet1_eta", choices=["jet1_eta", "pTZ", "mll", "deltaR_ll", "nJets", "none"])    
    parser.add_argument("--channel", default="inclusive", choices=["inclusive", "ee", "mumu"])

    args = parser.parse_args()

    os.makedirs(args.outdir, exist_ok=True)

    for flav in FLAVOURS.keys():

        if args.yvar == "none":
            out_name = os.path.join(
                args.outdir,
                f"leading_jet_pt_{args.channel}_{flav}.png"
            )

            plot_leading_jet_pt(
                args.nominal,
                args.alt,
                out_name,
                PT_BINS,
                flav,
                args.channel,
                "none",
                (0, 0)
            )

        else:
            y_bins = YVAR_BINS[args.yvar]

            for y_min, y_max in y_bins:

                y_label = f"{str(y_min).replace('.', 'p')}to{str(y_max).replace('.', 'p')}"

                out_name = os.path.join(
                    args.outdir,
                    f"leading_jet_pt_vs_{args.yvar}_{args.channel}_{flav}_{y_label}.png"
                )

                plot_leading_jet_pt(
                    args.nominal,
                    args.alt,
                    out_name,
                    PT_BINS,
                    flav,
                    args.channel,
                    args.yvar,
                    (y_min, y_max)
                )