import ROOT
import os
import argparse

ROOT.gROOT.SetBatch(True)
ROOT.gStyle.SetOptStat(0)

PT_BINS = [20, 50, 100, 150, 300]

YVAR_BINS = {
    "jet1_eta": [(0.0, 0.8), (0.8, 1.6), (1.6, 2.5)],
    "pTZ": [(0, 50), (50, 100), (100, 150), (150, 300)],
    "mll": [(80, 90), (90, 100), (100, 105)],
    "deltaR_ll": [(0.0, 1.0), (1.0, 2.0), (2.0, 3.0), (3.0, 5.0)],
    "nJets": [(1, 2), (2, 3), (3, 4), (4, 10)],

    # Added topology / reconstruction discriminants
    "m_lb": [(0, 50), (50, 100), (100, 150), (150, 250)],
    "mlb": [(0, 50), (50, 100), (100, 150), (150, 250)],

    # HyPER scores: adjust ranges if your score is not in [0,1]
    "hyper_score": [(0.0, 0.25), (0.25, 0.5), (0.5, 0.75), (0.75, 1.0)],
    "hyper_blep_score": [(0.0, 0.25), (0.25, 0.5), (0.5, 0.75), (0.75, 1.0)],
    "hyper_whad_score": [(0.0, 0.25), (0.25, 0.5), (0.5, 0.75), (0.75, 1.0)],
    "hyper_tophad_score": [(0.0, 0.25), (0.25, 0.5), (0.5, 0.75), (0.75, 1.0)],
    "hyper_combined_score": [(0.0, 0.05), (0.05, 0.15), (0.15, 0.35), (0.35, 1.0)],
}

# CLI names -> actual histogram variable names in ROOT file.
# Edit these if your FastFrames variables have different names.
YVAR_ALIASES = {
    "mlb": "m_lb",
    "m_lb": "m_lb",

    "hyper_score": "hyper_score",
    "hyper_blep_score": "hyper_blep_score",
    "hyper_whad_score": "hyper_whad_score",
    "hyper_tophad_score": "hyper_tophad_score",
    "hyper_combined_score": "hyper_combined_score",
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


def yvar_to_hist_var(yvar):
    return YVAR_ALIASES.get(yvar, yvar)


def build_hist_path(region_name, yvar):
    hist_var = yvar_to_hist_var(yvar)
    return f"NOSYS/{region_name}/jet1_pt_vs_{hist_var}_{region_name}"


def get_hist(file, path):
    h = file.Get(path)
    if not h:
        raise RuntimeError(f"Histogram not found: {path}")
    h.SetDirectory(0)
    return h


def project_pt_in_bin(th2, y_min, y_max):
    yaxis = th2.GetYaxis()
    bin_min = yaxis.FindBin(y_min)
    bin_max = yaxis.FindBin(y_max - 1e-6)
    proj = th2.ProjectionX(f"pt_{y_min}_{y_max}", bin_min, bin_max)
    proj.SetDirectory(0)
    return proj


def rebin_hist(hist, bins):
    nbins = len(bins) - 1
    arr = ROOT.std.vector("double")(bins)
    for x in bins:
        arr.push_back(float(x))
    rebinned = hist.Rebin(nbins, hist.GetName() + "_rebin", arr.data())
    rebinned.SetDirectory(0)
    return rebinned


def project_pt_in_abs_eta_bin(th2, eta_min, eta_max):
    yaxis = th2.GetYaxis()
    xaxis = th2.GetXaxis()

    if xaxis.GetXbins().GetSize() > 0:
        edges = [xaxis.GetXbins().GetArray()[i] for i in range(xaxis.GetNbins() + 1)]
        arr = ROOT.std.vector("double")()
        for x in edges:
            arr.push_back(float(x))
        proj = ROOT.TH1D(f"pt_absEta_{eta_min}_{eta_max}", "", len(edges) - 1, arr.data())
    else:
        proj = ROOT.TH1D(
            f"pt_absEta_{eta_min}_{eta_max}",
            "",
            xaxis.GetNbins(),
            xaxis.GetXmin(),
            xaxis.GetXmax(),
        )

    for ybin in range(1, yaxis.GetNbins() + 1):
        eta_center = yaxis.GetBinCenter(ybin)
        if eta_min <= abs(eta_center) < eta_max:
            temp = th2.ProjectionX(f"_px_{ybin}", ybin, ybin)
            proj.Add(temp)

    proj.SetDirectory(0)
    return proj


def plot_leading_jet_pt(nominal_path, alt_path, out_name, pt_bins, flavour, channel, yvar, y_range):
    nominal_file = ROOT.TFile.Open(nominal_path)
    alt_file = ROOT.TFile.Open(alt_path)

    if not nominal_file or nominal_file.IsZombie():
        raise RuntimeError(f"Could not open nominal file: {nominal_path}")
    if not alt_file or alt_file.IsZombie():
        raise RuntimeError(f"Could not open alternative file: {alt_path}")

    channel_suffix = CHANNELS[channel]
    flavour_suffix = FLAVOURS[flavour]
    region_name = f"Electron_basic_final_HyPER_B{channel_suffix}{flavour_suffix}"

    if yvar == "none":
        hist_path = f"NOSYS/{region_name}/jet1_pt_{region_name}"
        h_nom = get_hist(nominal_file, hist_path)
        h_alt = get_hist(alt_file, hist_path)
    else:
        hist_path = build_hist_path(region_name, yvar)
        h2_nom = get_hist(nominal_file, hist_path)
        h2_alt = get_hist(alt_file, hist_path)

        if yvar == "jet1_eta":
            h_nom = project_pt_in_abs_eta_bin(h2_nom, y_range[0], y_range[1])
            h_alt = project_pt_in_abs_eta_bin(h2_alt, y_range[0], y_range[1])
        else:
            h_nom = project_pt_in_bin(h2_nom, y_range[0], y_range[1])
            h_alt = project_pt_in_bin(h2_alt, y_range[0], y_range[1])

    h_nom = rebin_hist(h_nom, pt_bins)
    h_alt = rebin_hist(h_alt, pt_bins)

    canvas = ROOT.TCanvas("c", "", 800, 750)
    pad1 = ROOT.TPad("pad1", "", 0, 0.32, 1, 1.0)
    pad2 = ROOT.TPad("pad2", "", 0, 0.0, 1, 0.32)

    pad1.SetLeftMargin(0.14)
    pad2.SetLeftMargin(0.14)
    pad1.SetBottomMargin(0.02)
    pad2.SetTopMargin(0.02)
    pad2.SetBottomMargin(0.38)
    pad1.Draw()
    pad2.Draw()

    pad1.cd()

    h_nom.SetLineColor(ROOT.kBlack)
    h_nom.SetLineWidth(2)
    h_alt.SetLineColor(ROOT.kRed + 1)
    h_alt.SetLineWidth(2)

    y_min, y_max = y_range

    flav_label = "Inclusive flavour jets" if flavour == "inclusive" else f"{flavour} jets"
    chan_label = {"ee": "ee channel", "mumu": "#mu#mu channel"}.get(channel, "All channels")

    y_axis_titles = {
        "jet1_eta": "|#eta| (jet_{1})",
        "pTZ": "p_{T}^{Z} [GeV]",
        "mll": "m_{ll} [GeV]",
        "deltaR_ll": "#DeltaR(l,l)",
        "nJets": "nJets",
        "m_lb": "m_{lb} [GeV]",
        "mlb": "m_{lb} [GeV]",
        "hyper_score": "HyPER score",
        "hyper_blep_score": "HyPER b_{lep} score",
        "hyper_whad_score": "HyPER W_{had} score",
        "hyper_tophad_score": "HyPER t_{had} score",
        "hyper_combined_score": "HyPER combined score",
    }

    if yvar == "none":
        title = f"{chan_label}, {flav_label}"
    else:
        y_title = y_axis_titles.get(yvar, yvar)
        title = f"{chan_label}, {flav_label}, {y_min} < {y_title} < {y_max}"

    h_nom.SetTitle(title)
    h_nom.GetYaxis().SetTitle("Entries")
    h_nom.GetYaxis().SetTitleSize(0.055)
    h_nom.GetYaxis().SetTitleOffset(1.2)
    h_nom.GetYaxis().SetLabelSize(0.045)
    h_nom.GetXaxis().SetLabelSize(0)

    ymax = 1.25 * max(h_nom.GetMaximum(), h_alt.GetMaximum())
    h_nom.SetMaximum(ymax if ymax > 0 else 1.0)

    h_nom.Draw("HIST")
    h_alt.Draw("HIST SAME")

    legend = ROOT.TLegend(0.65, 0.78, 0.88, 0.88)
    legend.SetBorderSize(0)
    legend.SetFillStyle(0)
    legend.AddEntry(h_nom, "Nominal", "l")
    legend.AddEntry(h_alt, "Alternative", "l")
    legend.Draw()

    pad2.cd()

    ratio = h_alt.Clone("ratio")
    ratio.Divide(h_nom)

    ratio.SetMarkerStyle(20)
    ratio.SetMarkerSize(1.0)
    ratio.SetLineWidth(1)
    ratio.GetYaxis().SetTitle("Alt / Nom")
    ratio.GetYaxis().SetTitleSize(0.12)
    ratio.GetYaxis().SetTitleOffset(0.5)
    ratio.GetYaxis().SetLabelSize(0.10)
    ratio.GetYaxis().SetNdivisions(505)
    ratio.GetXaxis().SetTitle("Leading jet p_{T} [GeV]")
    ratio.GetXaxis().SetTitleSize(0.12)
    ratio.GetXaxis().SetLabelSize(0.10)
    ratio.SetMaximum(1.4)
    ratio.SetMinimum(0.6)
    ratio.Draw("E1")

    line = ROOT.TLine(pt_bins[0], 1.0, pt_bins[-1], 1.0)
    line.SetLineStyle(2)
    line.Draw()

    canvas.SaveAs(out_name)

    nominal_file.Close()
    alt_file.Close()


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--nominal", required=True)
    parser.add_argument("--alt", required=True)
    parser.add_argument("--outdir", required=True)
    parser.add_argument(
        "--yvar",
        default="jet1_eta",
        choices=list(YVAR_BINS.keys()) + ["none"],
    )
    parser.add_argument("--channel", default="inclusive", choices=list(CHANNELS.keys()))
    args = parser.parse_args()

    os.makedirs(args.outdir, exist_ok=True)

    for flav in FLAVOURS.keys():
        if args.yvar == "none":
            out_name = os.path.join(args.outdir, f"leading_jet_pt_{args.channel}_{flav}.png")
            plot_leading_jet_pt(
                args.nominal,
                args.alt,
                out_name,
                PT_BINS,
                flav,
                args.channel,
                "none",
                (0, 0),
            )
            continue

        for y_min, y_max in YVAR_BINS[args.yvar]:
            y_label = f"{str(y_min).replace('.', 'p')}to{str(y_max).replace('.', 'p')}"
            out_name = os.path.join(
                args.outdir,
                f"leading_jet_pt_vs_{args.yvar}_{args.channel}_{flav}_{y_label}.png",
            )
            plot_leading_jet_pt(
                args.nominal,
                args.alt,
                out_name,
                PT_BINS,
                flav,
                args.channel,
                args.yvar,
                (y_min, y_max),
            )