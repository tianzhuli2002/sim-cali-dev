import ROOT
import os
import sys
import argparse

# User config: set your calibration bin edges here
CALIB_PT_BINS = [20, 50, 100, 150, 300]

# Histogram path template (update if your files use a different convention)
HIST_PATH = "NOSYS/Zll_basic_final/jet1_pt_Zll_basic_final"

FLAVOURS = {
    "inclusive": "",
    "b": "_b",
    "c": "_c",
    "light": "_l",
}

def get_hist(file_path, hist_path):
    f = ROOT.TFile.Open(file_path)
    if not f or f.IsZombie():
        raise RuntimeError(f"Could not open file: {file_path}")
    h = f.Get(hist_path)
    if not h:
        raise RuntimeError(f"Could not find histogram {hist_path} in {file_path}")
    h = h.Clone()  # Detach from file
    h.SetDirectory(0)
    f.Close()
    return h


def rebin_hist(hist, bin_edges):
    import array
    bins = array.array('d', bin_edges)
    return hist.Rebin(len(bins)-1, hist.GetName()+"_rebin", bins)


def plot_leading_jet_pt(nominal_file, alt_file, out_name, base_hist_path=HIST_PATH, pt_bins=CALIB_PT_BINS, flavour=""):
    # Compose the correct histogram path for this flavour
    # e.g. NOSYS/Zll_basic_final_b/jet1_pt_Zll_basic_final_b
    if flavour == "" or flavour == "inclusive":
        hist_path = "NOSYS/Zll_basic_final/jet1_pt_Zll_basic_final"
    else:
        hist_path = f"NOSYS/Zll_basic_final{FLAVOURS[flavour]}/jet1_pt_Zll_basic_final{FLAVOURS[flavour]}"
    h_nom = get_hist(nominal_file, hist_path)
    h_alt = get_hist(alt_file, hist_path)
    h_nom_reb = rebin_hist(h_nom, pt_bins)
    h_alt_reb = rebin_hist(h_alt, pt_bins)

    # Compute normalization factors (Alternative/Nominal)
    nom_int = h_nom_reb.Integral(0, -1)
    alt_int = h_alt_reb.Integral(0, -1)
    norm_factor = alt_int / nom_int if nom_int > 0 else float('nan')

    # Per-bin norm factors (Alt/Nom)
    per_bin = []
    for i in range(1, h_nom_reb.GetNbinsX()+1):
        nom_bin = h_nom_reb.GetBinContent(i)
        alt_bin = h_alt_reb.GetBinContent(i)
        norm_bin = alt_bin / nom_bin if nom_bin > 0 else float('nan')
        per_bin.append(norm_bin)

    # Print per-bin yields for debugging/comparison
    bin_edges = [h_nom_reb.GetBinLowEdge(i) for i in range(1, h_nom_reb.GetNbinsX()+2)]
    print(f"  Bin edges: {bin_edges}")
    print(f"  Nominal yields: {[h_nom_reb.GetBinContent(i) for i in range(1, h_nom_reb.GetNbinsX()+1)]}")
    print(f"  Alternative yields: {[h_alt_reb.GetBinContent(i) for i in range(1, h_alt_reb.GetNbinsX()+1)]}")

    # Compute normalization factors (Alternative/Nominal)
    nom_int = h_nom_reb.Integral(0, -1)
    alt_int = h_alt_reb.Integral(0, -1)
    norm_factor = alt_int / nom_int if nom_int > 0 else float('nan')

    # Per-bin norm factors (Alt/Nom)
    per_bin = []
    for i in range(1, h_nom_reb.GetNbinsX()+1):
        nom_bin = h_nom_reb.GetBinContent(i)
        alt_bin = h_alt_reb.GetBinContent(i)
        norm_bin = alt_bin / nom_bin if nom_bin > 0 else float('nan')
        per_bin.append(norm_bin)

    c = ROOT.TCanvas("c", "Leading jet pT comparison", 900, 900)
    c.Divide(1,2)
    pad1 = c.cd(1)
    pad1.SetPad(0,0.3,1,1)
    pad1.SetBottomMargin(0.12)  # More space for x-axis of top plot
    pad1.SetLeftMargin(0.13)
    pad1.SetRightMargin(0.05)
    pad1.SetGrid()
    ROOT.gStyle.SetTitleFontSize(0.05)
    ROOT.gStyle.SetLabelSize(0.045, "XY")
    ROOT.gStyle.SetLegendFont(42)
    h_nom_reb.SetLineColor(ROOT.kBlue)
    h_nom_reb.SetLineWidth(3)
    h_nom_reb.SetTitle(f"Leading jet p_{{T}} ({flavour})\n Global flavour Norm factor (Alt/Nom): {norm_factor:.3f}")
    h_nom_reb.GetXaxis().SetTitle("")
    h_nom_reb.GetYaxis().SetTitle("Yield")
    h_nom_reb.SetStats(0)
    # Set y-axis max to 1.2x the largest bin content in either histogram
    max_yield = max(
        max([h_nom_reb.GetBinContent(i) for i in range(1, h_nom_reb.GetNbinsX()+1)]),
        max([h_alt_reb.GetBinContent(i) for i in range(1, h_alt_reb.GetNbinsX()+1)])
    )
    h_nom_reb.SetMaximum(1.2 * max_yield)
    h_nom_reb.Draw("hist")

    h_alt_reb.SetLineColor(ROOT.kRed)
    h_alt_reb.SetLineWidth(3)
    h_alt_reb.Draw("hist same")

    leg = ROOT.TLegend(0.60, 0.75, 0.88, 0.88)
    leg.SetTextSize(0.045)
    leg.AddEntry(h_nom_reb, os.path.basename(nominal_file), "l")
    leg.AddEntry(h_alt_reb, os.path.basename(alt_file), "l")
    leg.Draw()

    # Annotate normalization factor
    # latex = ROOT.TLatex()
    # latex.SetNDC()
    # latex.SetTextSize(0.045)
    # latex.DrawLatex(0.13, 0.88, f"Norm factor (Alt/Nom): {norm_factor:.3f}")

    # Ratio plot (Nom/Alt)
    c.cd(2)
    pad2 = c.cd(2)
    pad2.SetPad(0,0,1,0.3)
    pad2.SetTopMargin(0.08)
    pad2.SetBottomMargin(0.45)  # More space for x-axis label
    pad2.SetLeftMargin(0.13)    # More space for y-axis label
    pad2.SetRightMargin(0.05)
    pad2.SetGridy()

    ratio = h_alt_reb.Clone("ratio")
    ratio.SetDirectory(0)
    ratio.Divide(h_nom_reb)
    ratio.SetLineColor(ROOT.kBlack)
    ratio.SetLineWidth(2)
    ratio.SetMarkerStyle(20)
    ratio.SetTitle("")
    ratio.GetYaxis().SetTitle("Norm Factor Alt/Nom")
    ratio.GetYaxis().SetNdivisions(505)
    ratio.GetYaxis().SetTitleSize(0.08)
    ratio.GetYaxis().SetTitleOffset(0.4)
    ratio.GetYaxis().SetLabelSize(0.08)
    ratio.GetYaxis().SetRangeUser(0.75,1.25)
    ratio.GetXaxis().SetTitle("p_{T} [GeV]")
    ratio.GetXaxis().SetTitleSize(0.08)
    ratio.GetXaxis().SetLabelSize(0.08)
    ratio.Draw("ep")

    # Unity line
    unity = ROOT.TLine(ratio.GetXaxis().GetXmin(), 1.0, ratio.GetXaxis().GetXmax(), 1.0)
    unity.SetLineColor(ROOT.kGray+2)
    unity.SetLineStyle(2)
    unity.Draw("same")

    c.SaveAs(out_name)
    print(f"Plot saved to {out_name}")
    # Also return bin edges for CSV
    bin_edges = [h_nom_reb.GetBinLowEdge(i) for i in range(1, h_nom_reb.GetNbinsX()+2)]
    return norm_factor, per_bin, bin_edges


def main():
    parser = argparse.ArgumentParser(description="Compare leading jet pT between two Zll samples.")
    parser.add_argument("--nominal", required=True, help="Nominal ROOT file")
    parser.add_argument("--alt", required=True, help="Alternative ROOT file")
    parser.add_argument("--outdir", default="pt_plots", help="Output directory")
    parser.add_argument("--hist", default=HIST_PATH, help="Base histogram path in ROOT file")
    parser.add_argument("--bins", nargs='+', type=float, default=CALIB_PT_BINS, help="pT bin edges (GeV)")
    args = parser.parse_args()

    os.makedirs(args.outdir, exist_ok=True)

    import csv
    norm_factors = {}
    per_bin_factors = {}
    bin_edges_dict = {}
    for flav in FLAVOURS.keys():
        out_name = os.path.join(args.outdir, f"leading_jet_pt_{flav}.png")
        print(f"\nProcessing flavour: {flav}")
        norm, per_bin, bin_edges = plot_leading_jet_pt(
            args.nominal,
            args.alt,
            out_name,
            args.hist,
            args.bins,
            flav
        )
        norm_factors[flav] = norm
        per_bin_factors[flav] = per_bin
        bin_edges_dict[flav] = bin_edges
    # Save normalization factors to CSV
    csv_path = os.path.join(args.outdir, "normalization_factors.csv")
    with open(csv_path, "w", newline="") as csvfile:
        writer = csv.writer(csvfile)
        # Write header
        writer.writerow(["flavour", "total_norm_factor_alt_over_nom", "bin_edges", "per_bin_norm_factors"])
        for flav in FLAVOURS.keys():
            writer.writerow([
                flav,
                norm_factors[flav],
                bin_edges_dict[flav],
                per_bin_factors[flav]
            ])
    print(f"Normalization factors (total and per-bin) saved to {csv_path}")
if __name__ == "__main__":
    main()
