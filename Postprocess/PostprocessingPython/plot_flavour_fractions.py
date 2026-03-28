#!/usr/bin/env python3
"""
Create publication-quality flavour fraction plots from a ROOT histogram.

Reads a 1D histogram with labelled bins (flavours) and produces:
  - Bar chart with uncertainties
  - Pie chart
  - Combined view

Designed for presentation-ready output.
"""

import ROOT
import argparse
import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path


# ----------------------------------------------------------------------
# Styling
# ----------------------------------------------------------------------

try:
    import seaborn as sns
    plt.style.use("seaborn-v0_8-whitegrid")
    sns.set_palette("colorblind")
except Exception:
    plt.style.use("default")

plt.rcParams.update({
    "figure.facecolor": "white",
    "axes.labelsize": 12,
    "axes.titlesize": 14,
    "axes.titleweight": "bold",
    "xtick.labelsize": 11,
    "ytick.labelsize": 11,
})


FLAVOUR_COLOURS = {
    "light": "#1f77b4",
    "uds": "#1f77b4",
    "charm": "#ff7f0e",
    "c": "#ff7f0e",
    "bottom": "#d62728",
    "b": "#d62728",
}


# ----------------------------------------------------------------------
# ROOT Extraction
# ----------------------------------------------------------------------

def extract_histogram(root_path: str, hist_name: str):
    """Extract labels, values, errors and title from ROOT histogram."""

    root_file = ROOT.TFile.Open(root_path)
    if not root_file or root_file.IsZombie():
        raise RuntimeError(f"Cannot open ROOT file: {root_path}")

    hist = root_file.Get(hist_name)
    if not hist:
        raise RuntimeError(f"Histogram '{hist_name}' not found")

    labels, values, errors = [], [], []

    for i in range(1, hist.GetNbinsX() + 1):
        labels.append(hist.GetXaxis().GetBinLabel(i))
        values.append(hist.GetBinContent(i))
        errors.append(hist.GetBinError(i))

    title = hist.GetTitle()
    root_file.Close()
    #total_events = hist.GetEntries()
    
    return labels, np.array(values), np.array(errors), title


# ----------------------------------------------------------------------
# Utilities
# ----------------------------------------------------------------------

def flavour_colour(label: str):
    key = label.split("_")[-1].lower()
    return FLAVOUR_COLOURS.get(key, "#1f77b4")


def clean_label(label: str):
    return label.replace("_", " ").replace("jet1 ", "").title()


# ----------------------------------------------------------------------
# Plotting
# ----------------------------------------------------------------------

def plot_bar(labels, values, errors, title, output):
    fig, ax = plt.subplots(figsize=(8, 5))

    colours = [flavour_colour(l) for l in labels]
    x = np.arange(len(labels))

    bars = ax.bar(
        x,
        values,
        yerr=errors,
        capsize=4,
        color=colours,
        edgecolor="black",
        linewidth=1.2
    )

    ax.set_xticks(x)
    ax.set_xticklabels([clean_label(l) for l in labels])
    ax.set_ylabel("Fraction [%]")
    ax.set_title(title)
    ax.set_ylim(0, max(values) * 1.2)

    for bar, val, err in zip(bars, values, errors):
        ax.text(
            bar.get_x() + bar.get_width() / 2,
            bar.get_height(),
            f"{val:.1f} ± {err:.1f}%",
            ha="center",
            va="bottom",
            fontsize=10
        )

    fig.tight_layout()
    fig.savefig(output, dpi=300)
    plt.close(fig)


def plot_pie(labels, values, title, output):
    fig, ax = plt.subplots(figsize=(7, 6))

    colours = [flavour_colour(l) for l in labels]
    clean = [clean_label(l) for l in labels]

    wedges, _, autotexts = ax.pie(
        values,
        labels=clean,
        autopct="%.1f%%",
        startangle=90,
        colors=colours,
        wedgeprops={"edgecolor": "black", "linewidth": 1.5}
    )

    for t in autotexts:
        t.set_color("white")
        t.set_fontsize(11)
        t.set_weight("bold")

    ax.set_title(title)
    fig.tight_layout()
    fig.savefig(output, dpi=300)
    plt.close(fig)


def plot_combined(labels, values, errors, title, output):
    fig = plt.figure(figsize=(14, 5))

    colours = [flavour_colour(l) for l in labels]
    clean = [clean_label(l) for l in labels]
    x = np.arange(len(labels))

    # Bar
    ax1 = fig.add_subplot(121)
    bars = ax1.bar(x, values, yerr=errors, capsize=4,
                   color=colours, edgecolor="black", linewidth=1.2)

    ax1.set_xticks(x)
    ax1.set_xticklabels(clean)
    ax1.set_ylabel("Fraction [%]")
    ax1.set_title("Bar View")
    ax1.set_ylim(0, max(values) * 1.2)

    # Pie
    ax2 = fig.add_subplot(122)
    ax2.pie(values, labels=clean, autopct="%.1f%%",
            startangle=90, colors=colours,
            wedgeprops={"edgecolor": "black", "linewidth": 1.5})
    ax2.set_title("Composition")

    fig.suptitle(title)
    fig.tight_layout()
    fig.savefig(output, dpi=300)
    plt.close(fig)


# ----------------------------------------------------------------------
# Main
# ----------------------------------------------------------------------

def list_histograms(root_path: str):
    """List all histograms in a ROOT file."""
    root_file = ROOT.TFile.Open(root_path)
    if not root_file or root_file.IsZombie():
        raise RuntimeError(f"Cannot open ROOT file: {root_path}")
    
    print(f"\nAvailable histograms in {Path(root_path).name}:")
    histograms = []
    for key in root_file.GetListOfKeys():
        name = key.GetName()
        obj = root_file.Get(name)
        if isinstance(obj, ROOT.TH1):
            histograms.append(name)
            nbins = obj.GetNbinsX() if hasattr(obj, 'GetNbinsX') else 0
            print(f"  {name} ({nbins} bins)")
    
    root_file.Close()
    return histograms


def extract_leading_jet(labels, values, errors):
    """Extract only leading jet (jet1) from multi-jet histogram."""
    jet1_labels, jet1_values, jet1_errors = [], [], []
    
    for label, value, error in zip(labels, values, errors):
        if "jet1" in label.lower() or label.startswith("jet1"):
            # Clean up the label
            clean = label.replace("jet1_", "").replace("_HyPER", "").replace("_KLF", "")
            jet1_labels.append(clean)
            jet1_values.append(value)
            jet1_errors.append(error)
    
    return jet1_labels, np.array(jet1_values), np.array(jet1_errors)


def main():
    parser = argparse.ArgumentParser(
        description="Plot flavour fractions from a ROOT histogram"
    )

    parser.add_argument("input_file")
    parser.add_argument("-t", "--hist-name",
                        default="flavourFractions_Zll_basic_final")
    parser.add_argument("-o", "--output-dir", default=".")
    parser.add_argument("-f", "--formats",
                        nargs="+",
                        default=["bar", "pie", "combined"],
                        choices=["bar", "pie", "combined"])
    parser.add_argument("--list", action="store_true",
                        help="List available histograms and exit")
    parser.add_argument("--leading-only", action="store_true",
                        help="Extract only leading jet (jet1) from multi-jet histogram")
    parser.add_argument("--batch", action="store_true")

    args = parser.parse_args()
    
    input_path = Path(args.input_file)
    if not input_path.exists():
        raise FileNotFoundError(f"{input_path} not found")
    
    if args.list:
        list_histograms(str(input_path))
        return

    if args.batch:
        plt.switch_backend("Agg")

    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    labels, values, errors, title = extract_histogram(
        str(input_path), args.hist_name
    )
    
    # Extract leading jet only if requested
    if args.leading_only:
        old_count = len(labels)
        labels, values, errors = extract_leading_jet(labels, values, errors)
        if len(labels) < old_count:
            print(f"Extracted {len(labels)} leading jet bins from {old_count} total")

    base = input_path.stem
    suffix = args.hist_name.replace("_", "").lower()
    if args.leading_only:
        suffix += "_jet1"
    #total_events = np.sum(values)
    #title = rf"$N_{{\mathrm{{events}}}} = {total_events:.0f}$"
    print(title)
    title = r"$N_{\mathrm{events}} = 1.07 \times 10^{7}$"
    #print(title)
    #title = title.replace("Flavour Fractions Njets", r"$N_{\mathrm{jets}}$")
    if "bar" in args.formats:
        plot_bar(labels, values, errors, title,
                 output_dir / f"{base}_{suffix}_bar.png")

    if "pie" in args.formats:
        plot_pie(labels, values, title,
                 output_dir / f"{base}_{suffix}_pie.png")

    if "combined" in args.formats:
        plot_combined(labels, values, errors, title,
                      output_dir / f"{base}_{suffix}_combined.png")

    print(f"Plots written to: {output_dir}")


if __name__ == "__main__":
    ROOT.gROOT.SetBatch(True)
    main()