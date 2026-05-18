import argparse
import os

import ROOT

from plot_utils import (
    build_2d_path,
    draw_ratio_compare,
    format_range_label,
    get_histogram,
    open_root_file,
    project_x_in_abs_eta_bin,
    project_x_in_y_bin,
    rebin_hist,
    sanitize_label,
    discover_regions,
    is_electron_region,
    is_muon_region,
    is_gn2_split,
    derive_gn2_pair,
    get_flavour_suffix,
    get_split_type,
)

ROOT.gROOT.SetBatch(True)
ROOT.gStyle.SetOptStat(0)

PT_BINS = [20, 50, 100, 150, 300]

ELECTRON_HISTS = [
    ("probe_HyPER_pt", "probe_HyPER_m_lb", "mlb"),
    ("probe_HyPER_pt", "probe_HyPER_score", "score"),
    ("probe_HyPER_pt", "probe_HyPER_GN2", "gn2"),
    ("probe_HyPER_pt", "probe_HyPER_eta", "eta"),
    ("jet_bLep_HyPER_SV_mass", "jet_bLep_HyPER_pt", "svmass_vs_pt"),
]

MUON_HISTS = [
    ("probe_W1_HyPER_pt", "probe_W1_HyPER_mlj", "w1_mlj"),
    ("probe_W1_HyPER_pt", "probe_W1_HyPER_GN2", "w1_gn2"),
    ("probe_W1_HyPER_pt", "probe_W1_HyPER_score", "w1_score"),
    ("probe_W1_HyPER_pt", "probe_W1_HyPER_eta", "w1_eta"),
    ("probe_W2_HyPER_pt", "probe_W2_HyPER_mlj", "w2_mlj"),
    ("probe_W2_HyPER_pt", "probe_W2_HyPER_GN2", "w2_gn2"),
    ("probe_W2_HyPER_pt", "probe_W2_HyPER_score", "w2_score"),
    ("probe_W2_HyPER_pt", "probe_W2_HyPER_eta", "w2_eta"),
    ("probe_W1_HyPER_pt", "probe_W_min_GN2", "w1_min_gn2"),
    ("probe_W2_HyPER_pt", "probe_W_min_GN2", "w2_min_gn2"),
    ("probe_W1_HyPER_pt", "probe_W_max_GN2", "w1_max_gn2"),
    ("probe_W2_HyPER_pt", "probe_W_max_GN2", "w2_max_gn2"),
]

Y_BINS = {
    "mlb": [(0, 50), (50, 100), (100, 150), (150, 250)],
    "score": [(0.0, 0.25), (0.25, 0.5), (0.5, 0.75), (0.75, 1.0)],
    "gn2": [(0, 2), (2, 4), (4, 6), (6, 7)],
    "eta": [(0.0, 0.8), (0.8, 1.6), (1.6, 2.5)],
    "w1_mlj": [(0, 50), (50, 100), (100, 150), (150, 250)],
    "w2_mlj": [(0, 50), (50, 100), (100, 150), (150, 250)],
    "w1_gn2": [(0, 2), (2, 4), (4, 6), (6, 7)],
    "w2_gn2": [(0, 2), (2, 4), (4, 6), (6, 7)],
    "w1_score": [(0.0, 0.25), (0.25, 0.5), (0.5, 0.75), (0.75, 1.0)],
    "w2_score": [(0.0, 0.25), (0.25, 0.5), (0.5, 0.75), (0.75, 1.0)],
    "w1_eta": [(0.0, 0.8), (0.8, 1.6), (1.6, 2.5)],
    "w2_eta": [(0.0, 0.8), (0.8, 1.6), (1.6, 2.5)],
    "w1_min_gn2": [(0, 2), (2, 4), (4, 6), (6, 7)],
    "w2_min_gn2": [(0, 2), (2, 4), (4, 6), (6, 7)],
    "w1_max_gn2": [(0, 2), (2, 4), (4, 6), (6, 7)],
    "w2_max_gn2": [(0, 2), (2, 4), (4, 6), (6, 7)],
}

CHANNELS = {
    "inclusive": "",
    "ee": "_ee",
    "mumu": "_mumu",
}

ELECTRON_REGIONS = {
    "base": "Electron_basic_final_HyPER_B",
    "wps": [65, 70, 77, 85, 90, 100],
}

MUON_REGIONS = {
    "base": "Muon_basic_final_HyPER_B",
    "wps": [65, 70, 77, 85, 90, 100],
    "pairs": [(65, 65), (65, 70), (65, 77), (65, 85), (65, 90), (65, 100), (70, 65), (70, 70), (70, 77), (70, 85), (70, 90), (70, 100), (77, 65), (77, 70), (77, 77), (77, 85), (77, 90), (77, 100), (85, 65), (85, 70), (85, 77), (85, 85), (85, 90), (85, 100), (90, 65), (90, 70), (90, 77), (90, 85), (90, 90), (90, 100), (100, 65), (100, 70), (100, 77), (100, 85), (100, 90), (100, 100)],
    "gn2_suffixes": ["GN2lt6", "GN2ge6"],
    "flavours": ["", "_ll", "_lc", "_cl", "_lb", "_bl", "_cb", "_bc", "_cc", "_bb"],
}


def build_region_name(channel, wp=None, second_wp=None, gn2_suffix=None, flavour_suffix=""):
    base = ELECTRON_REGIONS["base"] if channel == "ee" else MUON_REGIONS["base"]
    parts = [base]
    if wp is not None:
        parts.append(f"PCBTWP{wp}")
    if second_wp is not None:
        parts.append(f"PCBTWP{second_wp}")
    if gn2_suffix:
        parts.append(gn2_suffix)
    if flavour_suffix:
        parts.append(flavour_suffix.lstrip("_"))
    return "_".join(parts)


def build_region_sets(channel):
    # Deprecated: region sets are discovered from YAML instead.
    raise RuntimeError("build_region_sets is deprecated; use discover_regions()")


def histogram_registry(channel):
    return ELECTRON_HISTS if channel == "ee" else MUON_HISTS


def y_bins_for(hist_label, split_variable=None):
    if split_variable and split_variable in Y_BINS:
        return Y_BINS[split_variable]
    return Y_BINS.get(hist_label, [(0, 1)])


def load_projected_hist(tfile, region_name, xvar, yvar, y_range):
    path = build_2d_path(region_name, xvar, yvar)
    hist2d = get_histogram(tfile, path)
    if not hist2d:
        return None
    if hist2d.InheritsFrom("TH1") and not hist2d.InheritsFrom("TH2"):
        print(f"WARNING: expected 2D histogram at {path} but found 1D object")
        return None
    if yvar == "jet_bLep_HyPER_eta" or yvar.endswith("_eta"):
        return project_x_in_abs_eta_bin(hist2d, y_range[0], y_range[1])
    return project_x_in_y_bin(hist2d, y_range[0], y_range[1])


def compare_two_regions(file_a, file_b, region_a, region_b, xvar, yvar, y_range, out_name, title, ratio_title, comparison_labels):
    hist_a = load_projected_hist(file_a, region_a, xvar, yvar, y_range)
    hist_b = load_projected_hist(file_b, region_b, xvar, yvar, y_range)
    if not hist_a or not hist_b:
        return False
    hist_a = rebin_hist(hist_a, PT_BINS)
    hist_b = rebin_hist(hist_b, PT_BINS)
    draw_ratio_compare(hist_a, hist_b, out_name, title, "Probe jet p_{T} [GeV]", comparison_labels, ratio_title=ratio_title)
    return True





def plot_region_comparison(nominal_path, alt_path, outdir, channel, mode, split_variable, filters=None, config_dir=None):
    nominal_file = open_root_file(nominal_path, "nominal")
    alt_file = open_root_file(alt_path, "alternative")
    summaries = {"plotted": 0, "skipped": 0, "missing": 0}
    missing_paths = []

    regions = discover_regions(config_dir)

    def region_matches(region_name):
        # channel filter
        if channel == 'ee' and not is_electron_region(region_name):
            return False
        if channel != 'ee' and is_electron_region(region_name):
            return False
        if filters is None:
            return True
        if filters.get('only_gn2') and not is_gn2_split(region_name):
            return False
        if filters.get('only_electron') and not is_electron_region(region_name):
            return False
        if filters.get('only_muon') and not is_muon_region(region_name):
            return False
        if filters.get('only_flavour'):
            flavour = get_flavour_suffix(region_name)
            if flavour != f"_{filters['only_flavour']}":
                return False
        if filters.get('region_regex'):
            import re
            if not re.search(filters['region_regex'], region_name):
                return False
        if filters.get('only_mlb') and 'mlb' not in region_name.lower():
            return False
        if filters.get('only_score') and 'score' not in region_name.lower():
            return False
        return True

    for r in regions:
        region_name = r['name']
        if not region_matches(region_name):
            continue
        # determine tag for output naming
        tag = region_name
        for xvar, yvar, hist_label in histogram_registry(channel):
            bins = y_bins_for(hist_label, split_variable)
            for y_min, y_max in bins:
                print(f"Checking region {region_name} for {xvar} vs {yvar} in {y_min} to {y_max}")
                title = f"{region_name}, {xvar} vs {yvar}, {y_min} < {yvar} < {y_max}"
                split_type = get_split_type(region_name)
                subdir = os.path.join(outdir, "electron" if is_electron_region(region_name) else "muon", split_type)
                out_name = os.path.join(
                    subdir,
                    f"{sanitize_label(channel)}_{sanitize_label(tag)}_{sanitize_label(hist_label)}_{sanitize_label(mode)}_{format_range_label(y_min, y_max)}.png",
                )
                if mode == "both":
                    ok_alt = compare_two_regions(nominal_file, alt_file, region_name, region_name, xvar, yvar, (y_min, y_max), out_name.replace(".png", "_altOverNom.png"), title, "Alt / Nom", ("Nominal", "Alternative"))
                    gn2_lt, gn2_ge = derive_gn2_pair(region_name)
                    ok_gn2 = compare_two_regions(nominal_file, nominal_file, gn2_lt, gn2_ge, xvar, yvar, (y_min, y_max), out_name.replace(".png", "_gn2.png"), title, "GN2ge6 / GN2lt6", ("GN2lt6", "GN2ge6"))
                    summaries["plotted"] += int(ok_alt) + int(ok_gn2)
                    summaries["skipped"] += int(not ok_alt) + int(not ok_gn2)
                    if not ok_alt:
                        missing_paths.append(build_2d_path(region_name, xvar, yvar))
                    if not ok_gn2:
                        missing_paths.append(build_2d_path(gn2_lt, xvar, yvar))
                        missing_paths.append(build_2d_path(gn2_ge, xvar, yvar))
                    continue
                if mode == "gn2lt-vs-gn2ge":
                    gn2_lt, gn2_ge = derive_gn2_pair(region_name)
                    ok = compare_two_regions(nominal_file, nominal_file, gn2_lt, gn2_ge, xvar, yvar, (y_min, y_max), out_name, title, "GN2ge6 / GN2lt6", ("GN2lt6", "GN2ge6"))
                    if not ok:
                        missing_paths.append(build_2d_path(gn2_lt, xvar, yvar))
                        missing_paths.append(build_2d_path(gn2_ge, xvar, yvar))
                else:
                    ok = compare_two_regions(nominal_file, alt_file, region_name, region_name, xvar, yvar, (y_min, y_max), out_name, title, "Alt / Nom", ("Nominal", "Alternative"))
                    if not ok:
                        missing_paths.append(build_2d_path(region_name, xvar, yvar))
                if ok:
                    summaries["plotted"] += 1
                else:
                    summaries["skipped"] += 1
                    summaries["missing"] += 1

    nominal_file.Close()
    alt_file.Close()
    print(f"Summary: discovered_regions={len(regions)} plotted={summaries['plotted']} skipped={summaries['skipped']} missing={summaries['missing']}")
    if missing_paths:
        print("Missing histogram paths (sample):")
        for p in sorted(set(missing_paths))[:50]:
            print(p)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--nominal", required=True)
    parser.add_argument("--alt", required=True)
    parser.add_argument("--outdir", required=True)
    parser.add_argument("--channel", choices=list(CHANNELS.keys()), default="ee")
    parser.add_argument("--mode", choices=["alt-over-nom", "gn2lt-vs-gn2ge", "both"], default="alt-over-nom")
    parser.add_argument("--split-variable", default=None)
    parser.add_argument("--only-gn2", action="store_true")
    parser.add_argument("--only-electron", action="store_true")
    parser.add_argument("--only-muon", action="store_true")
    parser.add_argument("--only-mlb", action="store_true")
    parser.add_argument("--only-score", action="store_true")
    parser.add_argument("--only-flavour", default=None, help="lc, l, c, b, etc.")
    parser.add_argument("--only-region-regex", default=None)
    parser.add_argument("--config-dir", default=None, help="Path to FastFramesConfig YAML files")
    args = parser.parse_args()

    os.makedirs(args.outdir, exist_ok=True)
    filters = {
        'only_gn2': args.only_gn2,
        'only_electron': args.only_electron,
        'only_muon': args.only_muon,
        'only_mlb': args.only_mlb,
        'only_score': args.only_score,
        'only_flavour': args.only_flavour,
        'region_regex': args.only_region_regex,
    }

    plot_region_comparison(args.nominal, args.alt, args.outdir, args.channel, args.mode, args.split_variable, filters=filters, config_dir=args.config_dir)