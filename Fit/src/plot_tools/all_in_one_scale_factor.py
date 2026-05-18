import smplotlib
import matplotlib.pyplot as plt
from matplotlib.ticker import FormatStrFormatter
from messages import fail, info, warn
from plot_tools.readCDI import CDI_SFs_reader, _bin_matches_wp, sum_in_quadrature
import config_tools.arguments_utils as arguments_utils
import config_tools.effmc_utils as effmc_utils
import config_tools.samples_utils as samples_utils
from config_tools.fit_model import (
    config_path,
    fit_output_dir,
    fit_results_path,
    load_manifest_for_config,
    manifest_summary,
    uses_alt_ttbar_sample,
)
import numpy as np
import os
import re
import copy
import importlib
import sys

flav_axis = {"l": 0, "c": 1, "b": 2}
flav_colour = {"l": "plum", "c": "blueviolet", "b": "cornflowerblue"}


def _attach_manifest(args):
    if not getattr(args, "use_manifest_for_plotting", False):
        args.fit_manifest_summary = None
        return None
    manifest = load_manifest_for_config(config_path(args, ""))
    if manifest is None:
        warn("Fit manifest not found next to generated config; using legacy plot sample resolution.")
        args.fit_manifest_summary = None
        return None
    summary = manifest_summary(manifest)
    args.fit_manifest_summary = summary
    info(f"Using fit manifest for plot sample roles: {summary['config_file']}")
    return summary


def _uses_alt_ttbar_sample_for_plot(args):
    summary = getattr(args, "fit_manifest_summary", None)
    if summary:
        observed = summary.get("observed_samples", {}).get("ttbar_sl", [])
        return any(
            samples_utils.classify_sample(sample).role == "ttbar_signal_alt"
            for sample in observed
        )
    return uses_alt_ttbar_sample(args)


def _manifest_ttbar_observed_samples(args):
    summary = getattr(args, "fit_manifest_summary", None)
    if not summary:
        return []
    return [
        sample
        for sample in summary.get("observed_samples", {}).get("ttbar_sl", [])
        if samples_utils.classify_sample(sample).role != "ttbar_data"
    ]


def _plot_overlay_with_length_guard(ax, xvals, yvals, xerrs, yerrs, warn_label, **plot_kwargs):
    lengths = [len(xvals), len(yvals), len(xerrs), len(yerrs)]
    n = min(lengths) if lengths else 0
    if n == 0:
        warn(f"{warn_label} arrays are empty; skipping overlay.")
        return False

    if len(set(lengths)) != 1:
        warn(
            f"{warn_label} lengths mismatch (x={len(xvals)}, y={len(yvals)}, "
            f"xerr={len(xerrs)}, yerr={len(yerrs)}); truncating to {n}."
        )

    ax.errorbar(
        xvals[:n],
        yvals[:n],
        xerr=xerrs[:n],
        yerr=yerrs[:n],
        **plot_kwargs,
    )
    return True


def _fit_results_filename(args):
    return fit_results_path(args)


def _require_fit_results(args):
    filename = _fit_results_filename(args)
    if os.path.exists(filename):
        return filename
    config_file = config_path(args, "")
    fail(
        "Missing TREx fit result file for plotting:\n"
        f"  {filename}\n"
        "Produce it with:\n"
        f"  trex-fitter hwfdp {config_file}"
    )
    sys.stdout.flush()
    sys.stderr.flush()
    os._exit(1)


def _fit_output_dir(args):
    return fit_output_dir(args)


def _output_extension(args):
    fmt = str(getattr(args, "output_format", "png") or "png").strip().lstrip(".").lower()
    return fmt if fmt in {"png", "pdf", "svg"} else "png"


def _map_reference_to_plot_pts(ref_bins, ref_sfs, ref_errs, plot_pts):
    if not ref_bins or not ref_sfs:
        return [], [], []

    ref_pts, _ = CDI_pt_bins(ref_bins)
    if not ref_pts:
        return [], [], []

    mapped_pts = []
    mapped_sfs = []
    mapped_errs = []
    for center in plot_pts:
        idx = min(range(len(ref_pts)), key=lambda k: abs(ref_pts[k] - center))
        mapped_pts.append(center)
        mapped_sfs.append(ref_sfs[idx])
        mapped_errs.append(ref_errs[idx] if idx < len(ref_errs) else 0.0)
    return mapped_pts, mapped_sfs, mapped_errs


def _build_antisf_reference(plot_pts, effmc_wp_dic, working_points, reference_reader, flav):
    ref_sfs_wp_dic = {}
    ref_errs_wp_dic = {}
    for wp in working_points:
        wp_str = str(wp)
        ref_bins, ref_sfs, ref_errs = reference_reader(flav, int(wp))
        _, mapped_sfs, mapped_errs = _map_reference_to_plot_pts(
            ref_bins, ref_sfs, ref_errs, plot_pts
        )
        if not mapped_sfs:
            return [], []
        ref_sfs_wp_dic[wp_str] = np.array(mapped_sfs, dtype=float)
        ref_errs_wp_dic[wp_str] = np.array(mapped_errs, dtype=float)

    ref_effMCfail = np.ones(len(plot_pts))
    for eff_val in effmc_wp_dic.values():
        ref_effMCfail = ref_effMCfail - eff_val

    ref_SFs = np.ones(len(plot_pts))
    for wp_str, sf_values in ref_sfs_wp_dic.items():
        ref_SFs = ref_SFs - sf_values * effmc_wp_dic[wp_str]
    ref_SFs = ref_SFs / ref_effMCfail

    ref_errSFs = np.zeros(len(plot_pts))
    for wp_str, err_values in ref_errs_wp_dic.items():
        weight = effmc_wp_dic[wp_str] / ref_effMCfail
        ref_errSFs += (weight * err_values) ** 2
    ref_errSFs = np.sqrt(ref_errSFs)

    return ref_SFs.tolist(), ref_errSFs.tolist()


def _effective_pcbt_wp_for_sf_lookup(args, flavour, wp):
    """Return the WP label used in fit-result parameter names.

    When `merge_SFl_65_70_PCBT` is enabled, light-jet SF parameters for PCBT
    WP65 and WP70 are merged and stored under the WP70 name in fit outputs.
    """

    wp_str = str(wp)
    if not getattr(args, "doPCBT", False):
        return wp_str

    if (
        flavour == "l"
        and wp_str == "65"
        and getattr(args, "merge_SFl_65_70_PCBT", False)
    ):
        return "70"

    return wp_str


def _read_nominal_from_config(args, normfactor_name, fit_name=None):
    """Read Nominal value for a NormFactor from the generated TREx .config file.
    
    Useful for Constant parameters that don't appear in fit results.
    Returns (value, error) tuple or None if not found.
    """
    if fit_name is None:
        fit_name = getattr(args, "fit_name", "")
    if not fit_name:
        return None
    
    args_config = copy.copy(args)
    args_config.fit_name = fit_name
    config_file = config_path(args_config, "")
    
    try:
        with open(config_file, "r") as f:
            in_block = False
            for line in f:
                if f"NormFactor: {normfactor_name}" in line:
                    in_block = True
                elif in_block:
                    if line.strip().startswith("Nominal:"):
                        match = re.search(r"Nominal:\s*([\d.eE+-]+)", line)
                        if match:
                            nominal_val = float(match.group(1))
                            return (nominal_val, 0.0)  # Zero error for fixed parameters.
                        return None
                    elif line.strip().startswith("NormFactor:") or line.strip().startswith("Sample:"):
                        # End of this block without finding Nominal.
                        return None
    except (FileNotFoundError, IOError):
        pass
    return None


def main():
    parser = arguments_utils.parser_arguments()
    args = parser.parse_args()

    # Set input paramters to values given by settings.ini
    if args.settings_file:
        args = arguments_utils.args_from_config(args, parser)
    else:
        fail("Please, provide settings.ini file")
    if getattr(args, "compare_truth", False):
        info("plotting.comparison resolves to truth; using truth-reference SF plotting backend.")
        truth_backend = importlib.import_module("plot_tools.altMCvsNominal")
        exit_code = 0
        try:
            truth_backend.run_from_args(args)
        except SystemExit as exc:
            exit_code = int(exc.code) if isinstance(exc.code, int) else 1
        sys.stdout.flush()
        sys.stderr.flush()
        os._exit(exit_code)
    _attach_manifest(args)

    jet_pt_bins = []
    for ptrange in args.jet_pt:
        jet_pt_bins.append(args.jet_pt[ptrange][0])
    jet_pt_bins.append(args.jet_pt[list(args.jet_pt)[-1]][1])

    wps = args.working_points["wp"]

    if args.doPCBT:
        info("Producing SF plots for PBCT")
        _require_fit_results(args)
        # 1. first we do the SF vs pT plot
        for WP in wps:
            info(f"Producing SFvpT for PCBT WP={WP}")
            save_figure(int(WP), args, jet_pt_bins)
        # 2. derive value of SF for 100-90 bin from the other WPs
        save_figure(int(WP), args, jet_pt_bins, doAntiSFPlot=True)
        # 3. then we do the SF vs PCBT bin plot
        for jetpt in args.jet_pt.keys():
            if args.doEffPlot is True:
                continue
            save_figure_PCBT(args, args.jet_pt[jetpt][0])
    else:
        for WP in wps:
            info(f"Producing SF plots for Cumulative WP={WP}")
            save_figure(int(WP), args, jet_pt_bins)


def save_figure_PCBT(args, jet_pt_bin):
    """create a figure with a panel split in 3
    where the three flavours are compared
    and save it as png for all PCBT SFs
    and one fixed value of the jet pt bin"""

    fig = plt.figure()
    gs = fig.add_gridspec(3, hspace=0)
    axs = gs.subplots(sharex=True)
    axs[2].set(xlabel="GN2v01 PCBT")

    PCBT_WPs = {
        100: "100-90",
        90: "90-85",
        85: "85-77",
        77: "77-70",
        70: "70-65",
        65: "65-0",
    }
    all_jet_pt_bins = args.jet_pt
    pt_bin_lo = ""
    pt_bin_hi = ""
    for pt_bins in all_jet_pt_bins:
        if all_jet_pt_bins[pt_bins][0] == jet_pt_bin:
            pt_bin_lo = str(jet_pt_bin)
            pt_bin_hi = str(all_jet_pt_bins[pt_bins][1])
    gn2_label = f"Run3 166/fb, GN2v01, Jet $p_T$ = {pt_bin_lo}-{pt_bin_hi} [GeV]"
    axs[0].set_title(gn2_label, fontsize=12)

    for flav in flav_axis.keys():
        plotting_PCBTSF_pt(flav, axs, args, jet_pt_bin)

    yticks = axs[2].get_yticklabels()
    yticks[-1].set_visible(False)
    yticks[-1].set_fontsize(5)

    which_plot = "scale_factor"
    if args.doEffPlot:
        which_plot = "eff"

    fit_subDir = _fit_output_dir(args)

    SF_plots_dir = f"{fit_subDir}/SFsPlots"
    if not os.path.exists(SF_plots_dir):
        os.makedirs(SF_plots_dir)

    WP_SF_plots_dir = f"{fit_subDir}/SFsPlots/PCBT_PTBIN{str(jet_pt_bin)}_{args.reco_alg}"
    if not os.path.exists(WP_SF_plots_dir):
        os.makedirs(WP_SF_plots_dir)

    figure_name = (
        f"{WP_SF_plots_dir}/{which_plot}_pcbt_{str(jet_pt_bin)}.{_output_extension(args)}"
    )
    fig.savefig(figure_name, dpi=300)


def plotting_PCBTSF_pt(flav, axs, args, jet_pt_bin):
    """get SFs and plot them in one canvas split in three"""
    SFs, errSFs, wps = get_jet_pt_values(flav, args, jet_pt_bin)
    ax = axs[flav_axis[flav]]
    ax.errorbar(
        wps, SFs, yerr=errSFs, fmt="o", color=flav_colour[flav], 
        label="Fitted SF", markersize=8, capsize=5, capthick=2
    )
    ax.yaxis.set_major_formatter(FormatStrFormatter("%.2f"))
    ax.legend(loc="best", fontsize=10, framealpha=0.9)
    ax.grid(True, alpha=0.3)
    which_plot = "SF"
    ax.set(ylabel=f"{flav}-jets {which_plot}")


def get_jet_pt_values(flav, args, jet_pt_bin):
    """return SF vs Pt for give flavour with their uncertainty"""
    SFs = []
    errSFs = []
    filename = _fit_results_filename(args)
    
    all_jet_pt_bins = args.jet_pt
    pt_bin_lo = ""
    pt_bin_hi = ""
    for pt_bins in all_jet_pt_bins:
        if all_jet_pt_bins[pt_bins][0] == jet_pt_bin:
            pt_bin_lo = str(jet_pt_bin)
            pt_bin_hi = str(all_jet_pt_bins[pt_bins][1])

    wps = args.working_points["wp"]
    for wp in wps:
        file = open(filename, "r")
        wp_eff = _effective_pcbt_wp_for_sf_lookup(args, flav, wp)
        base_name = f"SF{flav}_pcbt{wp_eff}"
        result = None
        for line in file:
            if f"{base_name}_{pt_bin_lo}_{pt_bin_hi}" in line:
                values = line.split()
                mean = float(values[1])
                error = float(values[2])
                result = mean, error

        if result is not None:
            mean, error = result
            SFs.append(mean)
            errSFs.append(error)
        else:
            fail("value not found in the file.")
            SFs.append(1.0)
            errSFs.append(0.0)

    # If requested, override the 65-0 light-jet SFs with the central values
    # from the 70-65 WP (useful when you want the looser bin to inherit
    # the fitted central value from the neighbouring WP). Implement by
    # copying the values in-place rather than recursion so callers always
    # receive arrays of the same length.
    try:
        use_override = getattr(args, "use_sfl65_from_7065", False)
    except Exception:
        use_override = False
    if use_override and flav == "l":
        try:
            idx70 = [str(x) for x in wps].index('70')
            idx65 = [str(x) for x in wps].index('65')
            SFs[idx65] = SFs[idx70]
            errSFs[idx65] = errSFs[idx70]
        except ValueError:
            # Missing WP entries; silently continue with original arrays.
            pass

    return SFs, errSFs, wps


def save_figure(WP, args, jet_pt_bins, doAntiSFPlot=False):
    """create a figure with a panel split in 3 (or 1 for single flavor)
    where the flavours are compared and save it as png"""

    # Determine which flavors to plot
    flavors_to_plot = list(flav_axis.keys())
    if hasattr(args, 'plot_flavor') and args.plot_flavor != "all":
        if args.plot_flavor in flav_axis:
            flavors_to_plot = [args.plot_flavor]

    n_panels = len(flavors_to_plot)
    
    # Create figure with appropriate number of panels
    if n_panels == 1:
        fig, ax = plt.subplots(figsize=(10, 6))
        axs = [ax, None, None]  # Pad for compatibility
    else:
        fig = plt.figure()
        gs = fig.add_gridspec(n_panels, hspace=0.3)
        axs = gs.subplots(sharex=True)
        # Ensure axs is indexable as list
        if not isinstance(axs, list):
            axs = list(axs)
        # Pad with None for compatibility
        while len(axs) < 3:
            axs.append(None)
    
    # Set log scale and limits for x-axis
    if n_panels == 1:
        axs[0].set_xscale("log")
        axs[0].set_xlim(15, 1500)
        axs[0].set(xlabel="Jet $p_T$ [GeV]")
    else:
        axs[-1].set_xscale("log")
        axs[-1].set_xlim(15, 1500)
        axs[-1].set(xlabel="Jet $p_T$ [GeV]")

    if args.doPCBT:
        PCBT_WPs = {90: "90-85", 85: "85-77", 77: "77-70", 70: "70-65", 65: "65-0"}
        gn2_label = f"Run3 166/fb, GN2v01 {PCBT_WPs[WP]}%"
        #gn2_label = f"Run3 166/fb, GN2v01 {PCBT_WPs[WP]}%, {args.reco_alg}"
        if doAntiSFPlot:
            gn2_label = f"Run3 166/fb, GN2v01 100-90%, {args.reco_alg}"
    else:
        gn2_label = f"Run3 166/fb, GN2v01 {WP}%, {args.reco_alg}"
    
    if n_panels == 1:
        axs[0].set_title(gn2_label, fontsize=12)
    else:
        axs[0].set_title(gn2_label, fontsize=12)

    for idx, flav in enumerate(flavors_to_plot):
        if doAntiSFPlot is True:
            plotting_antiSF(flav, axs, args, jet_pt_bins)
        else:
            plotting(WP, flav, axs, args, jet_pt_bins)

    if n_panels > 1:
        yticks = axs[-1].get_yticklabels()
        yticks[-1].set_visible(False)
        yticks[-1].set_fontsize(5)

    # For the special PCBT anti-SF figure (100-90) use higher y-axis precision
    if doAntiSFPlot is True and args.doPCBT is True:
        for ax in axs:
            if ax is not None:
                ax.yaxis.set_major_formatter(FormatStrFormatter("%.3f"))

    which_plot = "scale_factor"
    if args.doEffPlot:
        which_plot = "eff"

    fit_subDir = _fit_output_dir(args)

    SF_plots_dir = f"{fit_subDir}/SFsPlots"
    if not os.path.exists(SF_plots_dir):
        os.makedirs(SF_plots_dir)

    WP_SF_plots_dir = f"{fit_subDir}/SFsPlots/Cumulative"
    if args.doPCBT is True:
        WP_SF_plots_dir = f"{fit_subDir}/SFsPlots/PCBT_{args.reco_alg}"
    if not os.path.exists(WP_SF_plots_dir):
        os.makedirs(WP_SF_plots_dir)

    # Add flavor suffix to filename if plotting single flavor
    flavor_suffix = ""
    if hasattr(args, 'plot_flavor') and args.plot_flavor != "all":
        flavor_suffix = f"_{args.plot_flavor}"

    if doAntiSFPlot is True and args.doPCBT is True:
        figure_name = f"{WP_SF_plots_dir}/{which_plot}_pcbt_10090{flavor_suffix}.{_output_extension(args)}"
    elif doAntiSFPlot is False and args.doPCBT is True:
        figure_name = f"{WP_SF_plots_dir}/{which_plot}_pcbt{WP}{flavor_suffix}.{_output_extension(args)}"
    else:
        figure_name = f"{WP_SF_plots_dir}/{which_plot}_{WP}{flavor_suffix}.{_output_extension(args)}"
    fig.savefig(figure_name, dpi=300)
    plt.close(fig)


def plotting(WP, flav, axs, args, jet_pt_bins):
    """get SFs and plot them in one canvas split in three"""
    SFs, errSFs, Pts, errPts = get_plot_values(
        WP, flav, args, jet_pt_bins
    )
    effMC = get_effMC_values(WP, flav, args, jet_pt_bins)
    if _uses_alt_ttbar_sample_for_plot(args):
        effMC = get_effMC_H7_values(WP, flav, args, jet_pt_bins)
    if args.doEffPlot:
        errSFs = [eff * abs(err / sf) for eff, err, sf in zip(effMC, errSFs, SFs)]
        SFs = [sf * eff for eff, sf in zip(effMC, SFs)]
    
    # Print uncertainties for debugging
    info(f"Fitted {flav}-jets WP{WP} uncertainties: {errSFs}")
    
    ax = axs[flav_axis[flav]]
    
    # Plot fitted SFs
    ax.errorbar(
        Pts, SFs, xerr=errPts, yerr=errSFs, fmt="o", color=flav_colour[flav], 
        label="Fitted SF", markersize=8, capsize=5, capthick=2
    )
    
    ## now comparing to the CDI SFs
    if args.compare_cdi is True:
        CDIPtbins, SFCDI, errSFCDI = CDI_SFs_reader(flav, str(WP))
        CDIPts, errCDIPts = CDI_pt_bins(CDIPtbins)
        _plot_overlay_with_length_guard(
            ax,
            CDIPts,
            SFCDI,
            errCDIPts,
            errSFCDI,
            f"CDI overlay for {flav}-jets WP{WP}",
            fmt="s",
            mfc="none",
            color="red",
            label="CDI",
            markersize=6,
            capsize=5,
            capthick=2,
        )

    # Optional: overlay an external SF reference curve if provided in settings.
    if getattr(args, "compare_external_sf", False) and not args.doEffPlot:
        ext_bins, ext_sfs, ext_errs = external_sf_reader(args, flav, WP)
        if ext_bins:
            ext_pts, ext_err_pts = CDI_pt_bins(ext_bins)
            _plot_overlay_with_length_guard(
                ax,
                ext_pts,
                ext_sfs,
                ext_err_pts,
                ext_errs,
                "External SF overlay",
                fmt="^",
                mfc="none",
                color="black",
                label=getattr(args, "external_sf_label", "External reference") or "External reference",
                markersize=6,
                capsize=5,
                capthick=2,
            )
    
    if args.doEffPlot:
        erreffMC = [0 for eff in effMC]
        ax.errorbar(
            Pts,
            effMC,
            xerr=erreffMC,
            yerr=erreffMC,
            fmt="--",
            color=flav_colour[flav],
            label="",
        )
    if args.doEffPlot is False:
        ax.axhline(y=1, color="salmon", linestyle="--", alpha=0.5)
    ax.yaxis.set_major_formatter(FormatStrFormatter("%.2f"))
    
    # Add legend
    ax.legend(loc="best", fontsize=10, framealpha=0.9)
    ax.grid(True, alpha=0.3)
    
    which_plot = "SF"
    if args.doEffPlot:
        which_plot = r"$\epsilon_{data}$"
    ax.set(ylabel=f"{flav}-jets {which_plot}")


def plotting_antiSF(flav, axs, args, jet_pt_bins):
    """get SFs and plot them in one canvas split in three"""

    Pts = []
    errPts = []

    SFs_wp_dic = {}
    errSFs_wp_dic = {}
    effmc_wp_dic = {}
    for WP in args.working_points["wp"]:
        WP = int(WP)
        SFs_wp, errSFs_wp, Pts, errPts = get_plot_values(
            WP, flav, args, jet_pt_bins
        )
        SFs_wp_dic[str(WP)] = np.array([float(sf) for sf in SFs_wp])
        errSFs_wp_dic[str(WP)] = np.array([float(esf) for esf in errSFs_wp])
        effMC_pt = []
        for i in range(len(jet_pt_bins) - 1):
            result = extract_effMC_PCBT(
                args,
                flav,
                i,
                i + 1,
                jet_pt_bins,
                str(WP),
            )
            effMC_pt.append(float(result))
        effmc_wp_dic[str(WP)] = np.array(effMC_pt)

    # Optional: if configured, set SFl(65-0) = SFl(70-65) for plotting and anti-SF calculation
    # Only apply this override for light-jets and only copy the fitted SF arrays
    # (do NOT copy effMC or any "truth" SFs/effects).
    if getattr(args, "use_sfl65_from_7065", False) and flav == "l":
        if "70" in SFs_wp_dic:
            SFs_wp_dic["65"] = SFs_wp_dic["70"].copy()
            errSFs_wp_dic["65"] = errSFs_wp_dic["70"].copy()

    effMCfail = np.ones(len(effmc_wp_dic["90"]))
    for eff_val in effmc_wp_dic.values():
        effMCfail = effMCfail - eff_val
    SFs = np.ones(len(effmc_wp_dic["90"]))
    for workp in SFs_wp_dic.keys():
        SFs = SFs - SFs_wp_dic[workp] * effmc_wp_dic[workp]
    SFs = SFs / effMCfail
    errSFs = np.zeros(len(effmc_wp_dic["90"]))
    for wp in SFs_wp_dic.keys():
        weight = effmc_wp_dic[wp] / effMCfail
        errSFs += (weight * errSFs_wp_dic[wp])**2

    errSFs = np.sqrt(errSFs)

    if args.doEffPlot:
        errSFs = [eff * abs(err / sf) for eff, err, sf in zip(effMCfail, errSFs, SFs)]
        SFs = [sf * eff for eff, sf in zip(effMCfail, SFs)]
    
    ax = axs[flav_axis[flav]]
    ax.errorbar(
        Pts, SFs, xerr=errPts, yerr=errSFs, fmt="o", color=flav_colour[flav], 
        label="Fitted SF", markersize=8, capsize=5, capthick=2
    )
    if args.doEffPlot:
        erreffMCfail = [0 for eff in effMCfail]
        ax.errorbar(
            Pts,
            effMCfail,
            xerr=erreffMCfail,
            yerr=erreffMCfail,
            fmt="--",
            color=flav_colour[flav],
            label="",
        )
    if args.compare_cdi and not args.doEffPlot:
        cdi_antisf, cdi_errs = _build_antisf_reference(
            Pts,
            effmc_wp_dic,
            args.working_points["wp"],
            lambda ref_flav, wp_int: CDI_SFs_reader(ref_flav, str(wp_int)),
            flav,
        )
        _plot_overlay_with_length_guard(
            ax,
            Pts,
            cdi_antisf,
            errPts,
            cdi_errs,
            f"CDI anti-SF overlay for {flav}-jets",
            fmt="s",
            mfc="none",
            color="red",
            label="CDI",
            markersize=6,
            capsize=5,
            capthick=2,
        )
    # Optional: overlay external-derived anti-SF (compute from external CDI file)
    if args.compare_external_sf and not args.doEffPlot:
        try:
            ext_SFs, ext_errSFs = _build_antisf_reference(
                Pts,
                effmc_wp_dic,
                args.working_points["wp"],
                lambda ref_flav, wp_int: external_sf_reader(args, ref_flav, wp_int),
                flav,
            )
            _plot_overlay_with_length_guard(
                ax,
                Pts,
                ext_SFs,
                errPts,
                ext_errSFs,
                "External anti-SF overlay",
                fmt="^",
                mfc="none",
                color="black",
                label=getattr(args, "external_sf_label", "External reference") or "External reference",
                markersize=6,
                capsize=5,
                capthick=2,
            )
        except Exception:
            warn("Failed to overlay external anti-SF; skipping external overlay.")

    if args.doEffPlot is False:
        ax.axhline(y=1, color="salmon", linestyle="--", alpha=0.5)

    ax.yaxis.set_major_formatter(FormatStrFormatter("%.2f"))
    ax.legend(loc="best", fontsize=10, framealpha=0.9)
    ax.grid(True, alpha=0.3)
    which_plot = "SF"
    ax.set(ylabel=f"{flav}-jets {which_plot}")


def extract_SF(filename, args, flavour, i, j, jet_pt_bins, wp=""):
    """read fit result file and return
    SF for a given pt range, with uncertainty"""
    base_name = f"SF{flavour}"
    if args.doPCBT is True:
        wp_eff = _effective_pcbt_wp_for_sf_lookup(args, flavour, wp)
        base_name = f"SF{flavour}_pcbt{wp_eff}"
    with open(filename, "r") as file:
        for line in file:
            if f"{base_name}_{jet_pt_bins[i]}_{jet_pt_bins[j]}" in line:
                values = line.split()
                mean = float(values[1])
                error = float(values[2])
                return mean, error
    return None


def get_plot_values(WP, flav, args, jet_pt_bins):
    """return SF vs Pt for give flavour with their uncertainty"""
    SFs = []
    errSFs = []
    Pts = []
    errPts = []
    filename = _fit_results_filename(args) if args.doPCBT is True else ""
    for i in range(len(jet_pt_bins) - 1):
        if args.doPCBT is True:
            result = extract_SF(filename, args, flav, i, i + 1, jet_pt_bins, str(WP))
        else:
            filename = f"{args.fit_dir}/SIM_CAL_GN2v01{WP}/Fits/SIM_CAL_GN2v01{WP}.txt"
            result = extract_SF(filename, args, flav, i, i + 1, jet_pt_bins)
        if result is not None:
            mean, error = result
            SFs.append(mean)
            errSFs.append(error)
            Pts.append((jet_pt_bins[i] + jet_pt_bins[i + 1]) / 2)
            errPts.append((jet_pt_bins[i + 1] - jet_pt_bins[i]) / 2)
        else:
            # Try to read Nominal value from config file (for Constant parameters).
            wp_eff = _effective_pcbt_wp_for_sf_lookup(args, flav, WP)
            normfactor_name = f"SF{flav}_pcbt{wp_eff}_{jet_pt_bins[i]}_{jet_pt_bins[i+1]}"
            result_config = _read_nominal_from_config(args, normfactor_name, args.fit_name)
            if result_config is not None:
                mean, error = result_config
                SFs.append(mean)
                errSFs.append(error)
                Pts.append((jet_pt_bins[i] + jet_pt_bins[i + 1]) / 2)
                errPts.append((jet_pt_bins[i + 1] - jet_pt_bins[i]) / 2)
            else:
                warn(f"SF value not found in fit file or config for flav='{flav}', WP='{WP}', pT=[{jet_pt_bins[i]},{jet_pt_bins[i+1]}].")
                # Default to 1.0 with zero uncertainty if not found anywhere.
                SFs.append(1.0)
                errSFs.append(0.0)
                Pts.append((jet_pt_bins[i] + jet_pt_bins[i + 1]) / 2)
                errPts.append((jet_pt_bins[i + 1] - jet_pt_bins[i]) / 2)
    # Backwards-compat override: if requested, override WP=65 light-jet SFs
    # with the values from WP=70. Only copy the fitted SF arrays (central
    # values and their errors); do NOT copy effMC or any "truth" values.
    try:
        use_override = getattr(args, "use_sfl65_from_7065", False)
    except Exception:
        use_override = False
    if use_override and flav == "l" and int(WP) == 65:
        SFs_70 = []
        errSFs_70 = []
        for i in range(len(jet_pt_bins) - 1):
            # read the fitted SF value for WP=70 directly from the fit/text file
            result_70 = extract_SF(filename, args, flav, i, i + 1, jet_pt_bins, '70')
            if result_70 is not None:
                mean70, err70 = result_70
                SFs_70.append(mean70)
                errSFs_70.append(err70)
            else:
                SFs_70.append(1.0)
                errSFs_70.append(0.0)
        return SFs_70, errSFs_70, Pts, errPts

    return SFs, errSFs, Pts, errPts


def get_effMC_H7_values(WP, flav, args, jet_pt_bins):
    """return Herwig7 effMC for ttbar_herwig7 file"""
    eff_MC = []
    for i in range(len(jet_pt_bins) - 1):
        if args.doPCBT is True:
            result = extract_effMC_H7(args, flav, i, i + 1, jet_pt_bins, str(WP))
        # else:
        #    result = extract_effMC_H7(filename, flav, i, i + 1, jet_pt_bins)
        if result is not None:
            eff_MC.append(result)
        else:
            warn("eff_MC value NOT found")
    return eff_MC


def get_effMC_values(WP, flav, args, jet_pt_bins):
    """return effMC as extracted from workspace"""
    eff_MC = []
    for i in range(len(jet_pt_bins) - 1):
        if args.doPCBT is True:
            result = extract_effMC_PCBT(args, flav, i, i + 1, jet_pt_bins, str(WP))
        else:
            filename = f"{args.fit_dir}/SIM_CAL_GN2v01{WP}/RooStats/SIM_CAL_GN2v01{WP}.xml"
            result = extract_effMC(filename, flav, i, i + 1, jet_pt_bins)
        if result is not None:
            eff_MC.append(result)
        else:
            warn("eff_MC value NOT found")
    return eff_MC


def extract_effMC_H7(args, flavour, i, j, jet_pt_bins, wp):
    """read H7 effMC for PCBT from input file
    for a given flavour and pt range"""
    # not sure if I like this as I would like to make sure the effMC is the same as in the fit
    # ideally one should check that the effmc from this method and in the workspace are the same
    args_eff = args
    manifest_samples = _manifest_ttbar_observed_samples(args)
    if manifest_samples:
        args_eff = copy.copy(args)
        args_eff.samples = ",".join(manifest_samples)
    effmc, _ = effmc_utils.get_mc_eff_pt_sim(
        flavour, args_eff, wp, jet_pt_bins[i], jet_pt_bins[j]
    )
    return float(effmc)


def extract_effMC_PCBT(args, flavour, i, j, jet_pt_bins, wp, zll_alt: bool = False):
    """read effMC for PCBT from input file
    for a given flavour and pt range"""
    # not sure if I like this as I would like to make sure the effMC is the same as in the fit
    # ideally one should check that the effmc from this method and in the workspace are the same
    effmc, _ = effmc_utils.get_mc_eff_pt_sim(
        flavour, args, wp, jet_pt_bins[i], jet_pt_bins[j], zll_alt=zll_alt
    )
    return float(effmc)


def extract_effMC(filename, flavour, i, j, jet_pt_bins):
    """read effMC from workspace
    for a given flavour and pt range"""
    file = open(filename, "r")
    for line in file:
        if line.startswith('<Function Name="AntiSF'):
            elements = line.split("=")
            if elements[1].startswith(
                f'"AntiSF{flavour}_{jet_pt_bins[i]}_{jet_pt_bins[j]}'
            ):
                numerator = elements[2].split("/")[1]
                numerator = numerator.replace("(1-", "")
                numerator = numerator.replace(')" Dependents', "")
                return float(numerator)
    return None


def external_sf_reader(args, flav, WP):
    """Read an external SF text file (CDI-style) for a given flavor/WP."""

    path = getattr(args, "external_sf_file", "").strip()
    if not path:
        return [], [], []
    if not os.path.exists(path):
        warn(f"External SF file not found: {path}")
        return [], [], []

    entries = []  # collect (pt_min, pt_max, central_value, err)

    bin_pattern = re.compile(r"bin\((\d+)<pt<(\d+),([^)]+)\)\s*{([^}]*)}")
    central_value_pattern = re.compile(r"central_value\(\s*([\d.]+)\s*,\s*([\d.]+)%?\s*\)")
    sys_pattern = re.compile(r"sys\([a-zA-Z0-9_]+,([\d.-]+)%\)")
    usys_pattern = re.compile(r"usys\([a-zA-Z0-9_]+,([\d.-]+)%\)")
    
    with open(path, "r") as file:
        content = file.read()
        # If the external file contains analysis blocks only for specific flavours
        # (e.g. 'light' in this CDI file) avoid returning values for other
        # flavours so we don't accidentally overlay light SFs on 'c' or 'b'.
        present_flavs = set()
        for name in ("light", "charm", "heavy", "b", "c", "l"):
            if name in content:
                present_flavs.add(name)
        flav_map = {"l": "light", "c": "charm", "b": "heavy"}
        # If the file contains any flavour-specific blocks and it does not
        # include the requested flavour, return empty so caller skips overlay.
        if present_flavs:
            mapped = flav_map.get(flav, "")
            if mapped and mapped not in content:
                return [], [], []
        bins = bin_pattern.findall(content)
        for b in bins:
            pt_min = int(b[0])
            pt_max = int(b[1])
            bin_descriptor = b[2]
            bin_content = b[3]

            if not _bin_matches_wp(bin_descriptor, str(WP)):
                continue

            central_value_match = central_value_pattern.search(bin_content)
            if not central_value_match:
                continue

            central_value = float(central_value_match.group(1))
            central_percent = float(central_value_match.group(2))

            sys_percentages = [float(s) for s in sys_pattern.findall(bin_content)]
            usys_percentages = [float(u) for u in usys_pattern.findall(bin_content)]

            show_unc = getattr(args, "show_cdi_uncertainty", True)
            if show_unc:
                stat_abs = central_value * central_percent / 100.0
                syst_abs = [central_value * p / 100.0 for p in sys_percentages + usys_percentages]
                err_val = sum_in_quadrature([stat_abs] + syst_abs)
            else:
                err_val = central_value * central_percent / 100.0

            # Avoid duplicate entries for the same pt range (some CDI files list
            # both a range and a lower-only descriptor for the same WP).
            if any(e[0] == pt_min and e[1] == pt_max for e in entries):
                continue

            entries.append((pt_min, pt_max, central_value, err_val))
            
    if not entries:
        return [], [], []

    # sort by pt_min and align edges and SF arrays
    entries.sort(key=lambda x: x[0])
    edges = [int(e[0]) for e in entries]
    edges.append(int(entries[-1][1]))
    SFext = [float(e[2]) for e in entries]
    errSFext = [float(e[3]) for e in entries]

    return edges, SFext, errSFext


def CDI_pt_bins(pTcdi_list):
    """takes the pt bin from the cdi txt file
    and converts it to plotting format"""

    Pts = []
    errPts = []
    for i in range(len(pTcdi_list) - 1):
        Pts.append((pTcdi_list[i] + pTcdi_list[i + 1]) / 2)
        errPts.append((pTcdi_list[i + 1] - pTcdi_list[i]) / 2)
    return Pts, errPts


if __name__ == "__main__":
    main()
