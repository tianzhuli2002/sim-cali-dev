import smplotlib
import matplotlib.pyplot as plt
from matplotlib.ticker import FormatStrFormatter
from messages import fail, info, warn
from plot_tools.readCDI import CDI_SFs_reader
import config_tools.arguments_utils as arguments_utils
import config_tools.effmc_utils as effmc_utils
import numpy as np
import os
import re

flav_axis = {"l": 0, "c": 1, "b": 2}
flav_colour = {"l": "plum", "c": "blueviolet", "b": "cornflowerblue"}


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
    
    # Construct the config file path based on generator convention.
    config_dir = getattr(args, "config_dir", "")
    if not config_dir:
        return None
    
    # For PCBT fits, config_dir gets appended with _pcbt
    if getattr(args, "doPCBT", False) and not config_dir.endswith("_pcbt"):
        config_dir = config_dir + "_pcbt"
    
    reco_alg = getattr(args, "reco_alg", "HyPER")
    config_file = f"{config_dir}/config_PCBT_{reco_alg}_{fit_name}.config"
    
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

    jet_pt_bins = []
    for ptrange in args.jet_pt:
        jet_pt_bins.append(args.jet_pt[ptrange][0])
    jet_pt_bins.append(args.jet_pt[list(args.jet_pt)[-1]][1])

    wps = args.working_points["wp"]

    if args.doPCBT:
        info("Producing SF plots for PBCT")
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
    gn2_label = f"Run2 140/fb, GN2v01, Jet $p_T$ = {pt_bin_lo}-{pt_bin_hi} [GeV]"
    axs[0].set_title(gn2_label, fontsize=12)

    for flav in flav_axis.keys():
        plotting_PCBTSF_pt(flav, axs, args, jet_pt_bin)

    yticks = axs[2].get_yticklabels()
    yticks[-1].set_visible(False)
    yticks[-1].set_fontsize(5)

    which_plot = "scale_factor"
    if args.doEffPlot:
        which_plot = "eff"

    if args.fitasimov is True:
        fit_subDir = f"{args.fit_dir}/SIM_CAL_GN2v01_PCBT_{args.reco_alg}_{args.fit_name}_Asimov"
    elif args.fitherwig is True:
        fit_subDir = f"{args.fit_dir}/SIM_CAL_GN2v01_PCBT_{args.reco_alg}_{args.fit_name}_altMC"
    else:
        fit_subDir = f"{args.fit_dir}/SIM_CAL_GN2v01_PCBT_{args.reco_alg}_{args.fit_name}"

    SF_plots_dir = f"{fit_subDir}/SFsPlots"
    if not os.path.exists(SF_plots_dir):
        os.makedirs(SF_plots_dir)

    WP_SF_plots_dir = f"{fit_subDir}/SFsPlots/PCBT_PTBIN{str(jet_pt_bin)}_{args.reco_alg}"
    if not os.path.exists(WP_SF_plots_dir):
        os.makedirs(WP_SF_plots_dir)

    figure_name = (
        f"{WP_SF_plots_dir}/{which_plot}_pcbt_{str(jet_pt_bin)}.png"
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

    if args.fitasimov is True:
        filename = f"{args.fit_dir}/SIM_CAL_GN2v01_PCBT_{args.reco_alg}_{args.fit_name}_Asimov/Fits/SIM_CAL_GN2v01_PCBT_{args.reco_alg}_{args.fit_name}_Asimov.txt"
    elif args.fitherwig is True:
        filename = f"{args.fit_dir}/SIM_CAL_GN2v01_PCBT_{args.reco_alg}_{args.fit_name}_altMC/Fits/SIM_CAL_GN2v01_PCBT_{args.reco_alg}_{args.fit_name}_altMC.txt"
    else:
        filename = f"{args.fit_dir}/SIM_CAL_GN2v01_PCBT_{args.reco_alg}_{args.fit_name}/Fits/SIM_CAL_GN2v01_PCBT_{args.reco_alg}_{args.fit_name}.txt"
    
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
        gn2_label = f"Run2 140/fb, GN2v01 {PCBT_WPs[WP]}%, {args.reco_alg}"
        if doAntiSFPlot:
            gn2_label = f"Run2 140/fb, GN2v01 100-90%, {args.reco_alg}"
    else:
        gn2_label = f"Run2 140/fb, GN2v01 {WP}%, {args.reco_alg}"
    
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

    which_plot = "scale_factor"
    if args.doEffPlot:
        which_plot = "eff"

    if args.fitasimov is True:
        fit_subDir = f"{args.fit_dir}/SIM_CAL_GN2v01_PCBT_{args.reco_alg}_{args.fit_name}_Asimov"
    elif args.fitherwig is True:
        fit_subDir = f"{args.fit_dir}/SIM_CAL_GN2v01_PCBT_{args.reco_alg}_{args.fit_name}_altMC"
    else:
        fit_subDir = f"{args.fit_dir}/SIM_CAL_GN2v01_PCBT_{args.reco_alg}_{args.fit_name}"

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
        figure_name = f"{WP_SF_plots_dir}/{which_plot}_pcbt_10090{flavor_suffix}.png"
    elif doAntiSFPlot is False and args.doPCBT is True:
        figure_name = f"{WP_SF_plots_dir}/{which_plot}_pcbt{WP}{flavor_suffix}.png"
    else:
        figure_name = f"{WP_SF_plots_dir}/{which_plot}_{WP}{flavor_suffix}.png"
    fig.savefig(figure_name, dpi=300)
    plt.close(fig)


def plotting(WP, flav, axs, args, jet_pt_bins):
    """get SFs and plot them in one canvas split in three"""
    SFs, errSFs, Pts, errPts = get_plot_values(
        WP, flav, args, jet_pt_bins
    )
    effMC = get_effMC_values(WP, flav, args, jet_pt_bins)
    if args.fitherwig:
        #TO DO: indicate somewhere that fitHerwig=true leads to the efficiency being computed from Herwig, this is not obvious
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
        ax.errorbar(
            CDIPts,
            SFCDI,
            xerr=errCDIPts,
            yerr=errSFCDI,
            fmt="s",
            mfc="none",
            color="red",
            label="CDI",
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
            result = extract_effMC_PCBT(args, flav, i, i + 1, jet_pt_bins, str(WP))
            effMC_pt.append(float(result))
        effmc_wp_dic[str(WP)] = np.array(effMC_pt)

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
    file = open(filename, "r")
    base_name = f"SF{flavour}"
    if args.doPCBT is True:
        wp_eff = _effective_pcbt_wp_for_sf_lookup(args, flavour, wp)
        base_name = f"SF{flavour}_pcbt{wp_eff}"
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
    for i in range(len(jet_pt_bins) - 1):
        if args.doPCBT is True:
            if args.fitasimov is True:
                filename = f"{args.fit_dir}/SIM_CAL_GN2v01_PCBT_{args.reco_alg}_{args.fit_name}_Asimov/Fits/SIM_CAL_GN2v01_PCBT_{args.reco_alg}_{args.fit_name}_Asimov.txt"
            elif args.fitherwig is True:
                filename = f"{args.fit_dir}/SIM_CAL_GN2v01_PCBT_{args.reco_alg}_{args.fit_name}_altMC/Fits/SIM_CAL_GN2v01_PCBT_{args.reco_alg}_{args.fit_name}_altMC.txt"
            else:
                filename = f"{args.fit_dir}/SIM_CAL_GN2v01_PCBT_{args.reco_alg}_{args.fit_name}/Fits/SIM_CAL_GN2v01_PCBT_{args.reco_alg}_{args.fit_name}.txt"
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
    effmc, _ = effmc_utils.get_mc_eff_pt_sim(
        flavour, args, wp, jet_pt_bins[i], jet_pt_bins[j]
    )
    return float(effmc)


def extract_effMC_PCBT(args, flavour, i, j, jet_pt_bins, wp):
    """read effMC for PCBT from input file
    for a given flavour and pt range"""
    # not sure if I like this as I would like to make sure the effMC is the same as in the fit
    # ideally one should check that the effmc from this method and in the workspace are the same
    effmc, _ = effmc_utils.get_mc_eff_pt_sim(
        flavour, args, wp, jet_pt_bins[i], jet_pt_bins[j]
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
