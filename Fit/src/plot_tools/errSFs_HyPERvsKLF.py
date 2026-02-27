import smplotlib
import matplotlib.pyplot as plt
from matplotlib.ticker import FormatStrFormatter
from messages import fail, info, warn
from plot_tools.readCDI import CDI_SFs_reader
import config_tools.arguments_utils as arguments_utils
import config_tools.effmc_utils as effmc_utils
import numpy as np
import os

flav_axis = {"l": 0, "c": 1, "b": 2}
flav_colour = {"l": "plum", "c": "blueviolet", "b": "cornflowerblue"}
# version_suff = "_2040"
# version_suff = "_2040_ASIMOV"
version_suff = ""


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

    info("Producing HyPER vs KLF plots for PBCT")
    # 1. first we do the difference in SF error vs pT plot
    for WP in wps:
        info(f"Producing SFvpT for PCBT WP={WP}")
        save_figure(int(WP), args, jet_pt_bins)
    # 2. derive value of SF for 100-90 bin from the other WPs
    save_figure(int(WP), args, jet_pt_bins, doAntiSFPlot=True)


def extract_SF(filename, args, flavour, i, j, jet_pt_bins, wp=""):
    """read fit result file and return
    SF for a given pt range, with uncertainty"""
    file = open(filename, "r")
    base_name = f"SF{flavour}"
    if args.doPCBT is True:
        base_name = f"SF{flavour}_pcbt{wp}"
    for line in file:
        if f"{base_name}_{jet_pt_bins[i]}_{jet_pt_bins[j]}" in line:
            values = line.split()
            mean = float(values[1])
            error = float(values[2])
            return mean, error
    return None


def save_figure(WP, args, jet_pt_bins, doAntiSFPlot=False):
    """create a figure with a panel split in 3
    where the three flavours are compared
    and save it as png"""

    fig = plt.figure()
    gs = fig.add_gridspec(3, hspace=0)
    axs = gs.subplots(sharex=True)
    axs[2].set_xscale("log")
    axs[2].set_xlim(15, 1500)
    axs[2].set(xlabel="Jet $p_T$ [GeV]")

    PCBT_WPs = {90: "90-85", 85: "85-77", 77: "77-70", 70: "70-65", 65: "65-0"}
    gn2_label = f"Run2 140/fb, GN2v01 {PCBT_WPs[WP]}%, HyPER vs KLF"
    if doAntiSFPlot:
        gn2_label = "Run2 140/fb, GN2v01 100-90%, HyPER vs KLF"

    axs[0].set_title(gn2_label, fontsize=12)

    for flav in flav_axis.keys():
        if doAntiSFPlot is True:
            plotting_antiSF(flav, axs, args, jet_pt_bins)
        else:
            plotting(WP, flav, axs, args, jet_pt_bins)

    yticks = axs[2].get_yticklabels()
    yticks[-1].set_visible(False)
    yticks[-1].set_fontsize(5)

    which_plot = "err_HyPERvsKLF"

    plots_dir = f"{args.fit_dir}/{which_plot}"
    if not os.path.exists(plots_dir):
        os.makedirs(plots_dir)
        
    WP_err_plots_dir = f"{args.fit_dir}/{which_plot}_Plots"
    if not os.path.exists(WP_err_plots_dir):
        os.makedirs(WP_err_plots_dir)

    if doAntiSFPlot is True:
        figure_name = f"{WP_err_plots_dir}/{which_plot}_pcbt_10090{version_suff}.png"
    else:
        figure_name = f"{WP_err_plots_dir}/{which_plot}_pcbt{WP}{version_suff}.png"
    fig.savefig(figure_name, dpi=300)


def plotting(WP, flav, axs, args, jet_pt_bins):
    """get SFs and plot them in one canvas split in three"""
    SFs_HyPER, errSFs_HyPER, SFs_KLF, errSFs_KLF, Pts, errPts = get_plot_values(
        WP, flav, version_suff, args, jet_pt_bins
    )

    rel_diff = [(x - y)/y if y != 0 else 0 for x, y in zip(errSFs_HyPER, errSFs_KLF)]
    rel_diff = [x*100 for x in rel_diff]  # convert to percentage

    axs[flav_axis[flav]].errorbar(
        Pts, rel_diff, xerr=errPts, fmt="o", color=flav_colour[flav], label=""
    )

    axs[flav_axis[flav]].axhline(y=0, color="salmon", linestyle="--")
    axs[flav_axis[flav]].yaxis.set_major_formatter(FormatStrFormatter("%.1f"))
    axs[flav_axis[flav]].set(ylabel=f"{flav}-jets [%]")
    axs[flav_axis[flav]].set_ylim(-50, 50)


def plotting_antiSF(flav, axs, args, jet_pt_bins):
    """get SFs and plot them in one canvas split in three"""

    Pts = []
    errPts = []

    SFs_wp_dic_HyPER = {}
    errSFs_wp_dic_HyPER = {}
    effmc_wp_dic_HyPER = {}
    SFs_wp_dic_KLF = {}
    errSFs_wp_dic_KLF = {}
    effmc_wp_dic_KLF = {}
    for WP in args.working_points["wp"]:
        WP = int(WP)
        SFs_wp_HyPER, errSFs_wp_HyPER, SFs_wp_KLF, errSFs_wp_KLF, Pts, errPts = get_plot_values(
            WP, flav, version_suff, args, jet_pt_bins
        )
        SFs_wp_dic_HyPER[str(WP)] = np.array([float(sf) for sf in SFs_wp_HyPER])
        errSFs_wp_dic_HyPER[str(WP)] = np.array([float(esf) for esf in errSFs_wp_HyPER])
        effMC_pt_HyPER = []
        SFs_wp_dic_KLF[str(WP)] = np.array([float(sf) for sf in SFs_wp_KLF])
        errSFs_wp_dic_KLF[str(WP)] = np.array([float(esf) for esf in errSFs_wp_KLF])
        effMC_pt_KLF = []
        for i in range(len(jet_pt_bins) - 1):
            result_HyPER = extract_effMC_PCBT(args, flav, i, i + 1, jet_pt_bins, str(WP), "HyPER")
            result_KLF = extract_effMC_PCBT(args, flav, i, i + 1, jet_pt_bins, str(WP), "KLF")
            effMC_pt_HyPER.append(float(result_HyPER))
            effMC_pt_KLF.append(float(result_KLF))
        effmc_wp_dic_HyPER[str(WP)] = np.array(effMC_pt_HyPER)
        effmc_wp_dic_KLF[str(WP)] = np.array(effMC_pt_KLF)

    effMCfail_HyPER = np.ones(len(effmc_wp_dic_HyPER["90"]))
    effMCfail_KLF = np.ones(len(effmc_wp_dic_KLF["90"]))
    for eff_val in effmc_wp_dic_HyPER.values():
        effMCfail_HyPER = effMCfail_HyPER - eff_val
    for eff_val in effmc_wp_dic_KLF.values():
        effMCfail_KLF = effMCfail_KLF - eff_val
    SFs_HyPER = np.ones(len(effmc_wp_dic_HyPER["90"]))
    SFs_KLF = np.ones(len(effmc_wp_dic_KLF["90"]))
    for workp in SFs_wp_dic_HyPER.keys():
        SFs_HyPER = SFs_HyPER - SFs_wp_dic_HyPER[workp] * effmc_wp_dic_HyPER[workp]
    for workp in SFs_wp_dic_KLF.keys():
        SFs_KLF = SFs_KLF - SFs_wp_dic_KLF[workp] * effmc_wp_dic_KLF[workp]
    SFs_HyPER = SFs_HyPER / effMCfail_HyPER
    SFs_KLF = SFs_KLF / effMCfail_KLF
    errSFs_HyPER = np.zeros(len(effmc_wp_dic_HyPER["90"]))
    errSFs_KLF = np.zeros(len(effmc_wp_dic_KLF["90"]))
    for workp in SFs_wp_dic_HyPER.keys():
        errSFs_HyPER = errSFs_HyPER + np.power(
            errSFs_wp_dic_HyPER[workp] / SFs_wp_dic_HyPER[workp], 2
        )
    errSFs_HyPER = SFs_HyPER * np.sqrt(errSFs_HyPER)
    for workp in SFs_wp_dic_KLF.keys():
        errSFs_KLF = errSFs_KLF + np.power(
            errSFs_wp_dic_KLF[workp] / SFs_wp_dic_KLF[workp], 2
        )
    errSFs_KLF = SFs_KLF * np.sqrt(errSFs_KLF)

    rel_diff = [(x - y) / y if y != 0 else 0 for x, y in zip(errSFs_HyPER, errSFs_KLF)]
    rel_diff = [x*100 for x in rel_diff]  # convert to percentage

    axs[flav_axis[flav]].errorbar(
        Pts, rel_diff, xerr=errPts, fmt="o", color=flav_colour[flav], label=""
    )

    axs[flav_axis[flav]].axhline(y=0, color="salmon", linestyle="--")

    axs[flav_axis[flav]].yaxis.set_major_formatter(FormatStrFormatter("%.1f"))
    axs[flav_axis[flav]].set(ylabel=f"{flav}-jets [%]")
    axs[flav_axis[flav]].set_ylim(-50, 50)


def get_plot_values(WP, flav, version_suff, args, jet_pt_bins):
    """return SF vs Pt for give flavour with their uncertainty"""
    SFs_HyPER = []
    errSFs_HyPER = []
    SFs_KLF = []
    errSFs_KLF = []
    Pts = []
    errPts = []
    for i in range(len(jet_pt_bins) - 1):
        if args.doPCBT is True:
            filename_HyPER = f"{args.fit_dir}/SIM_CAL_GN2v01_PCBT_HyPER{version_suff}/Fits/SIM_CAL_GN2v01_PCBT_HyPER{version_suff}.txt"
            result_HyPER = extract_SF(filename_HyPER, args, flav, i, i + 1, jet_pt_bins, str(WP))
            filename_KLF = f"{args.fit_dir}/SIM_CAL_GN2v01_PCBT_KLF{version_suff}/Fits/SIM_CAL_GN2v01_PCBT_KLF{version_suff}.txt"
            result_KLF = extract_SF(filename_KLF, args, flav, i, i + 1, jet_pt_bins, str(WP))
        else:
            filename = f"{args.fit_dir}/SIM_CAL_GN2v01{WP}{version_suff}/Fits/SIM_CAL_GN2v01{WP}{version_suff}.txt"
            result = extract_SF(filename, args, flav, i, i + 1, jet_pt_bins)
        if result_HyPER is not None and result_KLF is not None:
            mean_HyPER, error_HyPER = result_HyPER
            mean_KLF, error_KLF = result_KLF
            SFs_HyPER.append(mean_HyPER)
            errSFs_HyPER.append(error_HyPER)
            SFs_KLF.append(mean_KLF)
            errSFs_KLF.append(error_KLF)
            Pts.append((jet_pt_bins[i] + jet_pt_bins[i + 1]) / 2)
            errPts.append((jet_pt_bins[i + 1] - jet_pt_bins[i]) / 2)
        else:
            fail("value not found in the file.")
    return SFs_HyPER, errSFs_HyPER, SFs_KLF, errSFs_KLF, Pts, errPts



def extract_effMC_PCBT(args, flavour, i, j, jet_pt_bins, wp, reco_alg):
    """read effMC for PCBT from input file
    for a given flavour and pt range"""
    # not sure if I like this as I would like to make sure the effMC is the same as in the fit
    # ideally one should check that the effmc from this method and in the workspace are the same
    effmc, _ = effmc_utils.get_mc_eff_pt_sim(
        flavour, args, wp, jet_pt_bins[i], jet_pt_bins[j], reco_alg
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


if __name__ == "__main__":
    main()
