import smplotlib
import matplotlib.pyplot as plt
from matplotlib.ticker import FormatStrFormatter
from matplotlib.lines import Line2D
from matplotlib.legend_handler import HandlerTuple
from messages import fail, info, warn
import config_tools.arguments_utils as arguments_utils
import config_tools.effmc_utils as effmc_utils
import numpy as np
import os
import json
from pathlib import Path

flav_axis = {"l": 0, "c": 1, "b": 2}
flav_colour = {"l": "plum", "c": "blueviolet", "b": "cornflowerblue"}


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

    json_dic = {}

    info("Producing SF plots for PBCT")
    # 1. first we do the SF vs pT plot
    for WP in wps:
        info(f"Producing SFvpT for PCBT WP={WP}")
        save_figure(int(WP), args, jet_pt_bins, json_dic=json_dic)
    # 2. derive value of SF for 100-90 bin from the other WPs
    save_figure(int(WP), args, jet_pt_bins, doAntiSFPlot=True, json_dic=json_dic)

    # 3. save the residuals in a json file
    fit_subDir = f"{args.fit_dir}/SIM_CAL_GN2v01_PCBT_{args.reco_alg}_{args.fit_name}_altMC"
    SF_plots_dir = f"{fit_subDir}/SFsPlots_truthVSfit"
    json_file_name = f"{SF_plots_dir}/residuals.json"
    with open(json_file_name, "w") as json_file:
        json.dump(json_dic, json_file, indent=4)

#TO DO: those functions should be shared with all_in_one_scale_factor.py to avoid duplicating code
def extract_SF(filename, args, flavour, i, j, jet_pt_bins, wp=""):
    """read fit result file and return
    SF for a given pt range, with uncertainty"""
    file = open(filename, "r")
    base_name = f"SF{flavour}_pcbt{wp}"
    for line in file:
        if f"{base_name}_{jet_pt_bins[i]}_{jet_pt_bins[j]}" in line:
            values = line.split()
            mean = float(values[1])
            error = float(values[2])
            return mean, error
    return None


def save_figure(WP, args, jet_pt_bins, doAntiSFPlot=False, json_dic=None):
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
    if args.isRun2:
        RunNb = 2
    else:        
        RunNb = 3
    gn2_label = f"Run{RunNb} 140/fb, GN2v01 {PCBT_WPs[WP]}%, {args.reco_alg}"
    if doAntiSFPlot:
        gn2_label = f"Run{RunNb} 140/fb, GN2v01 100-90%, {args.reco_alg}"

    axs[0].set_title(gn2_label, fontsize=12)

    for flav in flav_axis.keys():
        if doAntiSFPlot is True:
            plotting_antiSF(flav, axs, args, jet_pt_bins, json_dic=json_dic)
        else:
            plotting(WP, flav, axs, args, jet_pt_bins, json_dic=json_dic)


    yticks = axs[2].get_yticklabels()
    yticks[-1].set_visible(False)
    yticks[-1].set_fontsize(5)

    which_plot = "scale_factor"
    if args.doEffPlot:
        which_plot = "eff"

    fit_subDir = f"{args.fit_dir}/SIM_CAL_GN2v01_PCBT_{args.reco_alg}_{args.fit_name}_altMC"

    SF_plots_dir = f"{fit_subDir}/SFsPlots_truthVSfit"
    if not os.path.exists(SF_plots_dir):
        os.makedirs(SF_plots_dir)

    if doAntiSFPlot is True:
        figure_name = f"{SF_plots_dir}/{which_plot}_pcbt_10090.png"
    else:
        figure_name = f"{SF_plots_dir}/{which_plot}_pcbt{WP}.png"
    fig.savefig(figure_name, dpi=300)


def plotting(WP, flav, axs, args, jet_pt_bins, json_dic):
    """get SFs and plot them in one canvas split in three"""
    SFs, errSFs, Pts, errPts = get_plot_values(
        WP, flav, args, jet_pt_bins
    )

    effMC, err_effMC = get_effMC_values(WP, flav, args, jet_pt_bins)
    eff_Herwig, err_eff_Herwig = get_effMC_H7_values(WP, flav, args, jet_pt_bins)

    truth_SFs = [eff_Herwig / eff_Pythia for eff_Herwig, eff_Pythia in zip(eff_Herwig, effMC)]
    err_truth_SFs = [np.sqrt((err_eff_Herwig / eff_Pythia)**2 + (eff_Herwig * err_eff_Pythia / eff_Pythia**2)**2) for eff_Herwig, err_eff_Herwig, eff_Pythia, err_eff_Pythia in zip(eff_Herwig, err_eff_Herwig, effMC, err_effMC)]

    axs[flav_axis[flav]].errorbar(
        Pts, SFs, xerr=errPts, yerr=errSFs, fmt="o", color=flav_colour[flav], label=""
    )

    print(f"Truth SFs for WP {WP} {flav}-jets: {truth_SFs}")

    axs[flav_axis[flav]].errorbar(
        Pts,
        truth_SFs,
        xerr=errPts,
        yerr=err_truth_SFs,
        fmt="o",
        mfc="none",
        color="black",
        label="",
    )

    axs[flav_axis[flav]].axhline(y=1, color="salmon", linestyle="--")
    axs[flav_axis[flav]].yaxis.set_major_formatter(FormatStrFormatter("%.2f"))
    which_plot = "SF"

    axs[flav_axis[flav]].set(ylabel=f"{flav}-jets {which_plot}")

    #Put residual between truth and fit in json dic
    if flav not in json_dic:
        json_dic[flav] = {}
    if WP not in json_dic[flav]:
        json_dic[flav][WP] = {}
    for i, (pt_bin, sf, err_sf, truth_sf, err_truth_sf) in enumerate(zip(Pts, SFs, errSFs, truth_SFs, err_truth_SFs)):
        pt_bin_str = f"{jet_pt_bins[i]}_{jet_pt_bins[i+1]}"
        residual = abs(sf - truth_sf)
        err_residual = np.sqrt(err_sf**2 + err_truth_sf**2)
        json_dic[flav][WP][pt_bin_str] = {"residual_abs": residual, "err_residual": err_residual}

    #Add the legend
    fit_sf_handles = (
        Line2D([0], [0], marker='o', linestyle='None',
            color=flav_colour['l']),
        Line2D([0], [0], marker='o', linestyle='None',
            color=flav_colour['c']),
        Line2D([0], [0], marker='o', linestyle='None',
            color=flav_colour['b']),
    )

    truth_sf_handle = Line2D(
        [0], [0],
        marker='o',
        linestyle='None',
        color='black',
        markerfacecolor='none'
    )
    

    ms = 5       
    fs = 12

    leg = axs[0].legend(
        handles=[fit_sf_handles, truth_sf_handle],
        labels=["Fit SFs", "Truth SFs"],
        handler_map={tuple: HandlerTuple(ndivide=None)},
        loc="upper right",
        frameon=True,
        facecolor="white",
        framealpha=1.0,
        edgecolor="black",
        fontsize=fs,
    )


def plotting_antiSF(flav, axs, args, jet_pt_bins, json_dic):
    """get SFs and plot them in one canvas split in three"""

    Pts = []
    errPts = []

    SFs_wp_dic = {}
    errSFs_wp_dic = {}
    effmc_wp_dic = {}
    effaltMC_wp_dic = {}
    errEffmc_wp_dic = {}
    errEffaltMC_wp_dic = {}

    for WP in args.working_points["wp"]:
        WP = int(WP)

        #Getting fit values
        SFs_wp, errSFs_wp, Pts, errPts = get_plot_values(
            WP, flav, args, jet_pt_bins
        )

        SFs_wp_dic[str(WP)] = np.array([float(sf) for sf in SFs_wp])
        errSFs_wp_dic[str(WP)] = np.array([float(esf) for esf in errSFs_wp])
        
        effMC_pt = []
        effaltMC_pt = []
        err_effMC_pt = []
        err_effaltMC_pt = []
        for i in range(len(jet_pt_bins) - 1):
            eff_Pythia, err_eff_Pythia = extract_effMC_PCBT(args, flav, i, i + 1, jet_pt_bins, str(WP))
            eff_Herwig, err_eff_Herwig = extract_effMC_H7(args, flav, i, i + 1, jet_pt_bins, str(WP))
            effMC_pt.append(float(eff_Pythia))
            effaltMC_pt.append(float(eff_Herwig))
            err_effMC_pt.append(float(err_eff_Pythia))
            err_effaltMC_pt.append(float(err_eff_Herwig))
        effmc_wp_dic[str(WP)] = np.array(effMC_pt)
        effaltMC_wp_dic[str(WP)] = np.array(effaltMC_pt)
        errEffmc_wp_dic[str(WP)] = np.array(err_effMC_pt)
        errEffaltMC_wp_dic[str(WP)] = np.array(err_effaltMC_pt)


    effMCfail = np.ones(len(effmc_wp_dic["90"]))
    effaltMCfail = np.ones(len(effaltMC_wp_dic["90"]))
    for eff_val in effmc_wp_dic.values():
        effMCfail = effMCfail - eff_val
    for eff_val in effaltMC_wp_dic.values():
        effaltMCfail = effaltMCfail - eff_val

    truth_SFs = [eff_Herwig / eff_Pythia for eff_Herwig, eff_Pythia in zip(effaltMCfail, effMCfail)]

    SFs = np.ones(len(effmc_wp_dic["90"]))
    errSFs = np.zeros(len(effmc_wp_dic["90"]))

    err_effMCfail = np.zeros(len(effMCfail))
    err_effaltMCfail = np.zeros(len(effaltMCfail))

    for workp in SFs_wp_dic.keys():
        SFs = SFs - SFs_wp_dic[workp] * effmc_wp_dic[workp]
        weight = effmc_wp_dic[workp] / effMCfail
        errSFs += (weight * errSFs_wp_dic[workp])**2

        err_effMCfail     += errEffmc_wp_dic[workp]**2
        err_effaltMCfail  += errEffaltMC_wp_dic[workp]**2
    
    SFs = SFs / effMCfail    
    errSFs = np.sqrt(errSFs)
    err_effMCfail = np.sqrt(err_effMCfail)
    err_effaltMCfail = np.sqrt(err_effaltMCfail)


    err_truth_SFs = truth_SFs * np.sqrt(
        (err_effaltMCfail / effaltMCfail)**2 +
        (err_effMCfail     / effMCfail)**2
    )

    axs[flav_axis[flav]].errorbar(
        Pts, SFs, xerr=errPts, yerr=errSFs, fmt="o", color=flav_colour[flav], label=""
    )

    print(f"Truth 90-100 SFs for {flav}-jets: {truth_SFs}")

    axs[flav_axis[flav]].errorbar(
        Pts,
        truth_SFs,
        xerr=errPts,
        yerr=err_truth_SFs,
        fmt="o",
        mfc="none",
        color="black",
        label="",
    )

    axs[flav_axis[flav]].axhline(y=1, color="salmon", linestyle="--")

    axs[flav_axis[flav]].yaxis.set_major_formatter(FormatStrFormatter("%.2f"))
    which_plot = "SF"
    axs[flav_axis[flav]].set(ylabel=f"{flav}-jets {which_plot}")

    #Save to json
    if flav not in json_dic:
        json_dic[flav] = {}
    if "100" not in json_dic[flav]:
        json_dic[flav]["100"] = {}
    for i, (pt_bin, sf, err_sf, truth_sf, err_truth_sf) in enumerate(zip(Pts, SFs, errSFs, truth_SFs, err_truth_SFs)):
        pt_bin_str = f"{jet_pt_bins[i]}_{jet_pt_bins[i+1]}"
        residual = abs(sf - truth_sf)
        err_residual = np.sqrt(err_sf**2 + err_truth_sf**2)
        json_dic[flav]["100"][pt_bin_str] = {"residual_abs": residual, "err_residual": err_residual}

    #Add the legend
    fit_sf_handles = (
        Line2D([0], [0], marker='o', linestyle='None',
            color=flav_colour['l']),
        Line2D([0], [0], marker='o', linestyle='None',
            color=flav_colour['c']),
        Line2D([0], [0], marker='o', linestyle='None',
            color=flav_colour['b']),
    )

    truth_sf_handle = Line2D(
        [0], [0],
        marker='o',
        linestyle='None',
        color='black',
        markerfacecolor='none'
    )
    

    ms = 5       
    fs = 12

    leg = axs[0].legend(
        handles=[fit_sf_handles, truth_sf_handle],
        labels=["Fit SFs", "Truth SFs"],
        handler_map={tuple: HandlerTuple(ndivide=None)},
        loc="upper right",
        frameon=True,
        facecolor="white",
        framealpha=1.0,
        edgecolor="black",
        fontsize=fs,
    )

    


def extract_SF(filename, args, flavour, i, j, jet_pt_bins, wp=""):
    """read fit result file and return
    SF for a given pt range, with uncertainty"""
    file = open(filename, "r")
    base_name = f"SF{flavour}_pcbt{wp}"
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
        filename = f"{args.fit_dir}/SIM_CAL_GN2v01_PCBT_{args.reco_alg}_{args.fit_name}_altMC/Fits/SIM_CAL_GN2v01_PCBT_{args.reco_alg}_{args.fit_name}_altMC.txt"
        result = extract_SF(filename, args, flav, i, i + 1, jet_pt_bins, str(WP))
        
        if result is not None:
            mean, error = result
            SFs.append(mean)
            errSFs.append(error)
            Pts.append((jet_pt_bins[i] + jet_pt_bins[i + 1]) / 2)
            errPts.append((jet_pt_bins[i + 1] - jet_pt_bins[i]) / 2)
        else:
            fail("value not found in the file.")
    return SFs, errSFs, Pts, errPts

#This function is a dummy for testing purposes
# def get_plot_values(WP, flav, args, jet_pt_bins):
#     """Testing version: return dummy SFs and fixed Pts"""
#     n_bins = len(jet_pt_bins) - 1

#     SFs = [1.0] * n_bins
#     errSFs = [0.0] * n_bins
#     Pts = [40.0 if i == 0 else 230.0 for i in range(n_bins)]
#     errPts = [0.0] * n_bins

#     return SFs, errSFs, Pts, errPts

def get_effMC_H7_values(WP, flav, args, jet_pt_bins):
    """return Herwig7 effMC for ttbar_herwig7 file"""
    eff_MC = []
    err_eff_MC = []
    for i in range(len(jet_pt_bins) - 1):
        result, err_result = extract_effMC_H7(args, flav, i, i + 1, jet_pt_bins, str(WP))
        if result is not None:
            eff_MC.append(result)
            err_eff_MC.append(err_result)
        else:
            warn("eff_MC value NOT found")
    return eff_MC, err_eff_MC


def get_effMC_values(WP, flav, args, jet_pt_bins):
    """return effMC as extracted from workspace"""
    eff_MC = []
    err_eff_MC = []
    for i in range(len(jet_pt_bins) - 1):
        result, err_result = extract_effMC_PCBT(args, flav, i, i + 1, jet_pt_bins, str(WP))
        if result is not None:
            eff_MC.append(result)
            err_eff_MC.append(err_result)
        else:
            warn("eff_MC value NOT found")
    return eff_MC, err_eff_MC


def extract_effMC_H7(args, flavour, i, j, jet_pt_bins, wp):
    """read H7 effMC for PCBT from input file
    for a given flavour and pt range"""
    # not sure if I like this as I would like to make sure the effMC is the same as in the fit
    # ideally one should check that the effmc from this method and in the workspace are the same
    effmc, err_eff = effmc_utils.get_mc_eff_pt_sim(
        flavour, args, wp, jet_pt_bins[i], jet_pt_bins[j], isHerwig=True
    )
    return float(effmc), float(err_eff)


def extract_effMC_PCBT(args, flavour, i, j, jet_pt_bins, wp):
    """read effMC for PCBT from input file
    for a given flavour and pt range"""
    # not sure if I like this as I would like to make sure the effMC is the same as in the fit
    # ideally one should check that the effmc from this method and in the workspace are the same
    effmc, err_eff = effmc_utils.get_mc_eff_pt_sim(
        flavour, args, wp, jet_pt_bins[i], jet_pt_bins[j]
    )
    return float(effmc), float(err_eff)

if __name__ == "__main__":
    main()
