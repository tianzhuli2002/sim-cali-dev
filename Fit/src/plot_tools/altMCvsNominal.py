import smplotlib
import matplotlib.pyplot as plt
from matplotlib.ticker import FormatStrFormatter
from matplotlib.lines import Line2D
from messages import fail, info, warn
import config_tools.arguments_utils as arguments_utils
import config_tools.effmc_utils as effmc_utils
import numpy as np
import os
import copy
import re

flav_axis = {"l": 0, "c": 1, "b": 2}
flav_colour = {"l": "plum", "c": "blueviolet", "b": "cornflowerblue"}
colour_nom = "tab:blue"
colour_alt = "tab:orange"
colour_truth = "black"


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


def _pcbt_wp_for_truth_eff(args, wp):
    """Return the WP label used for truth-efficiency extraction.

    Truth efficiencies should use the actual WP binning, independent of any
    merged fit parameters.
    """

    if not getattr(args, "doPCBT", False):
        return str(wp)
    return str(wp)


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


def _fit_subdir(args, fit_name: str, variant: str) -> str:
    base = f"{args.fit_dir}/SIM_CAL_GN2v01_PCBT_{args.reco_alg}_{fit_name}"
    if variant == "altMC":
        return base + ""
    if variant == "nominal":
        return base
    raise ValueError(f"Unknown fit variant: {variant}")


def _fit_result_txt(args, fit_name: str, variant: str) -> str:
    subdir = _fit_subdir(args, fit_name, variant)
    suffix = "" if variant == "altMC" else ""
    return f"{subdir}/Fits/SIM_CAL_GN2v01_PCBT_{args.reco_alg}_{fit_name}{suffix}.txt"


def _resolve_nominal_fit_name(args) -> str | None:
    """Return nominal fit_name if available, else None.

    Priority:
    1) settings-provided `nominal_fit_name`
    2) heuristic replacement of 'powheg' -> 'nominal' if that directory exists
    """
    if getattr(args, "plot_nominal_fit", True) is False:
        return None

    explicit = getattr(args, "nominal_fit_name", None)
    if explicit:
        return explicit

    explicit_dir = getattr(args, "nominal_fit_dir", None)
    if explicit_dir:
        # Accept either a full path or a directory name under fit_dir
        nominal_dirname = os.path.basename(explicit_dir.rstrip("/"))
        prefix = f"SIM_CAL_GN2v01_PCBT_{args.reco_alg}_"
        if nominal_dirname.startswith(prefix):
            # Directory is e.g. SIM_CAL_GN2v01_PCBT_HyPER_<fit_name>
            fit_name_from_dir = nominal_dirname[len(prefix) :]
            if os.path.isdir(_fit_subdir(args, fit_name_from_dir, "nominal")):
                return fit_name_from_dir
        else:
            # User might have passed just the fit_name
            if os.path.isdir(_fit_subdir(args, nominal_dirname, "nominal")):
                return nominal_dirname

        warn(
            f"Could not resolve nominal fit from nominal_fit_dir='{explicit_dir}'. "
            "Expected a directory like SIM_CAL_GN2v01_PCBT_<reco_alg>_<fit_name> or a fit_name."
        )

    fit_name = getattr(args, "fit_name", "")
    if not fit_name:
        return None

    candidates = []
    if "powheg" in fit_name:
        candidates.append(fit_name.replace("powheg", "nominal"))
        candidates.append(fit_name.replace("_powheg", ""))
    if "MadGraph" in fit_name:
        candidates.append(fit_name.replace("MadGraph", "nominal"))
        candidates.append(fit_name.replace("MadGraph", "Nominal"))
        candidates.append(fit_name.replace("_MadGraph", ""))

    for cand in candidates:
        if os.path.isdir(_fit_subdir(args, cand, "nominal")):
            return cand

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

    nominal_fit_name = _resolve_nominal_fit_name(args)
    if nominal_fit_name is None:
        warn(
            "No nominal fit found for comparison. "
            "To overlay nominal-fit SFs, add `nominal_fit_name = <your_nominal_fit>` "
            "to the [defaults] section of your settings.ini."
        )

    info("Producing SF plots for PBCT")
    # 1. first we do the SF vs pT plot
    for WP in wps:
        info(f"Producing SFvpT for PCBT WP={WP}")
        save_figure(int(WP), args, jet_pt_bins, nominal_fit_name=nominal_fit_name)
    # 2. derive value of SF for 100-90 bin from the other WPs
    save_figure(int(WP), args, jet_pt_bins, doAntiSFPlot=True, nominal_fit_name=nominal_fit_name)


def save_figure(WP, args, jet_pt_bins, doAntiSFPlot=False, nominal_fit_name=None):
    """create a figure with a panel split in 3
    where the three flavours are compared
    and save it as png"""

    fig = plt.figure()
    gs = fig.add_gridspec(3, hspace=0)
    axs = gs.subplots(sharex=True)
    # Leave room on the right for an external legend
    fig.subplots_adjust(right=0.78)
    axs[2].set_xscale("log")
    axs[2].set_xlim(15, 1500)
    axs[2].set(xlabel="Jet $p_T$ [GeV]")

    PCBT_WPs = {90: "90-85", 85: "85-77", 77: "77-70", 70: "70-65", 65: "65-0"}
    gn2_label = f"Run3 166/fb, GN2v01 {PCBT_WPs[WP]}%"
        #gn2_label = f"Run2 140/fb, GN2v01 {PCBT_WPs[WP]}%, {args.reco_alg}"
    if doAntiSFPlot:
        gn2_label = f"Run3 166/fb, GN2v01 100-90%"
        #gn2_label = f"Run3 166/fb, GN2v01 {PCBT_WPs[WP]}%"
        #gn2_label = f"Run2 140/fb, GN2v01 {PCBT_WPs[WP]}%, {args.reco_alg}"

    axs[0].set_title(gn2_label, fontsize=12)

    for flav in flav_axis.keys():
        if doAntiSFPlot is True:
            plotting_antiSF(flav, axs, args, jet_pt_bins, nominal_fit_name=nominal_fit_name)
        else:
            plotting(WP, flav, axs, args, jet_pt_bins, nominal_fit_name=nominal_fit_name)

    yticks = axs[2].get_yticklabels()
    yticks[-1].set_visible(False)
    yticks[-1].set_fontsize(5)

    which_plot = "scale_factor"
    if args.doEffPlot:
        which_plot = "eff"

    fit_subDir = _fit_subdir(args, args.fit_name, "altMC")

    SF_plots_dir = f"{fit_subDir}/SFsPlots_truthVSfit"
    if not os.path.exists(SF_plots_dir):
        os.makedirs(SF_plots_dir)

    compare_tag = "_nomVsAlt" if nominal_fit_name else ""
    if doAntiSFPlot is True:
        figure_name = f"{SF_plots_dir}/{which_plot}_pcbt_10090{compare_tag}.png"
    else:
        figure_name = f"{SF_plots_dir}/{which_plot}_pcbt{WP}{compare_tag}.png"
    fig.savefig(figure_name, dpi=300, bbox_inches="tight")


def plotting(WP, flav, axs, args, jet_pt_bins, nominal_fit_name=None):
    """get SFs and plot them in one canvas split in three"""
    alt_SFs, alt_errSFs, Pts, errPts = get_plot_values(
        WP, flav, args, jet_pt_bins, fit_name=args.fit_name, variant="altMC"
    )

    nom_SFs = None
    nom_errSFs = None
    if nominal_fit_name:
        nom_SFs, nom_errSFs, _, _ = get_plot_values(
            WP, flav, args, jet_pt_bins, fit_name=nominal_fit_name, variant="nominal"
        )

    effMC, err_effMC = get_effMC_values(WP, flav, args, jet_pt_bins)
    eff_alt, err_eff_alt = get_effMC_alt_values(WP, flav, args, jet_pt_bins)

    #TO DO: add error on truth efficiencies, need to consider that the bkg is the same in both, as well as how good the processes are described
    truth_SFs = [eff_alt_i / eff_nom_i for eff_alt_i, eff_nom_i in zip(eff_alt, effMC)]
    err_truth_SFs = [
        np.sqrt((err_eff_alt_i / eff_nom_i) ** 2 + (eff_alt_i * err_eff_nom_i / eff_nom_i ** 2) ** 2)
        for eff_alt_i, err_eff_alt_i, eff_nom_i, err_eff_nom_i in zip(eff_alt, err_eff_alt, effMC, err_effMC)
    ]

    if nom_SFs is not None:
        # Small x-jitter so points don't overlap (log scale -> multiplicative shift)
        Pts_nom = [p * 0.97 for p in Pts]
        Pts_alt = [p * 1.03 for p in Pts]

        axs[flav_axis[flav]].errorbar(
            Pts_nom,
            nom_SFs,
            xerr=errPts,
            yerr=nom_errSFs,
            fmt="o",
            color=colour_nom,
            mfc=colour_nom,
            mec=colour_nom,
            ms=4,
            label="",
            zorder=3,
        )
        axs[flav_axis[flav]].errorbar(
            Pts_alt,
            alt_SFs,
            xerr=errPts,
            yerr=alt_errSFs,
            fmt="o",
            color=colour_alt,
            mfc=colour_alt,
            mec=colour_alt,
            ms=4,
            label="",
            zorder=4,
        )
    else:
        axs[flav_axis[flav]].errorbar(
            Pts,
            alt_SFs,
            xerr=errPts,
            yerr=alt_errSFs,
            fmt="o",
            color=colour_alt,
            label="",
        )

    axs[flav_axis[flav]].errorbar(
        Pts,
        truth_SFs,
        xerr=errPts,
        yerr=err_truth_SFs,
        fmt="o",
        mfc="none",
        color=colour_truth,
        label="",
    )

    axs[flav_axis[flav]].axhline(y=1, color="salmon", linestyle="--")
    axs[flav_axis[flav]].yaxis.set_major_formatter(FormatStrFormatter("%.2f"))
    which_plot = "SF"

    axs[flav_axis[flav]].set(ylabel=f"{flav}-jets {which_plot}")

    # Legend only once (top panel)
    if flav == "l":
        fs = 11
        truth_sf_handle = Line2D(
            [0],
            [0],
            marker="o",
            linestyle="None",
            color=colour_truth,
            markerfacecolor="none",
            markersize=5,
        )

        fit_alt_handle = Line2D(
            [0],
            [0],
            marker="o",
            linestyle="None",
            color=colour_alt,
            markerfacecolor=colour_alt,
            markersize=5,
        )

        if nominal_fit_name:
            fit_nom_handle = Line2D(
                [0],
                [0],
                marker="o",
                linestyle="None",
                color=colour_nom,
                markerfacecolor=colour_nom,
                markersize=5,
            )
            axs[0].legend(
                handles=[fit_nom_handle, fit_alt_handle, truth_sf_handle],
                labels=["Fit SFs (nominal)", "Fit SFs (alt)", "Truth SFs (alt/nom eff ratio)"],
                loc="upper left",
                bbox_to_anchor=(1.02, 1.0),
                borderaxespad=0.0,
                frameon=True,
                facecolor="white",
                edgecolor="black",
                fontsize=fs,
            )
        else:
            axs[0].legend(
                handles=[fit_alt_handle, truth_sf_handle],
                labels=["Fit SFs", "Truth SFs (alt/nom eff ratio)"],
                loc="upper left",
                bbox_to_anchor=(1.02, 1.0),
                borderaxespad=0.0,
                frameon=True,
                facecolor="white",
                edgecolor="black",
                fontsize=fs,
            )


def plotting_antiSF(flav, axs, args, jet_pt_bins, nominal_fit_name=None):
    """get SFs and plot them in one canvas split in three"""

    Pts = []
    errPts = []

    SFs_wp_dic = {}
    errSFs_wp_dic = {}
    SFs_wp_dic_nom = {}
    errSFs_wp_dic_nom = {}
    effmc_wp_dic = {}
    effaltMC_wp_dic = {}
    errEffmc_wp_dic = {}
    errEffaltMC_wp_dic = {}

    for WP in args.working_points["wp"]:
        WP = int(WP)

        #Getting fit values
        SFs_wp, errSFs_wp, Pts, errPts = get_plot_values(
            WP, flav, args, jet_pt_bins, fit_name=args.fit_name, variant="altMC"
        )

        SFs_wp_dic[str(WP)] = np.array([float(sf) for sf in SFs_wp])
        errSFs_wp_dic[str(WP)] = np.array([float(esf) for esf in errSFs_wp])

        if nominal_fit_name:
            SFs_wp_n, errSFs_wp_n, _, _ = get_plot_values(
                WP, flav, args, jet_pt_bins, fit_name=nominal_fit_name, variant="nominal"
            )
            SFs_wp_dic_nom[str(WP)] = np.array([float(sf) for sf in SFs_wp_n])
            errSFs_wp_dic_nom[str(WP)] = np.array([float(esf) for esf in errSFs_wp_n])
        
        effMC_pt = []
        effaltMC_pt = []
        err_effMC_pt = []
        err_effaltMC_pt = []
        for i in range(len(jet_pt_bins) - 1):
            eff_Pythia, err_eff_Pythia = extract_effMC_PCBT(args, flav, i, i + 1, jet_pt_bins, str(WP))
            eff_alt, err_eff_alt = extract_effMC_alt(args, flav, i, i + 1, jet_pt_bins, str(WP))
            effMC_pt.append(float(eff_Pythia))
            effaltMC_pt.append(float(eff_alt))
            err_effMC_pt.append(float(err_eff_Pythia))
            err_effaltMC_pt.append(float(err_eff_alt))
        effmc_wp_dic[str(WP)] = np.array(effMC_pt)
        effaltMC_wp_dic[str(WP)] = np.array(effaltMC_pt)
        errEffmc_wp_dic[str(WP)] = np.array(err_effMC_pt)
        errEffaltMC_wp_dic[str(WP)] = np.array(err_effaltMC_pt)

    # Optional: if configured, set SFl(65-0) = SFl(70-65) for plotting and anti-SF calculation
    if getattr(args, "use_sfl65_from_7065", False):
        if "70" in SFs_wp_dic:
            SFs_wp_dic["65"] = SFs_wp_dic["70"].copy()
            errSFs_wp_dic["65"] = errSFs_wp_dic["70"].copy()
        if "70" in effmc_wp_dic:
            effmc_wp_dic["65"] = effmc_wp_dic["70"].copy()
        if "70" in effaltMC_wp_dic:
            effaltMC_wp_dic["65"] = effaltMC_wp_dic["70"].copy()
        if "70" in errEffmc_wp_dic:
            errEffmc_wp_dic["65"] = errEffmc_wp_dic["70"].copy()
        if "70" in errEffaltMC_wp_dic:
            errEffaltMC_wp_dic["65"] = errEffaltMC_wp_dic["70"].copy()


    effMCfail = np.ones(len(effmc_wp_dic["90"]))
    effaltMCfail = np.ones(len(effaltMC_wp_dic["90"]))
    for eff_val in effmc_wp_dic.values():
        effMCfail = effMCfail - eff_val
    for eff_val in effaltMC_wp_dic.values():
        effaltMCfail = effaltMCfail - eff_val

    truth_SFs = [eff_Herwig / eff_Pythia for eff_Herwig, eff_Pythia in zip(effaltMCfail, effMCfail)]

    SFs_alt = np.ones(len(effmc_wp_dic["90"]))
    errSFs_alt = np.zeros(len(effmc_wp_dic["90"]))
    SFs_nom = None
    errSFs_nom = None
    if nominal_fit_name:
        SFs_nom = np.ones(len(effmc_wp_dic["90"]))
        errSFs_nom = np.zeros(len(effmc_wp_dic["90"]))

    err_effMCfail = np.zeros(len(effMCfail))
    err_effaltMCfail = np.zeros(len(effaltMCfail))

    for workp in SFs_wp_dic.keys():
        SFs_alt = SFs_alt - SFs_wp_dic[workp] * effmc_wp_dic[workp]
        weight = effmc_wp_dic[workp] / effMCfail
        errSFs_alt += (weight * errSFs_wp_dic[workp])**2

        if nominal_fit_name:
            SFs_nom = SFs_nom - SFs_wp_dic_nom[workp] * effmc_wp_dic[workp]
            errSFs_nom += (weight * errSFs_wp_dic_nom[workp])**2

        err_effMCfail     += errEffmc_wp_dic[workp]**2
        err_effaltMCfail  += errEffaltMC_wp_dic[workp]**2
    
    SFs_alt = SFs_alt / effMCfail
    errSFs_alt = np.sqrt(errSFs_alt)
    if nominal_fit_name:
        SFs_nom = SFs_nom / effMCfail
        errSFs_nom = np.sqrt(errSFs_nom)
    err_effMCfail = np.sqrt(err_effMCfail)
    err_effaltMCfail = np.sqrt(err_effaltMCfail)


    err_truth_SFs = truth_SFs * np.sqrt(
        (err_effaltMCfail / effaltMCfail)**2 +
        (err_effMCfail     / effMCfail)**2
    )

    if nominal_fit_name:
        Pts_nom = [p * 0.97 for p in Pts]
        Pts_alt = [p * 1.03 for p in Pts]
        axs[flav_axis[flav]].errorbar(
            Pts_nom,
            SFs_nom,
            xerr=errPts,
            yerr=errSFs_nom,
            fmt="o",
            color=colour_nom,
            mfc=colour_nom,
            mec=colour_nom,
            ms=4,
            label="",
            zorder=3,
        )
        axs[flav_axis[flav]].errorbar(
            Pts_alt,
            SFs_alt,
            xerr=errPts,
            yerr=errSFs_alt,
            fmt="o",
            color=colour_alt,
            mfc=colour_alt,
            mec=colour_alt,
            ms=4,
            label="",
            zorder=4,
        )
    else:
        axs[flav_axis[flav]].errorbar(
            Pts,
            SFs_alt,
            xerr=errPts,
            yerr=errSFs_alt,
            fmt="o",
            color=colour_alt,
            label="",
        )

    axs[flav_axis[flav]].errorbar(
        Pts,
        truth_SFs,
        xerr=errPts,
        yerr=err_truth_SFs,
        fmt="o",
        mfc="none",
        color=colour_truth,
        label="",
    )

    axs[flav_axis[flav]].axhline(y=1, color="salmon", linestyle="--")

    axs[flav_axis[flav]].yaxis.set_major_formatter(FormatStrFormatter("%.3f"))
    which_plot = "SF"
    axs[flav_axis[flav]].set(ylabel=f"{flav}-jets {which_plot}")

    if flav == "l":
        fs = 11
        truth_sf_handle = Line2D(
            [0],
            [0],
            marker="o",
            linestyle="None",
            color=colour_truth,
            markerfacecolor="none",
            markersize=5,
        )
        fit_alt_handle = Line2D(
            [0],
            [0],
            marker="o",
            linestyle="None",
            color=colour_alt,
            markerfacecolor=colour_alt,
            markersize=5,
        )

        if nominal_fit_name:
            fit_nom_handle = Line2D(
                [0],
                [0],
                marker="o",
                linestyle="None",
                color=colour_nom,
                markerfacecolor=colour_nom,
                markersize=5,
            )
            axs[0].legend(
                handles=[fit_nom_handle, fit_alt_handle, truth_sf_handle],
                labels=["Fit SFs (nominal)", "Fit SFs (alt)", "Truth SFs (alt/nom eff ratio)"],
                loc="upper left",
                bbox_to_anchor=(1.02, 1.0),
                borderaxespad=0.0,
                frameon=True,
                facecolor="white",
                edgecolor="black",
                fontsize=fs,
            )
        else:
            axs[0].legend(
                handles=[fit_alt_handle, truth_sf_handle],
                labels=["Fit SFs", "Truth SFs (alt/nom eff ratio)"],
                loc="upper left",
                bbox_to_anchor=(1.02, 1.0),
                borderaxespad=0.0,
                frameon=True,
                facecolor="white",
                edgecolor="black",
                fontsize=fs,
            )

    


def extract_SF(filename, args, flavour, i, j, jet_pt_bins, wp=""):
    """read fit result file and return
    SF for a given pt range, with uncertainty"""
    file = open(filename, "r")
    wp_eff = _effective_pcbt_wp_for_sf_lookup(args, flavour, wp)
    base_name = f"SF{flavour}_pcbt{wp_eff}"
    for line in file:
        if f"{base_name}_{jet_pt_bins[i]}_{jet_pt_bins[j]}" in line:
            values = line.split()
            mean = float(values[1])
            error = float(values[2])
            return mean, error
    return None


def get_plot_values(WP, flav, args, jet_pt_bins, fit_name=None, variant="altMC"):
    """return SF vs Pt for give flavour with their uncertainty"""
    SFs = []
    errSFs = []
    Pts = []
    errPts = []
    if fit_name is None:
        fit_name = args.fit_name
    for i in range(len(jet_pt_bins) - 1):
        filename = _fit_result_txt(args, fit_name, variant)
        result = extract_SF(filename, args, flav, i, i + 1, jet_pt_bins, str(WP))

        # Always append one entry per pT bin so downstream plotting has
        # consistent x/y lengths. Missing values are filled with NaN.
        Pts.append((jet_pt_bins[i] + jet_pt_bins[i + 1]) / 2)
        errPts.append((jet_pt_bins[i + 1] - jet_pt_bins[i]) / 2)

        if result is not None:
            mean, error = result
            SFs.append(mean)
            errSFs.append(error)
        else:
            # Try to read Nominal value from config file (for Constant parameters).
            wp_eff = _effective_pcbt_wp_for_sf_lookup(args, flav, WP)
            normfactor_name = f"SF{flav}_pcbt{wp_eff}_{jet_pt_bins[i]}_{jet_pt_bins[i+1]}"
            result_config = _read_nominal_from_config(args, normfactor_name, fit_name)
            if result_config is not None:
                mean, error = result_config
                SFs.append(mean)
                errSFs.append(error)
            else:
                warn(f"SF value not found in fit file for flav='{flav}', WP='{WP}', pT=[{jet_pt_bins[i]},{jet_pt_bins[i+1]}].")
                # If not in fit result or config, default to 1.0 with zero uncertainty.
                SFs.append(1.0)
                errSFs.append(0.0)
    # Backwards-compat override: if requested, override WP=65 light-jet SFs
    # with the values from WP=70. This is useful when WP65 should inherit
    # the fitted central value from the neighbouring WP70. Only the SF
    # central values and their errors are taken from WP70 (no effMC copying
    # is done here since this function only returns SF arrays).
    try:
        use_override = getattr(args, "use_sfl65_from_7065", False)
    except Exception:
        use_override = False
    if use_override and flav == "l" and int(WP) == 65:
        return get_plot_values(70, flav, args, jet_pt_bins, fit_name=fit_name, variant=variant)

    # Sherpa → MG+Py8 SF conversion:
    # SF_MGPy8 = SF_fit × (ε_Sherpa / ε_MGPy8)
    if getattr(args, "convert_sf_to_mgpy8", False):
        args_sh = _args_for_sherpa_eff(args)
        args_mg = _args_for_mgpy8_eff(args)
        if args_sh is not None and args_mg is not None:
            wp_eff = _effective_pcbt_wp_for_sf_lookup(args, flav, WP)
            for i in range(len(jet_pt_bins) - 1):
                try:
                    eff_sherpa, _ = effmc_utils.get_mc_eff_pt_sim(
                        flav, args_sh, wp_eff, jet_pt_bins[i], jet_pt_bins[i + 1]
                    )
                    eff_mgpy8, _ = effmc_utils.get_mc_eff_pt_sim(
                        flav, args_mg, wp_eff, jet_pt_bins[i], jet_pt_bins[i + 1],
                        zll_alt=True,
                    )
                    eff_sherpa_f = float(eff_sherpa)
                    eff_mgpy8_f = float(eff_mgpy8)
                    if eff_mgpy8_f > 0:
                        ratio = eff_sherpa_f / eff_mgpy8_f
                        SFs[i] = SFs[i] * ratio
                        errSFs[i] = errSFs[i] * ratio
                    else:
                        warn(f"ε_MGPy8=0 for flav={flav} WP={WP} pT=[{jet_pt_bins[i]},{jet_pt_bins[i+1]}]; skipping conversion for this bin.")
                except Exception as exc:
                    warn(f"SF MGPy8 conversion failed for flav={flav} WP={WP} bin {i}: {exc}")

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

def get_effMC_alt_values(WP, flav, args, jet_pt_bins):
    """return alt-MC effMC used for truth-SF comparison.

    For Zll studies this supports MadGraph as alt MC whenever MadGraph samples are
    present in args.samples (independent of fit flags).
    """
    eff_MC = []
    err_eff_MC = []
    for i in range(len(jet_pt_bins) - 1):
        result, err_result = extract_effMC_alt(args, flav, i, i + 1, jet_pt_bins, str(WP))
        if result is not None:
            eff_MC.append(result)
            err_eff_MC.append(err_result)
        else:
            warn(
                f"alt eff_MC value NOT found for flav='{flav}', WP='{WP}', pT=[{jet_pt_bins[i]},{jet_pt_bins[i+1]}]; filling NaN"
            )
            eff_MC.append(np.nan)
            err_eff_MC.append(np.nan)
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
            warn(
                f"nominal eff_MC value NOT found for flav='{flav}', WP='{WP}', pT=[{jet_pt_bins[i]},{jet_pt_bins[i+1]}]; filling NaN"
            )
            eff_MC.append(np.nan)
            err_eff_MC.append(np.nan)
    return eff_MC, err_eff_MC


def extract_effMC_alt(args, flavour, i, j, jet_pt_bins, wp):
    """read alt-MC effMC for PCBT from input file for a given flavour and pt range."""
    # not sure if I like this as I would like to make sure the effMC is the same as in the fit
    # ideally one should check that the effmc from this method and in the workspace are the same
    args_eff = _args_for_truth_eff(args)
    wp_eff = _pcbt_wp_for_truth_eff(args, wp)

    # Truth-SF numerator should reflect the alternative generator whenever it is
    # available in the provided sample list.
    samples_raw = getattr(args_eff, "samples", "") or ""
    zll_alt = "MadGraph" in samples_raw

    effmc, err_eff = effmc_utils.get_mc_eff_pt_sim(
        flavour,
        args_eff,
        wp_eff,
        jet_pt_bins[i],
        jet_pt_bins[j],
        zll_alt=zll_alt,
    )
    return float(effmc), float(err_eff)


def extract_effMC_PCBT(args, flavour, i, j, jet_pt_bins, wp):
    """read effMC for PCBT from input file
    for a given flavour and pt range"""
    # not sure if I like this as I would like to make sure the effMC is the same as in the fit
    # ideally one should check that the effmc from this method and in the workspace are the same
    args_eff = _args_for_truth_eff(args)
    wp_eff = _pcbt_wp_for_truth_eff(args, wp)
    effmc, err_eff = effmc_utils.get_mc_eff_pt_sim(
        flavour, args_eff, wp_eff, jet_pt_bins[i], jet_pt_bins[j]
    )
    return float(effmc), float(err_eff)


def _args_for_truth_eff(args):
    """Return an args-like object to use for truth-efficiency extraction.

    If `truth_zjets_only` is enabled, restrict samples to Zll_Z_jets* entries
    (including MadGraph variants) so truth SFs represent Z+jets only.
    """
    if getattr(args, "truth_zjets_only", False) is not True:
        return args

    samples_raw = getattr(args, "samples", "") or ""
    tokens = [s.strip() for s in samples_raw.split(",") if s.strip()]
    zjets_only = [s for s in tokens if "Zll_Z_jets" in s]

    if not zjets_only:
        warn(
            "truth_zjets_only=true but no 'Zll_Z_jets*' samples found in settings; "
            "falling back to full sample mixture for truth efficiencies."
        )
        return args

    args_eff = copy.copy(args)
    args_eff.samples = ",".join(zjets_only)
    return args_eff


def _args_for_mgpy8_eff(args):
    """Return an args-like object whose sample list resolves to MG+Py8 Zll samples only."""
    samples_raw = getattr(args, "samples", "") or ""
    tokens = [s.strip() for s in samples_raw.split(",") if s.strip()]
    mgpy8 = [s for s in tokens if "MadGraph" in s and "Zll" in s]
    if not mgpy8:
        warn(
            "convert_sf_to_mgpy8=true but no 'Zll_Z_jets_MadGraph*' sample found "
            "in settings — SF conversion will be skipped."
        )
        return None
    args_mg = copy.copy(args)
    args_mg.samples = ",".join(mgpy8)
    return args_mg


def _args_for_sherpa_eff(args):
    """Return an args-like object whose sample list resolves to Sherpa Zll samples only."""
    samples_raw = getattr(args, "samples", "") or ""
    tokens = [s.strip() for s in samples_raw.split(",") if s.strip()]
    sherpa = [s for s in tokens if "Zll_Z_jets" in s and "MadGraph" not in s]
    if not sherpa:
        warn(
            "convert_sf_to_mgpy8=true but no Sherpa Zll_Z_jets sample found "
            "in settings — SF conversion will be skipped."
        )
        return None
    args_sh = copy.copy(args)
    args_sh.samples = ",".join(sherpa)
    return args_sh


if __name__ == "__main__":
    main()
