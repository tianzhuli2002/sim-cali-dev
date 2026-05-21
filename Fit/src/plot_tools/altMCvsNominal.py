import smplotlib
import matplotlib.pyplot as plt
from matplotlib.ticker import FormatStrFormatter
from matplotlib.lines import Line2D
from messages import fail, info, warn
import config_tools.arguments_utils as arguments_utils
import config_tools.effmc_utils as effmc_utils
import config_tools.samples_utils as samples_utils
import config_tools.truth_reference as truth_reference
from config_tools.fit_model import (
    config_path,
    fit_output_dir,
    fit_results_path,
    load_manifest_for_config,
    manifest_summary,
)
import numpy as np
import os
import copy
import re

flav_axis = {"l": 0, "c": 1, "b": 2}
flav_colour = {"l": "plum", "c": "blueviolet", "b": "cornflowerblue"}
# flav_colour[flav] = "tab:blue"
# flav_colour[flav] = "tab:orange"
colour_truth = "black"
_FIXED_SF_INFO_SHOWN = set()
_TRUTH_REFERENCE_WARNINGS_SHOWN = set()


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


def _manifest_sources(args, source_kind):
    summary = getattr(args, "fit_manifest_summary", None)
    if not summary:
        return []
    sample_key = "observed_samples" if source_kind == "alt" else "nominal_samples"
    out = []
    for regime in ("ttbar_sl", "zll"):
        out.extend(summary.get(sample_key, {}).get(regime, []))
    if source_kind == "alt":
        out = [
            sample for sample in out
            if samples_utils.classify_sample(sample).role not in {"ttbar_data", "zll_data"}
        ]
    return out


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


def _fit_subdir(args, fit_name: str, variant: str) -> str:
    if variant not in {"altMC", "nominal"}:
        raise ValueError(f"Unknown fit variant: {variant}")
    return fit_output_dir(args, fit_name)


def _fit_result_txt(args, fit_name: str, variant: str) -> str:
    if variant not in {"altMC", "nominal"}:
        raise ValueError(f"Unknown fit variant: {variant}")
    return fit_results_path(args, fit_name)


def _output_extension(args):
    fmt = str(getattr(args, "output_format", "png") or "png").strip().lstrip(".").lower()
    return fmt if fmt in {"png", "pdf", "svg"} else "png"


def _require_fit_results(args, fit_name: str):
    filename = _fit_result_txt(args, fit_name, "altMC")
    if os.path.exists(filename):
        return filename
    config_file = config_path(args, "")
    fail(
        "Missing TREx fit result file for plotting:\n"
        f"  {filename}\n"
        "Produce it with:\n"
        f"  trex-fitter hwfdp {config_file}"
    )
    raise SystemExit(1)


def _resolve_nominal_fit_name(args) -> str | None:
    """Return nominal fit_name if available, else None.

    Priority:
    1) settings-provided `nominal_fit_name`
    2) heuristic replacement of 'powheg' -> 'nominal' if that directory exists
    """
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
    run_from_args(args)


def run_from_args(args):
    """Run truth/reference SF plotting for an already parsed settings object."""
    _attach_manifest(args)

    jet_pt_bins = []
    for ptrange in args.jet_pt:
        jet_pt_bins.append(args.jet_pt[ptrange][0])
    jet_pt_bins.append(args.jet_pt[list(args.jet_pt)[-1]][1])

    wps = args.working_points["wp"]

    nominal_fit_name = _resolve_nominal_fit_name(args)
    _require_fit_results(args, args.fit_name)
    _print_truth_reference_diagnostics(args, jet_pt_bins, wps)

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

    flavors_to_plot = list(flav_axis)
    if getattr(args, "plot_flavor", "all") != "all":
        if args.plot_flavor in flav_axis:
            flavors_to_plot = [args.plot_flavor]

    if len(flavors_to_plot) == 1:
        fig, ax = plt.subplots(figsize=(10, 6))
        axs = [None, None, None]
        axs[flav_axis[flavors_to_plot[0]]] = ax
        ax.set_xscale("log")
        ax.set_xlim(15, 1500)
        ax.set(xlabel="Jet $p_T$ [GeV]")
    else:
        fig = plt.figure()
        gs = fig.add_gridspec(3, hspace=0)
        axs = gs.subplots(sharex=True)
        axs[2].set_xscale("log")
        axs[2].set_xlim(15, 1500)
        axs[2].set(xlabel="Jet $p_T$ [GeV]")
    # Leave room on the right for an external legend
    fig.subplots_adjust(right=0.78)

    PCBT_WPs = {90: "90-85", 85: "85-77", 77: "77-70", 70: "70-65", 65: "65-0"}
    gn2_label = f"Run3 166/fb, GN2v01 {PCBT_WPs[WP]}%"
        #gn2_label = f"Run2 140/fb, GN2v01 {PCBT_WPs[WP]}%, {args.reco_alg}"
    if doAntiSFPlot:
        gn2_label = f"Run3 166/fb, GN2v01 100-90%"
        #gn2_label = f"Run3 166/fb, GN2v01 {PCBT_WPs[WP]}%"
        #gn2_label = f"Run2 140/fb, GN2v01 {PCBT_WPs[WP]}%, {args.reco_alg}"

    first_axis = next(ax for ax in axs if ax is not None)
    first_axis.set_title(gn2_label, fontsize=12)

    for flav in flavors_to_plot:
        if doAntiSFPlot is True:
            plotting_antiSF(flav, axs, args, jet_pt_bins, nominal_fit_name=nominal_fit_name)
        else:
            plotting(WP, flav, axs, args, jet_pt_bins, nominal_fit_name=nominal_fit_name)

    if len(flavors_to_plot) > 1:
        yticks = axs[2].get_yticklabels()
        yticks[-1].set_visible(False)
        yticks[-1].set_fontsize(5)

    which_plot = "scale_factor"
    # if args.doEffPlot:
    #     which_plot = "eff"

    fit_subDir = _fit_subdir(args, args.fit_name, "altMC")

    SF_plots_dir = f"{fit_subDir}/SFsPlots_truthVSfit"
    if not os.path.exists(SF_plots_dir):
        os.makedirs(SF_plots_dir)

    compare_tag = "_nomVsAlt" if nominal_fit_name else ""
    if doAntiSFPlot is True:
        figure_name = f"{SF_plots_dir}/{which_plot}_pcbt_10090{compare_tag}.{_output_extension(args)}"
    else:
        figure_name = f"{SF_plots_dir}/{which_plot}_pcbt{WP}{compare_tag}.{_output_extension(args)}"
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

    truth_SFs, err_truth_SFs = _truth_ratios(
        eff_alt,
        err_eff_alt,
        effMC,
        err_effMC,
        label=f"SF_{flav} WP{WP}",
        pt_bins=list(zip(jet_pt_bins[:-1], jet_pt_bins[1:])),
    )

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
            color=flav_colour[flav],
            mfc=flav_colour[flav],
            mec=flav_colour[flav],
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
            color=flav_colour[flav],
            mfc=flav_colour[flav],
            mec=flav_colour[flav],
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
            color=flav_colour[flav],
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
            color=flav_colour[flav],
            markerfacecolor=flav_colour[flav],
            markersize=5,
        )

        if nominal_fit_name:
            fit_nom_handle = Line2D(
                [0],
                [0],
                marker="o",
                linestyle="None",
                color=flav_colour[flav],
                markerfacecolor=flav_colour[flav],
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

    truth_SFs, _ = _truth_ratios(
        effaltMCfail,
        np.zeros(len(effaltMCfail)),
        effMCfail,
        np.zeros(len(effMCfail)),
        label=f"AntiSF_{flav}",
        pt_bins=list(zip(jet_pt_bins[:-1], jet_pt_bins[1:])),
    )
    truth_SFs = np.array(truth_SFs, dtype=float)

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
            color=flav_colour[flav],
            mfc=flav_colour[flav],
            mec=flav_colour[flav],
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
            color=flav_colour[flav],
            mfc=flav_colour[flav],
            mec=flav_colour[flav],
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
            color=flav_colour[flav],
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
            color=flav_colour[flav],
            markerfacecolor=flav_colour[flav],
            markersize=5,
        )

        if nominal_fit_name:
            fit_nom_handle = Line2D(
                [0],
                [0],
                marker="o",
                linestyle="None",
                color=flav_colour[flav],
                markerfacecolor=flav_colour[flav],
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
                _info_fixed_sf_once(args, flav)
                SFs.append(mean)
                errSFs.append(error)
            else:
                policy = (getattr(args, "parameter_policies", {}) or {}).get(f"SF_{flav}", "float")
                if policy not in {"float", "constrain"}:
                    _info_fixed_sf_once(args, flav)
                    SFs.append(np.nan)
                    errSFs.append(np.nan)
                else:
                    warn(
                        f"Floating SF value not found in fit file for flav='{flav}', WP='{WP}', "
                        f"pT=[{jet_pt_bins[i]},{jet_pt_bins[i+1]}]."
                    )
                    SFs.append(np.nan)
                    errSFs.append(np.nan)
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
    args_eff = _args_for_truth_eff(args, source_kind="alt")
    wp_eff = _pcbt_wp_for_truth_eff(args, wp)

    effmc, err_eff = effmc_utils.get_mc_eff_pt_sim(
        flavour,
        args_eff,
        wp_eff,
        jet_pt_bins[i],
        jet_pt_bins[j],
        zll_alt=truth_reference.contains_zll_alt(args_eff),
    )
    return float(effmc), float(err_eff)


def extract_effMC_PCBT(args, flavour, i, j, jet_pt_bins, wp):
    """read effMC for PCBT from input file
    for a given flavour and pt range"""
    # not sure if I like this as I would like to make sure the effMC is the same as in the fit
    # ideally one should check that the effmc from this method and in the workspace are the same
    args_eff = _args_for_truth_eff(args, source_kind="nominal")
    wp_eff = _pcbt_wp_for_truth_eff(args, wp)
    effmc, err_eff = effmc_utils.get_mc_eff_pt_sim(
        flavour, args_eff, wp_eff, jet_pt_bins[i], jet_pt_bins[j]
    )
    return float(effmc), float(err_eff)


def _args_for_truth_eff(args, source_kind="nominal"):
    manifest_sources = _manifest_sources(args, source_kind)
    args_eff = truth_reference.args_for_truth_eff(args, source_kind, manifest_sources)
    if getattr(args, "truth_zjets_only", False) is True and not samples_utils.sample_tokens(getattr(args_eff, "samples", "")):
        warn(
            "truth_zjets_only=true but no Zll Z+jets source was resolved; "
            "falling back to full sample mixture for truth efficiencies."
        )
    return args_eff


def _truth_ratios(eff_alt, err_eff_alt, eff_nom, err_eff_nom, *, label, pt_bins):
    ratios = []
    errors = []
    for idx, (alt, alt_err, nom, nom_err) in enumerate(
        zip(eff_alt, err_eff_alt, eff_nom, err_eff_nom)
    ):
        pt_label = pt_bins[idx] if idx < len(pt_bins) else ("?", "?")
        if not np.isfinite(alt) or not np.isfinite(nom) or nom <= 0:
            key = (label, pt_label)
            if key not in _TRUTH_REFERENCE_WARNINGS_SHOWN:
                _TRUTH_REFERENCE_WARNINGS_SHOWN.add(key)
                warn(
                    f"Truth reference unavailable for {label} pT={pt_label}: "
                    f"alt_eff={alt}, nominal_eff={nom}. Plotting NaN, not a unit fallback."
                )
            ratios.append(np.nan)
            errors.append(np.nan)
            continue
        ratio = float(alt) / float(nom)
        ratios.append(ratio)
        if not np.isfinite(alt_err) or not np.isfinite(nom_err):
            errors.append(np.nan)
        else:
            errors.append(
                np.sqrt((float(alt_err) / float(nom)) ** 2 + (float(alt) * float(nom_err) / float(nom) ** 2) ** 2)
            )
    return ratios, errors


def _info_fixed_sf_once(args, flav):
    policy = (getattr(args, "parameter_policies", {}) or {}).get(f"SF_{flav}", "float")
    if policy in {"float", "constrain"}:
        return
    key = (getattr(args, "fit_name", ""), flav, policy)
    if key in _FIXED_SF_INFO_SHOWN:
        return
    _FIXED_SF_INFO_SHOWN.add(key)
    info(f"SF_{flav} is fixed ({policy}); using resolved reference value rather than fit result when available.")


def _print_truth_reference_diagnostics(args, jet_pt_bins, wps):
    requested_flavours = [flav for flav in ("b", "c", "l") if getattr(args, "plot_flavor", "all") in {"all", flav}]
    requested_wps = [wp for wp in ("90", "65") if wp in {str(item) for item in wps}]
    requested_bins = [(20, 40), (40, 60)]
    nominal_sources = samples_utils.sample_tokens(getattr(_args_for_truth_eff(args, "nominal"), "samples", ""))
    alt_sources = samples_utils.sample_tokens(getattr(_args_for_truth_eff(args, "alt"), "samples", ""))
    rows = []
    for flav in requested_flavours:
        for wp in requested_wps:
            for lo, hi in requested_bins:
                if lo not in jet_pt_bins or hi not in jet_pt_bins:
                    continue
                i = jet_pt_bins.index(lo)
                if i + 1 >= len(jet_pt_bins) or jet_pt_bins[i + 1] != hi:
                    continue
                try:
                    nom, _ = extract_effMC_PCBT(args, flav, i, i + 1, jet_pt_bins, str(wp))
                    alt, _ = extract_effMC_alt(args, flav, i, i + 1, jet_pt_bins, str(wp))
                    ratio = float(alt) / float(nom) if float(nom) > 0 else np.nan
                    rows.append((f"SF_{flav}", f"WP{wp}", f"{lo}-{hi}", float(nom), float(alt), ratio))
                except Exception as exc:
                    warn(f"Truth reference diagnostic failed for SF_{flav} WP{wp} pT={lo}-{hi}: {exc}")
    if not rows:
        return
    info("Truth reference diagnostic (alt/nom efficiency ratios):")
    info(f"  nominal sources: {','.join(nominal_sources)}")
    info(f"  alt sources: {','.join(alt_sources)}")
    info("  parameter  WP    pT       nominal_eff  alt_eff     ratio")
    for param, wp, pt, nom, alt, ratio in rows:
        info(f"  {param:<9} {wp:<5} {pt:<8} {nom:11.6f} {alt:9.6f} {ratio:9.6f}")


if __name__ == "__main__":
    main()
