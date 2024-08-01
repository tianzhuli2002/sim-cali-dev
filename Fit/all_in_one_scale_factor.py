import smplotlib
import matplotlib.pyplot as plt
from matplotlib.ticker import FormatStrFormatter
import arguments_utils

flav_axis = {"l": 0, "c": 1, "b": 2}
flav_colour = {"l": "plum", "c": "blueviolet", "b": "cornflowerblue"}
version_suff = ""


def main():
    parser = arguments_utils.parser_arguments()
    args = parser.parse_args()

    # Set input paramters to values given by settings.ini
    if args.settings_file:
        args = arguments_utils.args_from_config(args, parser)
    else:
        print("Please, provide settings.ini file")

    jet_pt_bins = []
    for ptrange in args.jet_pt:
        jet_pt_bins.append(args.jet_pt[ptrange][0])

    wps = args.working_points["wp"]
    for WP in wps:
        WP = int(WP)
        fig = plt.figure()
        gs = fig.add_gridspec(3, hspace=0)
        axs = gs.subplots(sharex=True)
        axs[2].set(xlabel="Jet $p_T$ [GeV]")
        for flav in flav_axis.keys():
            plotting(WP, flav, axs, args, jet_pt_bins)
        yticks = axs[2].get_yticklabels()
        yticks[-1].set_visible(False)
        yticks[-1].set_fontsize(5)
        which_plot = "scale_factor"
        if args.doEffPlot:
            which_plot = "eff"
        fig.savefig(
            f"{args.fit_dir}/SFsPlots/{which_plot}_{WP}{version_suff}.png", dpi=300
        )


def plotting(WP, flav, axs, args, jet_pt_bins):
    """get SFs and plot them in one canvas split in three"""
    SFs, errSFs, Pts, errPts = get_plot_values(
        WP, flav, version_suff, args, jet_pt_bins
    )
    effMC = get_effMC_values(WP, flav, version_suff, args, jet_pt_bins)
    if args.doEffPlot:
        errSFs = [eff * abs(err / sf) for eff, err, sf in zip(effMC, errSFs, SFs)]
        SFs = [sf * eff for eff, sf in zip(effMC, SFs)]
    axs[flav_axis[flav]].errorbar(
        Pts, SFs, xerr=errPts, yerr=errSFs, fmt="o", color=flav_colour[flav], label=""
    )
    if args.doEffPlot:
        erreffMC = [0 for eff in effMC]
        axs[flav_axis[flav]].errorbar(
            Pts,
            effMC,
            xerr=erreffMC,
            yerr=erreffMC,
            fmt="--",
            color=flav_colour[flav],
            label="",
        )
    if args.doEffPlot is False:
        axs[flav_axis[flav]].axhline(y=1, color="salmon", linestyle="--")
    axs[flav_axis[flav]].yaxis.set_major_formatter(FormatStrFormatter("%.2f"))
    if flav == "l":
        scale_factor_lim = axs[flav_axis[flav]].get_ylim()
        axs[flav_axis[flav]].text(
            20,
            scale_factor_lim[1] - scale_factor_lim[1] * 0.15,
            "Run2, 140/fb",
            fontsize=12,
        )
        axs[flav_axis[flav]].text(
            20,
            scale_factor_lim[1] - scale_factor_lim[1] * 0.30,
            f"GN2v01, {WP}%",
            fontsize=12,
        )
    which_plot = "SF"
    if args.doEffPlot:
        which_plot = "$\epsilon_{data}$"
    axs[flav_axis[flav]].set(ylabel=f"{flav}-jets {which_plot}")


def extract_SF(filename, flavour, i, j, jet_pt_bins):
    """read fit result file and return
    SF for a given pt range, with uncertainty"""
    file = open(filename, "r")
    for line in file:
        if f"SF{flavour}_{jet_pt_bins[i]}_{jet_pt_bins[j]}" in line:
            values = line.split()
            mean = float(values[1])
            error = float(values[2])
            return mean, error
    return None


def get_plot_values(WP, flav, version_suff, args, jet_pt_bins):
    """return SF vs Pt for give flavour with their uncertainty"""
    SFs = []
    errSFs = []
    Pts = []
    errPts = []
    for i in range(len(jet_pt_bins) - 1):
        filename = (
            f"{args.fit_dir}/SIM_CAL_GN2{WP}{version_suff}/Fits/SIM_CAL_GN2{WP}{version_suff}.txt"
        )
        result = extract_SF(filename, flav, i, i + 1, jet_pt_bins)
        if result is not None:
            mean, error = result
            SFs.append(mean)
            errSFs.append(error)
            Pts.append((jet_pt_bins[i] + jet_pt_bins[i + 1]) / 2)
            errPts.append((jet_pt_bins[i + 1] - jet_pt_bins[i]) / 2)
        else:
            print("value not found in the file.")
    return SFs, errSFs, Pts, errPts


def get_effMC_values(WP, flav, version_suff, args, jet_pt_bins):
    """return effMC as extracted from workspace"""
    eff_MC = []
    for i in range(len(jet_pt_bins) - 1):
        filename = (
            f"{args.fit_dir}/SIM_CAL_GN2{WP}{version_suff}/RooStats/SIM_CAL_GN2{WP}{version_suff}.xml"
        )
        result = extract_effMC(filename, flav, i, i + 1, jet_pt_bins)
        if result is not None:
            eff_MC.append(result)
        else:
            print("eff_MC value not found in the file.")
    return eff_MC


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
