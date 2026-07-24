# src/plot_tools/all_in_one_scale_factor.py

import os

import numpy as np

from messages import info, warn
from plot_tools.readCDI import (
    CDI_SFs_reader,
    get_cdi_sf_err_for_light_bin,
)
from plot_tools.sf_result_lookup import resolve_sf_point
from plot_tools.sf_plot_style import (
    FLAV_AXIS as flav_axis,
    PCBT_WP_LABELS,
    add_sf_legend,
    build_sf_canvas,
    format_sf_axis,
    hide_touching_ticklabels,
    reference_errorbar_kwargs,
    resolve_output_extension,
    save_figure as save_plot_figure,
    sf_errorbar_kwargs,
    make_gn2_pcbt_title,
    run_lumi_label,
)

from plot_tools.sf_axis_limits import apply_fit_array_limits

import config_tools.arguments_utils as arguments_utils
from config_tools.antisf_policy import antisf_coefficients, evaluate_antisf
from plot_tools.sf_points import selected_flavours

from config_tools.fit_model import (
    fit_output_dir,
    fit_results_path,
)

REFERENCE_LABEL_CDI = "CDI"


def _fit_results_filename(args):
    return fit_results_path(args)


def _fit_output_dir(args):
    return fit_output_dir(args)


def _require_fit_results(args):
    filename = _fit_results_filename(args)
    if not os.path.isfile(filename):
        raise FileNotFoundError(
            "Missing TREx fit result file for plotting:\n"
            f"  {filename}"
        )
    return filename



def _plot_overlay_with_length_guard(ax, xvals, yvals, xerrs, yerrs, warn_label, **plot_kwargs):
    lengths = [len(xvals), len(yvals), len(xerrs), len(yerrs)]
    if len(set(lengths)) != 1:
        raise ValueError(
            f"{warn_label} lengths mismatch "
            f"(x={len(xvals)}, y={len(yvals)}, xerr={len(xerrs)}, yerr={len(yerrs)})"
        )
    if not lengths or lengths[0] == 0:
        raise ValueError(f"{warn_label} arrays are empty")

    plot_kwargs.setdefault("label", "")

    ax.errorbar(
        xvals,
        yvals,
        xerr=xerrs,
        yerr=yerrs,
        **plot_kwargs,
    )
    return True


def _flavours_to_plot(args):
    return selected_flavours(args)







def _effective_pcbt_wp_for_sf_lookup(args, flavour, wp):
    wp_str = str(wp)

    if (
        flavour == "l"
        and wp_str == "65"
        and getattr(args, "merge_SFl_65_70_PCBT", False)
    ):
        return "70"

    return wp_str


def main():
    parser = arguments_utils.parser_arguments()
    args = parser.parse_args()

    if not args.settings_file:
        raise SystemExit("Please provide --settings SETTINGS.ini")
    args = arguments_utils.args_from_config(args, parser)

    if getattr(args, "compare_truth", False):
        info("plotting.comparison resolves to truth; using truth-reference SF plotting backend.")
        from plot_tools import truth_scale_factor

        truth_scale_factor.run_from_args(args)
        return 0

    jet_pt_bins = []
    for key in args.jet_pt:
        jet_pt_bins.append(args.jet_pt[key][0])
    jet_pt_bins.append(args.jet_pt[list(args.jet_pt)[-1]][1])

    wps = args.working_points["wp"]

    info("Producing SF plots for PCBT")
    _require_fit_results(args)

    for wp in wps:
        info(f"Producing SF vs pT for PCBT WP={wp}")
        save_figure(int(wp), args, jet_pt_bins)

    save_figure(100, args, jet_pt_bins, doAntiSFPlot=True)

    for jetpt in args.jet_pt:
        save_figure_PCBT(args, args.jet_pt[jetpt][0])


def save_figure(WP, args, jet_pt_bins, doAntiSFPlot=False):
    flavours_to_plot = _flavours_to_plot(args)

    fig, axs = build_sf_canvas(flavours_to_plot, xlabel="Jet $p_T$ [GeV]", logx=True)

    title = make_gn2_pcbt_title(
        wp=WP,
        reco_alg=args.reco_alg,
        is_run2=getattr(args, "isRun2", False),
        anti_sf=doAntiSFPlot,
        tagger=args.zll_tagger,
    )

    first_axis = next(ax for ax in axs if ax is not None)
    first_axis.set_title(title, fontsize=12)
    add_sf_legend(first_axis, REFERENCE_LABEL_CDI, flavours=flavours_to_plot)

    for flav in flavours_to_plot:
        if doAntiSFPlot:
            plotting_antiSF(flav, axs, args, jet_pt_bins)
        else:
            plotting(WP, flav, axs, args, jet_pt_bins)

    if len(flavours_to_plot) > 1:
        hide_touching_ticklabels(axs)

    outdir = f"{_fit_output_dir(args)}/SFsPlots/PCBT_{args.reco_alg}"
    flavour_suffix = ""
    if str(getattr(args, "plot_flavor", "all") or "all").strip().lower() != "all":
        flavour_suffix = "_" + "_".join(flavours_to_plot)

    if doAntiSFPlot:
        outpath = f"{outdir}/scale_factor_pcbt_10090{flavour_suffix}.{resolve_output_extension(args)}"
    else:
        outpath = f"{outdir}/scale_factor_pcbt{WP}{flavour_suffix}.{resolve_output_extension(args)}"

    save_plot_figure(fig, outpath)


def plotting(WP, flav, axs, args, jet_pt_bins):
    sfs, errs, pts, err_pts = get_plot_values(
        WP,
        flav,
        args,
        jet_pt_bins,
    )

    info(
        f"Fitted {flav}-jets WP{WP} "
        f"uncertainties: {errs}"
    )

    ax = axs[flav_axis[flav]]

    ax.errorbar(
        pts,
        sfs,
        xerr=err_pts,
        yerr=errs,
        **sf_errorbar_kwargs(flav),
    )

    reference_pts = []
    reference_xerrs = []
    reference_sfs = []
    reference_yerrs = []

    if args.compare_cdi:
        (
            cdi_bins,
            cdi_sfs,
            cdi_errs,
        ) = CDI_SFs_reader(
            args,
            flav,
            str(WP),
        )

        (
            cdi_pts,
            cdi_err_pts,
        ) = CDI_pt_bins(cdi_bins)

        _plot_overlay_with_length_guard(
            ax,
            cdi_pts,
            cdi_sfs,
            cdi_err_pts,
            cdi_errs,
            (
                "CDI overlay for "
                f"{flav}-jets WP{WP}"
            ),
            **reference_errorbar_kwargs(),
        )

        reference_pts = cdi_pts
        reference_xerrs = cdi_err_pts
        reference_sfs = cdi_sfs
        reference_yerrs = cdi_errs

    format_sf_axis(
        ax,
        flav,
    )

    apply_fit_array_limits(
        ax,
        pts,
        sfs,
        x_errors=err_pts,
        y_errors=errs,
        reference_x_values=(
            reference_pts
        ),
        reference_y_values=(
            reference_sfs
        ),
        reference_x_errors=(
            reference_xerrs
        ),
        reference_y_errors=(
            reference_yerrs
        ),
    )



def plotting_antiSF(flav, axs, args, jet_pt_bins):
    """Plot the fitted 100-90 anti-SF and the direct CDI fail-category reference."""

    working_points = [str(wp) for wp in args.working_points["wp"]]
    sfs_by_wp = {}
    errs_by_wp = {}
    pts = []
    err_pts = []

    for wp in working_points:
        sfs, errs, pts, err_pts = get_plot_values(
            int(wp),
            flav,
            args,
            jet_pt_bins,
        )
        sfs_by_wp[wp] = [float(value) for value in sfs]
        errs_by_wp[wp] = [abs(float(value)) for value in errs]

    if (
        getattr(args, "use_sfl65_from_7065", False)
        and flav == "l"
        and "70" in sfs_by_wp
    ):
        sfs_by_wp["65"] = list(sfs_by_wp["70"])
        errs_by_wp["65"] = list(errs_by_wp["70"])

    anti_sfs = []
    anti_errs = []
    reference_sfs = []
    reference_errs = []

    for index, (lo, hi) in enumerate(zip(jet_pt_bins[:-1], jet_pt_bins[1:])):
        coefficients = antisf_coefficients(
            args,
            working_points,
            flav,
            lo,
            hi,
        )
        value, error = evaluate_antisf(
            coefficients,
            {wp: sfs_by_wp[wp][index] for wp in working_points},
            {wp: errs_by_wp[wp][index] for wp in working_points},
        )
        anti_sfs.append(value)
        anti_errs.append(error)

        if args.compare_cdi:
            reference = get_cdi_sf_err_for_light_bin(
                args,
                flav,
                "100",
                lo,
                hi,
                analysis_bin_index=index,
            )
            if reference is None:
                raise RuntimeError(
                    f"Missing CDI WP100 fail-category reference for {flav}-jets, "
                    f"pT={lo}-{hi}"
                )
            reference_sfs.append(float(reference[0]))
            reference_errs.append(abs(float(reference[1])))

    info(
        f"Derived fitted 100-90 {flav}-jet uncertainties: "
        f"{anti_errs}"
    )
    if args.compare_cdi:
        info(
            f"CDI 100-90 {flav}-jet uncertainties: "
            f"{reference_errs}"
        )

    if np.allclose(np.asarray(anti_errs, dtype=float), 0.0):
        warn(
            f"Derived fitted 100-90 {flav}-jet uncertainties are all zero. "
            "The contributing fitted/fixed SF uncertainties resolved to zero."
        )

    ax = axs[flav_axis[flav]]
    ax.errorbar(
        pts,
        anti_sfs,
        xerr=err_pts,
        yerr=anti_errs,
        **sf_errorbar_kwargs(flav),
    )

    if args.compare_cdi:
        _plot_overlay_with_length_guard(
            ax,
            pts,
            reference_sfs,
            err_pts,
            reference_errs,
            f"CDI WP100 overlay for {flav}-jets",
            **reference_errorbar_kwargs(),
        )

    format_sf_axis(ax, flav, anti_sf=True)
    apply_fit_array_limits(
        ax,
        pts,
        anti_sfs,
        x_errors=err_pts,
        y_errors=anti_errs,
        reference_x_values=pts if reference_sfs else None,
        reference_y_values=reference_sfs if reference_sfs else None,
        reference_x_errors=err_pts if reference_sfs else None,
        reference_y_errors=reference_errs if reference_sfs else None,
        minimum_y_padding=5.0e-4,
    )





def save_figure_PCBT(args, jet_pt_bin):
    flavours_to_plot = _flavours_to_plot(args)

    fig, axs = build_sf_canvas(
        flavours_to_plot,
        xlabel=f"{args.zll_tagger} PCBT",
        logx=False,
    )

    pt_bin_lo = ""
    pt_bin_hi = ""

    for key in args.jet_pt:
        if args.jet_pt[key][0] == jet_pt_bin:
            pt_bin_lo = str(jet_pt_bin)
            pt_bin_hi = str(args.jet_pt[key][1])

    first_axis = next(ax for ax in axs if ax is not None)
    first_axis.set_title(
        f"{run_lumi_label(is_run2=getattr(args, 'isRun2', False))}, "
        f"{args.zll_tagger}, Jet $p_T$ = {pt_bin_lo}-{pt_bin_hi} GeV, "
        f"{args.reco_alg}",
        fontsize=12,
    )
    add_sf_legend(first_axis, REFERENCE_LABEL_CDI, flavours=flavours_to_plot)

    for flav in flavours_to_plot:
        plotting_PCBTSF_pt(flav, axs, args, jet_pt_bin)

    if len(flavours_to_plot) > 1:
        hide_touching_ticklabels(axs)

    outdir = f"{_fit_output_dir(args)}/SFsPlots/PCBT_PTBIN{jet_pt_bin}_{args.reco_alg}"
    flavour_suffix = ""
    if str(getattr(args, "plot_flavor", "all") or "all").strip().lower() != "all":
        flavour_suffix = "_" + "_".join(flavours_to_plot)

    outpath = f"{outdir}/scale_factor_pcbt_{jet_pt_bin}{flavour_suffix}.{resolve_output_extension(args)}"
    save_plot_figure(fig, outpath)


def plotting_PCBTSF_pt(flav, axs, args, jet_pt_bin):
    sfs, errs, wps = get_jet_pt_values(flav, args, jet_pt_bin)
    x_positions = np.arange(len(wps))
    x_labels = [PCBT_WP_LABELS.get(int(wp), str(wp)) for wp in wps]

    ax = axs[flav_axis[flav]]

    ax.errorbar(
        x_positions,
        sfs,
        yerr=errs,
        **sf_errorbar_kwargs(flav),
    )
    ax.set_xticks(x_positions)
    ax.set_xticklabels(x_labels)

    format_sf_axis(ax, flav)
    apply_fit_array_limits(
        ax,
        x_positions,
        sfs,
        y_errors=errs,
        set_x=False,
    )


def get_jet_pt_values(flav, args, jet_pt_bin):
    """Return SF vs PCBT WP for one fixed pT bin."""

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

    if not pt_bin_lo or not pt_bin_hi:
        raise ValueError(
            f"Requested pT lower edge {jet_pt_bin} is not present exactly in "
            f"settings {getattr(args, 'settings_file', '<unknown>')}: {all_jet_pt_bins}"
        )

    wps = args.working_points["wp"]

    for wp in wps:
        wp_eff = _effective_pcbt_wp_for_sf_lookup(args, flav, wp)
        normfactor_name = f"SF{flav}_pcbt{wp_eff}_{pt_bin_lo}_{pt_bin_hi}"
        result = resolve_sf_point(
            args,
            flav,
            wp,
            pt_bin_lo,
            pt_bin_hi,
            normfactor_name,
            filename,
            fit_name=args.fit_name,
        )
        mean, error = result
        SFs.append(mean)
        errSFs.append(error)

    if getattr(args, "use_sfl65_from_7065", False) and flav == "l":
        try:
            idx70 = [str(x) for x in wps].index("70")
            idx65 = [str(x) for x in wps].index("65")
            SFs[idx65] = SFs[idx70]
            errSFs[idx65] = errSFs[idx70]
        except ValueError:
            pass

    return SFs, errSFs, wps




def get_plot_values(WP, flav, args, jet_pt_bins):
    sfs = []
    errs = []
    pts = []
    err_pts = []
    filename = _fit_results_filename(args)

    for idx in range(len(jet_pt_bins) - 1):
        lo = jet_pt_bins[idx]
        hi = jet_pt_bins[idx + 1]

        pts.append((lo + hi) / 2)
        err_pts.append((hi - lo) / 2)

        wp_eff = _effective_pcbt_wp_for_sf_lookup(args, flav, WP)
        name = f"SF{flav}_pcbt{wp_eff}_{lo}_{hi}"
        result = resolve_sf_point(
            args,
            flav,
            WP,
            lo,
            hi,
            name,
            filename,
            fit_name=args.fit_name,
        )
        sf, err = result
        sfs.append(sf)
        errs.append(err)

    if getattr(args, "use_sfl65_from_7065", False) and flav == "l" and int(WP) == 65:
        return get_plot_values(70, flav, args, jet_pt_bins)

    return sfs, errs, pts, err_pts






def CDI_pt_bins(edges):
    pts = []
    errs = []

    for idx in range(len(edges) - 1):
        pts.append((edges[idx] + edges[idx + 1]) / 2)
        errs.append((edges[idx + 1] - edges[idx]) / 2)

    return pts, errs


if __name__ == "__main__":
    main()
