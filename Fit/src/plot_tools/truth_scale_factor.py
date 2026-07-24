# src/plot_tools/truth_scale_factor.py

import os

from messages import fail, info
from plot_tools.sf_result_lookup import resolve_sf_point
from plot_tools.sf_axis_limits import apply_fit_array_limits
from plot_tools.sf_plot_style import (
    FLAV_AXIS as flav_axis,
    add_sf_legend,
    build_sf_canvas,
    format_sf_axis,
    hide_touching_ticklabels,
    reference_errorbar_kwargs,
    resolve_output_extension,
    save_figure as save_plot_figure,
    sf_errorbar_kwargs,
    make_gn2_pcbt_title,
)

import config_tools.arguments_utils as arguments_utils
from config_tools.antisf_policy import antisf_coefficients, evaluate_antisf
import config_tools.truth_reference as truth_reference
from plot_tools.sf_points import selected_flavours

from config_tools.fit_model import (
    fit_output_dir,
    fit_results_path,
)

REFERENCE_LABEL_TRUTH = "Truth SFs"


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


def _require_fit_results(args):
    filename = fit_results_path(args)
    if not os.path.isfile(filename):
        raise FileNotFoundError(
            "Missing TREx fit result file for plotting:\n"
            f"  {filename}"
        )
    return filename


def main():
    parser = arguments_utils.parser_arguments()
    args = parser.parse_args()

    if args.settings_file:
        args = arguments_utils.args_from_config(args, parser)
    else:
        fail("Please, provide settings.ini file")
        raise SystemExit(1)

    run_from_args(args)


def run_from_args(args):
    jet_pt_bins = [args.jet_pt[key][0] for key in args.jet_pt]
    jet_pt_bins.append(args.jet_pt[list(args.jet_pt)[-1]][1])
    wps = args.working_points["wp"]

    _require_fit_results(args)
    info("Producing fitted SF and truth-reference plots for PCBT")

    for wp in wps:
        info(f"Producing SF vs pT for PCBT WP={wp}")
        save_figure(int(wp), args, jet_pt_bins)

    info("Producing derived 100-90 anti-SF vs pT")
    save_figure(100, args, jet_pt_bins, doAntiSFPlot=True)


def save_figure(WP, args, jet_pt_bins, doAntiSFPlot=False):
    flavours_to_plot = _flavours_to_plot(args)
    fig, axs = build_sf_canvas(
        flavours_to_plot,
        xlabel="Jet $p_T$ [GeV]",
        logx=True,
    )

    first_axis = next(ax for ax in axs if ax is not None)
    first_axis.set_title(
        make_gn2_pcbt_title(
            wp=WP,
            reco_alg=args.reco_alg,
            is_run2=getattr(args, "isRun2", False),
            anti_sf=doAntiSFPlot,
            tagger=args.zll_tagger,
        ),
        fontsize=12,
    )
    add_sf_legend(
        first_axis,
        REFERENCE_LABEL_TRUTH,
        flavours=flavours_to_plot,
    )

    for flavour in flavours_to_plot:
        if doAntiSFPlot:
            plotting_antiSF(flavour, axs, args, jet_pt_bins)
        else:
            plotting(WP, flavour, axs, args, jet_pt_bins)

    if len(flavours_to_plot) > 1:
        hide_touching_ticklabels(axs)

    outdir = f"{fit_output_dir(args)}/SFsPlots_truthVSfit"
    flavour_suffix = ""
    if str(getattr(args, "plot_flavor", "all") or "all").strip().lower() != "all":
        flavour_suffix = "_" + "_".join(flavours_to_plot)

    filename = "scale_factor_pcbt_10090" if doAntiSFPlot else f"scale_factor_pcbt{WP}"
    outpath = f"{outdir}/{filename}{flavour_suffix}.{resolve_output_extension(args)}"
    save_plot_figure(fig, outpath)


def plotting(WP, flav, axs, args, jet_pt_bins):
    """Plot one fitted tagged interval and its direct truth reference."""

    fit_sfs, fit_errs, pts, err_pts = get_plot_values(
        WP,
        flav,
        args,
        jet_pt_bins,
    )

    truth_sfs = []
    truth_errs = []
    for lo, hi in zip(jet_pt_bins[:-1], jet_pt_bins[1:]):
        value, error = truth_reference.truth_sf_ratio_pcbt_with_error(
            args,
            flav,
            str(WP),
            lo,
            hi,
        )
        truth_sfs.append(float(value))
        truth_errs.append(abs(float(error)))

    ax = axs[flav_axis[flav]]
    ax.errorbar(
        pts,
        fit_sfs,
        xerr=err_pts,
        yerr=fit_errs,
        **sf_errorbar_kwargs(flav),
    )
    ax.errorbar(
        pts,
        truth_sfs,
        xerr=err_pts,
        yerr=truth_errs,
        **reference_errorbar_kwargs(),
    )

    format_sf_axis(ax, flav)
    apply_fit_array_limits(
        ax,
        pts,
        fit_sfs,
        x_errors=err_pts,
        y_errors=fit_errs,
        reference_x_values=pts,
        reference_y_values=truth_sfs,
        reference_x_errors=err_pts,
        reference_y_errors=truth_errs,
    )


def plotting_antiSF(flav, axs, args, jet_pt_bins):
    """Plot fitted and direct truth-reference WP100 fail-category SFs."""

    working_points = [str(wp) for wp in args.working_points["wp"]]
    sfs_by_wp = {}
    errs_by_wp = {}
    pts = []
    err_pts = []

    for wp in working_points:
        sfs, errors, pts, err_pts = get_plot_values(
            int(wp),
            flav,
            args,
            jet_pt_bins,
    )
        sfs_by_wp[wp] = [float(value) for value in sfs]
        errs_by_wp[wp] = [abs(float(value)) for value in errors]

    if (
        getattr(args, "use_sfl65_from_7065", False)
        and flav == "l"
        and "70" in sfs_by_wp
    ):
        sfs_by_wp["65"] = list(sfs_by_wp["70"])
        errs_by_wp["65"] = list(errs_by_wp["70"])

    fitted = []
    fitted_errors = []
    truth = []
    truth_errors = []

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
        fitted.append(value)
        fitted_errors.append(error)

        truth_value, truth_error = truth_reference.truth_sf_ratio_pcbt_with_error(
            args,
            flav,
            "100",
            lo,
            hi,
        )
        truth.append(float(truth_value))
        truth_errors.append(abs(float(truth_error)))

    info(
        f"Derived fitted 100-90 {flav}-jet uncertainties: "
        f"{fitted_errors}"
    )
    info(
        f"Truth 100-90 {flav}-jet uncertainties: "
        f"{truth_errors}"
    )

    ax = axs[flav_axis[flav]]
    ax.errorbar(
        pts,
        fitted,
        xerr=err_pts,
        yerr=fitted_errors,
        **sf_errorbar_kwargs(flav),
    )
    ax.errorbar(
        pts,
        truth,
        xerr=err_pts,
        yerr=truth_errors,
        **reference_errorbar_kwargs(),
    )

    format_sf_axis(ax, flav, anti_sf=True)
    apply_fit_array_limits(
        ax,
        pts,
        fitted,
        x_errors=err_pts,
        y_errors=fitted_errors,
        reference_x_values=pts,
        reference_y_values=truth,
        reference_x_errors=err_pts,
        reference_y_errors=truth_errors,
        minimum_y_padding=5.0e-4,
    )


def get_plot_values(
    WP,
    flav,
    args,
    jet_pt_bins,
):
    """Read fitted or fixed SF points for the current settings fit."""

    filename = fit_results_path(args)

    sfs = []
    errs = []
    pts = []
    err_pts = []

    for idx in range(
        len(jet_pt_bins) - 1
    ):
        lo = jet_pt_bins[idx]
        hi = jet_pt_bins[idx + 1]

        pts.append(
            (lo + hi) / 2
        )
        err_pts.append(
            (hi - lo) / 2
        )

        wp_eff = (
            _effective_pcbt_wp_for_sf_lookup(
                args,
                flav,
                WP,
            )
        )

        normfactor_name = (
            f"SF{flav}_pcbt{wp_eff}_"
            f"{lo}_{hi}"
        )

        sf, error = resolve_sf_point(
            args,
            flav,
            WP,
            lo,
            hi,
            normfactor_name,
            filename,
        )

        sfs.append(float(sf))
        errs.append(
            abs(float(error))
        )

    if (
        getattr(
            args,
            "use_sfl65_from_7065",
            False,
        )
        and flav == "l"
        and int(WP) == 65
    ):
        return get_plot_values(
            70,
            flav,
            args,
            jet_pt_bins,
        )

    return (
        sfs,
        errs,
        pts,
        err_pts,
    )



if __name__ == "__main__":
    main()
