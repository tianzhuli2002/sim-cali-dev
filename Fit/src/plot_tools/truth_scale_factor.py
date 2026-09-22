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
    save_figure_formats,
    save_figure as save_plot_figure,
    sf_errorbar_kwargs,
    make_gn2_pcbt_title,
)

import config_tools.arguments_utils as arguments_utils
from config_tools.antisf_policy import (
    antisf_coefficients,
    evaluate_antisf,
    sf_covariance_from_correlation,
)
from config_tools.parameter_policy import sf_parameter_wp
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
    return sf_parameter_wp(args, flavour, wp)


def _require_fit_results(args):
    filename = fit_results_path(args)
    if not os.path.isfile(filename):
        raise FileNotFoundError(
            "Missing TREx fit result file for plotting:\n"
            f"  {filename}"
        )
    return filename


def _fit_sf_correlation(args):
    from plot_tools.correlation import load_correlation_matrix

    _, matrix = load_correlation_matrix(fit_output_dir(args))
    return matrix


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
    wps = args.working_points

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
            tagger=args.zll_parent_tagger,
        ),
        fontsize=12,
    )
    add_sf_legend(
        first_axis,
        REFERENCE_LABEL_TRUTH,
        flavours=flavours_to_plot,
    )
    correlation_matrix = _fit_sf_correlation(args) if doAntiSFPlot else None

    for flavour in flavours_to_plot:
        if doAntiSFPlot:
            plotting_antiSF(flavour, axs, args, jet_pt_bins, correlation_matrix)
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
    save_figure_formats(
        fig,
        str(outpath.rsplit(".", 1)[0]),
        getattr(args, "output_formats", (resolve_output_extension(args),)),
    )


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
        truth = truth_reference.truth_sf_pcbt(
            args,
            flav,
            str(WP),
            lo,
            hi,
        )
        truth_sfs.append(float(truth.ratio))
        truth_errs.append(abs(float(truth.ratio_error)))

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
        yerr=truth_errs if args.show_reference_uncertainty else None,
        **reference_errorbar_kwargs(),
    )

    format_sf_axis(ax, flav)
    apply_fit_array_limits(
        ax,
        pts,
        fit_sfs,
        x_errors=err_pts,
        y_errors=fit_errs,
        reference_values=truth_sfs,
        reference_errors=truth_errs,
        include_reference_errors=args.show_reference_uncertainty,
    )


def plotting_antiSF(flav, axs, args, jet_pt_bins, correlation_matrix):
    """Plot fitted and direct truth-reference WP100 fail-category SFs."""

    working_points = list(args.working_points)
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
            sf_covariance=sf_covariance_from_correlation(
                coefficients,
                {wp: errs_by_wp[wp][index] for wp in working_points},
                correlation_matrix,
            ),
        )
        fitted.append(value)
        fitted_errors.append(error)

        truth_point = truth_reference.truth_sf_pcbt(
            args,
            flav,
            "100",
            lo,
            hi,
        )
        truth.append(float(truth_point.ratio))
        truth_errors.append(abs(float(truth_point.ratio_error)))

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
        yerr=truth_errors if args.show_reference_uncertainty else None,
        **reference_errorbar_kwargs(),
    )

    format_sf_axis(ax, flav, anti_sf=True)
    apply_fit_array_limits(
        ax,
        pts,
        fitted,
        x_errors=err_pts,
        y_errors=fitted_errors,
        minimum_y_padding=5.0e-4,
        reference_values=truth,
        reference_errors=truth_errors,
        include_reference_errors=args.show_reference_uncertainty,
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

    return (
        sfs,
        errs,
        pts,
        err_pts,
    )



if __name__ == "__main__":
    main()
