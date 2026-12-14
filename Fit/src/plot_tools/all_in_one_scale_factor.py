"""`plotsf`: the SFs of one fit.

Figures: SF vs pT per exclusive PCBT interval, the derived 100-90 AntiSF, the cumulative working points (fit
covariance propagated) and SF vs PCBT interval per pT bin. Every SF sits at the centre of its physical pT bin with a
bar over the bin; a fixed SF is an open marker without an error bar. Only the flavours the prescription calibrates
are drawn (sf_plot_style.calibrated_flavours).

Reference ([plotting] reference; auto: truth for target = alt_mc, cdi for a data fit with a [cdi] section, else
none), drawn as a grey open diamond (sf_plot_style.ORDINARY_REFERENCE_STYLE):
  truth  the generator truth (alternative / nominal efficiency of the same interval and pT bin) on the fit bins, also
         for the 100-90 AntiSF and the cumulative working points;
  cdi    the external CDI SF of the exclusive interval (incl. 100-90) at the centre of its own native pT interval with
         a bar over it (cdi.cdi_bin: the identical bin, else the documented positional correspondence); a fit bin
         without a CDI interval is omitted with a warning. The cumulative working points have no CDI reference (the
         CDI holds exclusive intervals without correlations), and the SF-vs-PCBT figures only draw CDI intervals
         identical to the fit pT bin (a categorical axis cannot show a different pT support);
  none   the fitted SFs alone (e.g. the flip tag, which has no direct-tag CDI).
Multi-fit comparisons, reference ratios and the compact summaries: `plotsfcompare`.
"""

import argparse
from dataclasses import replace

import numpy as np

from config_tools import fit_paths, settings as settings_module
from config_tools.settings import TAGGED
from messages import warn
from plot_tools.sf_axis_limits import apply_fit_array_limits
from plot_tools.sf_plot_style import (
    FIT_OFFSET,
    FLAV_AXIS,
    ORDINARY_REFERENCE_STYLE,
    PCBT_WP_LABELS,
    REFERENCE_OFFSET,
    add_sf_legend,
    apply_sf_style,
    bin_extent,
    build_sf_canvas,
    calibrated_flavours,
    dodge,
    draw_reference,
    draw_sf_points,
    format_sf_axis,
    make_gn2_pcbt_title,
    mark_clipped_reference,
    reference_errorbar_kwargs,
    save_figure_formats,
    series_label,
    sf_errorbar_kwargs,
)
from plot_tools.sf_points import selected_flavours
from plot_tools.sf_result_lookup import fit_result, fitted_antisf, fitted_cumulative_sf, resolve_sf_point

REFERENCE_LABEL = {"truth": "Truth SFs", "cdi": "CDI"}
_WARNED: set = set()


def _flavours_to_plot(args):
    calibrated = calibrated_flavours(args)
    return [f for f in selected_flavours(args) if f in calibrated]


def _reference(args):
    """truth, cdi or None (the [plotting] reference of the fit)."""
    return None if args.plotting.reference == "none" else args.plotting.reference


def _truth_points(args, flav, intervals, bins):
    """Generator-truth SFs (value list, error list) of `intervals` (one exclusive interval, or the tagged intervals
    of a cumulative working point) in the pT `bins`."""
    from config_tools.efficiency import efficiencies

    points = [efficiencies(args).truth(flav, intervals, (lo, hi)) for lo, hi in bins]
    return [float(p.ratio) for p in points], [abs(float(p.ratio_error)) for p in points]


def _cdi_points(args, flav, wp, bins):
    """CDI entries (fit_low, fit_high, cdi_low, cdi_high), values and errors of the exclusive interval `wp` in the fit
    `bins`; a bin without a CDI interval is left out (one warning per flavour and interval)."""
    from config_tools.cdi import cdi_bin, cdi_sf

    entries, values, errors = [], [], []
    for lo, hi in bins:
        try:
            native = cdi_bin(args, flav, wp, (lo, hi))
            value, error = cdi_sf(args, flav, wp, (lo, hi))
        except (RuntimeError, ValueError, FileNotFoundError) as error:
            if (flav, wp, lo) not in _WARNED:
                _WARNED.add((flav, wp, lo))
                warn(f"no CDI reference for {flav}-jets PCBT {wp}, pT {lo}-{hi} GeV (not drawn): {error}")
            continue
        entries.append((lo, hi, *native))
        values.append(float(value))
        errors.append(abs(float(error)))
    return entries, values, errors


def _draw_reference(ax, args, flav, intervals, edges):
    """The fit's reference on the SF-vs-pT axis; returns (x, values, errors) for the axis limits, or None.
    intervals: one exclusive interval (str) or the tagged intervals of a cumulative working point (list)."""
    kind = _reference(args)
    bins = list(zip(edges[:-1], edges[1:]))
    if kind == "truth":
        values, errors = _truth_points(args, flav, intervals, bins)
        entries = [(lo, hi, lo, hi) for lo, hi in bins]
    elif kind == "cdi" and isinstance(intervals, str):
        entries, values, errors = _cdi_points(args, flav, intervals, bins)
    else:
        return None
    if not entries:
        return None
    shown = errors if args.plotting.show_reference_uncertainty else None
    xs = draw_reference(ax, entries, values, shown, **ORDINARY_REFERENCE_STYLE)
    return xs, values, errors


def _finish_axis(ax, args, flav, xs, values, errors, reference, anti_sf=False, **limits):
    format_sf_axis(ax, flav, anti_sf=anti_sf)
    ref_x, ref_values, ref_errors = reference or (None, None, None)
    shown = ref_errors if args.plotting.show_reference_uncertainty else None
    apply_fit_array_limits(ax, xs, values, y_errors=errors, reference_values=ref_values, reference_errors=shown,
                           **limits)
    if reference and args.plotting.show_reference_uncertainty:
        mark_clipped_reference(ax, ref_x, ref_values, ref_errors)


def _legend(axs, args, flavours, references):
    """Legend after drawing: the reference entry only when a reference was drawn."""
    first_axis = next(ax for ax in axs if ax is not None)
    label = REFERENCE_LABEL[_reference(args)] if any(references.values()) else None
    add_sf_legend(first_axis, label, flavours=flavours, fit_label=series_label(args))
    return first_axis


def _debug(args, message):
    if args.verbose:
        print(message)


def _save(fig, args, folder, name, flavours):
    suffix = "" if set(args.plotting.flavours) == {"b", "c", "l"} else "_" + "_".join(flavours)
    save_figure_formats(fig, f"{fit_paths.resolve_trex_output_dir(args)}/SFsPlots/{folder}/{name}{suffix}",
                        args.plotting.formats)


def main(argv=None):
    parser = settings_module.add_arguments(argparse.ArgumentParser(description="Plot the fitted SFs"))
    parser.add_argument("--formats", help="override [plotting] formats")
    namespace = parser.parse_args(argv)
    apply_sf_style()
    args = settings_module.from_arguments(namespace)
    if namespace.formats is not None:
        formats = tuple(item.strip() for item in namespace.formats.split(","))
        if not set(formats) <= {"pdf", "png"} or len(set(formats)) != len(formats):
            parser.error("--formats requires distinct comma-separated values from pdf,png")
        args = replace(args, plotting=replace(args.plotting, formats=formats))

    fit_result(args)        # refuse a missing or unaccepted fit before drawing anything
    edges = list(args.pt_edges)
    kind = _reference(args)
    print("[plotsf] Generating physical SF figures " + {"truth": "with the generator truth",
                                                        "cdi": "with the CDI reference"}.get(
        kind, "without a reference ([plotting] reference = none" + (": no direct-tag CDI for GN2Flip)"
                                                                     if args.tagger == "GN2Flip" else ")")), flush=True)
    for wp in args.working_points:
        save_figure(int(wp), args, edges)
    save_figure(100, args, edges, doAntiSFPlot=True)
    for wp in args.working_points:
        save_figure_cumulative(int(wp), args, edges)
    for low, _ in args.pt_bins:
        save_figure_PCBT(args, low)
    print(f"[plotsf] Completed: {fit_paths.resolve_trex_output_dir(args)}/SFsPlots", flush=True)
    return 0


def save_figure(WP, args, jet_pt_bins, doAntiSFPlot=False):
    flavours = _flavours_to_plot(args)
    fig, axs = build_sf_canvas(flavours, xlabel=r"Jet $p_{\mathrm{T}}$ [GeV]", pt_edges=jet_pt_bins)
    references = {flav: plotting_antiSF(flav, axs, args, jet_pt_bins) if doAntiSFPlot
                  else plotting(WP, flav, axs, args, jet_pt_bins) for flav in flavours}
    _legend(axs, args, flavours, references).set_title(
        make_gn2_pcbt_title(wp=WP, anti_sf=doAntiSFPlot, tagger=args.tagger))
    name = "scale_factor_pcbt_10090" if doAntiSFPlot else f"scale_factor_pcbt{WP}"
    _save(fig, args, f"PCBT_{args.reco_alg}", name, flavours)


def plotting(WP, flav, axs, args, jet_pt_bins):
    sfs, errs = get_plot_values(WP, flav, args, jet_pt_bins)
    _debug(args, f"Fitted {flav}-jets WP{WP} uncertainties: {errs}")
    ax = axs[FLAV_AXIS[flav]]
    pts = dodge(jet_pt_bins, 0.0)
    draw_sf_points(ax, pts, sfs, yerr=errs, xerr=bin_extent(pts, jet_pt_bins), **sf_errorbar_kwargs(flav))
    reference = _draw_reference(ax, args, flav, str(WP), jet_pt_bins)
    _finish_axis(ax, args, flav, pts, sfs, errs, reference)
    return reference


def plotting_antiSF(flav, axs, args, jet_pt_bins):
    """The derived 100-90 AntiSF (fit covariance propagated), with the truth or the CDI 100-90 reference."""
    by_wp = {wp: get_plot_values(int(wp), flav, args, jet_pt_bins)[0] for wp in args.working_points}
    anti_sfs, anti_errs = [], []
    for index, (lo, hi) in enumerate(zip(jet_pt_bins[:-1], jet_pt_bins[1:])):
        value, error = fitted_antisf(args, flav, (lo, hi), {wp: by_wp[wp][index] for wp in by_wp})
        anti_sfs.append(value)
        anti_errs.append(error)
    _debug(args, f"Derived fitted 100-90 {flav}-jet uncertainties: {anti_errs}")
    if np.allclose(np.asarray(anti_errs, dtype=float), 0.0):
        warn(f"Derived fitted 100-90 {flav}-jet uncertainties are all zero: every contributing SF is fixed.")
    ax = axs[FLAV_AXIS[flav]]
    pts = dodge(jet_pt_bins, 0.0)
    draw_sf_points(ax, pts, anti_sfs, yerr=anti_errs, xerr=bin_extent(pts, jet_pt_bins), **sf_errorbar_kwargs(flav))
    reference = _draw_reference(ax, args, flav, "100", jet_pt_bins)
    _finish_axis(ax, args, flav, pts, anti_sfs, anti_errs, reference, anti_sf=True, minimum_y_padding=5.0e-4)
    return reference


def save_figure_PCBT(args, jet_pt_bin):
    """SF versus PCBT interval in one pT bin (the reference beside each fitted point)."""
    flavours = _flavours_to_plot(args)
    lo, hi = next((low, high) for low, high in args.pt_bins if low == jet_pt_bin)
    fig, axs = build_sf_canvas(flavours, xlabel=f"{args.tagger} PCBT interval [%]", logx=False)
    references = {flav: plotting_PCBTSF_pt(flav, axs, args, (lo, hi)) for flav in flavours}
    _legend(axs, args, flavours, references).set_title(
        f"{args.tagger} · " + rf"Jet $p_{{\mathrm{{T}}}}$ {lo}–{hi} GeV")
    _save(fig, args, f"PCBT_PTBIN{jet_pt_bin}_{args.reco_alg}", f"scale_factor_pcbt_{jet_pt_bin}", flavours)


def plotting_PCBTSF_pt(flav, axs, args, pt_bin):
    wps = list(args.working_points)
    filename = str(fit_paths.resolve_fit_result_file(args))
    points = [resolve_sf_point(args, flav, wp, pt_bin[0], pt_bin[1], f"SF{flav}_pcbt{wp}_{pt_bin[0]}_{pt_bin[1]}",
                               filename, fit_name=args.fit_name) for wp in wps]
    sfs, errs = [float(v) for v, _ in points], [abs(float(e)) for _, e in points]
    x_positions = np.arange(len(wps))
    ax = axs[FLAV_AXIS[flav]]
    kind = _reference(args)
    ref_x, values, errors = [], [], []
    if kind == "truth":
        truths = [_truth_points(args, flav, str(wp), [pt_bin]) for wp in wps]
        ref_x, values, errors = list(x_positions), [v[0] for v, _ in truths], [e[0] for _, e in truths]
    elif kind == "cdi":
        # categorical axis: only CDI intervals with the fit's own pT bin (a different native interval is not shown)
        for x, wp in zip(x_positions, wps):
            entries, value, error = _cdi_points(args, flav, str(wp), [pt_bin])
            if entries and tuple(entries[0][2:]) == tuple(pt_bin):
                ref_x.append(x)
                values.append(value[0])
                errors.append(error[0])
    reference = None
    draw_sf_points(ax, x_positions + (FIT_OFFSET if ref_x else 0.0), sfs, yerr=errs, **sf_errorbar_kwargs(flav))
    if ref_x:
        ref_x = np.asarray(ref_x) + REFERENCE_OFFSET      # categorical axis: beside the fit, not behind it
        ax.errorbar(ref_x, values, yerr=errors if args.plotting.show_reference_uncertainty else None,
                    **reference_errorbar_kwargs())
        reference = (ref_x, values, errors)
    ax.set_xticks(x_positions)
    ax.set_xticklabels([PCBT_WP_LABELS.get(int(wp), str(wp)).replace("-", "–") for wp in wps])
    _finish_axis(ax, args, flav, x_positions, sfs, errs, reference, set_x=False)
    return reference


def get_plot_values(WP, flav, args, jet_pt_bins):
    """Fitted (or fixed) SF and error of one exclusive interval in every fit pT bin."""
    filename = str(fit_paths.resolve_fit_result_file(args))
    sfs, errs = [], []
    for lo, hi in zip(jet_pt_bins[:-1], jet_pt_bins[1:]):
        sf, err = resolve_sf_point(args, flav, WP, lo, hi, f"SF{flav}_pcbt{WP}_{lo}_{hi}", filename,
                                   fit_name=args.fit_name)
        sfs.append(float(sf))
        errs.append(abs(float(err)))
    return sfs, errs


def save_figure_cumulative(WP, args, jet_pt_bins):
    """Cumulative working-point SFs (every tagged interval at least as tight as WP), fit covariance propagated; in
    MC-to-MC fits with the cumulative generator-truth efficiency ratio. Data fits have no cumulative reference here:
    the CDI files hold exclusive intervals without correlations."""
    flavours = _flavours_to_plot(args)
    fig, axs = build_sf_canvas(flavours, xlabel=r"Jet $p_{\mathrm{T}}$ [GeV]", pt_edges=jet_pt_bins)
    references = {}
    intervals = TAGGED[TAGGED.index(str(WP)):]
    for flav in flavours:
        by_wp = {wp: get_plot_values(int(wp), flav, args, jet_pt_bins)[0] for wp in args.working_points}
        values, errors = [], []
        for index, (lo, hi) in enumerate(zip(jet_pt_bins[:-1], jet_pt_bins[1:])):
            value, error = fitted_cumulative_sf(args, flav, (lo, hi), WP, {wp: by_wp[wp][index] for wp in by_wp})
            values.append(value)
            errors.append(error)
        ax = axs[FLAV_AXIS[flav]]
        pts = dodge(jet_pt_bins, 0.0)
        draw_sf_points(ax, pts, values, yerr=errors, xerr=bin_extent(pts, jet_pt_bins), **sf_errorbar_kwargs(flav))
        references[flav] = _draw_reference(ax, args, flav, intervals, jet_pt_bins)
        _finish_axis(ax, args, flav, pts, values, errors, references[flav])
    _legend(axs, args, flavours, references).set_title(f"{args.tagger} cumulative WP {WP}")
    _save(fig, args, f"Cumulative_{args.reco_alg}", f"scale_factor_cumulative_wp{WP}", flavours)


if __name__ == "__main__":
    main()
