# src/plot_tools/all_in_one_scale_factor.py

import copy
import importlib
import os
import sys

import smplotlib
import matplotlib.pyplot as plt
import numpy as np

from messages import fail, info, warn
from plot_tools.readCDI import CDI_SFs_reader, _bin_matches_wp, get_cdi_sf_for_light_bin, sum_in_quadrature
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
)

import config_tools.arguments_utils as arguments_utils
import config_tools.effmc_utils as effmc_utils
import config_tools.samples_utils as samples_utils

from config_tools.fit_model import (
    config_path,
    fit_output_dir,
    fit_results_path,
    load_manifest_for_config,
    manifest_summary,
    uses_alt_ttbar_sample,
)

REFERENCE_LABEL_CDI = "CDI"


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


def _manifest_ttbar_observed_samples(args):
    summary = getattr(args, "fit_manifest_summary", None)
    if not summary:
        return []

    return [
        sample
        for sample in summary.get("observed_samples", {}).get("ttbar_sl", [])
        if samples_utils.classify_sample(sample).role != "ttbar_data"
    ]


def _fit_results_filename(args):
    return fit_results_path(args)


def _fit_output_dir(args):
    return fit_output_dir(args)


def _require_fit_results(args):
    filename = _fit_results_filename(args)
    if os.path.exists(filename):
        return filename

    fail(
        "Missing TREx fit result file for plotting:\n"
        f"  {filename}\n"
        "Produce it with:\n"
        f"  trex-fitter hwfdp {config_path(args, '')}"
    )
    sys.stdout.flush()
    sys.stderr.flush()
    os._exit(1)


def _plot_overlay_with_length_guard(ax, xvals, yvals, xerrs, yerrs, warn_label, **plot_kwargs):
    lengths = [len(xvals), len(yvals), len(xerrs), len(yerrs)]
    n = min(lengths) if lengths else 0

    if n == 0:
        warn(f"{warn_label} arrays are empty; skipping overlay.")
        return False

    if len(set(lengths)) != 1:
        warn(
            f"{warn_label} lengths mismatch "
            f"(x={len(xvals)}, y={len(yvals)}, xerr={len(xerrs)}, yerr={len(yerrs)}); "
            f"truncating to {n}."
        )

    plot_kwargs.setdefault("label", "")

    ax.errorbar(
        xvals[:n],
        yvals[:n],
        xerr=xerrs[:n],
        yerr=yerrs[:n],
        **plot_kwargs,
    )
    return True


def _map_reference_to_plot_pts(ref_bins, ref_sfs, ref_errs, plot_pts):
    if not ref_bins or not ref_sfs:
        return [], [], []

    ref_pts, _ = CDI_pt_bins(ref_bins)
    if not ref_pts:
        return [], [], []

    mapped_pts = []
    mapped_sfs = []
    mapped_errs = []

    for center in plot_pts:
        idx = min(range(len(ref_pts)), key=lambda k: abs(ref_pts[k] - center))
        mapped_pts.append(center)
        mapped_sfs.append(ref_sfs[idx])
        mapped_errs.append(ref_errs[idx] if idx < len(ref_errs) else 0.0)

    return mapped_pts, mapped_sfs, mapped_errs


def _build_antisf_reference(args, jet_pt_bins, effmc_wp_dic, working_points, flav):
    ref_sfs_wp_dic = {}
    ref_errs_wp_dic = {}

    for wp in working_points:
        wp_str = str(wp)
        mapped_sfs = []
        mapped_errs = []

        for idx in range(len(jet_pt_bins) - 1):
            lo = jet_pt_bins[idx]
            hi = jet_pt_bins[idx + 1]

            # Use the same CDI mapping/fixing strategy as config generation.
            sf = get_cdi_sf_for_light_bin(
                args,
                flav,
                wp_str,
                lo,
                hi,
                analysis_bin_index=idx,
            )

            if sf is None:
                warn(
                    f"CDI anti-SF reference missing for {flav}-jets "
                    f"WP{wp_str}, pT={lo}-{hi}; skipping CDI anti-SF overlay."
                )
                return [], []

            mapped_sfs.append(float(sf))
            mapped_errs.append(0.0)

        ref_sfs_wp_dic[wp_str] = np.array(mapped_sfs, dtype=float)
        ref_errs_wp_dic[wp_str] = np.array(mapped_errs, dtype=float)

    ref_effMCfail = np.ones(len(jet_pt_bins) - 1)
    for eff_val in effmc_wp_dic.values():
        ref_effMCfail -= eff_val

    if np.any(ref_effMCfail <= 0):
        warn("CDI anti-SF reference has non-positive fail efficiency; skipping overlay.")
        return [], []

    ref_sfs = np.ones(len(jet_pt_bins) - 1)
    for wp_str, sf_values in ref_sfs_wp_dic.items():
        ref_sfs -= sf_values * effmc_wp_dic[wp_str]

    ref_sfs /= ref_effMCfail

    ref_errs = np.zeros(len(jet_pt_bins) - 1)
    for wp_str, err_values in ref_errs_wp_dic.items():
        weight = effmc_wp_dic[wp_str] / ref_effMCfail
        ref_errs += (weight * err_values) ** 2

    return ref_sfs.tolist(), np.sqrt(ref_errs).tolist()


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

    if args.settings_file:
        args = arguments_utils.args_from_config(args, parser)
    else:
        fail("Please, provide settings.ini file")
        sys.stdout.flush()
        sys.stderr.flush()
        os._exit(1)

    if getattr(args, "compare_truth", False):
        info("plotting.comparison resolves to truth; using truth-reference SF plotting backend.")
        truth_backend = importlib.import_module("plot_tools.altMCvsNominal")

        exit_code = 0
        try:
            truth_backend.run_from_args(args)
        except SystemExit as exc:
            exit_code = int(exc.code) if isinstance(exc.code, int) else 1

        sys.stdout.flush()
        sys.stderr.flush()
        os._exit(exit_code)

    _attach_manifest(args)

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
    flavours_to_plot = list(flav_axis)

    if getattr(args, "plot_flavor", "all") != "all" and args.plot_flavor in flav_axis:
        flavours_to_plot = [args.plot_flavor]

    fig, axs = build_sf_canvas(flavours_to_plot, xlabel="Jet $p_T$ [GeV]", logx=True)

    if doAntiSFPlot:
        title = f"Run3 166/fb, GN2v01 100-90%, {args.reco_alg}"
    else:
        title = f"Run3 166/fb, GN2v01 {PCBT_WP_LABELS.get(int(WP), str(WP))}%"

    first_axis = next(ax for ax in axs if ax is not None)
    first_axis.set_title(title, fontsize=12)
    add_sf_legend(first_axis, REFERENCE_LABEL_CDI)

    for flav in flavours_to_plot:
        if doAntiSFPlot:
            plotting_antiSF(flav, axs, args, jet_pt_bins)
        else:
            plotting(WP, flav, axs, args, jet_pt_bins)

    if len(flavours_to_plot) > 1:
        hide_touching_ticklabels(axs)

    outdir = f"{_fit_output_dir(args)}/SFsPlots/PCBT_{args.reco_alg}"
    flavour_suffix = ""
    if getattr(args, "plot_flavor", "all") != "all":
        flavour_suffix = f"_{args.plot_flavor}"

    if doAntiSFPlot:
        outpath = f"{outdir}/scale_factor_pcbt_10090{flavour_suffix}.{resolve_output_extension(args)}"
    else:
        outpath = f"{outdir}/scale_factor_pcbt{WP}{flavour_suffix}.{resolve_output_extension(args)}"

    save_plot_figure(fig, outpath)


def plotting(WP, flav, axs, args, jet_pt_bins):
    sfs, errs, pts, err_pts = get_plot_values(WP, flav, args, jet_pt_bins)

    info(f"Fitted {flav}-jets WP{WP} uncertainties: {errs}")

    ax = axs[flav_axis[flav]]

    ax.errorbar(
        pts,
        sfs,
        xerr=err_pts,
        yerr=errs,
        **sf_errorbar_kwargs(flav),
    )

    if args.compare_cdi:
        cdi_bins, cdi_sfs, cdi_errs = CDI_SFs_reader(flav, str(WP))
        cdi_pts, cdi_err_pts = CDI_pt_bins(cdi_bins)

        _plot_overlay_with_length_guard(
            ax,
            cdi_pts,
            cdi_sfs,
            cdi_err_pts,
            cdi_errs,
            f"CDI overlay for {flav}-jets WP{WP}",
            **reference_errorbar_kwargs(),
        )

    if getattr(args, "compare_external_sf", False):
        ext_bins, ext_sfs, ext_errs = external_sf_reader(args, flav, WP)

        if ext_bins:
            ext_pts, ext_err_pts = CDI_pt_bins(ext_bins)
            _plot_overlay_with_length_guard(
                ax,
                ext_pts,
                ext_sfs,
                ext_err_pts,
                ext_errs,
                "External SF overlay",
                **reference_errorbar_kwargs(marker="^", alpha=0.72, colour="0.25"),
            )

    format_sf_axis(ax, flav)


def plotting_antiSF(flav, axs, args, jet_pt_bins):
    pts = []
    err_pts = []

    sfs_by_wp = {}
    errs_by_wp = {}
    effmc_by_wp = {}

    for wp in args.working_points["wp"]:
        wp = int(wp)

        sfs, errs, pts, err_pts = get_plot_values(wp, flav, args, jet_pt_bins)

        sfs_by_wp[str(wp)] = np.array(sfs, dtype=float)
        errs_by_wp[str(wp)] = np.array(errs, dtype=float)

        effs = []
        for idx in range(len(jet_pt_bins) - 1):
            result = extract_effMC_PCBT(args, flav, idx, idx + 1, jet_pt_bins, str(wp))
            effs.append(float(result))

        effmc_by_wp[str(wp)] = np.array(effs, dtype=float)

    if getattr(args, "use_sfl65_from_7065", False) and flav == "l":
        if "70" in sfs_by_wp:
            sfs_by_wp["65"] = sfs_by_wp["70"].copy()
            errs_by_wp["65"] = errs_by_wp["70"].copy()

    if not effmc_by_wp:
        warn(f"No effMC values available for {flav}-jets anti-SF plot.")
        return

    reference_wp = next(iter(effmc_by_wp))
    eff_fail = np.ones(len(effmc_by_wp[reference_wp]))

    for effs in effmc_by_wp.values():
        eff_fail -= effs

    anti_sfs = np.ones(len(eff_fail))
    for wp in sfs_by_wp:
        anti_sfs -= sfs_by_wp[wp] * effmc_by_wp[wp]

    anti_sfs /= eff_fail

    anti_errs = np.zeros(len(eff_fail))
    for wp in sfs_by_wp:
        weight = effmc_by_wp[wp] / eff_fail
        anti_errs += (weight * errs_by_wp[wp]) ** 2

    anti_errs = np.sqrt(anti_errs)

    ax = axs[flav_axis[flav]]

    ax.errorbar(
        pts,
        anti_sfs,
        xerr=err_pts,
        yerr=anti_errs,
        **sf_errorbar_kwargs(flav),
    )

    if args.compare_cdi:
        cdi_antisf, cdi_errs = _build_antisf_reference(
            args,
            jet_pt_bins,
            effmc_by_wp,
            args.working_points["wp"],
            flav,
        )

        _plot_overlay_with_length_guard(
            ax,
            pts,
            cdi_antisf,
            err_pts,
            cdi_errs,
            f"CDI anti-SF overlay for {flav}-jets",
            **reference_errorbar_kwargs(),
        )

    if getattr(args, "compare_external_sf", False):
        try:
            ext_sfs, ext_errs = _build_antisf_reference(
                pts,
                effmc_by_wp,
                args.working_points["wp"],
                lambda ref_flav, wp_int: external_sf_reader(args, ref_flav, wp_int),
                flav,
            )

            _plot_overlay_with_length_guard(
                ax,
                pts,
                ext_sfs,
                err_pts,
                ext_errs,
                "External anti-SF overlay",
                **reference_errorbar_kwargs(marker="^", alpha=0.72, colour="0.25"),
            )

        except Exception:
            warn("Failed to overlay external anti-SF; skipping external overlay.")

    format_sf_axis(ax, flav, anti_sf=True)


def save_figure_PCBT(args, jet_pt_bin):
    flavours_to_plot = list(flav_axis)

    if getattr(args, "plot_flavor", "all") != "all" and args.plot_flavor in flav_axis:
        flavours_to_plot = [args.plot_flavor]

    fig, axs = build_sf_canvas(flavours_to_plot, xlabel="GN2v01 PCBT", logx=False)

    pt_bin_lo = ""
    pt_bin_hi = ""

    for key in args.jet_pt:
        if args.jet_pt[key][0] == jet_pt_bin:
            pt_bin_lo = str(jet_pt_bin)
            pt_bin_hi = str(args.jet_pt[key][1])

    first_axis = next(ax for ax in axs if ax is not None)
    first_axis.set_title(
        f"Run3 166/fb, GN2v01, Jet $p_T$ = {pt_bin_lo}-{pt_bin_hi} [GeV]",
        fontsize=12,
    )
    add_sf_legend(first_axis, REFERENCE_LABEL_CDI)

    for flav in flavours_to_plot:
        plotting_PCBTSF_pt(flav, axs, args, jet_pt_bin)

    if len(flavours_to_plot) > 1:
        hide_touching_ticklabels(axs)

    outdir = f"{_fit_output_dir(args)}/SFsPlots/PCBT_PTBIN{jet_pt_bin}_{args.reco_alg}"
    outpath = f"{outdir}/scale_factor_pcbt_{jet_pt_bin}.{resolve_output_extension(args)}"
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
        warn(f"Could not resolve pT bin starting at {jet_pt_bin}; using fallback values.")
        pt_bin_lo = str(jet_pt_bin)
        pt_bin_hi = ""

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
        if result is not None:
            mean, error = result
            SFs.append(mean)
            errSFs.append(error)
            continue

        SFs.append(1.0)
        errSFs.append(0.0)

    if getattr(args, "use_sfl65_from_7065", False) and flav == "l":
        try:
            idx70 = [str(x) for x in wps].index("70")
            idx65 = [str(x) for x in wps].index("65")
            SFs[idx65] = SFs[idx70]
            errSFs[idx65] = errSFs[idx70]
        except ValueError:
            pass

    return SFs, errSFs, wps


def extract_SF(filename, args, flavour, i, j, jet_pt_bins, wp=""):
    wp_eff = _effective_pcbt_wp_for_sf_lookup(args, flavour, wp)
    name = f"SF{flavour}_pcbt{wp_eff}_{jet_pt_bins[i]}_{jet_pt_bins[j]}"
    return resolve_sf_point(
        args,
        flavour,
        wp,
        jet_pt_bins[i],
        jet_pt_bins[j],
        name,
        filename,
        fit_name=args.fit_name,
    )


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
        if result is not None:
            sf, err = result
            sfs.append(sf)
            errs.append(err)
            continue

        sfs.append(1.0)
        errs.append(0.0)

    if getattr(args, "use_sfl65_from_7065", False) and flav == "l" and int(WP) == 65:
        return get_plot_values(70, flav, args, jet_pt_bins)

    return sfs, errs, pts, err_pts


def extract_effMC_PCBT(args, flavour, i, j, jet_pt_bins, wp, zll_alt=False):
    effmc, _ = effmc_utils.get_mc_eff_pt_sim(
        flavour,
        args,
        wp,
        jet_pt_bins[i],
        jet_pt_bins[j],
        zll_alt=zll_alt,
    )

    return float(effmc)


def extract_effMC_H7(args, flavour, i, j, jet_pt_bins, wp):
    args_eff = args
    manifest_samples = _manifest_ttbar_observed_samples(args)

    if manifest_samples:
        args_eff = copy.copy(args)
        args_eff.samples = ",".join(manifest_samples)

    effmc, _ = effmc_utils.get_mc_eff_pt_sim(
        flavour,
        args_eff,
        wp,
        jet_pt_bins[i],
        jet_pt_bins[j],
    )

    return float(effmc)


def external_sf_reader(args, flav, WP):
    path = getattr(args, "external_sf_file", "").strip()

    if not path:
        return [], [], []

    if not os.path.exists(path):
        warn(f"External SF file not found: {path}")
        return [], [], []

    entries = []

    bin_pattern = re.compile(r"bin\((\d+)<pt<(\d+),([^)]+)\)\s*{([^}]*)}")
    central_pattern = re.compile(r"central_value\(\s*([\d.]+)\s*,\s*([\d.]+)%?\s*\)")
    sys_pattern = re.compile(r"sys\([a-zA-Z0-9_]+,([\d.-]+)%\)")
    usys_pattern = re.compile(r"usys\([a-zA-Z0-9_]+,([\d.-]+)%\)")

    with open(path) as handle:
        content = handle.read()

    present_flavs = set()
    for name in ("light", "charm", "heavy", "b", "c", "l"):
        if name in content:
            present_flavs.add(name)

    flav_map = {"l": "light", "c": "charm", "b": "heavy"}

    if present_flavs:
        mapped = flav_map.get(flav, "")
        if mapped and mapped not in content:
            return [], [], []

    for pt_min, pt_max, descriptor, body in bin_pattern.findall(content):
        if not _bin_matches_wp(descriptor, str(WP)):
            continue

        central_match = central_pattern.search(body)
        if not central_match:
            continue

        central = float(central_match.group(1))
        central_percent = float(central_match.group(2))

        sys_percentages = [float(s) for s in sys_pattern.findall(body)]
        usys_percentages = [float(u) for u in usys_pattern.findall(body)]

        if getattr(args, "show_cdi_uncertainty", True):
            stat_abs = central * central_percent / 100.0
            syst_abs = [central * p / 100.0 for p in sys_percentages + usys_percentages]
            err = sum_in_quadrature([stat_abs] + syst_abs)
        else:
            err = central * central_percent / 100.0

        pt_min = int(pt_min)
        pt_max = int(pt_max)

        if any(entry[0] == pt_min and entry[1] == pt_max for entry in entries):
            continue

        entries.append((pt_min, pt_max, central, err))

    if not entries:
        return [], [], []

    entries.sort(key=lambda item: item[0])

    edges = [entry[0] for entry in entries]
    edges.append(entries[-1][1])

    return edges, [entry[2] for entry in entries], [entry[3] for entry in entries]


def CDI_pt_bins(edges):
    pts = []
    errs = []

    for idx in range(len(edges) - 1):
        pts.append((edges[idx] + edges[idx + 1]) / 2)
        errs.append((edges[idx + 1] - edges[idx]) / 2)

    return pts, errs


if __name__ == "__main__":
    main()
