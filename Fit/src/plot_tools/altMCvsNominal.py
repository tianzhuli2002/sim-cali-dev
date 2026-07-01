# src/plot_tools/altMCvsNominal.py

import copy
import os
import re
from pathlib import Path

import smplotlib
import matplotlib.pyplot as plt
import numpy as np

from messages import fail, info, warn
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
import config_tools.truth_reference as truth_reference

from config_tools.fit_model import (
    config_path,
    fit_output_dir,
    fit_results_path,
    load_manifest_for_config,
    manifest_summary,
)

REFERENCE_LABEL_TRUTH = "Truth SFs"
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
            sample
            for sample in out
            if samples_utils.classify_sample(sample).role not in {"ttbar_data", "zll_data"}
        ]

    return out


def _flavours_to_plot(args):
    requested = str(getattr(args, "plot_flavor", "all") or "all").strip()

    if requested.lower() == "all":
        return list(flav_axis)

    tokens = [
        token.strip()
        for token in re.split(r"[,\s]+", requested)
        if token.strip()
    ]

    invalid = [token for token in tokens if token not in flav_axis]
    if invalid:
        fail(
            f"Invalid plot_flavor value(s): {invalid}. "
            f"Allowed values are: all, {', '.join(flav_axis)} "
            "or comma-separated subsets such as l,c."
        )
        raise SystemExit(1)

    return [flav for flav in flav_axis if flav in tokens]


def _effective_pcbt_wp_for_sf_lookup(args, flavour, wp):
    wp_str = str(wp)

    if (
        flavour == "l"
        and wp_str == "65"
        and getattr(args, "merge_SFl_65_70_PCBT", False)
    ):
        return "70"

    return wp_str


def _pcbt_wp_for_truth_eff(_args, wp):
    return str(wp)


def _fit_subdir(args, fit_name, variant):
    if variant not in {"altMC", "nominal"}:
        raise ValueError(f"Unknown fit variant: {variant}")
    return fit_output_dir(args, fit_name)


def _fit_result_txt(args, fit_name, variant):
    if variant not in {"altMC", "nominal"}:
        raise ValueError(f"Unknown fit variant: {variant}")
    return fit_results_path(args, fit_name)


def _require_fit_results(args, fit_name):
    filename = _fit_result_txt(args, fit_name, "altMC")
    if os.path.exists(filename):
        return filename

    fail(
        "Missing TREx fit result file for plotting:\n"
        f"  {filename}\n"
        "Produce it with:\n"
        f"  trex-fitter hwfdp {config_path(args, '')}"
    )
    raise SystemExit(1)


def _resolve_nominal_fit_name(args):
    explicit = getattr(args, "nominal_fit_name", None)
    if explicit:
        return explicit

    explicit_dir = getattr(args, "nominal_fit_dir", None)
    if explicit_dir:
        dirname = os.path.basename(explicit_dir.rstrip("/"))
        prefix = f"SIM_CAL_GN2v01_PCBT_{args.reco_alg}_"

        if dirname.startswith(prefix):
            candidate = dirname[len(prefix):]
        else:
            candidate = dirname

        if os.path.isdir(_fit_subdir(args, candidate, "nominal")):
            return candidate

        warn(f"Could not resolve nominal fit from nominal_fit_dir={explicit_dir!r}.")

    fit_name = getattr(args, "fit_name", "")
    if not fit_name:
        return None

    candidates = []

    if "powheg" in fit_name:
        candidates.extend([
            fit_name.replace("powheg", "nominal"),
            fit_name.replace("_powheg", ""),
        ])

    if "MadGraph" in fit_name:
        candidates.extend([
            fit_name.replace("MadGraph", "nominal"),
            fit_name.replace("MadGraph", "Nominal"),
            fit_name.replace("_MadGraph", ""),
        ])

    for candidate in candidates:
        if os.path.isdir(_fit_subdir(args, candidate, "nominal")):
            return candidate

    return None


def main():
    parser = arguments_utils.parser_arguments()
    args = parser.parse_args()

    if args.settings_file:
        args = arguments_utils.args_from_config(args, parser)
    else:
        fail("Please, provide settings.ini file")
        raise SystemExit(1)

    run_from_args(args)

def _run_lumi_label(args) -> str:
    if getattr(args, "isRun2", False):
        return "Run 3 166/fb" #"Run 2 140/fb"
    return "Run 3 166/fb"

def run_from_args(args):
    _attach_manifest(args)

    jet_pt_bins = []
    for key in args.jet_pt:
        jet_pt_bins.append(args.jet_pt[key][0])
    jet_pt_bins.append(args.jet_pt[list(args.jet_pt)[-1]][1])

    wps = args.working_points["wp"]

    nominal_fit_name = _resolve_nominal_fit_name(args)
    _require_fit_results(args, args.fit_name)
    _print_truth_reference_diagnostics(args, jet_pt_bins, wps)

    info("Producing SF plots for PCBT")

    for wp in wps:
        info(f"Producing SF vs pT for PCBT WP={wp}")
        save_figure(int(wp), args, jet_pt_bins, nominal_fit_name=nominal_fit_name)

    save_figure(100, args, jet_pt_bins, doAntiSFPlot=True, nominal_fit_name=nominal_fit_name)


def save_figure(WP, args, jet_pt_bins, doAntiSFPlot=False, nominal_fit_name=None):
    flavours_to_plot = _flavours_to_plot(args)

    fig, axs = build_sf_canvas(flavours_to_plot, xlabel="Jet $p_T$ [GeV]", logx=True)

    run_lumi = _run_lumi_label(args)

    if doAntiSFPlot:
        title = f"{run_lumi}, GN2v01 100-90%"
    else:
        title = f"{run_lumi}, GN2v01 {PCBT_WP_LABELS.get(int(WP), str(WP))}%"

    first_axis = next(ax for ax in axs if ax is not None)
    first_axis.set_title(title, fontsize=12)
    add_sf_legend(
        first_axis,
        REFERENCE_LABEL_TRUTH,
        nominal_fit=bool(nominal_fit_name),
        flavours=flavours_to_plot,
    )

    for flav in flavours_to_plot:
        if doAntiSFPlot:
            plotting_antiSF(flav, axs, args, jet_pt_bins, nominal_fit_name=nominal_fit_name)
        else:
            plotting(WP, flav, axs, args, jet_pt_bins, nominal_fit_name=nominal_fit_name)

    if len(flavours_to_plot) > 1:
        hide_touching_ticklabels(axs)

    fit_subdir = _fit_subdir(args, args.fit_name, "altMC")
    outdir = f"{fit_subdir}/SFsPlots_truthVSfit"
    compare_tag = "_nomVsAlt" if nominal_fit_name else ""
    flavour_suffix = ""
    if str(getattr(args, "plot_flavor", "all") or "all").strip().lower() != "all":
        flavour_suffix = "_" + "_".join(flavours_to_plot)

    if doAntiSFPlot:
        outpath = (
            f"{outdir}/scale_factor_pcbt_10090{compare_tag}{flavour_suffix}."
            f"{resolve_output_extension(args)}"
        )
    else:
        outpath = (
            f"{outdir}/scale_factor_pcbt{WP}{compare_tag}{flavour_suffix}."
            f"{resolve_output_extension(args)}"
        )

    save_plot_figure(fig, outpath)


def plotting(WP, flav, axs, args, jet_pt_bins, nominal_fit_name=None):
    alt_sfs, alt_errs, pts, err_pts = get_plot_values(
        WP,
        flav,
        args,
        jet_pt_bins,
        fit_name=args.fit_name,
        variant="altMC",
    )

    nom_sfs = None
    nom_errs = None

    if nominal_fit_name:
        nom_sfs, nom_errs, _, _ = get_plot_values(
            WP,
            flav,
            args,
            jet_pt_bins,
            fit_name=nominal_fit_name,
            variant="nominal",
        )

    eff_nom, err_eff_nom = get_effMC_values(WP, flav, args, jet_pt_bins)
    eff_alt, err_eff_alt = get_effMC_alt_values(WP, flav, args, jet_pt_bins)

    truth_sfs, truth_errs = _truth_ratios(
        eff_alt,
        err_eff_alt,
        eff_nom,
        err_eff_nom,
        label=f"SF_{flav} WP{WP}",
        pt_bins=list(zip(jet_pt_bins[:-1], jet_pt_bins[1:])),
    )

    ax = axs[flav_axis[flav]]

    if nom_sfs is not None:
        pts_nom = [p * 0.97 for p in pts]
        pts_alt = [p * 1.03 for p in pts]

        ax.errorbar(
            pts_nom,
            nom_sfs,
            xerr=err_pts,
            yerr=nom_errs,
            **sf_errorbar_kwargs(flav, alpha=0.55),
        )

        ax.errorbar(
            pts_alt,
            alt_sfs,
            xerr=err_pts,
            yerr=alt_errs,
            **sf_errorbar_kwargs(flav, alpha=1.0),
        )
    else:
        ax.errorbar(
            pts,
            alt_sfs,
            xerr=err_pts,
            yerr=alt_errs,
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


def plotting_antiSF(flav, axs, args, jet_pt_bins, nominal_fit_name=None):
    pts = []
    err_pts = []

    sfs_alt_by_wp = {}
    errs_alt_by_wp = {}
    sfs_nom_by_wp = {}
    errs_nom_by_wp = {}

    eff_nom_by_wp = {}
    eff_alt_by_wp = {}
    err_eff_nom_by_wp = {}
    err_eff_alt_by_wp = {}

    for wp in args.working_points["wp"]:
        wp = int(wp)

        sfs, errs, pts, err_pts = get_plot_values(
            wp,
            flav,
            args,
            jet_pt_bins,
            fit_name=args.fit_name,
            variant="altMC",
        )

        sfs_alt_by_wp[str(wp)] = np.array(sfs, dtype=float)
        errs_alt_by_wp[str(wp)] = np.array(errs, dtype=float)

        if nominal_fit_name:
            nom_sfs, nom_errs, _, _ = get_plot_values(
                wp,
                flav,
                args,
                jet_pt_bins,
                fit_name=nominal_fit_name,
                variant="nominal",
            )
            sfs_nom_by_wp[str(wp)] = np.array(nom_sfs, dtype=float)
            errs_nom_by_wp[str(wp)] = np.array(nom_errs, dtype=float)

        eff_nom = []
        eff_alt = []
        err_eff_nom = []
        err_eff_alt = []

        for idx in range(len(jet_pt_bins) - 1):
            nom_val, nom_err = extract_effMC_PCBT(
                args,
                flav,
                idx,
                idx + 1,
                jet_pt_bins,
                str(wp),
            )
            alt_val, alt_err = extract_effMC_alt(
                args,
                flav,
                idx,
                idx + 1,
                jet_pt_bins,
                str(wp),
            )

            eff_nom.append(float(nom_val))
            eff_alt.append(float(alt_val))
            err_eff_nom.append(float(nom_err))
            err_eff_alt.append(float(alt_err))

        eff_nom_by_wp[str(wp)] = np.array(eff_nom, dtype=float)
        eff_alt_by_wp[str(wp)] = np.array(eff_alt, dtype=float)
        err_eff_nom_by_wp[str(wp)] = np.array(err_eff_nom, dtype=float)
        err_eff_alt_by_wp[str(wp)] = np.array(err_eff_alt, dtype=float)

    if getattr(args, "use_sfl65_from_7065", False) and flav == "l":
        for mapping in (
            sfs_alt_by_wp,
            errs_alt_by_wp,
            sfs_nom_by_wp,
            errs_nom_by_wp,
        ):
            if "70" in mapping:
                mapping["65"] = mapping["70"].copy()

    reference_wp = next(iter(eff_nom_by_wp))
    eff_fail_nom = np.ones(len(eff_nom_by_wp[reference_wp]))
    eff_fail_alt = np.ones(len(eff_alt_by_wp[reference_wp]))

    for value in eff_nom_by_wp.values():
        eff_fail_nom -= value

    for value in eff_alt_by_wp.values():
        eff_fail_alt -= value

    truth_sfs, _ = _truth_ratios(
        eff_fail_alt,
        np.zeros(len(eff_fail_alt)),
        eff_fail_nom,
        np.zeros(len(eff_fail_nom)),
        label=f"AntiSF_{flav}",
        pt_bins=list(zip(jet_pt_bins[:-1], jet_pt_bins[1:])),
    )
    truth_sfs = np.array(truth_sfs, dtype=float)

    fit_alt = np.ones(len(eff_fail_nom))
    err_alt = np.zeros(len(eff_fail_nom))

    fit_nom = np.ones(len(eff_fail_nom)) if nominal_fit_name else None
    err_nom = np.zeros(len(eff_fail_nom)) if nominal_fit_name else None

    err_eff_fail_nom = np.zeros(len(eff_fail_nom))
    err_eff_fail_alt = np.zeros(len(eff_fail_alt))

    for wp in sfs_alt_by_wp:
        fit_alt -= sfs_alt_by_wp[wp] * eff_nom_by_wp[wp]
        weight = eff_nom_by_wp[wp] / eff_fail_nom
        err_alt += (weight * errs_alt_by_wp[wp]) ** 2

        if nominal_fit_name:
            fit_nom -= sfs_nom_by_wp[wp] * eff_nom_by_wp[wp]
            err_nom += (weight * errs_nom_by_wp[wp]) ** 2

        err_eff_fail_nom += err_eff_nom_by_wp[wp] ** 2
        err_eff_fail_alt += err_eff_alt_by_wp[wp] ** 2

    fit_alt /= eff_fail_nom
    err_alt = np.sqrt(err_alt)

    if nominal_fit_name:
        fit_nom /= eff_fail_nom
        err_nom = np.sqrt(err_nom)

    err_eff_fail_nom = np.sqrt(err_eff_fail_nom)
    err_eff_fail_alt = np.sqrt(err_eff_fail_alt)

    truth_errs = truth_sfs * np.sqrt(
        (err_eff_fail_alt / eff_fail_alt) ** 2
        + (err_eff_fail_nom / eff_fail_nom) ** 2
    )

    ax = axs[flav_axis[flav]]

    if nominal_fit_name:
        pts_nom = [p * 0.97 for p in pts]
        pts_alt = [p * 1.03 for p in pts]

        ax.errorbar(
            pts_nom,
            fit_nom,
            xerr=err_pts,
            yerr=err_nom,
            **sf_errorbar_kwargs(flav, alpha=0.55),
        )

        ax.errorbar(
            pts_alt,
            fit_alt,
            xerr=err_pts,
            yerr=err_alt,
            **sf_errorbar_kwargs(flav, alpha=1.0),
        )
    else:
        ax.errorbar(
            pts,
            fit_alt,
            xerr=err_pts,
            yerr=err_alt,
            **sf_errorbar_kwargs(flav),
        )

    ax.errorbar(
        pts,
        truth_sfs,
        xerr=err_pts,
        yerr=truth_errs,
        **reference_errorbar_kwargs(),
    )

    format_sf_axis(ax, flav, anti_sf=True)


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
        fit_name=getattr(args, "fit_name", None),
    )


def get_plot_values(WP, flav, args, jet_pt_bins, fit_name=None, variant="altMC"):
    if fit_name is None:
        fit_name = args.fit_name

    filename = _fit_result_txt(args, fit_name, variant)

    sfs = []
    errs = []
    pts = []
    err_pts = []

    for idx in range(len(jet_pt_bins) - 1):
        lo = jet_pt_bins[idx]
        hi = jet_pt_bins[idx + 1]

        pts.append((lo + hi) / 2)
        err_pts.append((hi - lo) / 2)

        wp_eff = _effective_pcbt_wp_for_sf_lookup(args, flav, WP)
        normfactor_name = f"SF{flav}_pcbt{wp_eff}_{lo}_{hi}"
        result = resolve_sf_point(
            args,
            flav,
            WP,
            lo,
            hi,
            normfactor_name,
            filename,
            fit_name=fit_name,
        )
        if result is not None:
            sf, err = result
            sfs.append(sf)
            errs.append(err)
            continue

        sfs.append(np.nan)
        errs.append(np.nan)

    if getattr(args, "use_sfl65_from_7065", False) and flav == "l" and int(WP) == 65:
        return get_plot_values(70, flav, args, jet_pt_bins, fit_name=fit_name, variant=variant)

    return sfs, errs, pts, err_pts


def get_effMC_alt_values(WP, flav, args, jet_pt_bins):
    effs = []
    errs = []

    for idx in range(len(jet_pt_bins) - 1):
        val, err = extract_effMC_alt(args, flav, idx, idx + 1, jet_pt_bins, str(WP))
        effs.append(float(val))
        errs.append(float(err))

    return effs, errs


def get_effMC_values(WP, flav, args, jet_pt_bins):
    effs = []
    errs = []

    for idx in range(len(jet_pt_bins) - 1):
        val, err = extract_effMC_PCBT(args, flav, idx, idx + 1, jet_pt_bins, str(WP))
        effs.append(float(val))
        errs.append(float(err))

    return effs, errs


def extract_effMC_alt(args, flavour, i, j, jet_pt_bins, wp):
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
    args_eff = _args_for_truth_eff(args, source_kind="nominal")
    wp_eff = _pcbt_wp_for_truth_eff(args, wp)

    effmc, err_eff = effmc_utils.get_mc_eff_pt_sim(
        flavour,
        args_eff,
        wp_eff,
        jet_pt_bins[i],
        jet_pt_bins[j],
    )

    return float(effmc), float(err_eff)


def _args_for_truth_eff(args, source_kind="nominal"):
    manifest_sources = _manifest_sources(args, source_kind)
    return truth_reference.args_for_truth_eff(args, source_kind, manifest_sources)


def _truth_ratios(eff_alt, err_eff_alt, eff_nom, err_eff_nom, *, label, pt_bins):
    ratios = []
    errors = []

    for idx, (alt, alt_err, nom, nom_err) in enumerate(
        zip(eff_alt, err_eff_alt, eff_nom, err_eff_nom)
    ):
        pt_bin = pt_bins[idx] if idx < len(pt_bins) else ("?", "?")

        if not np.isfinite(alt) or not np.isfinite(nom) or nom <= 0:
            key = (label, pt_bin)
            if key not in _TRUTH_REFERENCE_WARNINGS_SHOWN:
                _TRUTH_REFERENCE_WARNINGS_SHOWN.add(key)
                warn(
                    f"Truth reference unavailable for {label} pT={pt_bin}: "
                    f"alt_eff={alt}, nominal_eff={nom}. Plotting NaN."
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
                np.sqrt(
                    (float(alt_err) / float(nom)) ** 2
                    + (float(alt) * float(nom_err) / float(nom) ** 2) ** 2
                )
            )

    return ratios, errors


def _print_truth_reference_diagnostics(args, jet_pt_bins, wps):
    requested_flavours = _flavours_to_plot(args)
    requested_wps = [wp for wp in ("90", "65") if wp in {str(item) for item in wps}]
    requested_bins = [(20, 40), (40, 60)]

    nominal_sources = samples_utils.sample_tokens(
        getattr(_args_for_truth_eff(args, "nominal"), "samples", "")
    )
    alt_sources = samples_utils.sample_tokens(
        getattr(_args_for_truth_eff(args, "alt"), "samples", "")
    )

    rows = []

    for flav in requested_flavours:
        for wp in requested_wps:
            for lo, hi in requested_bins:
                if lo not in jet_pt_bins or hi not in jet_pt_bins:
                    continue

                idx = jet_pt_bins.index(lo)
                if idx + 1 >= len(jet_pt_bins) or jet_pt_bins[idx + 1] != hi:
                    continue

                try:
                    nom, _ = extract_effMC_PCBT(args, flav, idx, idx + 1, jet_pt_bins, str(wp))
                    alt, _ = extract_effMC_alt(args, flav, idx, idx + 1, jet_pt_bins, str(wp))
                    ratio = float(alt) / float(nom) if float(nom) > 0 else np.nan
                    rows.append((f"SF_{flav}", f"WP{wp}", f"{lo}-{hi}", nom, alt, ratio))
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
