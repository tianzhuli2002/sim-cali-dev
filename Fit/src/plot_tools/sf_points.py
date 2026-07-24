"""Scale-factor point extraction shared by comparison plotting."""

from __future__ import annotations


import config_tools.arguments_utils as arguments_utils
from config_tools.fit_paths import fit_tag, resolve_fit_result_file
from plot_tools.sf_result_lookup import resolve_sf_point


def load_settings(settings_file: str):
    parser = arguments_utils.parser_arguments()
    args = parser.parse_args(["--settings", settings_file])
    return arguments_utils.args_from_config(args, parser)


def jet_pt_edges(args) -> list[int]:
    edges = [args.jet_pt[key][0] for key in args.jet_pt]
    edges.append(args.jet_pt[list(args.jet_pt)[-1]][1])
    return edges


def selected_flavours(args, flavours: str | None = None) -> list[str]:
    import re

    raw = flavours if flavours is not None else getattr(args, "plot_flavor", "all")
    value = str(raw or "all").strip()
    requested = (
        ["l", "c", "b"]
        if value.lower() == "all"
        else [token for token in re.split(r"[,\s]+", value) if token]
    )
    invalid = [flavour for flavour in requested if flavour not in {"l", "c", "b"}]
    if invalid:
        raise ValueError(f"Invalid flavours: {invalid}; expected l,c,b")
    return [flavour for flavour in ("l", "c", "b") if flavour in requested]


def selected_wps(args, wps: str | None = None) -> list[str]:
    values = [str(x) for x in args.working_points["wp"]]
    if not wps:
        return values
    requested = [x.strip() for x in wps.split(",") if x.strip()]
    missing = [wp for wp in requested if wp not in values]
    if missing:
        raise ValueError(f"Requested WP(s) not in settings: {missing}; available={values}")
    return requested


def effective_pcbt_wp_for_sf_lookup(args, flavour: str, wp: str) -> str:
    wp_str = str(wp)
    if (
        flavour == "l"
        and wp_str == "65"
        and getattr(args, "merge_SFl_65_70_PCBT", False)
    ):
        return "70"
    return wp_str


def extract_fit_points(settings_file: str, label: str, *, flavours=None, wps=None) -> list[dict]:
    args = load_settings(settings_file)
    flavours = flavours or selected_flavours(args)
    wps = wps or selected_wps(args)
    edges = jet_pt_edges(args)
    fit_result_file = resolve_fit_result_file(args, must_exist=False)
    tag = fit_tag(args)
    rows = []

    for flavour in flavours:
        for wp in wps:
            for idx, (lo, hi) in enumerate(zip(edges[:-1], edges[1:])):
                wp_eff = effective_pcbt_wp_for_sf_lookup(args, flavour, wp)
                normfactor = f"SF{flavour}_pcbt{wp_eff}_{lo}_{hi}"
                result = resolve_sf_point(
                    args,
                    flavour,
                    wp,
                    lo,
                    hi,
                    normfactor,
                    str(fit_result_file),
                    fit_name=args.fit_name,
                )
                sf, sf_error = result
                rows.append(
                    {
                        "fit_label": label,
                        "settings_file": str(settings_file),
                        "fit_name": getattr(args, "fit_name", ""),
                        "fit_tag": tag,
                        "topology": args.fit_model.calibration_profile,
                        "tagger": args.zll_tagger,
                        "point_status": "fitted_or_declared_fixed",
                        "warnings": "",
                        "status": "ok",
                        "warning": "",
                        "flavour": flavour,
                        "wp": str(wp),
                        "pt_low": float(lo),
                        "pt_high": float(hi),
                        "pt_center": 0.5 * (float(lo) + float(hi)),
                        "pt_error_low": 0.5 * (float(hi) - float(lo)),
                        "pt_error_high": 0.5 * (float(hi) - float(lo)),
                        "sf": float(sf),
                        "sf_error": float(sf_error),
                    }
                )

    return rows


def settings_args(settings_file: str):
    return load_settings(settings_file)
