"""Scale-factor point extraction shared by comparison plotting."""

from __future__ import annotations


from config_tools.fit_paths import resolve_fit_result_file
from config_tools.settings import read_settings
from plot_tools.sf_result_lookup import resolve_sf_point, sf_point_status


_LOADED: dict = {}


def register_settings(settings_files, postprocess_root=None, output_roots=None) -> None:
    """Read the compared settings once, with the command-line input directory and fit directories (one per file)."""
    output_roots = list(output_roots or [None] * len(settings_files))
    if len(output_roots) != len(settings_files):
        raise SystemExit("--output-roots needs one directory per settings file")
    if len(set(settings_files)) != len(settings_files):
        raise SystemExit("each compared fit needs its own settings file (copy the INI to compare two fit directories "
                         "of the same settings)")
    for path, output_root in zip(settings_files, output_roots):
        _LOADED[path] = read_settings(path, postprocess_root=postprocess_root, output_root=output_root)


def load_settings(settings_file: str):
    if settings_file not in _LOADED:
        raise SystemExit(f"{settings_file} was not registered (register_settings)")
    return _LOADED[settings_file]


def jet_pt_edges(args) -> list[int]:
    return list(args.pt_edges)


def selected_flavours(args, flavours: str | None = None) -> list[str]:
    import re

    raw = flavours if flavours is not None else ",".join(args.plotting.flavours)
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
    values = list(args.working_points)
    if not wps:
        return values
    requested = [x.strip() for x in wps.split(",") if x.strip()]
    missing = [wp for wp in requested if wp not in values]
    if missing:
        raise ValueError(f"Requested WP(s) not in settings: {missing}; available={values}")
    return requested


def effective_pcbt_wp_for_sf_lookup(args, flavour: str, wp: str) -> str:
    return str(wp)


def extract_fit_points(settings_file: str, label: str, *, flavours=None, wps=None) -> list[dict]:
    args = load_settings(settings_file)
    flavours = flavours or selected_flavours(args)
    wps = wps or selected_wps(args)
    edges = jet_pt_edges(args)
    fit_result_file = resolve_fit_result_file(args, must_exist=False)
    tag = args.fit_tag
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
                        "topology": args.topology,
                        "tagger": args.tagger,
                        "point_status": sf_point_status(args, flavour, wp, (lo, hi)),  # fitted/fixed/tied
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
