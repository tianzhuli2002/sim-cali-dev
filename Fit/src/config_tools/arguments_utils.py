"""Strict parser for the small human-facing Fit settings files."""

from __future__ import annotations

import argparse
import ast
import configparser
import math
from pathlib import Path
import re
from types import SimpleNamespace

import yaml

from selection_catalogue import (
    require_blep_parent,
    require_blep_score,
    require_blep_score_edge,
    require_d1c_parent_pair,
    require_wprobe_score,
    require_wprobe_score_edge,
    require_zll_score_edge,
    require_zll_pcbt_interval,
    require_zll_raw_gn2_edge,
    score_threshold_token,
    ZLL_NATIVE_PT_INTERVALS,
)

from .fit_model import resolve_fit_model
from .fit_paths import resolve_fit_paths
from .fit_settings import (
    BlepNormSettings,
    D1cMigrationSettings,
    FitSettings,
    ParameterSetting,
    ScoreSplitSettings,
    WProbeNormSettings,
    ZllNormSettings,
)
from . import region_splits


CANONICAL_SECTIONS = {
    "normalisation.d1c_migration",
    "fit", "paths", "ttbar_samples", "zll_samples", "scale_factors",
    "scale_factor_policy.zll",
    "normalisation.blep", "normalisation.wprobe", "normalisation.zll",
    "regions", "region_split.blep_untagged_mlb", "region_split.wprobe_raw_gn2",
    "region_partition.blep_wmax",
    "region_split.wprobe_d1c", "region_split.wprobe_charm",
    "region_split.blep_charm",
    "region_split.zll_c_vs_light", "region_split.zll_raw_gn2", "zll",
    "region_split.zll_65wp_raw_gn2",
    "cdi", "plotting",
}
ALLOWED_KEYS = {
    "normalisation.d1c_migration": {"enabled", "model", "parameter", "min_neff"},
    "fit": {"name", "target", "topology", "reco", "run_period", "do_lhscan"},
    "paths": {"postprocess_root", "output_root", "postprocess_config"},
    "ttbar_samples": {"nominal", "alternative", "backgrounds", "data"},
    "zll_samples": {"nominal", "alternative", "backgrounds", "data", "pseudodata_file"},
    "scale_factors": {"b", "c", "l"},
    "scale_factor_policy.zll": {"light_65"},
    "normalisation.blep": {
        "bottom", "bottom_pt_bins", "charm", "charm_pt_bins",
        "light", "light_pt_bins",
    },
    "normalisation.wprobe": {
        "model", "pt_bins", "charm_pt_bins", "lcl", "ll", "lc", "cl",
        "pair", "one_charm", "lb", "bl",
    },
    "normalisation.zll": {
        "model", "light_pt_bins", "charm_pt_bins", "bottom_pt_bins",
        "light", "charm", "bottom", "rate", "c_over_l", "b_over_l",
        "heavy_base", "c_over_b",
    },
    "regions": {"blep_selection"},
    "region_partition.blep_wmax": {"enabled", "working_points"},
    "region_split.blep_untagged_mlb": {"enabled", "variable", "edges", "overflow"},
    "region_split.wprobe_raw_gn2": {"enabled", "parents", "threshold"},
    "region_split.wprobe_d1c": {"enabled", "parents", "threshold", "invalid"},
    "region_split.wprobe_charm": {
        "enabled", "score", "variant", "mode", "parents", "edges", "threshold", "invalid",
    },
    "region_split.blep_charm": {
        "enabled", "score", "variant", "mode", "parents", "edges", "threshold", "invalid",
    },
    "region_split.zll_c_vs_light": {
        "enabled", "parents", "pt_bins", "threshold", "edges", "mode", "variant", "invalid",
    },
    "region_split.zll_65wp_raw_gn2": {
        "enabled", "parents", "pt_bins", "threshold", "invalid",
    },
    "region_split.zll_raw_gn2": {
        "enabled", "score", "parents", "pt_bins", "mode", "edges", "threshold", "invalid",
    },
    "zll": {"tagger"},
    "cdi": {"base_dir", "b_file", "c_file", "l_file", "bin_mapping"},
    "plotting": {
        "reference", "formats", "flavours", "show_reference_uncertainty",
        "correlation_profile", "correlation_annotation_threshold",
    },
}

FIT_TARGETS = {"data", "alt_mc", "asimov"}
CALIBRATION_PROFILES = {"combined", "ttbar_sl", "zll"}
ELECTRON_SPLIT_MODES = {"none", "two_bin", "four_bin"}
CDI_FIXING_STRATEGIES = {
    "ordered", "explicit_range", "max_overlap", "first_overlap", "mc_weighted_overlap",
}


def parser_arguments():
    parser = argparse.ArgumentParser(description="Read physical Fit INI settings")
    parser.add_argument(
        "--settings_file", "--settings", type=str, required=True,
        dest="settings_file", help="Current Fit INI settings file",
    )
    parser.add_argument("--mode", choices=("production", "development"), default="production")
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument(
        "--postprocess-root", dest="postprocess_root_override", default=None,
        help="Temporary explicit override for [paths].postprocess_root",
    )
    return parser


def args_from_config(cli_args, parser=None) -> FitSettings:
    settings_file = getattr(cli_args, "settings_file", None)
    if not settings_file:
        raise ValueError("A settings file path is required")
    config = configparser.ConfigParser(interpolation=None)
    if not config.read(settings_file):
        raise FileNotFoundError(f"Could not read settings file: {settings_file}")
    return _settings_from_config(config, settings_file, cli_args)


def _validate_settings_keys(config):
    for section in config.sections():
        if section not in CANONICAL_SECTIONS:
            raise ValueError(f"Unknown or obsolete settings section [{section}]")
        for key in config[section]:
            if key not in ALLOWED_KEYS[section]:
                raise ValueError(f"Unknown settings key {section}.{key}")


def _require_sections(config, sections):
    missing = [section for section in sections if not config.has_section(section)]
    if missing:
        raise ValueError(
            "Canonical settings are missing required sections: "
            + ", ".join(f"[{section}]" for section in missing)
        )


def _require_options(config, section, options):
    missing = [key for key in options if not config.has_option(section, key)]
    if missing:
        raise ValueError(
            f"[{section}] is missing required physical settings: " + ", ".join(missing)
        )


def _string_list(config, section, key, *, required=True) -> tuple[str, ...]:
    if not config.has_option(section, key):
        if required:
            raise ValueError(f"[{section}] requires {key}")
        return ()
    values = tuple(item.strip() for item in config.get(section, key).split(",") if item.strip())
    if not values:
        raise ValueError(f"{section}.{key} must be a non-empty comma-separated list")
    if any(any(character in item for character in "[]'\"") for item in values):
        raise ValueError(
            f"{section}.{key} uses comma-separated strings without Python brackets or quotes"
        )
    if len(set(values)) != len(values):
        raise ValueError(f"{section}.{key} contains duplicate values: {values}")
    return values


def _numeric_edges(config, section, key, *, required=True, min_count=2):
    if not config.has_option(section, key):
        if required:
            raise ValueError(f"[{section}] requires {key}")
        return None
    raw = config.get(section, key).strip()
    try:
        parsed = ast.literal_eval(raw)
    except (ValueError, SyntaxError) as exc:
        raise ValueError(f"{section}.{key} must be a numeric edge list such as [20, 50, 100]") from exc
    if not isinstance(parsed, list) or len(parsed) < min_count:
        count_text = "one" if min_count == 1 else "two"
        raise ValueError(f"{section}.{key} requires at least {count_text} edge(s)")
    if any(isinstance(value, bool) or not isinstance(value, (int, float)) for value in parsed):
        raise ValueError(f"{section}.{key} edges must all be numeric")
    values = tuple(float(value) for value in parsed)
    if not all(math.isfinite(value) for value in values):
        raise ValueError(f"{section}.{key} edges must all be finite")
    if any(right <= left for left, right in zip(values, values[1:])):
        raise ValueError(f"{section}.{key} edges must be strictly increasing")
    return tuple(int(value) if value.is_integer() else value for value in values)


def _parse_d1c_migration(config, split):
    section = "normalisation.d1c_migration"
    if not config.getboolean(section, "enabled", fallback=False):
        return None
    if split is None or split.score != "d1c_max" or split.mode != "binary":
        raise ValueError(f"{section} requires enabled binary d1c_max splitting")
    model = _choice(config, section, "model", {"global", "per_parent"}, "global")
    parameter = _parameter_setting(config, section, "parameter", allow_cdi=False)
    if parameter.mode not in {"float", "gaussian", "fixed"}:
        raise ValueError(f"{section}.parameter must be float, gaussian:<percent>%, or fixed:<value>")
    if parameter.mode == "fixed" and parameter.fixed_value <= 0:
        raise ValueError(f"{section}.parameter fixed value must be positive")
    min_neff = config.getfloat(section, "min_neff", fallback=25)
    if not math.isfinite(min_neff) or min_neff <= 0:
        raise ValueError(f"{section}.min_neff must be positive and finite")
    return D1cMigrationSettings(model, parameter, min_neff)


def _parameter_setting(config, section, key, *, allow_cdi: bool) -> ParameterSetting:
    raw = config.get(section, key).strip().lower()
    if raw in {"float", "truth"}:
        return ParameterSetting(raw)
    if raw == "cdi":
        if not allow_cdi:
            raise ValueError(
                f"{section}.{key}=cdi is not a physical NormFactor policy; "
                "use float, truth, fixed:<value>, or gaussian:<percent>%"
            )
        return ParameterSetting("cdi")
    if raw.startswith("fixed:"):
        return ParameterSetting(
            "fixed",
            fixed_value=_finite_number(raw.partition(":")[2], f"{section}.{key}=fixed"),
        )
    if raw.startswith("gaussian:"):
        value = raw.partition(":")[2].strip()
        if not value.endswith("%"):
            raise ValueError(f"{section}.{key}=gaussian must use gaussian:<percent>%")
        percent = _finite_number(value[:-1], f"{section}.{key}=gaussian")
        if percent <= 0:
            raise ValueError(f"{section}.{key}=gaussian percentage must be positive")
        return ParameterSetting("gaussian", sigma_relative=percent / 100.0)
    allowed = "float, cdi, truth, fixed:<value>, or gaussian:<percent>%" if allow_cdi else "float, truth, fixed:<value>, or gaussian:<percent>%"
    raise ValueError(f"{section}.{key} must be {allowed}")


def _normalisation_policy(config, section, key, *, target) -> ParameterSetting:
    """Parse one optional NF policy, retaining the historical float default."""
    setting = (
        _parameter_setting(config, section, key, allow_cdi=False)
        if config.has_option(section, key)
        else ParameterSetting("float")
    )
    _validate_setting_target(
        setting, target=target, context=f"{section}.{key}", scale_factor=False
    )
    return setting


def _zll_light_65_policy(config, *, target, has_zll: bool) -> str:
    """Parse the one maintained Zll light-PCBT65 policy switch."""
    section = "scale_factor_policy.zll"
    if not config.has_section(section):
        return "free"
    if not has_zll:
        raise ValueError(f"[{section}] requires an enabled Zll topology")
    raw = config.get(section, "light_65", fallback="free").strip().lower()
    if raw in {"free", "tie_to_70", "fixed_one", "truth"}:
        policy = raw
    elif raw.startswith("gaussian_one:"):
        value = raw.partition(":")[2].strip()
        if not value.endswith("%"):
            raise ValueError(
                f"{section}.light_65=gaussian_one must use gaussian_one:<percent>%"
            )
        percent = _finite_number(value[:-1], f"{section}.light_65=gaussian_one")
        if percent <= 0:
            raise ValueError(
                f"{section}.light_65=gaussian_one percentage must be positive"
            )
        policy = f"gaussian_one:{percent:g}%"
    else:
        raise ValueError(
            f"{section}.light_65 must be free, tie_to_70, fixed_one, truth, "
            "or gaussian_one:<percent>%"
        )
    if policy == "truth" and target != "alt_mc":
        raise ValueError(f"{section}.light_65=truth is valid only for fit.target=alt_mc")
    return policy


def _finite_number(raw, context):
    try:
        value = float(str(raw).strip())
    except ValueError as exc:
        raise ValueError(f"{context} requires a finite number") from exc
    if not math.isfinite(value):
        raise ValueError(f"{context} requires a finite number")
    return value


def _validate_setting_target(setting, *, target, context, scale_factor):
    if setting.mode == "truth" and target != "alt_mc":
        raise ValueError(f"{context}=truth is valid only for fit.target=alt_mc")
    if setting.mode == "cdi" and target == "alt_mc":
        raise ValueError(f"{context}=cdi is not a generator-truth closure policy for fit.target=alt_mc")
    if not scale_factor and setting.mode == "cdi":
        raise ValueError(f"{context}=cdi is not valid for a normalisation factor")


def _validate_edges_on_grid(section, key, edges, native_edges):
    if edges[0] != native_edges[0] or edges[-1] != native_edges[-1]:
        raise ValueError(f"{section}.{key} must cover [{native_edges[0]}, {native_edges[-1]}] exactly")
    missing = [value for value in edges if value not in native_edges]
    if missing:
        raise ValueError(
            f"{section}.{key} edges must be exact native pT boundaries; "
            f"invalid={missing}, native={list(native_edges)}"
        )
    return tuple(edges)


def _jet_pt_from_edges(edges):
    return {
        f"pt{index}": [int(low), int(high)]
        for index, (low, high) in enumerate(zip(edges[:-1], edges[1:]), 1)
    }


def _normalise_zll_tagger(raw):
    value = str(raw).strip()
    if value not in {"GN2v01", "GN2Flip"}:
        raise ValueError(f"Unsupported zll.tagger {raw!r}; use GN2v01 or GN2Flip")
    return value


def _plot_reference_from_config(config, target):
    requested = config.get("plotting", "reference", fallback="auto").strip().lower()
    if requested not in {"auto", "cdi", "truth", "none"}:
        raise ValueError("plotting.reference must be auto, cdi, truth, or none")
    resolved = ("truth" if target == "alt_mc" else "cdi") if requested == "auto" else requested
    if resolved == "truth" and target != "alt_mc":
        raise ValueError("plotting.reference=truth is valid only for fit.target=alt_mc")
    return requested, resolved


def _plot_formats_from_config(config) -> tuple[str, ...]:
    raw = config.get("plotting", "formats", fallback="pdf,png")
    formats = tuple(item.strip().lower().lstrip(".") for item in raw.split(",") if item.strip())
    if not formats or any(item not in {"pdf", "png"} for item in formats):
        raise ValueError("plotting.formats must contain one or more of pdf,png")
    if len(set(formats)) != len(formats):
        raise ValueError("plotting.formats must not contain duplicates")
    return formats


def _choice(config, section, key, allowed, fallback):
    value = config.get(section, key, fallback=fallback).strip().lower()
    if value not in allowed:
        raise ValueError(f"{section}.{key} must be one of {sorted(allowed)}; got {value!r}")
    return value


def _parse_pt_bin_restriction(config, section, active_pt_bins):
    if not config.has_option(section, "pt_bins"):
        return ()
    try:
        parsed = ast.literal_eval(config.get(section, "pt_bins"))
        pt_bins = tuple(tuple(map(int, pair)) for pair in parsed)
    except (ValueError, SyntaxError, TypeError) as exc:
        raise ValueError(f"{section}.pt_bins must be a numeric interval list") from exc
    active = set(tuple(map(int, pair)) for pair in (active_pt_bins or ZLL_NATIVE_PT_INTERVALS))
    if (
        not pt_bins
        or len(set(pt_bins)) != len(pt_bins)
        or any(pair not in active for pair in pt_bins)
    ):
        raise ValueError(
            f"{section}.pt_bins contains an interval outside the active physical grid "
            f"{sorted(active)}"
        )
    return pt_bins


def _parse_zll_probe_score_split(config, active_pt_bins=None):
    section = "region_split.zll_c_vs_light"
    if not config.has_section(section):
        return None
    enabled = config.getboolean(section, "enabled", fallback=False)
    if not enabled:
        return None
    parents = _string_list(config, section, "parents")
    if parents == ("all",):
        parents = tuple(item.label for item in region_splits.ZLL_PCBT_INTERVALS)
    else:
        for parent in parents:
            require_zll_pcbt_interval(parent)
    has_threshold = config.has_option(section, "threshold")
    has_edges = config.has_option(section, "edges")
    if has_threshold == has_edges:
        raise ValueError(
            f"[{section}] must provide exactly one of threshold or edges"
        )
    mode = config.get(section, "mode", fallback="binary").strip().lower()
    if mode not in {"binary", "multi_bin"}:
        raise ValueError(f"{section}.mode must be binary or multi_bin")
    if has_threshold:
        threshold = _finite_number(config.get(section, "threshold"), f"{section}.threshold")
        edges = (threshold,)
    else:
        parsed_edges = _numeric_edges(config, section, "edges", min_count=1)
        edges = tuple(float(value) for value in parsed_edges)
    if mode == "binary" and len(edges) != 1:
        raise ValueError(f"{section}.mode=binary requires exactly one edge")
    if mode == "multi_bin" and len(edges) < 2:
        raise ValueError(f"{section}.mode=multi_bin requires at least two edges")
    for edge in edges:
        require_zll_score_edge(edge)
        score_threshold_token(edge)
    pt_bins = _parse_pt_bin_restriction(config, section, active_pt_bins)
    invalid = _choice(config, section, "invalid", {"separate", "fold_low"}, "separate")
    if invalid == "fold_low" and mode != "binary":
        raise ValueError("region_split.zll_c_vs_light.invalid=fold_low requires mode=binary")
    variant = config.get(section, "variant", fallback=None)
    threshold = edges[0]
    if variant is not None:
        variant = variant.strip()
        if not re.fullmatch(r"[A-Za-z][A-Za-z0-9_]*", variant):
            raise ValueError(f"{section}.variant must be a safe physical token")
    return ScoreSplitSettings(
        parents, pt_bins, invalid,
        score="c_vs_light", mode=mode, edges=edges, variant=variant,
    )


def _parse_zll_raw_gn2_split(config, active_pt_bins=None):
    new_section = "region_split.zll_raw_gn2"
    old_section = "region_split.zll_65wp_raw_gn2"
    if config.has_section(new_section) and config.has_section(old_section):
        raise ValueError(
            f"Use only one of [{new_section}] and [{old_section}]"
        )
    section = new_section if config.has_section(new_section) else old_section
    if not config.has_section(section) or not config.getboolean(section, "enabled", fallback=False):
        return None
    parents = _string_list(config, section, "parents", required=False) or ("65-0",)
    if parents != ("65-0",):
        raise ValueError(
            f"{section}.parents must be exactly 65-0, the canonical PCBT65 interval"
        )
    if section == new_section:
        score = config.get(section, "score", fallback="gn2v01_raw_b").strip().lower()
        if score != "gn2v01_raw_b":
            raise ValueError(
                f"{section}.score must be gn2v01_raw_b; the raw coordinate is the "
                "nominal GN2v01 b discriminator"
            )
        mode = config.get(section, "mode", fallback="binary").strip().lower()
        if mode != "binary":
            raise ValueError(f"{section}.mode must be binary")
        has_threshold = config.has_option(section, "threshold")
        has_edges = config.has_option(section, "edges")
        if has_threshold == has_edges:
            raise ValueError(f"[{section}] must provide exactly one of threshold or edges")
        if has_edges:
            edges = _numeric_edges(config, section, "edges", min_count=1)
            if len(edges) != 1:
                raise ValueError(f"{section}.edges must contain exactly one edge")
            threshold = float(edges[0])
        else:
            threshold = _finite_number(config.get(section, "threshold"), f"{section}.threshold")
    else:
        if not config.has_option(section, "threshold"):
            raise ValueError(f"[{section}] requires threshold")
        threshold = _finite_number(config.get(section, "threshold"), f"{section}.threshold")
    try:
        require_zll_raw_gn2_edge(threshold)
    except ValueError as exc:
        raise ValueError(f"{section}.threshold: {exc}") from exc
    invalid = _choice(config, section, "invalid", {"separate"}, "separate")
    pt_bins = _parse_pt_bin_restriction(config, section, active_pt_bins)
    return ScoreSplitSettings(
        parents, pt_bins, invalid,
        score="raw_gn2", mode="binary", edges=(threshold,), variant="pcbt65_raw_gn2",
    )


def _parse_wprobe_d1c_split(config):
    section = "region_split.wprobe_d1c"
    if not config.has_section(section):
        return None
    enabled = config.getboolean(section, "enabled", fallback=False)
    if not enabled:
        return None
    pairs = _string_list(config, section, "parents")
    for pair in pairs:
        require_d1c_parent_pair(pair)
    threshold = _finite_number(config.get(section, "threshold"), f"{section}.threshold")
    require_wprobe_score_edge(threshold)
    score_threshold_token(threshold)
    invalid = _choice(config, section, "invalid", {"separate"}, "separate")
    return ScoreSplitSettings(
        pairs, (), invalid,
        score="d1c_max", mode="binary", edges=(threshold,), variant=None,
    )


def _parse_wprobe_charm_split(config):
    """Parse one explicit W-probe charm representation into one internal object."""
    new_section = "region_split.wprobe_charm"
    old_section = "region_split.wprobe_d1c"
    if config.has_section(new_section) and config.has_section(old_section):
        raise ValueError(
            f"Use only one of [{new_section}] and [{old_section}]"
        )
    if config.has_section(old_section):
        return _parse_wprobe_d1c_split(config)
    if not config.has_section(new_section):
        return None
    section = new_section
    if not config.getboolean(section, "enabled", fallback=False):
        return None
    score = require_wprobe_score(config.get(section, "score"))
    pairs = _string_list(config, section, "parents")
    for pair in pairs:
        require_d1c_parent_pair(pair)
    mode = config.get(section, "mode", fallback="binary").strip().lower()
    if mode not in {"binary", "multi_bin", "ordered"}:
        raise ValueError(f"{section}.mode must be binary, multi_bin, or ordered")
    if (score == "ordered_c_vs_light") != (mode == "ordered"):
        raise ValueError(
            f"{section}: ordered_c_vs_light requires mode=ordered; scalar W-probe "
            "scores require mode=binary or mode=multi_bin"
        )
    has_threshold = config.has_option(section, "threshold")
    has_edges = config.has_option(section, "edges")
    if has_threshold == has_edges:
        raise ValueError(f"[{section}] must provide exactly one of threshold or edges")
    if has_threshold:
        edges = (_finite_number(config.get(section, "threshold"), f"{section}.threshold"),)
    else:
        edges = tuple(float(value) for value in _numeric_edges(
            config, section, "edges", min_count=1
        ))
    required_count = 1 if mode in {"binary", "ordered"} else 2
    invalid_count = (
        len(edges) != required_count
        if mode in {"binary", "ordered"}
        else len(edges) < required_count
    )
    if invalid_count:
        requirement = "exactly one" if required_count == 1 else "at least two"
        raise ValueError(f"{section}.edges: {mode} mode requires {requirement} edge(s)")
    for edge in edges:
        require_wprobe_score_edge(edge)
        score_threshold_token(edge)
    invalid = _choice(config, section, "invalid", {"separate"}, "separate")
    return ScoreSplitSettings(
        pairs, (), invalid,
        # Legacy aliases remain parseable but cannot control physical names.
        score=score, mode=mode, edges=edges, variant=None,
    )


def _parse_blep_charm_split(config):
    """Parse the optional bLep CvsB observation split."""
    section = "region_split.blep_charm"
    if not config.has_section(section):
        return None
    if not config.getboolean(section, "enabled", fallback=False):
        return None
    score = require_blep_score(config.get(section, "score", fallback="cvsb"))
    parents = _string_list(config, section, "parents")
    parents = tuple(require_blep_parent(parent) for parent in parents)
    mode = config.get(section, "mode", fallback="binary").strip().lower()
    if mode not in {"binary", "multi_bin"}:
        raise ValueError(f"{section}.mode must be binary or multi_bin")
    has_threshold = config.has_option(section, "threshold")
    has_edges = config.has_option(section, "edges")
    if has_threshold == has_edges:
        raise ValueError(f"[{section}] must provide exactly one of threshold or edges")
    if has_threshold:
        edges = (_finite_number(config.get(section, "threshold"), f"{section}.threshold"),)
    else:
        edges = tuple(float(value) for value in _numeric_edges(
            config, section, "edges", min_count=1
        ))
    required_count = 1 if mode == "binary" else 2
    if (mode == "binary" and len(edges) != 1) or (
        mode == "multi_bin" and len(edges) < 2
    ):
        requirement = "exactly one" if mode == "binary" else "at least two"
        raise ValueError(f"{section}.edges: {mode} mode requires {requirement} edge(s)")
    for edge in edges:
        require_blep_score_edge(edge)
        score_threshold_token(edge)
    invalid = _choice(config, section, "invalid", {"separate"}, "separate")
    return ScoreSplitSettings(
        parents, (), invalid,
        # ``variant`` was an arbitrary alias in older settings.  The physical
        # child token is derived from score/mode/edges, so it is deliberately
        # not carried into the maintained settings object.
        score=score, mode=mode, edges=edges, variant=None,
    )


def _parse_blep_wmax_partition(config, *, selection: str, has_ttbar: bool):
    """Parse the optional exhaustive Base -> WMax electron partition.

    The partition is deliberately separate from ``regions.blep_selection``:
    the historical default remains the single WAnti90 selection.  A
    partition is a replacement of the valid Base population and therefore
    must be requested with ``blep_selection=base``.
    """
    section = "region_partition.blep_wmax"
    if not config.has_section(section) or not config.getboolean(
        section, "enabled", fallback=False
    ):
        return ()
    if not has_ttbar:
        raise ValueError(f"[{section}] requires an enabled ttbar topology")
    if selection != "base":
        raise ValueError(
            f"[{section}] is an exhaustive Base partition and requires "
            "[regions].blep_selection=base"
        )
    wps = _string_list(config, section, "working_points")
    try:
        region_splits.wmax_partition_categories(wps)
    except ValueError as exc:
        raise ValueError(f"{section}.working_points: {exc}") from exc
    return tuple(str(value).removeprefix("WP") for value in wps)


def _validate_postprocess_score_candidate(
    split: ScoreSplitSettings | None,
    *,
    kind: str,
    selection: str | None = None,
    config_path: Path | None = None,
    active_pt_bins=None,
) -> None:
    """Require an enabled Fit score split to be in the published candidate library.

    The Postprocess family may publish a superset of the parents selected by a
    Fit model.  Score, mode, exact edges, invalid policy and (for bLep) the
    physical selection must agree exactly; parent replacement is allowed only
    for a subset of that family.
    """
    if split is None:
        return
    if kind not in {"wprobe", "blep", "zll_c_vs_light", "zll_raw_gn2"}:
        raise ValueError(f"Unknown Postprocess score-candidate kind {kind!r}")
    config_path = Path(config_path or (
        Path(__file__).resolve().parents[3] / "Postprocess/configs/postprocess.yml"
    ))
    if not config_path.is_file():
        raise ValueError(f"Maintained Postprocess candidate config is missing: {config_path}")
    try:
        with config_path.open() as stream:
            data = yaml.safe_load(stream)
        if kind in {"wprobe", "blep"}:
            entries = data["jobs"]["split"]["ttbar"][
                "wprobe_score_splits" if kind == "wprobe" else "blep_score_splits"
            ]
        else:
            zll = data["jobs"]["split"]["zll"]
            entries = zll.get(
                "score_splits", {}
            ).get("c_vs_light", {}) if kind == "zll_c_vs_light" else zll.get(
                "raw_gn2_splits", []
            )
    except (KeyError, TypeError, OSError, yaml.YAMLError) as exc:
        raise ValueError(
            f"Cannot inspect maintained Postprocess {kind} score candidates in {config_path}"
        ) from exc

    requested_parents = set(split.parents)
    available = []
    if kind in {"wprobe", "blep"}:
        candidate_entries = entries or ()
        for entry in candidate_entries:
            candidate = {
                "score": entry.get("score"),
                "parents": tuple(str(value) for value in entry.get("parents", ())),
                "mode": entry.get("mode"),
                "edges": tuple(float(value) for value in entry.get("edges", ())),
                "invalid": entry.get("invalid", "separate"),
            }
            if kind == "blep":
                candidate["selection"] = entry.get("selection", "WAnti90")
            available.append(candidate)
            if (
                candidate["score"] == split.score
                and candidate["mode"] == split.mode
                and candidate["invalid"] == split.invalid
                and candidate["edges"] == tuple(split.edges)
                and requested_parents.issubset(set(candidate["parents"]))
                and (kind != "blep" or candidate["selection"] == selection)
            ):
                return
    else:
        active = tuple(tuple(map(int, pair)) for pair in (active_pt_bins or ()))
        if active == tuple(tuple(map(int, pair)) for pair in ZLL_NATIVE_PT_INTERVALS):
            scheme = "native"
        elif active == ((20, 40), (40, 60), (60, 140), (140, 400)):
            scheme = "common"
        else:
            raise ValueError(
                f"Cannot validate {kind} publication for unsupported active Zll pT grid: {active}"
            )
        if kind == "zll_c_vs_light":
            settings = entries or {}
            top_parents = tuple(str(value) for value in settings.get("parents", ()))
            pt_schemes = tuple(settings.get("pt_schemes", ("native",)))
            variants = settings.get("variants")
            if variants:
                candidate_entries = []
                for variant in variants:
                    candidate_entries.append({
                        "parents": tuple(str(value) for value in (variant.get("parents") or top_parents)),
                        "mode": variant.get("mode"),
                        "edges": tuple(float(value) for value in variant.get("edges", ())),
                        "invalid": "separate",
                        "pt_schemes": pt_schemes,
                    })
            else:
                candidate_entries = [
                    {"parents": top_parents, "mode": "binary", "edges": (float(value),),
                     "invalid": "separate", "pt_schemes": pt_schemes}
                    for value in settings.get("thresholds", ())
                ]
            available = candidate_entries
            for candidate in candidate_entries:
                if (
                    scheme in candidate["pt_schemes"]
                    and candidate["mode"] == split.mode
                    and candidate["edges"] == tuple(split.edges)
                    and candidate["invalid"] == split.invalid
                    and requested_parents.issubset(set(candidate["parents"]))
                ):
                    return
        else:
            candidate_entries = entries or ()
            for entry in candidate_entries:
                candidate = {
                    "score": "gn2v01_raw_b",
                    "parents": tuple(str(value) for value in entry.get("parents", ("65-0",))),
                    "mode": "binary",
                    "edges": (float(entry.get("threshold")),),
                    "invalid": entry.get("invalid", "separate"),
                    "pt_schemes": tuple(entry.get("pt_schemes", ("native", "common"))),
                }
                available.append(candidate)
                if (
                    scheme in candidate["pt_schemes"]
                    and candidate["edges"] == tuple(split.edges)
                    and candidate["invalid"] == split.invalid
                    and requested_parents.issubset(set(candidate["parents"]))
                ):
                    return

    details = (
        f"score={split.score}, parents={tuple(split.parents)}, mode={split.mode}, "
        f"edges={tuple(split.edges)}, invalid={split.invalid}"
    )
    if selection is not None and kind == "blep":
        details += f", selection={selection}"
    raise ValueError(
        f"{kind} Fit score candidate is not published by Postprocess: {details}; "
        f"active config={config_path}; available published candidates={available}"
    )


def _settings_from_config(config, settings_file, cli_args):
    _validate_settings_keys(config)
    _require_sections(config, ("fit", "paths", "scale_factors", "cdi", "plotting"))
    _require_options(config, "fit", ("name", "target", "topology", "reco"))
    _require_options(config, "scale_factors", ("b", "c", "l"))
    _require_options(config, "cdi", ("base_dir", "b_file", "c_file", "l_file", "bin_mapping"))

    target = config.get("fit", "target").strip().lower()
    profile = config.get("fit", "topology").strip().lower()
    if target not in FIT_TARGETS:
        raise ValueError(f"fit.target must be one of {sorted(FIT_TARGETS)}")
    if profile not in CALIBRATION_PROFILES:
        raise ValueError(f"fit.topology must be one of {sorted(CALIBRATION_PROFILES)}")
    has_ttbar = profile in {"ttbar_sl", "combined"}
    has_zll = profile in {"zll", "combined"}

    required = []
    if has_ttbar:
        required += [
            "ttbar_samples", "normalisation.blep", "normalisation.wprobe",
            "regions", "region_split.blep_untagged_mlb", "region_split.wprobe_raw_gn2",
        ]
    if has_zll:
        required += ["zll_samples", "normalisation.zll", "zll"]
    _require_sections(config, required)
    if not has_ttbar:
        bad = [
            s for s in (
                "ttbar_samples", "normalisation.blep", "normalisation.wprobe", "regions",
                "region_split.blep_untagged_mlb", "region_split.wprobe_raw_gn2",
                "region_split.wprobe_d1c", "region_split.wprobe_charm",
            "region_split.blep_charm",
        ) if config.has_section(s)
        ]
        if bad:
            raise ValueError(f"Topology {profile} cannot contain ttbar sections: {bad}")
    if not has_zll:
        bad = [
            s for s in (
                "zll_samples", "normalisation.zll", "zll",
                "region_split.zll_c_vs_light", "region_split.zll_raw_gn2",
                "region_split.zll_65wp_raw_gn2",
            )
            if config.has_section(s)
        ]
        if bad:
            raise ValueError(f"Topology {profile} cannot contain Zll sections: {bad}")

    fit_name = config.get("fit", "name").strip()
    reco_alg = config.get("fit", "reco").strip()
    if not fit_name or not reco_alg:
        raise ValueError("fit.name and fit.reco must not be empty")
    if reco_alg != "HyPER":
        raise ValueError("fit.reco must be HyPER; no other reconstruction ABI is maintained")
    run_period = config.get("fit", "run_period", fallback="run3").strip().lower()
    if run_period not in {"run2", "run3"}:
        raise ValueError("fit.run_period must be run2 or run3")
    is_run2 = run_period == "run2"

    _require_options(config, "paths", ("postprocess_root", "output_root"))
    settings_path = Path(settings_file).expanduser().resolve()

    def resolve_user_path(raw: str, key: str) -> str:
        value = str(raw).strip()
        if not value:
            raise ValueError(f"paths.{key} must not be empty")
        path = Path(value).expanduser()
        if not path.is_absolute():
            path = settings_path.parent / path
        return str(path.resolve())

    override = getattr(cli_args, "postprocess_root_override", None)
    postprocess_root = resolve_user_path(
        override if override is not None else config.get("paths", "postprocess_root"),
        "postprocess_root",
    )
    output_root = resolve_user_path(config.get("paths", "output_root"), "output_root")
    default_postprocess_config = (
        Path(__file__).resolve().parents[3] / "Postprocess/configs/postprocess.yml"
    )
    postprocess_config = resolve_user_path(
        config.get("paths", "postprocess_config", fallback=str(default_postprocess_config)),
        "postprocess_config",
    )
    if not Path(postprocess_config).is_file():
        raise FileNotFoundError(
            f"Configured paths.postprocess_config does not exist: {postprocess_config}"
        )
    config_dir = str(Path(output_root) / "configs")
    fit_dir = output_root
    input_dir = str(Path(postprocess_root) / "all")
    split_dir = str(Path(postprocess_root) / "splitByPt")
    cdi_base_dir = resolve_user_path(config.get("cdi", "base_dir"), "cdi.base_dir")
    for cdi_key in ("b_file", "c_file", "l_file"):
        if not config.get("cdi", cdi_key).strip():
            raise ValueError(f"cdi.{cdi_key} must not be empty")

    sample_groups = {"ttbar_sl": "", "zll": ""}
    sample_sources = {}
    for topology, enabled in (("ttbar", has_ttbar), ("zll", has_zll)):
        if not enabled:
            continue
        section = f"{topology}_samples"
        required_sample_keys = ["nominal", "backgrounds"]
        if target == "alt_mc":
            required_sample_keys.append("alternative")
        _require_options(config, section, required_sample_keys)
        nominal = config.get(section, "nominal").strip()
        alternative = config.get(section, "alternative", fallback="").strip()
        backgrounds = _string_list(config, section, "backgrounds")
        data = config.get(section, "data", fallback="").strip()
        if target == "data" and not data:
            raise ValueError(f"[{section}] requires data for fit.target=data")
        if target != "data" and config.has_option(section, "data"):
            raise ValueError(f"{section}.data is irrelevant for fit.target={target}; remove it")
        if target != "alt_mc" and config.has_option(section, "alternative"):
            raise ValueError(f"{section}.alternative is irrelevant for fit.target={target}; remove it")
        group = ",".join((*((data,) if data else ()), *backgrounds))
        sample_groups["ttbar_sl" if topology == "ttbar" else "zll"] = group
        sample_sources[f"{topology}_nominal"] = nominal
        if alternative:
            sample_sources[f"{topology}_alternative"] = alternative

    w_edges = _numeric_edges(config, "normalisation.wprobe", "pt_bins") if has_ttbar else None
    zll_light = _numeric_edges(config, "normalisation.zll", "light_pt_bins") if has_zll else None
    if has_ttbar and has_zll and w_edges != zll_light:
        raise ValueError(
            "Combined fits require normalisation.wprobe.pt_bins and "
            "normalisation.zll.light_pt_bins to use the explicit combined pT grid"
        )
    native_edges = w_edges if has_ttbar else zll_light
    jet_pt = _jet_pt_from_edges(native_edges)

    sf_settings = {
        flavour: _parameter_setting(config, "scale_factors", flavour, allow_cdi=True)
        for flavour in ("b", "c", "l")
    }
    for flavour, setting in sf_settings.items():
        _validate_setting_target(setting, target=target, context=f"scale_factors.{flavour}", scale_factor=True)

    blep_norms = None
    wprobe_norms = None
    electron_fail90_mlb = "none"
    ttbar_selection = "base"
    ttbar_b_enh_partition_wps = ()
    wprobe_pairs = ()
    if has_ttbar:
        _require_options(config, "normalisation.blep", (
            "bottom", "bottom_pt_bins", "charm", "charm_pt_bins", "light", "light_pt_bins",
        ))
        settings = {
            physical: _parameter_setting(config, "normalisation.blep", physical, allow_cdi=False)
            for physical in ("bottom", "charm", "light")
        }
        for physical, setting in settings.items():
            _validate_setting_target(setting, target=target, context=f"normalisation.blep.{physical}", scale_factor=False)
        edges = {}
        for physical in ("bottom", "charm", "light"):
            key = f"{physical}_pt_bins"
            edges[physical] = _validate_edges_on_grid(
                "normalisation.blep", key, _numeric_edges(config, "normalisation.blep", key), native_edges
            )
        blep_norms = BlepNormSettings(
            settings["bottom"], edges["bottom"], settings["charm"], edges["charm"],
            settings["light"], edges["light"],
        )

        _require_options(config, "normalisation.wprobe", ("model", "pt_bins"))
        w_model = config.get("normalisation.wprobe", "model").strip().lower()
        allowed_w_models = {
            "shared_ll_lc_cl", "factorised_one_charm",
            "role_separated_one_charm", "independent_ll_lc_cl",
        }
        if w_model not in allowed_w_models:
            raise ValueError(
                "normalisation.wprobe.model must be one of "
                + ", ".join(sorted(allowed_w_models))
            )
        charm_edges = _numeric_edges(config, "normalisation.wprobe", "charm_pt_bins", required=False)
        if w_model in {"shared_ll_lc_cl", "independent_ll_lc_cl"} and charm_edges is not None:
            raise ValueError(
                "normalisation.wprobe.charm_pt_bins is irrelevant for "
                f"model={w_model}"
            )
        if w_model in {"factorised_one_charm", "role_separated_one_charm"}:
            if charm_edges is None:
                raise ValueError(
                    f"model={w_model} requires normalisation.wprobe.charm_pt_bins"
                )
            charm_edges = _validate_edges_on_grid("normalisation.wprobe", "charm_pt_bins", charm_edges, native_edges)
        if w_model == "shared_ll_lc_cl":
            policy_keys = ("lcl", "lb", "bl")
            irrelevant = {"pair", "one_charm", "ll", "lc", "cl"}
        elif w_model == "factorised_one_charm":
            policy_keys = ("pair", "one_charm", "lb", "bl")
            irrelevant = {"lcl", "ll", "lc", "cl"}
        elif w_model == "role_separated_one_charm":
            policy_keys = ("pair", "lc", "cl", "lb", "bl")
            irrelevant = {"lcl", "one_charm", "ll"}
        else:
            policy_keys = ("ll", "lc", "cl", "lb", "bl")
            irrelevant = {"lcl", "pair", "one_charm"}
        supplied_irrelevant = sorted(
            key for key in irrelevant if config.has_option("normalisation.wprobe", key)
        )
        if supplied_irrelevant:
            raise ValueError(
                f"normalisation.wprobe keys are irrelevant for model={w_model}: "
                + ", ".join(supplied_irrelevant)
            )
        policies = {
            key: _normalisation_policy(
                config, "normalisation.wprobe", key, target=target
            )
            for key in policy_keys
        }
        wprobe_norms = WProbeNormSettings(
            w_model, tuple(native_edges), charm_edges, policies
        )

        _require_options(config, "regions", ("blep_selection",))
        ttbar_selection = region_splits.normalize_ttbar_b_enh_sel(config.get("regions", "blep_selection"))
        ttbar_b_enh_partition_wps = _parse_blep_wmax_partition(
            config, selection=ttbar_selection, has_ttbar=has_ttbar
        )
        electron_fail90_mlb = "none"
        mlb_section = "region_split.blep_untagged_mlb"
        if config.getboolean(mlb_section, "enabled", fallback=False):
            variable = config.get(mlb_section, "variable", fallback="mLB").strip()
            overflow = config.get(mlb_section, "overflow", fallback="last").strip().lower()
            edges = _numeric_edges(config, mlb_section, "edges")
            if variable != "mLB" or edges != (0, 60, 100, 150) or overflow != "last":
                raise ValueError(
                    "region_split.blep_untagged_mlb must use variable=mLB, "
                    "edges=[0,60,100,150], overflow=last"
                )
            electron_fail90_mlb = "four_bin"
        wprobe_pairs = _string_list(config, "region_split.wprobe_raw_gn2", "parents") if config.getboolean("region_split.wprobe_raw_gn2", "enabled", fallback=False) else ()
        for pair in wprobe_pairs:
            if not re.fullmatch(r"(?:65|70|77|85|90|100)x(?:65|70|77|85|90|100)", pair):
                raise ValueError(f"region_split.wprobe_raw_gn2.parents has invalid ordered physical pair {pair!r}")
        if config.getboolean("region_split.wprobe_raw_gn2", "enabled", fallback=False):
            threshold = config.getfloat("region_split.wprobe_raw_gn2", "threshold")
            if threshold != 6:
                raise ValueError("region_split.wprobe_raw_gn2.threshold must be exactly 6")

    zll_norms = None
    zll_parent_tagger = "GN2v01"
    if has_zll:
        _require_options(config, "normalisation.zll", ("model", "light_pt_bins", "charm_pt_bins", "bottom_pt_bins"))
        model = config.get("normalisation.zll", "model").strip().lower()
        if model not in {
            "independent_flavours",
            "factorised_to_light",
            "factorised_heavy_to_bottom",
        }:
            raise ValueError(
                "normalisation.zll.model must be independent_flavours, "
                "factorised_to_light or factorised_heavy_to_bottom"
            )
        physical = {
            "light": zll_light,
            "charm": _numeric_edges(config, "normalisation.zll", "charm_pt_bins"),
            "bottom": _numeric_edges(config, "normalisation.zll", "bottom_pt_bins"),
        }
        for name, values in physical.items():
            physical[name] = _validate_edges_on_grid(
                "normalisation.zll", f"{name}_pt_bins", values, native_edges
            )
        if model == "independent_flavours":
            policy_keys = ("light", "charm", "bottom")
            irrelevant = {"rate", "c_over_l", "b_over_l", "heavy_base", "c_over_b"}
        elif model == "factorised_to_light":
            policy_keys = ("rate", "c_over_l", "b_over_l")
            irrelevant = {"light", "charm", "bottom", "heavy_base", "c_over_b"}
        else:
            policy_keys = ("light", "heavy_base", "c_over_b")
            irrelevant = {"charm", "bottom", "rate", "c_over_l", "b_over_l"}
        supplied_irrelevant = sorted(
            key for key in irrelevant if config.has_option("normalisation.zll", key)
        )
        if supplied_irrelevant:
            raise ValueError(
                f"normalisation.zll keys are irrelevant for model={model}: "
                + ", ".join(supplied_irrelevant)
            )
        policies = {
            key: _normalisation_policy(config, "normalisation.zll", key, target=target)
            for key in policy_keys
        }
        zll_norms = ZllNormSettings(
            model, physical["light"], physical["charm"], physical["bottom"], policies
        )
        _require_options(config, "zll", ("tagger",))
        zll_parent_tagger = _normalise_zll_tagger(config.get("zll", "tagger"))

    zll_light_65_policy = _zll_light_65_policy(
        config, target=target, has_zll=has_zll
    )

    active_zll_pt_bins = tuple(
        tuple(map(int, values)) for values in jet_pt.values()
    ) if has_zll else ZLL_NATIVE_PT_INTERVALS
    zll_score_split = _parse_zll_probe_score_split(config, active_zll_pt_bins)
    zll_raw_gn2_split = _parse_zll_raw_gn2_split(config, active_zll_pt_bins)
    if zll_score_split:
        if not has_zll:
            raise ValueError("region_split.zll_c_vs_light requires an enabled Zll topology")
        region_splits.require_zll_auxiliary_score(
            zll_parent_tagger, zll_score_split.score
        )
    if zll_raw_gn2_split and not has_zll:
        raise ValueError("region_split.zll_65wp_raw_gn2 requires an enabled Zll topology")
    if zll_score_split and zll_raw_gn2_split:
        if "65-0" in zll_score_split.parents and (
            not zll_score_split.pt_bins or not zll_raw_gn2_split.pt_bins
            or set(zll_score_split.pt_bins) & set(zll_raw_gn2_split.pt_bins)
        ):
            raise ValueError(
                "c_vs_light and raw-GN2 replacement splits cannot both replace "
                "the same Zll PCBT65 parent/pT bin"
            )

    zll_fake_data_file = None
    if has_zll and config.has_option("zll_samples", "pseudodata_file"):
        zll_fake_data_file = config.get("zll_samples", "pseudodata_file").strip()
        if not zll_fake_data_file or target != "alt_mc":
            raise ValueError("zll_samples.pseudodata_file is non-empty and valid only for target=alt_mc")

    reference, reference_resolved = _plot_reference_from_config(config, target)
    plot_formats = _plot_formats_from_config(config)
    correlation_profile = _choice(
        config, "plotting", "correlation_profile", {"compact", "standard", "full"}, "standard"
    )
    correlation_threshold = config.getfloat("plotting", "correlation_annotation_threshold", fallback=0.30)
    if not math.isfinite(correlation_threshold) or correlation_threshold < 0 or correlation_threshold > 1:
        raise ValueError("plotting.correlation_annotation_threshold must be finite in [0,1]")
    temp = SimpleNamespace(
        fit_target=target, calibration_profile=profile,
        sample_groups=sample_groups, sample_sources=sample_sources,
        postprocess_root=postprocess_root, input_dir=input_dir, split_dir=split_dir,
        config_dir=config_dir, fit_dir=fit_dir,
    )
    fit_model = resolve_fit_model(temp)
    fit_paths = resolve_fit_paths(temp)
    wprobe_split = _parse_wprobe_charm_split(config)
    blep_score_split = _parse_blep_charm_split(config)
    enforce_published_candidates = config.has_option("paths", "postprocess_config")
    if enforce_published_candidates and config.has_section("region_split.wprobe_charm"):
        _validate_postprocess_score_candidate(
            wprobe_split, kind="wprobe", config_path=Path(postprocess_config)
        )
    if enforce_published_candidates and config.has_section("region_split.blep_charm"):
        _validate_postprocess_score_candidate(
            blep_score_split, kind="blep", selection=ttbar_selection,
            config_path=Path(postprocess_config),
        )
    if enforce_published_candidates and config.has_section("region_split.zll_c_vs_light"):
        _validate_postprocess_score_candidate(
            zll_score_split,
            kind="zll_c_vs_light",
            config_path=Path(postprocess_config),
            active_pt_bins=active_zll_pt_bins,
        )
    if enforce_published_candidates and (
        config.has_section("region_split.zll_raw_gn2") or config.has_section(
        "region_split.zll_65wp_raw_gn2"
        )
    ):
        _validate_postprocess_score_candidate(
            zll_raw_gn2_split,
            kind="zll_raw_gn2",
            config_path=Path(postprocess_config),
            active_pt_bins=active_zll_pt_bins,
        )
    migration = _parse_d1c_migration(config, wprobe_split)
    return FitSettings(
        settings_file=str(settings_file), mode=getattr(cli_args, "mode", "production"),
        dry_run=bool(getattr(cli_args, "dry_run", False)), fit_name=fit_name,
        fit_target=target, calibration_profile=profile, reco_alg=reco_alg,
        isRun2=is_run2, do_lhscan=config.getboolean("fit", "do_lhscan", fallback=False),
        postprocess_root=postprocess_root,
        postprocess_config=postprocess_config,
        output_root=output_root,
        input_dir=input_dir, split_dir=split_dir, config_dir=config_dir, fit_dir=fit_dir,
        fit_paths=fit_paths, jet_pt=jet_pt, scale_factor_settings=sf_settings,
        blep_norms=blep_norms, wprobe_norms=wprobe_norms, zll_norms=zll_norms,
        sample_groups=sample_groups, sample_sources=sample_sources, fit_model=fit_model,
        ttbar_b_enh_sel=ttbar_selection, electron_fail90_mlb=electron_fail90_mlb,
        ttbar_b_enh_partition_wps=ttbar_b_enh_partition_wps,
        blep_score_split=blep_score_split,
        wprobe_gn2_pairs=wprobe_pairs, zll_parent_tagger=zll_parent_tagger,
        zll_score_split=zll_score_split,
        zll_raw_gn2_split=zll_raw_gn2_split,
        zll_light_65_policy=zll_light_65_policy,
        wprobe_score_split=wprobe_split,
        d1c_migration=migration,
        zll_fake_data_file=zll_fake_data_file,
        cdi_txt=cdi_base_dir,
        b_jets_cdi=config.get("cdi", "b_file").strip(),
        c_jets_cdi=config.get("cdi", "c_file").strip(),
        l_jets_cdi=config.get("cdi", "l_file").strip(),
        cdi_fixing_strategy=_choice(config, "cdi", "bin_mapping", CDI_FIXING_STRATEGIES, "ordered"),
        plot_flavor=config.get("plotting", "flavours", fallback="all").strip(),
        plot_comparison=reference, plot_comparison_resolved=reference_resolved,
        show_reference_uncertainty=config.getboolean(
            "plotting", "show_reference_uncertainty", fallback=True
        ),
        output_format=plot_formats[0],
        plot_formats=plot_formats,
        correlation_profile=correlation_profile,
        correlation_annotation_threshold=correlation_threshold,
    )
