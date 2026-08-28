"""Strict parser for the small human-facing Fit settings files."""

from __future__ import annotations

import argparse
import ast
import configparser
import math
import os
from pathlib import Path
import re
from types import SimpleNamespace

from selection_catalogue import (
    require_d1c_parent_pair,
    require_zll_pcbt_interval,
    score_threshold_token,
)

from .fit_model import resolve_fit_model
from .fit_paths import resolve_fit_paths
from .fit_settings import (
    BlepNormSettings,
    FitSettings,
    ParameterSetting,
    ScoreSplitSettings,
    WProbeNormSettings,
    ZllNormSettings,
)
from . import region_splits


CANONICAL_SECTIONS = {
    "fit", "paths", "ttbar_samples", "zll_samples", "scale_factors",
    "blep_norms", "wprobe_norms", "zll_norms", "blep_regions",
    "wprobe_regions", "zll", "zll_score_split", "wprobe_d1c_split",
    "cdi", "plotting",
}
ALLOWED_KEYS = {
    "fit": {"name", "target", "topology", "reco", "run_period", "do_lhscan"},
    "paths": {"postprocess_root", "config_dir", "fit_dir"},
    "ttbar_samples": {"nominal", "alternative", "backgrounds", "data"},
    "zll_samples": {"nominal", "alternative", "backgrounds", "data", "pseudodata_file"},
    "scale_factors": {"b", "c", "l"},
    "blep_norms": {
        "bottom", "bottom_pt_bins", "charm", "charm_pt_bins",
        "light", "light_pt_bins",
    },
    "wprobe_norms": {"model", "pair_pt_bins", "charm_pt_bins"},
    "zll_norms": {"model", "light_pt_bins", "charm_pt_bins", "bottom_pt_bins"},
    "blep_regions": {"selection", "electron_fail90_mlb"},
    "wprobe_regions": {"gn2_pairs"},
    "zll": {"parent_tagger"},
    "zll_score_split": {"parent_intervals", "pt_bins", "threshold"},
    "wprobe_d1c_split": {"parent_pairs", "threshold"},
    "cdi": {"base_dir", "b_jets", "c_jets", "l_jets", "cdi_fixing_strategy"},
    "plotting": {"comparison", "output_format", "plot_flavours", "show_cdi_uncertainty"},
}

FIT_TARGETS = {"data", "alt_mc", "asimov"}
CALIBRATION_PROFILES = {"combined", "ttbar_sl", "zll"}
ELECTRON_SPLIT_MODES = {"none", "two_bin", "four_bin"}
CDI_FIXING_STRATEGIES = {
    "ordered", "explicit_range", "max_overlap", "first_overlap", "mc_weighted_overlap",
}


def parser_arguments():
    parser = argparse.ArgumentParser(description="Generate a Fit config from physical INI settings")
    parser.add_argument(
        "--settings_file", "--settings", type=str, required=True,
        dest="settings_file", help="Current Fit INI settings file",
    )
    parser.add_argument("--mode", choices=("production", "development"), default="production")
    parser.add_argument("--dry-run", action="store_true")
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


def _numeric_edges(config, section, key, *, required=True):
    if not config.has_option(section, key):
        if required:
            raise ValueError(f"[{section}] requires {key}")
        return None
    raw = config.get(section, key).strip()
    try:
        parsed = ast.literal_eval(raw)
    except (ValueError, SyntaxError) as exc:
        raise ValueError(f"{section}.{key} must be a numeric edge list such as [20, 50, 100]") from exc
    if not isinstance(parsed, list) or len(parsed) < 2:
        raise ValueError(f"{section}.{key} requires at least two edges")
    if any(isinstance(value, bool) or not isinstance(value, (int, float)) for value in parsed):
        raise ValueError(f"{section}.{key} edges must all be numeric")
    values = tuple(float(value) for value in parsed)
    if not all(math.isfinite(value) for value in values):
        raise ValueError(f"{section}.{key} edges must all be finite")
    if any(right <= left for left, right in zip(values, values[1:])):
        raise ValueError(f"{section}.{key} edges must be strictly increasing")
    return tuple(int(value) if value.is_integer() else value for value in values)


def _parameter_setting(config, section, key, *, allow_reference: bool) -> ParameterSetting:
    raw = config.get(section, key).strip().lower()
    if raw in {"float", "truth"}:
        return ParameterSetting(raw)
    if raw == "reference":
        if not allow_reference:
            raise ValueError(
                f"{section}.{key}=reference is not a physical NormFactor policy; "
                "use float, truth, fixed:<value>, or gaussian:<percent>%"
            )
        return ParameterSetting("reference")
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
    allowed = "float, truth, reference, fixed:<value>, or gaussian:<percent>%" if allow_reference else "float, truth, fixed:<value>, or gaussian:<percent>%"
    raise ValueError(f"{section}.{key} must be {allowed}")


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
    if setting.mode == "reference" and target == "alt_mc":
        raise ValueError(f"{context}=reference is not a generator-truth closure policy")
    if not scale_factor and setting.mode == "reference":
        raise ValueError(f"{context}=reference is not valid for a normalisation factor")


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
        raise ValueError(f"Unsupported zll.parent_tagger {raw!r}; use GN2v01 or GN2Flip")
    return value


def _plot_comparison_from_config(config, target):
    requested = config.get("plotting", "comparison", fallback="auto").strip().lower()
    if requested not in {"auto", "cdi", "truth", "none"}:
        raise ValueError("plotting.comparison must be auto, cdi, truth, or none")
    resolved = ("truth" if target == "alt_mc" else "cdi") if requested == "auto" else requested
    if resolved == "truth" and target != "alt_mc":
        raise ValueError("plotting.comparison=truth is valid only for fit.target=alt_mc")
    return requested, resolved


def _choice(config, section, key, allowed, fallback):
    value = config.get(section, key, fallback=fallback).strip().lower()
    if value not in allowed:
        raise ValueError(f"{section}.{key} must be one of {sorted(allowed)}; got {value!r}")
    return value


def _parse_zll_probe_score_split(config):
    if not config.has_section("zll_score_split"):
        return None
    parents = _string_list(config, "zll_score_split", "parent_intervals")
    for parent in parents:
        require_zll_pcbt_interval(parent)
    threshold = config.getfloat("zll_score_split", "threshold")
    score_threshold_token(threshold)
    if not math.isclose(threshold * 50, round(threshold * 50), abs_tol=1e-10):
        raise ValueError("zll_score_split.threshold must be an exact 0.02 score-axis boundary")
    pt_bins = ()
    if config.has_option("zll_score_split", "pt_bins"):
        try:
            parsed = ast.literal_eval(config.get("zll_score_split", "pt_bins"))
            pt_bins = tuple(tuple(map(int, pair)) for pair in parsed)
        except (ValueError, SyntaxError, TypeError) as exc:
            raise ValueError("zll_score_split.pt_bins must be a numeric interval list") from exc
        native = {(20, 50), (50, 100), (100, 150), (150, 300)}
        if not pt_bins or any(pair not in native for pair in pt_bins):
            raise ValueError("zll_score_split.pt_bins contains a non-native Zll interval")
    return ScoreSplitSettings(threshold, parents, pt_bins)


def _parse_wprobe_d1c_split(config):
    if not config.has_section("wprobe_d1c_split"):
        return None
    pairs = _string_list(config, "wprobe_d1c_split", "parent_pairs")
    for pair in pairs:
        require_d1c_parent_pair(pair)
    threshold = config.getfloat("wprobe_d1c_split", "threshold")
    score_threshold_token(threshold)
    if not math.isclose(threshold * 50, round(threshold * 50), abs_tol=1e-10):
        raise ValueError("wprobe_d1c_split.threshold must be an exact 0.02 D1c-axis boundary")
    return ScoreSplitSettings(threshold, pairs)


def _settings_from_config(config, settings_file, cli_args):
    _validate_settings_keys(config)
    _require_sections(config, ("fit", "scale_factors"))
    _require_options(config, "fit", ("name", "target", "topology", "reco"))
    _require_options(config, "scale_factors", ("b", "c", "l"))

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
        required += ["ttbar_samples", "blep_norms", "wprobe_norms", "blep_regions", "wprobe_regions"]
    if has_zll:
        required += ["zll_samples", "zll_norms", "zll"]
    _require_sections(config, required)
    if not has_ttbar:
        bad = [s for s in ("ttbar_samples", "blep_norms", "wprobe_norms", "blep_regions", "wprobe_regions", "wprobe_d1c_split") if config.has_section(s)]
        if bad:
            raise ValueError(f"Topology {profile} cannot contain ttbar sections: {bad}")
    if not has_zll:
        bad = [s for s in ("zll_samples", "zll_norms", "zll", "zll_score_split") if config.has_section(s)]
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

    if config.has_option("paths", "postprocess_root"):
        raise ValueError(
            "paths.postprocess_root is runtime state, not a physics setting; "
            "set SIM_CALI_POSTPROCESS_ROOT"
        )
    postprocess_root = os.environ.get("SIM_CALI_POSTPROCESS_ROOT", "").strip()
    if not postprocess_root:
        raise ValueError(
            "SIM_CALI_POSTPROCESS_ROOT must name the exact Postprocess output root"
        )
    config_dir = config.get("paths", "config_dir", fallback=f"trex-output-sim-{profile}/configs_pcbt").strip()
    fit_dir = config.get("paths", "fit_dir", fallback=f"trex-output-sim-{profile}/").strip()
    if not postprocess_root or not config_dir or not fit_dir:
        raise ValueError("Configured production paths must not be empty")
    input_dir = str(Path(postprocess_root) / "all")
    split_dir = str(Path(postprocess_root) / "splitByPt")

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

    w_edges = _numeric_edges(config, "wprobe_norms", "pair_pt_bins") if has_ttbar else None
    zll_light = _numeric_edges(config, "zll_norms", "light_pt_bins") if has_zll else None
    if has_ttbar and has_zll and w_edges != zll_light:
        raise ValueError(
            "Combined fits require wprobe_norms.pair_pt_bins and "
            "zll_norms.light_pt_bins to use the explicit combined pT grid"
        )
    native_edges = w_edges if has_ttbar else zll_light
    jet_pt = _jet_pt_from_edges(native_edges)

    sf_settings = {
        flavour: _parameter_setting(config, "scale_factors", flavour, allow_reference=True)
        for flavour in ("b", "c", "l")
    }
    for flavour, setting in sf_settings.items():
        _validate_setting_target(setting, target=target, context=f"scale_factors.{flavour}", scale_factor=True)

    blep_norms = None
    wprobe_norms = None
    electron_fail90_mlb = "none"
    ttbar_selection = "base"
    wprobe_pairs = ()
    if has_ttbar:
        _require_options(config, "blep_norms", (
            "bottom", "bottom_pt_bins", "charm", "charm_pt_bins", "light", "light_pt_bins",
        ))
        settings = {
            physical: _parameter_setting(config, "blep_norms", physical, allow_reference=False)
            for physical in ("bottom", "charm", "light")
        }
        for physical, setting in settings.items():
            _validate_setting_target(setting, target=target, context=f"blep_norms.{physical}", scale_factor=False)
        edges = {}
        for physical in ("bottom", "charm", "light"):
            key = f"{physical}_pt_bins"
            edges[physical] = _validate_edges_on_grid(
                "blep_norms", key, _numeric_edges(config, "blep_norms", key), native_edges
            )
        blep_norms = BlepNormSettings(
            settings["bottom"], edges["bottom"], settings["charm"], edges["charm"],
            settings["light"], edges["light"],
        )

        _require_options(config, "wprobe_norms", ("model", "pair_pt_bins"))
        w_model = config.get("wprobe_norms", "model").strip().lower()
        if w_model not in {"lcl_shared", "charm_factorised"}:
            raise ValueError("wprobe_norms.model must be lcl_shared or charm_factorised")
        charm_edges = _numeric_edges(config, "wprobe_norms", "charm_pt_bins", required=False)
        if w_model == "lcl_shared" and charm_edges is not None:
            raise ValueError("wprobe_norms.charm_pt_bins is irrelevant for model=lcl_shared")
        if w_model == "charm_factorised":
            if charm_edges is None:
                raise ValueError("model=charm_factorised requires wprobe_norms.charm_pt_bins")
            charm_edges = _validate_edges_on_grid("wprobe_norms", "charm_pt_bins", charm_edges, native_edges)
        wprobe_norms = WProbeNormSettings(w_model, tuple(native_edges), charm_edges)

        _require_options(config, "blep_regions", ("selection", "electron_fail90_mlb"))
        ttbar_selection = region_splits.normalize_ttbar_b_enh_sel(config.get("blep_regions", "selection"))
        electron_fail90_mlb = config.get("blep_regions", "electron_fail90_mlb").strip().lower()
        if electron_fail90_mlb not in ELECTRON_SPLIT_MODES:
            raise ValueError("blep_regions.electron_fail90_mlb must be none, two_bin, or four_bin")
        wprobe_pairs = _string_list(config, "wprobe_regions", "gn2_pairs")
        for pair in wprobe_pairs:
            if not re.fullmatch(r"(?:65|70|77|85|90|100)x(?:65|70|77|85|90|100)", pair):
                raise ValueError(f"wprobe_regions.gn2_pairs has invalid ordered physical pair {pair!r}")

    zll_norms = None
    zll_parent_tagger = "GN2v01"
    if has_zll:
        _require_options(config, "zll_norms", ("model", "light_pt_bins", "charm_pt_bins", "bottom_pt_bins"))
        model = config.get("zll_norms", "model").strip().lower()
        if model not in {"independent", "factorised"}:
            raise ValueError("zll_norms.model must be independent or factorised")
        physical = {
            "light": zll_light,
            "charm": _numeric_edges(config, "zll_norms", "charm_pt_bins"),
            "bottom": _numeric_edges(config, "zll_norms", "bottom_pt_bins"),
        }
        for name, values in physical.items():
            physical[name] = _validate_edges_on_grid(
                "zll_norms", f"{name}_pt_bins", values, native_edges
            )
        zll_norms = ZllNormSettings(
            model, physical["light"], physical["charm"], physical["bottom"]
        )
        _require_options(config, "zll", ("parent_tagger",))
        zll_parent_tagger = _normalise_zll_tagger(config.get("zll", "parent_tagger"))

    zll_fake_data_file = None
    if has_zll and config.has_option("zll_samples", "pseudodata_file"):
        zll_fake_data_file = config.get("zll_samples", "pseudodata_file").strip()
        if not zll_fake_data_file or target != "alt_mc":
            raise ValueError("zll_samples.pseudodata_file is non-empty and valid only for target=alt_mc")

    comparison, comparison_resolved = _plot_comparison_from_config(config, target)
    temp = SimpleNamespace(
        fit_target=target, calibration_profile=profile,
        sample_groups=sample_groups, sample_sources=sample_sources,
        postprocess_root=postprocess_root, input_dir=input_dir, split_dir=split_dir,
        config_dir=config_dir, fit_dir=fit_dir,
    )
    fit_model = resolve_fit_model(temp)
    fit_paths = resolve_fit_paths(temp)
    return FitSettings(
        settings_file=str(settings_file), mode=getattr(cli_args, "mode", "production"),
        dry_run=bool(getattr(cli_args, "dry_run", False)), fit_name=fit_name,
        fit_target=target, calibration_profile=profile, reco_alg=reco_alg,
        isRun2=is_run2, do_lhscan=config.getboolean("fit", "do_lhscan", fallback=False),
        postprocess_root=postprocess_root,
        input_dir=input_dir, split_dir=split_dir, config_dir=config_dir, fit_dir=fit_dir,
        fit_paths=fit_paths, jet_pt=jet_pt, scale_factor_settings=sf_settings,
        blep_norms=blep_norms, wprobe_norms=wprobe_norms, zll_norms=zll_norms,
        sample_groups=sample_groups, sample_sources=sample_sources, fit_model=fit_model,
        ttbar_b_enh_sel=ttbar_selection, electron_fail90_mlb=electron_fail90_mlb,
        wprobe_gn2_pairs=wprobe_pairs, zll_parent_tagger=zll_parent_tagger,
        zll_score_split=_parse_zll_probe_score_split(config),
        wprobe_d1c_split=_parse_wprobe_d1c_split(config),
        zll_fake_data_file=zll_fake_data_file,
        cdi_txt=config.get("cdi", "base_dir", fallback="comb_CDI/CalibrationResults/analyses/2026-03-RUN3-MC23-official"),
        b_jets_cdi=config.get("cdi", "b_jets", fallback="bjets/ttbar_pdf/continuous/btag_ttbarPDF_v1.0_26-3-24_GN2v01_Continuous-step4-formatted.txt"),
        c_jets_cdi=config.get("cdi", "c_jets", fallback="cjets/ttbarC/continuous/ttbar1lepC_GN2v01FixedCutBEff_PFlow_Continuous_4bins_22_24_13Mar26_hyper-step4-formatted.txt"),
        l_jets_cdi=config.get("cdi", "l_jets", fallback="ljets/negative_tags/continuous/LightCalibration_AntiKt4EMPFlowJets_GN2v01_Continuous_16Mar2026_RUN3-step4-formatted.txt"),
        cdi_fixing_strategy=_choice(config, "cdi", "cdi_fixing_strategy", CDI_FIXING_STRATEGIES, "ordered"),
        plot_flavor=config.get("plotting", "plot_flavours", fallback="all").strip(),
        plot_comparison=comparison, plot_comparison_resolved=comparison_resolved,
        show_cdi_uncertainty=config.getboolean("plotting", "show_cdi_uncertainty", fallback=True),
        output_format=config.get("plotting", "output_format", fallback="pdf").strip(),
    )
