"""Strict parser for the small human-facing Fit settings files."""

from __future__ import annotations
from dataclasses import replace

import argparse
import ast
import configparser
import math
from pathlib import Path
import re
import warnings
from types import SimpleNamespace

from selection_catalogue import (
    require_blep_parent,
    require_blep_score,
    require_blep_score_edge,
    require_d1c_parent_pair,
    require_raw_gn2_parent_pair,
    require_wprobe_score,
    require_wprobe_score_parent_pair,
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
    BlepWMaxTransferSettings,
    D1cMigrationSettings,
    FitSettings,
    ParameterSetting,
    ScoreSplitSettings,
    WProbeNormSettings,
    ZllNormSettings,
    ZllHier3Settings,
)
from . import region_splits


CANONICAL_SECTIONS = {
    "normalisation.blep_wmax_transfer",
    "normalisation.d1c_migration",
    "fit", "paths", "ttbar_samples", "zll_samples", "scale_factors",
    "scale_factor_policy.zll",
    "normalisation.blep", "normalisation.wprobe", "normalisation.zll",
    "regions", "region_split.blep_untagged_mlb", "region_split.wprobe_raw_gn2",
    "region_partition.blep_wmax", "region_split.blep_tagged_mlb",
    "region_split.wprobe_d1c", "region_split.wprobe_charm",
    "region_split.blep_charm",
    "region_split.zll_c_vs_light", "region_split.zll_raw_gn2", "zll",
    "region_split.zll_65wp_raw_gn2",
    "cdi", "plotting",
    "ttbar", "ttbar.blep.rates", "ttbar.blep.cvs_b",
    "ttbar.wprobe.sv_pair", "ttbar.wprobe.cvs_light", "zll.rates",
}
ALLOWED_KEYS = {
    "normalisation.blep_wmax_transfer": {
        "enabled", "boundary", "parameterisation", "bottom", "charm", "light",
        "bottom_scope", "charm_scope", "light_scope",
        "bottom_pt_bins", "charm_pt_bins", "light_pt_bins", "transfer_process",
    },
    "normalisation.d1c_migration": {"enabled", "model", "parameter", "min_neff"},
    "fit": {"name", "target", "topology", "reco", "run_period", "do_lhscan", "zll_tagger"},
    "paths": {"postprocess_root", "output_root"},
    "ttbar_samples": {"nominal", "alternative", "backgrounds", "data"},
    "zll_samples": {"nominal", "alternative", "backgrounds", "data", "pseudodata_file"},
    "scale_factors": {"b", "c", "l", "bottom", "charm", "light"},
    "scale_factor_policy.zll": {"light_65"},
    "normalisation.blep": {
        "model",
        "bottom", "bottom_pt_bins", "charm", "charm_pt_bins",
        "light", "light_pt_bins",
    },
    "normalisation.wprobe": {
        "model", "pt_bins", "charm_pt_bins", "lcl", "ll", "lc", "cl",
        "pair", "one_charm", "tag_pairs", "lb", "bl", "extra_pairs", "extra_pair", "tag_side_selection",
    },
    "normalisation.zll": {
        "model", "light_pt_bins", "charm_pt_bins", "bottom_pt_bins",
        "light", "charm", "bottom", "rate", "c_over_l", "b_over_l",
        "heavy_base", "c_over_b",
    },
    "regions": {"blep_selection", "omit"},
    "region_partition.blep_wmax": {"enabled", "working_points", "tagging_reference_category"},
    "region_split.blep_tagged_mlb": {"enabled", "parents", "pt_bins", "variable", "edges", "overflow"},
    "region_split.blep_untagged_mlb": {"enabled", "variable", "edges", "overflow"},
    "region_split.wprobe_raw_gn2": {"enabled", "parents", "threshold"},
    "region_split.wprobe_d1c": {"enabled", "parents", "threshold", "invalid"},
    "region_split.wprobe_charm": {
        "enabled", "score", "variant", "mode", "parents", "edges", "threshold", "invalid",
    },
    "region_split.blep_charm": {
        "wmax_categories",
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
    "zll": {
        "enabled", "tagger", "rate_model", "light", "charm", "bottom",
        "light_pt_bins", "charm_pt_bins", "bottom_pt_bins", "pt_bins",
        "omit_regions", "region_model",
    },
    "ttbar": {"reconstruction", "pt_bins"},
    "ttbar.blep.rates": {
        "bottom", "bottom_pt_bins", "charm", "charm_pt_bins", "light", "light_pt_bins",
    },
    "ttbar.blep.cvs_b": {"enabled", "parents", "threshold", "invalid", "selection"},
    "ttbar.wprobe.sv_pair": {"enabled", "partition_variable", "partition_edges", "transfer_model", "transfer_process"},
    "ttbar.wprobe.cvs_light": {"enabled", "partition_variable", "threshold", "invalid", "transfer_model", "transfer_process"},
    "zll.rates": {
        "model", "bottom", "bottom_pt_bins", "charm", "charm_pt_bins", "light", "light_pt_bins",
    },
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


WPROBE_TAG_SIDE_SELECTIONS = {"current_85_77", "both77", "bhad70"}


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
    from .wprobe_observation import parse_observation
    observation=parse_observation(config)
    if config.has_section('ttbar.wprobe.observation'):config.remove_section('ttbar.wprobe.observation')
    _translate_semantic_settings(config)
    settings=_settings_from_config(config, settings_file, cli_args)
    if observation and (not settings.fit_model.ttbar_sl.enabled or set(observation.parents) & (set(settings.wprobe_gn2_pairs) | set(getattr(settings.wprobe_score_split,'parents',())))):
        raise ValueError('W observation requires ttbar and disjoint existing replacement parents')
    return replace(settings,wprobe_observation=observation)


def _translate_semantic_settings(config):
    """Resolve the public physics vocabulary into the maintained parser input.

    The legacy parser remains the single strict validation path.  This
    adapter translates only syntax; it does not choose samples or change the
    statistical model.  Both interfaces therefore reach the same FitSettings
    representation and model renderers.
    """
    if config.has_option("fit", "zll_tagger"):
        if config.has_section("zll") and config.has_option("zll", "tagger"):
            raise ValueError("Use only legacy fit.zll_tagger or zll.tagger, not both")
        if not config.has_section("zll"):
            config.add_section("zll")
        config.set("zll", "tagger", config.get("fit", "zll_tagger"))
        config.remove_option("fit", "zll_tagger")
        warnings.warn(
            "fit.zll_tagger is deprecated; use [zll].tagger. The Zll model is unchanged.",
            FutureWarning,
            stacklevel=3,
        )

    canonical_sections = {
        "ttbar", "ttbar.blep", "ttbar.blep.rates", "ttbar.blep.cvs_b",
        "ttbar.blep.complement", "ttbar.blep.untagged_mlb",
        "ttbar.wprobe", "ttbar.wprobe.one_charm", "ttbar.wprobe.reconstruction",
        "ttbar.wprobe.raw_gn2", "ttbar.wprobe.sv_pair", "ttbar.wprobe.cvs_light",
        "zll.cvs_light", "zll.rates",
    }
    present = canonical_sections & set(config.sections())
    has_zll_semantics = (
        config.has_option("zll", "rate_model")
        or config.has_section("zll.rates")
        or config.has_section("zll.cvs_light")
    )
    canonical = bool(present or has_zll_semantics)
    if not canonical:
        legacy = [
            section for section in (
                "normalisation.blep", "normalisation.wprobe", "normalisation.zll",
                "region_partition.blep_wmax", "normalisation.blep_wmax_transfer",
            ) if config.has_section(section)
        ]
        if legacy:
            warnings.warn(
                "Legacy Fit physics settings are deprecated; use [ttbar.blep], "
                "[ttbar.wprobe], and [zll] semantic sections. The generated model "
                "is unchanged.",
                FutureWarning,
                stacklevel=3,
            )
        return

    def require_no_legacy(section, replacement):
        if config.has_section(section):
            raise ValueError(
                f"Do not mix [{section}] with semantic [{replacement}] settings"
            )

    def new_section(name, values):
        if config.has_section(name):
            raise ValueError(f"Cannot translate semantic settings: [{name}] already exists")
        config.add_section(name)
        for key, value in values.items():
            config.set(name, key, str(value))

    def strict_bool(section, key, default=None):
        if not config.has_option(section, key):
            if default is None:
                raise ValueError(f"[{section}] requires {key}")
            return default
        try:
            return config.getboolean(section, key)
        except ValueError as exc:
            raise ValueError(f"{section}.{key} must be true or false") from exc

    if config.has_option("fit", "tagger"):
        raise ValueError("A fit-global tagger is not supported; set [zll].tagger for Zll")

    topology = config.get("fit", "topology", fallback="").strip().lower()
    if topology == "ttbar":
        config.set("fit", "topology", "ttbar_sl")
    elif topology not in {"ttbar_sl", "zll", "combined"}:
        raise ValueError("fit.topology must be ttbar, zll, or combined")
    if topology == "combined" and canonical:
        if not config.has_option("zll", "tagger"):
            raise ValueError("Canonical combined settings require explicit [zll].tagger=GN2v01")
        if _normalise_zll_tagger(config.get("zll", "tagger")) != "GN2v01":
            raise ValueError("Canonical combined fits require direct [zll].tagger=GN2v01")

    # Public flavour names are normalized once before the existing strict
    # parser sees its established b/c/l keys.
    for short, public in (("b", "bottom"), ("c", "charm"), ("l", "light")):
        has_short = config.has_option("scale_factors", short)
        has_public = config.has_option("scale_factors", public)
        if has_short and has_public:
            raise ValueError(f"Use only one of scale_factors.{short} and scale_factors.{public}")
        if has_public:
            config.set("scale_factors", short, config.get("scale_factors", public))
            config.remove_option("scale_factors", public)

    if config.has_section("ttbar"):
        if topology not in {"ttbar", "ttbar_sl", "combined"}:
            raise ValueError("[ttbar] settings require fit.topology=ttbar or combined")
        _require_options(config, "ttbar", ("reconstruction", "pt_bins"))
        reco = config.get("ttbar", "reconstruction").strip()
        if config.has_option("fit", "reco") and config.get("fit", "reco").strip() != reco:
            raise ValueError("fit.reco conflicts with ttbar.reconstruction")
        config.set("fit", "reco", reco)
        tt_edges = _numeric_edges(config, "ttbar", "pt_bins")
        if config.has_section("ttbar.wprobe") and config.has_option("ttbar.wprobe", "pt_bins"):
            if _numeric_edges(config, "ttbar.wprobe", "pt_bins") != tt_edges:
                raise ValueError("ttbar.pt_bins conflicts with ttbar.wprobe.pt_bins")
        elif config.has_section("ttbar.wprobe"):
            config.set("ttbar.wprobe", "pt_bins", config.get("ttbar", "pt_bins"))
    elif topology == "ttbar":
        raise ValueError("Canonical fit.topology=ttbar requires [ttbar]")
    elif not config.has_option("fit", "reco"):
        # The maintained Zll reconstruction ABI is fixed to HyPER.
        config.set("fit", "reco", "HyPER")

    semantic_keys = {
        "ttbar": {"reconstruction", "pt_bins"},
        "ttbar.blep": {
            "enabled", "selection", "include_complement", "rate_model", "tagging_reference",
            "bottom", "bottom_pt_bins", "charm", "charm_pt_bins",
            "light", "light_pt_bins",
        },
        "ttbar.blep.rates": {
            "bottom", "bottom_pt_bins", "charm", "charm_pt_bins", "light", "light_pt_bins",
        },
        "ttbar.blep.cvs_b": {"enabled", "parents", "threshold", "invalid", "selection"},
        "ttbar.blep.complement": {
            "enabled", "reference", "transfer_model", "transfer_process",
            "bottom", "bottom_grouping", "bottom_pt_bins",
            "charm", "charm_grouping", "charm_pt_bins",
            "light", "light_grouping", "light_pt_bins",
        },
        "ttbar.blep.untagged_mlb": {"enabled", "preset"},
        "ttbar.wprobe": {
            "enabled", "rate_model", "composition_model", "pt_bins",
            "rate_policy", "bottom_pair_policy", "tag_side_selection",
        },
        "ttbar.wprobe.one_charm": {"policy", "grouping", "charm_pt_bins", "tag_pairs"},
        "ttbar.wprobe.reconstruction": {
            "enabled", "partition_variable", "partition_edges",
            "transfer_model", "transfer_process",
        },
        "ttbar.wprobe.raw_gn2": {"enabled", "parents", "preset"},
        "ttbar.wprobe.sv_pair": {"enabled", "partition_variable", "partition_edges", "transfer_model", "transfer_process"},
        "ttbar.wprobe.cvs_light": {"enabled", "partition_variable", "threshold", "invalid", "transfer_model", "transfer_process"},
        "zll.cvs_light": {"enabled", "parents", "threshold", "invalid"},
        "zll.rates": {"model", "bottom", "bottom_pt_bins", "charm", "charm_pt_bins", "light", "light_pt_bins"},
    }
    for section in present:
        unknown = sorted(set(config[section]) - semantic_keys[section])
        if unknown:
            raise ValueError(f"Unknown semantic settings in [{section}]: {unknown}")
    if present & {"ttbar.blep.rates", "ttbar.blep.cvs_b", "ttbar.blep.complement", "ttbar.blep.untagged_mlb"} and not config.has_section("ttbar.blep"):
        raise ValueError("bLep child settings require [ttbar.blep]")
    if present & {"ttbar.wprobe.one_charm", "ttbar.wprobe.reconstruction", "ttbar.wprobe.raw_gn2", "ttbar.wprobe.sv_pair", "ttbar.wprobe.cvs_light"} and not config.has_section("ttbar.wprobe"):
        raise ValueError("W-probe child settings require [ttbar.wprobe]")

    if config.has_section("ttbar.blep"):
        source = "ttbar.blep"
        require_no_legacy("normalisation.blep", source)
        require_no_legacy("region_partition.blep_wmax", source)
        require_no_legacy("normalisation.blep_wmax_transfer", source)
        if not strict_bool(source, "enabled"):
            raise ValueError("bLep is a required ttbar calibration region; enabled=false is unsupported")
        selection = config.get(source, "selection", fallback="").strip()
        if selection != "WAnti90":
            raise ValueError(f"{source}.selection currently supports only WAnti90")
        rate_model = config.get(source, "rate_model", fallback="").strip().lower()
        if rate_model != "shared_parent":
            raise ValueError(f"{source}.rate_model must be shared_parent")
        include_complement = strict_bool(source, "include_complement", default=False)
        rates_section = "ttbar.blep.rates"
        if config.has_section(rates_section):
            inline_keys = [key for key in config[source] if key in {
                "bottom", "bottom_pt_bins", "charm", "charm_pt_bins", "light", "light_pt_bins"
            }]
            if inline_keys:
                raise ValueError(f"Use either [{rates_section}] or inline bLep rates, not both: {inline_keys}")
            _require_options(config, rates_section, (
                "bottom", "bottom_pt_bins", "charm", "charm_pt_bins", "light", "light_pt_bins"
            ))
            rate_source = rates_section
        else:
            rate_source = source
        policies = {key: config.get(rate_source, key, fallback="").strip()
                    for key in ("bottom", "charm", "light")}
        pt_bins = {key: config.get(rate_source, f"{key}_pt_bins", fallback="").strip()
                   for key in ("bottom", "charm", "light")}
        if any(not value for value in (*policies.values(), *pt_bins.values())):
            raise ValueError(f"[{source}] requires bottom/charm/light policies and pT bins")
        new_section("normalisation.blep", {
            "model": "shared_parent",
            **policies,
            **{f"{key}_pt_bins": value for key, value in pt_bins.items()},
        })
        if config.has_section("regions") and config.has_option("regions", "blep_selection"):
            raise ValueError(f"Do not combine {source}.selection with regions.blep_selection")
        if not config.has_section("regions"):
            config.add_section("regions")
        config.set("regions", "blep_selection", "base" if include_complement else "WAnti90")

        complement_section = "ttbar.blep.complement"
        complement_present = config.has_section(complement_section)
        transfer_enabled = strict_bool(complement_section, "enabled", default=False) if complement_present else False
        if transfer_enabled and not include_complement:
            raise ValueError("bLep complement transfer requires include_complement=true")
        if complement_present and not transfer_enabled:
            used = [key for key in config[complement_section] if key != "enabled"]
            if used:
                raise ValueError(
                    f"[{complement_section}] has transfer settings while enabled=false: {used}"
                )
        if include_complement:
            new_section("region_partition.blep_wmax", {
                "enabled": "true", "working_points": "90",
            })
        tagging_reference=config.get(source,'tagging_reference',fallback='parent').strip()
        if tagging_reference not in {'parent','selected'}:raise ValueError(f'{source}.tagging_reference must be parent or selected')
        if tagging_reference=='selected':
            if not include_complement:raise ValueError('tagging_reference=selected requires include_complement=true')
            config.set('region_partition.blep_wmax','tagging_reference_category','WMax2_lt_WP90')
        if transfer_enabled:
            _require_options(config, complement_section, (
                "reference", "transfer_model", "transfer_process", "bottom", "charm", "light",
            ))
            if config.get(complement_section, "reference").strip().lower() != "selected":
                raise ValueError(f"{complement_section}.reference must be selected")
            transfer_model = config.get(complement_section, "transfer_model").strip().lower()
            if transfer_model != "odds_ratio":
                raise ValueError(f"{complement_section}.transfer_model must be odds_ratio")
            process = config.get(complement_section, "transfer_process").strip().lower()
            if process != "nominal_ttbar":
                raise ValueError(
                    f"{complement_section}.transfer_process currently supports only nominal_ttbar"
                )
            transfer_values = {
                "enabled": "true", "boundary": "90", "parameterisation": transfer_model,
                "transfer_process": process,
            }
            for flavour in ("bottom", "charm", "light"):
                transfer_values[flavour] = config.get(complement_section, flavour).strip()
                grouping = config.get(
                    complement_section, f"{flavour}_grouping",
                    fallback="global" if flavour == "bottom" else "per_pt",
                ).strip().lower()
                if grouping == "global":
                    transfer_values[f"{flavour}_scope"] = "shared"
                elif grouping == "per_pt":
                    transfer_values[f"{flavour}_scope"] = "pt"
                    if config.has_option(complement_section, f"{flavour}_pt_bins"):
                        transfer_values[f"{flavour}_pt_bins"] = config.get(
                            complement_section, f"{flavour}_pt_bins"
                        ).strip()
                else:
                    raise ValueError(
                        f"{complement_section}.{flavour}_grouping must be global or per_pt"
                    )
            new_section("normalisation.blep_wmax_transfer", transfer_values)

    cvsb_section = "ttbar.blep.cvs_b"
    if config.has_section(cvsb_section):
        enabled = strict_bool(cvsb_section, "enabled", default=False)
        supplied = [key for key in config[cvsb_section] if key != "enabled"]
        if enabled:
            _require_options(config, cvsb_section, ("parents", "threshold"))
            if _string_list(config, cvsb_section, "parents") != ("90",):
                raise ValueError("ttbar.blep.cvs_b.parents currently supports only 90")
            threshold = config.getfloat(cvsb_section, "threshold")
            require_blep_score_edge(threshold)
            if config.get(cvsb_section, "selection", fallback="A90").strip() != "A90":
                raise ValueError("ttbar.blep.cvs_b.selection currently supports only A90")
            if config.has_section("region_split.blep_charm"):
                raise ValueError(f"Do not mix [{cvsb_section}] with [region_split.blep_charm]")
            values = {
                "enabled": "true", "score": "cvsb", "parents": "90",
                "mode": "binary", "edges": f"[{threshold:.12g}]",
                "invalid": config.get(cvsb_section, "invalid", fallback="separate"),
            }
            if config.getboolean("ttbar.blep", "include_complement", fallback=False):
                values["wmax_categories"] = "WMax2_lt_WP90"
            new_section("region_split.blep_charm", values)
        elif supplied:
            raise ValueError(f"[{cvsb_section}] has options while enabled=false: {supplied}")

    if config.has_section("ttbar.blep.untagged_mlb"):
        source = "ttbar.blep.untagged_mlb"
        if strict_bool(source, "enabled", default=False):
            if config.get(source, "preset", fallback="").strip() != "run3_four_bins":
                raise ValueError(f"{source}.preset must be run3_four_bins")
            require_no_legacy("region_split.blep_untagged_mlb", source)
            new_section("region_split.blep_untagged_mlb", {
                "enabled": "true", "variable": "mLB", "edges": "[0, 60, 100, 150]",
                "overflow": "last",
            })
        elif config.get(source, "preset", fallback="").strip():
            raise ValueError(f"{source}.preset is meaningful only when enabled=true")

    if config.has_section("ttbar.wprobe"):
        source = "ttbar.wprobe"
        require_no_legacy("normalisation.wprobe", source)
        if not strict_bool(source, "enabled"):
            raise ValueError("The current ttbar topology requires an enabled W-probe region")
        rate_model = config.get(source, "rate_model", fallback="").strip().lower()
        composition = config.get(source, "composition_model", fallback="").strip().lower()
        if rate_model not in {"per_pt_pair", "per_flavour_pair"}:
            raise ValueError(f"{source}.rate_model must be per_pt_pair or per_flavour_pair")
        if rate_model == "per_flavour_pair" and composition != "fixed":
            raise ValueError("per_flavour_pair is the fixed-composition independent oracle only")
        if composition not in {"fixed", "one_charm_ratio", "total_preserving_r1c"}:
            raise ValueError(f"{source}.composition_model must be fixed, one_charm_ratio or total_preserving_r1c")
        pt_bins = config.get(source, "pt_bins", fallback="").strip()
        if not pt_bins:
            raise ValueError(f"[{source}] requires pt_bins")
        one_section = "ttbar.wprobe.one_charm"
        one_present = config.has_section(one_section)
        if composition == "fixed" and one_present:
            raise ValueError("[ttbar.wprobe.one_charm] is invalid when composition_model=fixed")
        tag_side_selection = config.get(source, "tag_side_selection", fallback="").strip()
        values = {"model": {"fixed": "shared_ll_lc_cl", "one_charm_ratio": "factorised_one_charm",
                            "total_preserving_r1c": "total_preserving_r1c"}[composition],
                  "pt_bins": pt_bins}
        if tag_side_selection:
            values["tag_side_selection"] = tag_side_selection
        if rate_model == "per_flavour_pair":
            values["model"] = "independent_ll_lc_cl"
        if config.has_option(source, "rate_policy"):
            if rate_model == "per_flavour_pair":
                for pair in ("ll", "lc", "cl"):
                    values[pair] = config.get(source, "rate_policy").strip()
            else:
                values["lcl" if composition == "fixed" else "pair"] = config.get(source, "rate_policy").strip()
        bottom_policy = config.get(source, "bottom_pair_policy", fallback="").strip()
        if bottom_policy:
            values["lb"] = bottom_policy
            values["bl"] = bottom_policy
        if composition == "one_charm_ratio":
            if not one_present:
                raise ValueError("composition_model=one_charm_ratio requires [ttbar.wprobe.one_charm]")
            if config.has_option(one_section, "tag_pairs"):
                raise ValueError("tag_pairs is supported only with composition_model=total_preserving_r1c")
            if config.get(one_section, "grouping", fallback="charm_pt").strip().lower() != "charm_pt":
                raise ValueError(f"{one_section}.grouping must be charm_pt")
            _require_options(config, one_section, ("policy", "charm_pt_bins"))
            values["one_charm"] = config.get(one_section, "policy").strip()
            values["charm_pt_bins"] = config.get(one_section, "charm_pt_bins").strip()
        if composition == "total_preserving_r1c":
            if not one_present:
                raise ValueError("total_preserving_r1c requires [ttbar.wprobe.one_charm]")
            _require_options(config, one_section, ("policy", "grouping"))
            if config.get(one_section, "grouping").strip().lower() != "inclusive":
                raise ValueError("total_preserving_r1c supports grouping=inclusive only; charm-pT scopes require an explicit ll allocation")
            if config.has_option(one_section, "charm_pt_bins"):
                raise ValueError("Inclusive total_preserving_r1c does not accept charm_pt_bins")
            values["one_charm"] = config.get(one_section, "policy").strip()
            tag_pairs = _string_list(config, one_section, "tag_pairs", required=False)
            if tag_pairs:
                tag_pairs = tuple(require_raw_gn2_parent_pair(pair) for pair in tag_pairs)
                raw_section = "ttbar.wprobe.raw_gn2"
                if not strict_bool(raw_section, "enabled", default=False):
                    raise ValueError("total-preserving tag_pairs require the matching raw-GN2 parent split")
                raw_parents = tuple(
                    require_raw_gn2_parent_pair(pair)
                    for pair in _string_list(config, raw_section, "parents")
                )
                missing = sorted(set(tag_pairs) - set(raw_parents))
                if missing:
                    raise ValueError(
                        "total-preserving tag_pairs must be included in the raw-GN2 parents: "
                        + ", ".join(missing)
                    )
                values["tag_pairs"] = ", ".join(tag_pairs)
        new_section("normalisation.wprobe", values)

    for section in (
        "ttbar.wprobe.reconstruction", "ttbar.wprobe.sv_pair", "ttbar.wprobe.cvs_light"
    ):
        if config.has_section(section):
            enabled = strict_bool(section, "enabled", default=False)
            supplied = [key for key in config[section] if key != "enabled"]
            if enabled:
                raise ValueError(f"[{section}] is not implemented; enabled=true cannot be used")
            if supplied:
                raise ValueError(f"[{section}] has candidate settings while enabled=false: {supplied}")
    raw_gn2 = "ttbar.wprobe.raw_gn2"
    raw_enabled = strict_bool(raw_gn2, "enabled", default=False) if config.has_section(raw_gn2) else False
    if config.has_section(raw_gn2) and not raw_enabled:
        supplied = [key for key in config[raw_gn2] if key != "enabled"]
        if supplied:
            raise ValueError(f"[{raw_gn2}] has candidate settings while enabled=false: {supplied}")
    if raw_enabled:
        if config.has_section("region_split.wprobe_raw_gn2"):
            raise ValueError(f"Do not mix [{raw_gn2}] with [region_split.wprobe_raw_gn2]")
        _require_options(config, raw_gn2, ("parents", "preset"))
        if config.get(raw_gn2, "preset").strip().lower() != "threshold_6":
            raise ValueError(f"{raw_gn2} currently supports only preset=threshold_6")
        new_section("region_split.wprobe_raw_gn2", {
            "enabled": "true", "parents": config.get(raw_gn2, "parents"), "threshold": "6",
        })

    if has_zll_semantics:
        source = "zll"
        require_no_legacy("normalisation.zll", source)
        if not config.has_section(source):
            raise ValueError("[zll.rates] requires [zll] with a local tagger choice")
        if not config.getboolean(source, "enabled", fallback=True):
            raise ValueError("Zll rate settings require [zll].enabled=true")
        rates_section = "zll.rates"
        use_rates_section = config.has_section(rates_section)
        if use_rates_section:
            if not config.has_option(source, "enabled"):
                raise ValueError("[zll.rates] requires explicit [zll].enabled=true")
            if not config.has_option(source, "pt_bins"):
                raise ValueError("[zll.rates] requires explicit [zll].pt_bins")
            if config.has_option(source, "rate_model") or any(
                config.has_option(source, key) for key in (
                    "light", "charm", "bottom", "light_pt_bins", "charm_pt_bins", "bottom_pt_bins"
                )
            ):
                raise ValueError("Use either [zll.rates] or inline [zll] rates, not both")
            _require_options(config, rates_section, (
                "model", "light", "charm", "bottom", "light_pt_bins", "charm_pt_bins", "bottom_pt_bins"
            ))
            rate_source = rates_section
            rate_model = config.get(rates_section, "model").strip().lower()
        else:
            rate_source = source
            rate_model = config.get(source, "rate_model", fallback="").strip().lower()
        if rate_model != "per_flavour_pt":
            raise ValueError("Zll rates.model currently supports only per_flavour_pt")
        _require_options(config, source, ("tagger",))
        _require_options(config, rate_source, (
            "light", "charm", "bottom", "light_pt_bins", "charm_pt_bins", "bottom_pt_bins",
        ))
        if config.has_option(source, "pt_bins"):
            common_edges = _numeric_edges(config, source, "pt_bins")
            for flavour in ("light", "charm", "bottom"):
                if _numeric_edges(config, rate_source, f"{flavour}_pt_bins") != common_edges:
                    raise ValueError(
                        f"zll.pt_bins must match zll.rates.{flavour}_pt_bins when supplied"
                    )
        new_section("normalisation.zll", {
            "model": "independent_flavours",
            **{key: config.get(rate_source, key).strip() for key in ("light", "charm", "bottom")},
            **{f"{key}_pt_bins": config.get(rate_source, f"{key}_pt_bins").strip()
               for key in ("light", "charm", "bottom")},
        })
        for key in ("enabled", "rate_model", "light", "charm", "bottom", "light_pt_bins", "charm_pt_bins", "bottom_pt_bins", "pt_bins"):
            if config.has_option(source, key):
                config.remove_option(source, key)
    if config.has_section("zll.cvs_light"):
        source = "zll.cvs_light"
        require_no_legacy("region_split.zll_c_vs_light", source)
        values = {"enabled": str(strict_bool(source, "enabled", default=False)).lower()}
        if config.getboolean(source, "enabled", fallback=False):
            _require_options(config, source, ("parents", "threshold"))
            threshold = require_zll_score_edge(config.getfloat(source, "threshold"))
            values.update({
                "parents": config.get(source, "parents"), "threshold": f"{threshold:.12g}",
                "invalid": config.get(source, "invalid", fallback="separate"),
            })
        new_section("region_split.zll_c_vs_light", values)

    # The legacy core parser historically required these sections even when
    # their partitions were inactive.  Preserve that validated default while
    # keeping it implicit in new semantic settings.
    if config.has_section("ttbar_samples") and config.has_section("normalisation.blep"):
        for section in ("region_split.blep_untagged_mlb", "region_split.wprobe_raw_gn2"):
            if not config.has_section(section):
                new_section(section, {"enabled": "false"})

    # New syntax has now been consumed.  This keeps the existing strict
    # parser and renderer input vocabulary private to the adapter boundary.
    for section in canonical_sections - {"ttbar.blep"}:
        if config.has_section(section):
            config.remove_section(section)
    if config.has_section("ttbar.blep"):
        config.remove_section("ttbar.blep")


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
        return "float"
    if not has_zll:
        raise ValueError(f"[{section}] requires an enabled Zll topology")
    raw = config.get(section, "light_65", fallback="float").strip().lower()
    legacy = {
        "free": "float",
        "fixed_one": "fixed:1",
    }
    if raw.startswith("gaussian_one:"):
        raw = "gaussian:" + raw.partition(":")[2]
        legacy_value = True
    else:
        legacy_value = raw in legacy
        raw = legacy.get(raw, raw)
    if legacy_value:
        warnings.warn(
            f"{section}.light_65 uses a legacy policy spelling; use {raw!r}. "
            "The generated model is unchanged.",
            FutureWarning,
            stacklevel=3,
        )
    if raw == "tie_to_70":
        policy = raw
    elif raw in {"float", "cdi", "truth"}:
        policy = raw
    elif raw.startswith("fixed:"):
        value = _finite_number(raw.partition(":")[2], f"{section}.light_65=fixed")
        if value <= 0:
            raise ValueError(f"{section}.light_65=fixed must be positive")
        policy = f"fixed:{value:g}"
    elif raw.startswith("gaussian:"):
        value = raw.partition(":")[2].strip()
        if not value.endswith("%"):
            raise ValueError(f"{section}.light_65=gaussian must use gaussian:<percent>%")
        percent = _finite_number(value[:-1], f"{section}.light_65=gaussian")
        if percent <= 0:
            raise ValueError(f"{section}.light_65=gaussian percentage must be positive")
        policy = f"gaussian:{percent:g}%"
    else:
        raise ValueError(
            f"{section}.light_65 must be float, cdi, truth, fixed:<value>, "
            "gaussian:<percent>%, or the physical grouping policy tie_to_70"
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
    invalid = _choice(
        config, section, "invalid",
        {"separate", "fold_low", "omit_if_zero"}, "separate",
    )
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


def _parse_zll_region_model(config, active_pt_bins=None, *, has_zll: bool):
    """Resolve one named, non-overlapping Zll region architecture."""
    if not config.has_option("zll", "region_model"):
        return None, None, None
    if not has_zll:
        raise ValueError("zll.region_model requires an enabled Zll topology")
    model = config.get("zll", "region_model").strip().lower()
    if model != "cvsl_all_hier3_65":
        raise ValueError(
            "zll.region_model must be the validated preset 'cvsl_all_hier3_65'"
        )
    legacy_sections = (
        "region_split.zll_c_vs_light",
        "region_split.zll_raw_gn2",
        "region_split.zll_65wp_raw_gn2",
    )
    supplied = [section for section in legacy_sections if config.has_section(section)]
    if supplied:
        raise ValueError(
            "zll.region_model cannot be combined with low-level Zll split sections: "
            + ", ".join(supplied)
        )
    # The five exclusive intervals above the tail use the ordinary
    # CvsLight partition.  PCBT65's 65-0 tail is replaced by the mutually
    # exclusive three-way HIER3 partition below.
    parents = tuple(
        item.label for item in region_splits.ZLL_PCBT_INTERVALS
        if item.label != "65-0"
    )
    for parent in parents:
        require_zll_pcbt_interval(parent)
    raw_threshold = region_splits.ZLL_HIER3_RAW_GN2_THRESHOLD
    require_zll_raw_gn2_edge(raw_threshold)
    edges = (0.90,)
    require_zll_score_edge(edges[0])
    pt_bins = tuple(tuple(map(int, pair)) for pair in (active_pt_bins or ()))
    score = ScoreSplitSettings(
        parents=parents,
        pt_bins=pt_bins,
        invalid="omit_if_zero",
        score="c_vs_light",
        mode="binary",
        edges=edges,
    )
    hier3 = ZllHier3Settings(
        pt_bins=pt_bins,
        raw_gn2_threshold=raw_threshold,
        preset=model,
    )
    return model, score, hier3


def _parse_zll_raw_gn2_split(config, active_pt_bins=None):
    new_section = "region_split.zll_raw_gn2"
    old_section = "region_split.zll_65wp_raw_gn2"
    if (
        config.has_section(new_section)
        and config.has_section(old_section)
        and config.getboolean(new_section, "enabled", fallback=False)
        and config.getboolean(old_section, "enabled", fallback=False)
    ):
        raise ValueError(
            f"Use only one of [{new_section}] and [{old_section}]"
        )
    section = (
        new_section
        if config.has_section(new_section)
        and config.getboolean(new_section, "enabled", fallback=False)
        else old_section
    )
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
    invalid = _choice(config, section, "invalid", {"separate", "omit_if_zero"}, "separate")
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
    if (
        config.has_section(new_section)
        and config.has_section(old_section)
        and config.getboolean(new_section, "enabled", fallback=False)
        and config.getboolean(old_section, "enabled", fallback=False)
    ):
        raise ValueError(
            f"Use only one of [{new_section}] and [{old_section}]"
        )
    if config.has_section(new_section) and config.getboolean(
        new_section, "enabled", fallback=False
    ):
        section = new_section
    elif config.has_section(old_section):
        section = old_section
    else:
        return None
    if section == old_section:
        return _parse_wprobe_d1c_split(config)
    if not config.getboolean(section, "enabled", fallback=False):
        return None
    score = require_wprobe_score(config.get(section, "score"))
    pairs = _string_list(config, section, "parents")
    for pair in pairs:
        require_wprobe_score_parent_pair(score, pair)
    mode = config.get(section, "mode", fallback="binary").strip().lower()
    if mode not in {"binary", "multi_bin", "ordered", "ordered_count"}:
        raise ValueError(f"{section}.mode must be binary, multi_bin, or ordered")
    if (score == "ordered_c_vs_light") != (mode in {"ordered", "ordered_count"}):
        raise ValueError(
            f"{section}: ordered_c_vs_light requires mode=ordered or ordered_count; scalar W-probe "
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
    required_count = 1 if mode in {"binary", "ordered", "ordered_count"} else 2
    invalid_count = (
        len(edges) != required_count
        if mode in {"binary", "ordered", "ordered_count"}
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
    invalid = _choice(config, section, "invalid", {"separate", "omit_if_zero"}, "separate")
    return ScoreSplitSettings(
        parents, (), invalid,
        # ``variant`` was an arbitrary alias in older settings.  The physical
        # child token is derived from score/mode/edges, so it is deliberately
        # not carried into the maintained settings object.
        score=score, mode=mode, edges=edges, variant=None,
        wmax_categories=_string_list(config, section, "wmax_categories", required=False),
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


def _parse_blep_wmax_transfer(config, *, partition, has_ttbar, target, native_edges):
    section = "normalisation.blep_wmax_transfer"
    if not config.getboolean(section, "enabled", fallback=False):
        return None
    _require_options(config, section, ("boundary", "parameterisation", "bottom", "charm", "light"))
    boundary = config.get(section, "boundary").strip()
    if not has_ttbar or tuple(partition) != (boundary,):
        raise ValueError(f"[{section}] requires the matching exhaustive two-category WMax partition; boundary={boundary}, partition={partition}")
    transfer_process = config.get(section, "transfer_process", fallback="nominal_ttbar").strip().lower()
    if transfer_process != "nominal_ttbar":
        raise ValueError(
            f"{section}.transfer_process currently supports only nominal_ttbar; "
            "background samples remain unchanged"
        )
    parameterisation = _choice(config, section, "parameterisation", {"odds_ratio"}, "odds_ratio")
    policies, bins, shared = {}, {}, []
    for flavour, physical in (("b", "bottom"), ("c", "charm"), ("l", "light")):
        policies[flavour] = _normalisation_policy(config, section, physical, target=target)
        scope = _choice(config, section, f"{physical}_scope", {"shared", "pt"}, "pt")
        if scope == "shared":
            if config.has_option(section, f"{physical}_pt_bins"):
                raise ValueError(f"{section}.{physical}_pt_bins must be absent for shared scope (the complete native grid)")
            bins[flavour] = tuple(native_edges)
            shared.append(flavour)
        else:
            edges = _numeric_edges(config, section, f"{physical}_pt_bins")
            if any(edge not in native_edges for edge in edges):
                raise ValueError(f"{section}.{physical}_pt_bins must lie on the ttbar grid {native_edges}: {edges}")
            native_intervals = set(zip(native_edges[:-1], native_edges[1:]))
            if any(pt not in native_intervals for pt in zip(edges[:-1], edges[1:])):
                raise ValueError(f"{section}.{physical}_pt_bins must use consecutive native intervals: {edges}")
            bins[flavour] = tuple(edges)
        if policies[flavour].mode == "fixed" and not 0.3 <= policies[flavour].fixed_value <= 3.0:
            raise ValueError(f"{section}.{physical}: fixed odds ratio must lie in [0.3,3]")
    return BlepWMaxTransferSettings(
        boundary, parameterisation, policies, bins, tuple(shared), transfer_process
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
    tagged_mlb_parents = ()
    tagged_mlb_pt_bins = ()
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
            "shared_ll_lc_cl", "factorised_one_charm", "total_preserving_r1c",
            "role_separated_one_charm", "independent_ll_lc_cl",
        }
        if w_model not in allowed_w_models:
            raise ValueError(
                "normalisation.wprobe.model must be one of "
                + ", ".join(sorted(allowed_w_models))
            )
        charm_edges = _numeric_edges(config, "normalisation.wprobe", "charm_pt_bins", required=False)
        if w_model in {"shared_ll_lc_cl", "independent_ll_lc_cl", "total_preserving_r1c"} and charm_edges is not None:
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
            irrelevant = {"pair", "one_charm", "tag_pairs", "ll", "lc", "cl"}
        elif w_model in {"factorised_one_charm", "total_preserving_r1c"}:
            policy_keys = ("pair", "one_charm", "lb", "bl")
            irrelevant = {"lcl", "ll", "lc", "cl"}
            if w_model == "factorised_one_charm":
                irrelevant.add("tag_pairs")
        elif w_model == "role_separated_one_charm":
            policy_keys = ("pair", "lc", "cl", "lb", "bl")
            irrelevant = {"lcl", "one_charm", "tag_pairs", "ll"}
        else:
            policy_keys = ("ll", "lc", "cl", "lb", "bl")
            irrelevant = {"lcl", "pair", "one_charm", "tag_pairs"}
        supplied_irrelevant = sorted(
            key for key in irrelevant if config.has_option("normalisation.wprobe", key)
        )
        if supplied_irrelevant:
            raise ValueError(
                f"normalisation.wprobe keys are irrelevant for model={w_model}: "
                + ", ".join(supplied_irrelevant)
            )
        if config.has_option("normalisation.wprobe", "extra_pairs") and not config.get(
            "normalisation.wprobe", "extra_pairs"
        ).strip():
            extra_pairs = ()
        else:
            extra_pairs = _string_list(
                config, "normalisation.wprobe", "extra_pairs", required=False
            )
        allowed_extra_pairs = {"cc", "bc", "cb", "bb"}
        invalid_extra_pairs = sorted(set(extra_pairs) - allowed_extra_pairs)
        if invalid_extra_pairs:
            raise ValueError(
                "normalisation.wprobe.extra_pairs contains unsupported pairs: "
                + ", ".join(invalid_extra_pairs)
            )
        if extra_pairs and len(set(extra_pairs)) != len(extra_pairs):
            raise ValueError("normalisation.wprobe.extra_pairs contains duplicate values")
        if not extra_pairs and config.has_option("normalisation.wprobe", "extra_pair"):
            raise ValueError(
                "normalisation.wprobe.extra_pair is irrelevant when extra_pairs is empty"
            )
        if extra_pairs and not config.has_option("normalisation.wprobe", "extra_pair"):
            raise ValueError(
                "normalisation.wprobe.extra_pair is required when extra_pairs is non-empty"
            )
        policies = {
            key: _normalisation_policy(
                config, "normalisation.wprobe", key, target=target
            )
            for key in policy_keys
        }
        if extra_pairs:
            policies["extra_pair"] = _normalisation_policy(
                config, "normalisation.wprobe", "extra_pair", target=target
            )
        tag_side_selection = config.get(
            "normalisation.wprobe", "tag_side_selection", fallback=""
        ).strip()
        if tag_side_selection and tag_side_selection not in WPROBE_TAG_SIDE_SELECTIONS:
            raise ValueError(
                "normalisation.wprobe.tag_side_selection must be one of "
                f"{sorted(WPROBE_TAG_SIDE_SELECTIONS)}, got {tag_side_selection!r}"
            )
        tag_pairs = _string_list(
            config, "normalisation.wprobe", "tag_pairs", required=False
        )
        if tag_pairs and w_model != "total_preserving_r1c":
            raise ValueError("normalisation.wprobe.tag_pairs requires model=total_preserving_r1c")
        tag_pairs = tuple(require_raw_gn2_parent_pair(pair) for pair in tag_pairs)
        wprobe_norms = WProbeNormSettings(
            w_model, tuple(native_edges), charm_edges, policies, tuple(extra_pairs),
            tag_side_selection=tag_side_selection or None,
            one_charm_tag_pairs=tag_pairs or None,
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

    section = "region_split.blep_tagged_mlb"
    if config.getboolean(section, "enabled", fallback=False):
        if not has_ttbar:
            raise ValueError("Tagged mLB requires ttbar electron channels")
        tagged_mlb_parents = tuple(_string_list(config, section, "parents"))
        tagged_mlb_pt_bins = tuple(tuple(pair) for pair in ast.literal_eval(config.get(section, "pt_bins")))
        if (not tagged_mlb_parents or len(set(tagged_mlb_parents)) != len(tagged_mlb_parents)
                or not set(tagged_mlb_parents) <= {"90", "85", "77", "70", "65"}
                or not tagged_mlb_pt_bins or len(set(tagged_mlb_pt_bins)) != len(tagged_mlb_pt_bins)
                or any(pair not in {(20,40), (40,60), (60,140), (140,400)} for pair in tagged_mlb_pt_bins)):
            raise ValueError("Tagged mLB requires distinct tagged parents and exact common pT intervals")
        if (config.get(section, "variable", fallback="mLB") != "mLB"
                or _numeric_edges(config, section, "edges") != (0,60,100,150)
                or config.get(section, "overflow", fallback="last") != "last"):
            raise ValueError("Tagged mLB requires mLB, edges=[0,60,100,150], overflow=last")
        if ttbar_b_enh_partition_wps:
            raise ValueError("Tagged mLB with WMax categories requires a joint projection; unsupported in this pilot")
        # Concurrent replacement of the same parent requires a joint projection.
        if config.getboolean("region_split.blep_charm", "enabled", fallback=False):
            score_parents = _string_list(config, "region_split.blep_charm", "parents")
            if set(score_parents) & set(tagged_mlb_parents):
                raise ValueError("Tagged mLB and bLep score partitions cannot replace the same PCBT parent")

    zll_norms = None
    zll_parent_tagger = "GN2v01"
    if has_zll:
        _require_options(config, "normalisation.zll", ("model", "light_pt_bins", "charm_pt_bins", "bottom_pt_bins"))
        model = config.get("normalisation.zll", "model").strip().lower()
        if model not in {
            "independent_flavours",
            "factorised_to_light",
            "total_preserving_heavy_composition",
            "factorised_heavy_to_bottom",
        }:
            raise ValueError(
                "normalisation.zll.model must be independent_flavours, "
                "factorised_to_light, total_preserving_heavy_composition or "
                "factorised_heavy_to_bottom"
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
        elif model in {"factorised_to_light", "total_preserving_heavy_composition"}:
            policy_keys = ("rate", "c_over_l", "b_over_l")
            irrelevant = {"light", "charm", "bottom", "heavy_base", "c_over_b"}
        else:
            policy_keys = ("light", "heavy_base", "c_over_b")
            irrelevant = {"charm", "bottom", "rate", "c_over_l", "b_over_l"}
        if model == "total_preserving_heavy_composition":
            full_interval = (native_edges[0], native_edges[-1])
            if physical["charm"] != full_interval or physical["bottom"] != full_interval:
                raise ValueError(
                    "total_preserving_heavy_composition requires one global "
                    "charm_pt_bins and bottom_pt_bins interval spanning the full Zll grid"
                )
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
        if topology == "combined" and has_zll_semantics and zll_parent_tagger != "GN2v01":
            raise ValueError("Canonical combined fits require direct [zll].tagger=GN2v01")

    zll_light_65_policy = _zll_light_65_policy(
        config, target=target, has_zll=has_zll
    )
    omitted_regions = (
        tuple(_string_list(config, "regions", "omit", required=False))
        + (tuple(_string_list(config, "zll", "omit_regions", required=False)) if has_zll else ())
    )
    if len(set(omitted_regions)) != len(omitted_regions):
        raise ValueError("Region omission list contains duplicate names")

    active_zll_pt_bins = tuple(
        tuple(map(int, values)) for values in jet_pt.values()
    ) if has_zll else ZLL_NATIVE_PT_INTERVALS
    zll_region_model, preset_zll_score_split, zll_hier3_split = _parse_zll_region_model(
        config, active_zll_pt_bins, has_zll=has_zll
    )
    zll_score_split = _parse_zll_probe_score_split(config, active_zll_pt_bins)
    zll_raw_gn2_split = _parse_zll_raw_gn2_split(config, active_zll_pt_bins)
    if zll_region_model:
        if zll_score_split or zll_raw_gn2_split:
            raise ValueError(
                "zll.region_model resolved alongside an active legacy Zll split"
            )
        zll_score_split = preset_zll_score_split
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
    active_categories = {category.token for category in region_splits.wmax_partition_categories(ttbar_b_enh_partition_wps)} if ttbar_b_enh_partition_wps else set()
    reference_category = config.get("region_partition.blep_wmax", "tagging_reference_category", fallback=None)
    if reference_category is not None and reference_category not in active_categories:
        raise ValueError(f"region_partition.blep_wmax.tagging_reference_category must name an active category: {reference_category}")
    if blep_score_split and blep_score_split.wmax_categories:
        if not set(blep_score_split.wmax_categories) <= active_categories:
            raise ValueError("region_split.blep_charm.wmax_categories must name active WMax categories")
        if "100" in blep_score_split.parents:
            raise ValueError("Category-scoped bLep score splitting is supported for tagged PCBT parents only")
    if has_ttbar and config.get("normalisation.blep", "model", fallback="shared_parent").strip() != "shared_parent":
        raise ValueError("normalisation.blep.model must be shared_parent")
    blep_transfer = _parse_blep_wmax_transfer(
        config, partition=ttbar_b_enh_partition_wps, has_ttbar=has_ttbar,
        target=target, native_edges=tuple(dict.fromkeys(edge for pt in jet_pt.values() for edge in pt)),
    )
    migration = _parse_d1c_migration(config, wprobe_split)
    return FitSettings(
        settings_file=str(settings_file), mode=getattr(cli_args, "mode", "production"),
        dry_run=bool(getattr(cli_args, "dry_run", False)), fit_name=fit_name,
        fit_target=target, calibration_profile=profile, reco_alg=reco_alg,
        isRun2=is_run2, do_lhscan=config.getboolean("fit", "do_lhscan", fallback=False),
        postprocess_root=postprocess_root,
        output_root=output_root,
        input_dir=input_dir, split_dir=split_dir, config_dir=config_dir, fit_dir=fit_dir,
        fit_paths=fit_paths, jet_pt=jet_pt, scale_factor_settings=sf_settings,
        blep_norms=blep_norms, wprobe_norms=wprobe_norms, zll_norms=zll_norms,
        sample_groups=sample_groups, sample_sources=sample_sources, fit_model=fit_model,
        tagged_mlb_parents=tagged_mlb_parents, tagged_mlb_pt_bins=tagged_mlb_pt_bins,
        ttbar_b_enh_sel=ttbar_selection, electron_fail90_mlb=electron_fail90_mlb,
        ttbar_b_enh_partition_wps=ttbar_b_enh_partition_wps,
        blep_score_split=blep_score_split,
        wprobe_gn2_pairs=wprobe_pairs, zll_parent_tagger=zll_parent_tagger,
        zll_region_model=zll_region_model,
        zll_score_split=zll_score_split,
        zll_hier3_split=zll_hier3_split,
        zll_raw_gn2_split=zll_raw_gn2_split,
        zll_light_65_policy=zll_light_65_policy,
        wprobe_score_split=wprobe_split,
        d1c_migration=migration,
        blep_wmax_transfer=blep_transfer,
        blep_tagging_reference_category=reference_category,
        omitted_regions=tuple(omitted_regions),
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
        blep_selection_name=("WAnti90" if ttbar_selection == "WAnti90" or ttbar_b_enh_partition_wps else "Base"),
        blep_include_complement=bool(ttbar_b_enh_partition_wps),
        blep_rate_model="shared_parent",
    )


# Historical YAML output is intentionally available only through this module.
from .resolved_settings import resolved_settings_payload
import yaml

def write_resolved_settings(args, config_path: str | Path) -> Path:
    """Write a stable YAML sibling after config generation/validation succeeds."""
    path = Path(config_path).with_suffix(".resolved.yaml")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        yaml.safe_dump(resolved_settings_payload(args, config_path), sort_keys=False, allow_unicode=True),
        encoding="utf-8",
    )
    return path
