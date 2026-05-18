import argparse
import ast
import configparser

from .fit_model import has_ttbar_sl_samples, has_zll_samples, resolve_fit_model
from .parameter_policy import W_PROBE_FLAVOUR_COMBOS, W_PROBE_OVERRIDE_GROUPS
from .region_splits import normalize_muon_65wp_split_wps


CANONICAL_SECTIONS = {
    "fit",
    "paths",
    "samples",
    "parameters",
    "constraints",
    "cdi",
    "working_points",
    "jet_pt",
    "plotting",
    "region_splits",
}

LEGACY_ACTIVE_SECTIONS = {"defaults", "special", "cdi_tools"}
_WARNED_DEPRECATED_CDI_OPTIONS = set()

REMOVED_ACTIVE_OPTIONS = {
    "fitHerwig": "use [fit] target=alt_mc and alt_mc_source=herwig",
    "fitMadGraph": "use [fit] target=alt_mc and alt_mc_source=madgraph",
    "fitAsimov": "use [fit] target=asimov",
    "per_flavor_norm_ptbins": "use region-owned [parameters] Norm_Zll_l=float",
    "float_per_flavour_norm": "use region-owned [parameters] Norm_Zll_l=float",
    "float_SFlight_65WP": "removed; SF policy is set with [parameters] SF_l",
    "fix_SFl_to_cdi": "use [parameters] SF_l=fix_to_cdi",
    "split": "removed from active settings; canonical generation is split PCBT",
    "doPCBT": "removed from active settings; canonical generation is PCBT",
    "doEffPlot": "plotting mode is no longer part of active generation settings",
    "merge_SFl_65_70_PCBT": "use [constraints] merge_sfl_tail_bins=true|false",
    "use_sfl65_from_7065": "use [constraints] merge_sfl_tail_bins=true|false",
    "merge_sfl_70_65_and_65_0": "use [constraints] merge_sfl_tail_bins=true|false",
}

FIT_TARGETS = {"data", "alt_mc", "asimov"}
CALIBRATION_PROFILES = {"combined", "ttbar_sl", "zll"}
ALT_MC_SOURCES = {"none", "auto", "herwig", "madgraph"}
ELECTRON_SPLIT_MODES = {"none", "low_high", "four_bin"}
MUON_GN2_SPLIT_BASES = {"none", "w1w2", "minmaxmean", "all"}
MUON_GN2_SPLIT_MODES = {"low_high"}
PARAMETER_POLICIES = {
    "float",
    "fix",
    "fix_to_cdi",
    "fix_to_truth",
    "constrain",
    "off",
}

UNSUPPORTED_TRUE_SPECIAL_OPTIONS = {
    "map_sherpa_to_mgpy8",
    "map_sherpa_to_mgpy8_efficiency",
    "map_sherpa_to_mgpy8_light_only",
    "map_sherpa_to_mgpy8_per_sample_factors",
    "map_sherpa_to_mgpy8_exact_region_factors",
    "map_sherpa_to_mgpy8_single_factor",
    "map_exact_region_use_total_source",
    "map_target_apply_cdi_bc",
    "use_mapped_efficiency_for_antisf",
    "use_mapped_efficiency_for_antisf_all",
    "plot_mapped_efficiency_for_antisf",
    "split_zll_samples_per_process",
    "use_flavfrac",
    "use_flavour_fraction_model",
    "per_flavor_flavfrac_ptbins",
    "fix_flavfrac_to_truth_ptbins",
    "flavfrac_samples_simple",
    "apply_global_flavor_norm",
}

DEPRECATED_SPECIAL_OPTIONS = {
    "fitHerwig": "fitHerwig is deprecated; use fit_mode=alt_mc and alt_mc_source=herwig",
    "fitMadGraph": "fitMadGraph is deprecated; use fit_mode=alt_mc and alt_mc_source=madgraph",
}


def _csv_tokens(value):
    if not isinstance(value, str):
        return []
    return [token.strip() for token in value.split(",") if token.strip()]


def _has_ttbar_sl_samples(samples_value):
    """Return true for the current ttbar single-lepton sample namespace."""
    return has_ttbar_sl_samples(samples_value)


def _has_zll_samples(samples_value):
    return has_zll_samples(samples_value)


def _select_single_pt_bin(jet_pt_dict, selector):
    """Return a single-entry jet_pt dict selected by key/index/range selector.

    Supported selector formats:
      - key: "pt2"
      - index (1-based): "2"
      - explicit range: "50,100"
    """
    if not selector:
        return jet_pt_dict

    raw = str(selector).strip()
    if not raw:
        return jet_pt_dict

    # 1) Direct key lookup (e.g. pt2)
    if raw in jet_pt_dict:
        return {raw: jet_pt_dict[raw]}

    # 2) 1-based index lookup (e.g. 2)
    if raw.isdigit():
        idx = int(raw) - 1
        keys = list(jet_pt_dict.keys())
        if 0 <= idx < len(keys):
            key = keys[idx]
            return {key: jet_pt_dict[key]}

    # 3) Explicit range lookup (e.g. 50,100)
    if "," in raw:
        try:
            lo_str, hi_str = [x.strip() for x in raw.split(",", 1)]
            lo = int(lo_str)
            hi = int(hi_str)
            for key, value in jet_pt_dict.items():
                if isinstance(value, list) and len(value) >= 2:
                    if int(value[0]) == lo and int(value[1]) == hi:
                        return {key: value}
        except Exception:
            pass

    print(
        "WARNING: special.only_ptbin='{}' did not match any configured jet_pt bin; "
        "using all bins.".format(raw)
    )
    return jet_pt_dict


def args_from_config(args, parser):
    """Read settings from args.settings_file without reparsing process argv."""

    config = configparser.ConfigParser()
    settings_file = getattr(args, "settings_file", None)
    if not settings_file:
        raise ValueError("A settings file path is required")
    if not config.read(settings_file):
        raise FileNotFoundError(f"Could not read settings file: {settings_file}")

    if _looks_canonical(config):
        return _args_from_canonical_config(args, config, settings_file)

    _reject_legacy_active_config(config)

    # This is only reachable for malformed files with neither canonical nor
    # legacy sections. Keep the error explicit instead of guessing.
    raise ValueError(
        "Settings must use canonical sections [fit], [paths], [samples], "
        "[parameters], [constraints], [cdi], [working_points], and [jet_pt]."
    )


def _looks_canonical(config):
    return config.has_section("fit") or config.has_section("paths")


def _reject_legacy_active_config(config):
    legacy_sections = [section for section in LEGACY_ACTIVE_SECTIONS if config.has_section(section)]
    if legacy_sections:
        raise ValueError(
            "Legacy settings sections are archived and no longer supported in active "
            f"workflows: {', '.join(f'[{section}]' for section in legacy_sections)}. "
            "Use canonical sections [fit], [paths], [samples], [parameters], "
            "[constraints], [cdi], [working_points], and [jet_pt]."
        )


def _require_sections(config, sections):
    missing = [section for section in sections if not config.has_section(section)]
    if missing:
        raise ValueError(
            "Canonical settings are missing required sections: "
            + ", ".join(f"[{section}]" for section in missing)
        )


def _validate_no_removed_active_options(config):
    for section in config.sections():
        for option in config.options(section):
            for legacy_name, replacement in REMOVED_ACTIVE_OPTIONS.items():
                if option.lower() == legacy_name.lower():
                    raise ValueError(
                        f"{section}.{legacy_name} is removed from active settings; "
                        f"{replacement}."
                    )


def _literal_section(config, section):
    values = {}
    for key, value in config.items(section):
        values[key] = ast.literal_eval(value)
    return values


def _csv(value):
    return ",".join(_csv_tokens(value))


def _config_get(config, section, option, fallback=None):
    if not config.has_section(section):
        return fallback
    return config.get(section, option, fallback=fallback)


def _config_getboolean(config, section, option, fallback=False):
    if not config.has_section(section):
        return fallback
    return config.getboolean(section, option, fallback=fallback)


def _warn_deprecated_cdi_option(option, replacement):
    key = option.lower()
    if key in _WARNED_DEPRECATED_CDI_OPTIONS:
        return
    _WARNED_DEPRECATED_CDI_OPTIONS.add(key)
    print(
        f"WARNING: [cdi] {option} is deprecated; {replacement}. "
        "Canonical [cdi] only describes CDI/reference file locations."
    )


def _plot_comparison_from_config(config, target, alt_mc_source):
    old_compare = None
    if config.has_option("cdi", "compare"):
        old_compare = config.getboolean("cdi", "compare")
        _warn_deprecated_cdi_option(
            "compare",
            "use [plotting] comparison = cdi|truth|none|auto",
        )
    if config.has_option("cdi", "local"):
        _warn_deprecated_cdi_option(
            "local",
            "use explicit [cdi] base_dir/b_jets/c_jets/l_jets paths",
        )

    if config.has_option("plotting", "comparison"):
        requested = config.get("plotting", "comparison").strip().lower()
    elif old_compare is not None:
        requested = "cdi" if old_compare else "none"
    else:
        requested = "auto"

    if requested not in {"auto", "cdi", "truth", "none"}:
        raise ValueError("plotting.comparison must be auto, cdi, truth, or none")

    resolved = "truth" if requested == "auto" and target == "alt_mc" else requested
    if requested == "auto" and target != "alt_mc":
        resolved = "cdi"

    if resolved == "truth":
        if target != "alt_mc":
            raise ValueError(
                "plotting.comparison=truth is only valid for fit.target=alt_mc. "
                "Use comparison=cdi, none, or auto for data/asimov fits."
            )
        if alt_mc_source in {"", "none"}:
            raise ValueError(
                "plotting.comparison=truth requires fit.alt_mc_source=herwig, "
                "madgraph, or auto."
            )

    return requested, resolved


def _choice(config, section, option, allowed, fallback):
    value = _config_get(config, section, option, fallback=fallback)
    value = str(value).strip().lower()
    if value not in allowed:
        raise ValueError(
            f"{section}.{option} must be one of {sorted(allowed)}; got {value!r}"
        )
    return value


def _policy(config, name, fallback="float"):
    value = config.get("parameters", name, fallback=fallback).strip().lower()
    if value.startswith("fix_to_constant:"):
        return value
    if value == "fix_to_constant":
        raise ValueError(
            f"parameters.{name}=fix_to_constant requires an explicit value, "
            "for example fix_to_constant:1.0"
        )
    if value not in PARAMETER_POLICIES:
        raise ValueError(
            f"parameters.{name} must be one of {sorted(PARAMETER_POLICIES)} "
            "or fix_to_constant:<value>"
        )
    return value


# def _override_policy(config, name, value):
#     value = value.strip().lower()
#     if value in {"float", "fix", "fix_to_truth"}:
#         return value
#     raise ValueError(
#         f"parameters.{name} must be float, fix, or fix_to_truth"
#     )
def _override_policy(config, name, value):
    value = value.strip().lower()

    if value.startswith("fix_to_constant:"):
        raw = value.split(":", 1)[1].strip()
        try:
            float(raw)
        except ValueError as exc:
            raise ValueError(
                f"parameters.{name}={value} has invalid constant value; "
                "use fix_to_constant:<number>, for example fix_to_constant:1.0"
            ) from exc
        return value

    if value == "fix_to_constant":
        raise ValueError(
            f"parameters.{name}=fix_to_constant requires an explicit value, "
            "for example fix_to_constant:1.0"
        )

    if value in {"float", "fix", "fix_to_truth"}:
        return value

    raise ValueError(
        f"parameters.{name} must be float, fix, fix_to_truth, "
        "or fix_to_constant:<number>"
    )

def _expand_parameter_override(raw_name, raw_value, config, overrides, source):
    """Add one native ttbar SL category override to overrides."""
    valid_blep = {f"Norm_bLep_{flavour}" for flavour in ("b", "c", "l")}
    valid_w = {f"Norm_W_{combo}" for combo in W_PROBE_FLAVOUR_COMBOS}
    valid_groups = set(W_PROBE_OVERRIDE_GROUPS)

    name = raw_name.strip()
    for canonical in valid_blep | valid_w | valid_groups:
        if canonical.lower() == name.lower():
            name = canonical
            break
    policy = _override_policy(config, name, raw_value)

    if name in W_PROBE_OVERRIDE_GROUPS:
        expanded_names = [f"Norm_W_{combo}" for combo in W_PROBE_OVERRIDE_GROUPS[name]]
    elif name in valid_blep or name in valid_w:
        expanded_names = [name]
    else:
        raise ValueError(
            f"Unsupported ttbar normalization parameter '{raw_name}'. Use "
            "Norm_bLep_b/c/l, Norm_W_b/c/l, or concrete Norm_W_<ij> names."
        )

    for expanded_name in expanded_names:
        previous = overrides.get(expanded_name)
        if previous is not None and previous != policy:
            raise ValueError(
                f"Conflicting parameter override for {expanded_name}: "
                f"{previous} vs {policy} from {source}."
            )
        overrides[expanded_name] = policy


def _parse_parameter_overrides(config):
    overrides = {}

    if config.has_section("parameter_overrides"):
        raise ValueError(
            "[parameter_overrides] is removed from active settings; put native "
            "ttbar controls directly in [parameters]."
        )

    if config.has_section("parameters"):
        for raw_name, raw_value in config.items("parameters"):
            if _is_native_ttbar_override_name(raw_name):
                _expand_parameter_override(raw_name, raw_value, config, overrides, "[parameters]")

    return overrides


def _is_native_ttbar_override_name(name):
    raw = name.strip().lower()
    valid_blep = {f"norm_blep_{flavour}" for flavour in ("b", "c", "l")}
    valid_w = {f"norm_w_{combo}" for combo in W_PROBE_FLAVOUR_COMBOS}
    valid_groups = {key.lower() for key in W_PROBE_OVERRIDE_GROUPS}
    return raw in valid_blep or raw in valid_w or raw in valid_groups


def _bool_from_run_period(value):
    run_period = value.strip().lower()
    if run_period == "run2":
        return True
    if run_period == "run3":
        return False
    raise ValueError("fit.run_period must be run2 or run3")


def _validate_norm_policy(name, policy):
    if policy in {"float", "off", "fix", "fix_to_truth"}:
        return
    if str(policy).startswith("fix_to_constant:"):
        return
    if name == "Norm_bLep" and policy == "constrain":
        return
    raise ValueError(
        f"parameters.{name}={policy} is not supported for NormFactor families; "
        "use float, fix, fix_to_truth, or off."
    )


def _args_from_canonical_config(args, config, settings_file):
    _require_sections(
        config,
        ["fit", "paths", "samples", "parameters", "constraints", "cdi", "working_points", "jet_pt"],
    )
    _validate_no_removed_active_options(config)

    args = argparse.Namespace(**vars(args))
    args.settings_file = settings_file

    target = config.get("fit", "target").strip().lower()
    profile = config.get("fit", "profile").strip().lower()
    alt_mc_source = config.get("fit", "alt_mc_source", fallback="none").strip().lower()
    if target not in FIT_TARGETS:
        raise ValueError(f"fit.target must be one of {sorted(FIT_TARGETS)}")
    if profile not in CALIBRATION_PROFILES:
        raise ValueError(f"fit.profile must be one of {sorted(CALIBRATION_PROFILES)}")
    if alt_mc_source not in ALT_MC_SOURCES:
        raise ValueError(f"fit.alt_mc_source must be one of {sorted(ALT_MC_SOURCES)}")
    if target == "asimov" and alt_mc_source != "none":
        raise ValueError("fit.target=asimov requires alt_mc_source=none")
    if target != "alt_mc" and alt_mc_source != "none":
        raise ValueError("fit.alt_mc_source must be none unless fit.target=alt_mc")
    if target == "alt_mc" and alt_mc_source == "none":
        raise ValueError("fit.target=alt_mc requires alt_mc_source=auto, herwig, or madgraph")

    args.fit_name = config.get("fit", "fit_name")
    args.reco_alg = config.get("fit", "reco_alg", fallback="HyPER")
    args.config_file = config.get("fit", "config_file")
    args.isRun2 = _bool_from_run_period(config.get("fit", "run_period", fallback="run2"))
    args.calibration_profile = profile
    args.fit_target = target
    args.fit_mode = "alt_mc" if target == "alt_mc" else "nominal"
    args.alt_mc_source = alt_mc_source
    args.fitasimov = target == "asimov"

    args.input_dir = config.get("paths", "input_dir")
    args.config_dir = config.get("paths", "config_dir")
    args.fit_dir = config.get("paths", "fit_dir")

    sample_groups = {
        "ttbar_sl": _csv(config.get("samples", "ttbar_sl", fallback="")),
        "zll": _csv(config.get("samples", "zll", fallback="")),
    }
    args.sample_groups = sample_groups
    if profile == "combined":
        args.samples = _csv(",".join([sample_groups["ttbar_sl"], sample_groups["zll"]]))
    else:
        args.samples = sample_groups[profile]

    args.jet_pt = _literal_section(config, "jet_pt")
    args.working_points = _literal_section(config, "working_points")

    sf_names = ("SF_b", "SF_c", "SF_l")
    family_norm_names = (
        "Norm_Zll_b",
        "Norm_Zll_c",
        "Norm_Zll_l",
        "Norm_W",
        "Norm_bLep",
    )
    ttbar_native_names = (
        "Norm_bLep_b",
        "Norm_bLep_c",
        "Norm_bLep_l",
        "Norm_W_b",
        "Norm_W_c",
        "Norm_W_l",
    )
    legacy_aliases = ("Norm_bLep_light", "Norm_W_light")
    fake_ttbar_families = ("Norm_ttbarSL_b", "Norm_ttbarSL_c", "Norm_ttbarSL_l")
    generic_norms = ("Norm", "Norm.", "Norm_l", "Norm_b", "Norm_c")
    for name in generic_norms:
        if config.has_option("parameters", name):
            raise ValueError(
                f"parameters.{name} is removed from active settings; use "
                "region-owned Norm_Zll_b/c/l and native ttbar Norm_bLep_* / "
                "Norm_W_* controls."
            )
    for name in legacy_aliases:
        if config.has_option("parameters", name):
            raise ValueError(
                f"parameters.{name} is removed; use explicit native names "
                "Norm_bLep_l or Norm_W_l."
            )
    for name in fake_ttbar_families:
        if config.has_option("parameters", name):
            raise ValueError(
                f"parameters.{name} is not supported; use native ttbar "
                "Norm_bLep_b/c/l and Norm_W_b/c/l controls."
            )
    if config.has_option("parameters", "merge_cl_norms"):
        raise ValueError(
            "parameters.merge_cl_norms is removed from active settings; use "
            "explicit region-owned Norm_Zll_b/c/l policies."
        )

    parameter_policies = {name: _policy(config, name) for name in sf_names}
    parameter_policies.update({name: _policy(config, name, fallback="off") for name in family_norm_names})
    args.parameter_policies = parameter_policies
    args.parameter_overrides = _parse_parameter_overrides(config)
    for name in family_norm_names:
        _validate_norm_policy(name, parameter_policies[name])

    # Internal compatibility attributes. They are not accepted in active
    # settings but keep the existing rendering code on the same physics path.
    args.split = True
    args.doEffPlot = False
    args.doPCBT = True
    args.float_SFlight_65WP = False
    args.noSFc = False
    args.fitLCali = profile == "zll"
    args.noGlobalNorm = True

    # PCBT-only option: merge the two loosest PCBT light-jet SF bins
    # (70-65% and 65-0%) onto a single parameter. Default is conservative:
    # emit separate bins unless the setting explicitly opts into the merge.
    merge_sfl_default = False
    args.merge_SFl_65_70_PCBT = config.getboolean(
        "constraints", "merge_sfl_tail_bins", fallback=merge_sfl_default
    )
    args.fix_SFl_65_0_to_one = config.getboolean(
        "constraints", "fix_sfl_65_0_to_one", fallback=False
    )

    sf_b = parameter_policies["SF_b"]
    sf_c = parameter_policies["SF_c"]
    sf_l = parameter_policies["SF_l"]
    for name, policy in (("SF_b", sf_b), ("SF_c", sf_c), ("SF_l", sf_l)):
        if policy == "off":
            raise ValueError(f"parameters.{name}=off is not supported for shared SFs")
        # if policy.startswith("fix_to_constant:"):
        #     raise ValueError(
        #         f"parameters.{name}={policy} is debug-only and not supported in "
        #         "active canonical workflows; use fix_to_truth or fix_to_cdi."
        #     )
    args.fix_SFbc_to_truth = sf_b == "fix_to_truth" and sf_c == "fix_to_truth"
    args.fix_SFl_to_truth = sf_l == "fix_to_truth"
    args.fix_SFbc_to_cdi = sf_b == "fix_to_cdi" and sf_c == "fix_to_cdi"
    args.fix_SFl_to_cdi = sf_l == "fix_to_cdi"
    args.fix_SFbc_to_one = False

    args.fix_global_norm_to_truth = False
    args.global_norm_zjets_source = "nominal"
    args.zll_fake_data_file = config.get("samples", "zll_pseudodata_file", fallback="").strip() or None
    args.truth_zjets_only = profile == "zll"

    # Zll sample names are always emitted in the unified namespace
    # (`Zll_b_jets*`, `Zll_c_jets*`, `Zll_light_jets*`).

    # Optional: use SFl(70-65) central values for SFl(65-0) in post-fit plotting
    args.use_sfl65_from_7065 = args.merge_SFl_65_70_PCBT

    # Optional: include the global normalization parameter in the POI list
    args.include_global_norm_poi = False

    # Optional: control whether to generate the LH scan line in the Fit block
    # If false, the generator will comment out the doLHscan line in the config.
    args.do_lhscan = config.getboolean("fit", "do_lhscan", fallback=True)

    # Optional: run/generate config for only one pT bin.
    # Supported formats:
    #   - key: "pt2"
    #   - 1-based index: "2"
    #   - explicit range: "50,100"
    # If empty or missing, all configured bins are used.
    args.only_ptbin = config.get("fit", "only_ptbin", fallback="").strip()
    if args.only_ptbin:
        args.jet_pt = _select_single_pt_bin(args.jet_pt, args.only_ptbin)
        print(
            "INFO: only_ptbin={} -> using jet_pt bins: {}".format(
                args.only_ptbin, list(args.jet_pt.keys())
            )
        )

    # Optional: merge c and light flavour normalization factors into a single norm
    # (keeps b separate). When true, generator will produce Norm_cl_* instead
    # of separate Norm_c_* and Norm_l_* entries.
    args.merge_cl_norms = False
    
    # Optional: restrict config to a single working point (e.g., "90")
    args.only_wp = config.get("fit", "only_wp", fallback=None)
    if args.only_wp:
        args.only_wp = str(args.only_wp).strip()
    
    # Per-flavor normalization factors (instead of single global norm)
    args.per_flavor_norm = False
    args.per_flavor_norm_ptbins = any(
        parameter_policies[name] != "off"
        for name in ("Norm_Zll_b", "Norm_Zll_c", "Norm_Zll_l")
    )
    args.per_flavor_norm_wp = False
    
    args.fit_model = resolve_fit_model(args)
    has_ttbar_sl_samples = args.fit_model.ttbar_sl.enabled
    has_zll_samples = args.fit_model.zll.enabled
    args.has_ttbar_sl_samples = has_ttbar_sl_samples
    args.has_zll_samples = has_zll_samples

    # Normalization factors float by default in the current calibration model.
    # Public settings should usually fix or constrain them, not enable floating.
    args.fix_light_norms = parameter_policies["Norm_Zll_l"] != "float"
    args._conflicting_light_norm_settings = False
    args.float_light_norm_factors = bool(has_zll_samples and parameter_policies["Norm_Zll_l"] == "float")
    args.float_light_norm_factors_per_wp = False
    args.float_light_norm_factors_per_pt = True
    args.apply_light_norm_factors_to_ttbar_sl = False

    # ttbar SL normalization model for simultaneous ttbar SL + Zll fits.
    # Defaults are workflow-aware: configs with ttbar SL samples get the W-probe
    # and b-lep probe NormFactors automatically; Zll-only configs do not.
    args.disable_ttbar_sl_norm_factors = False
    default_use_ttbar_sl_norms = has_ttbar_sl_samples and not args.disable_ttbar_sl_norm_factors
    w_probe_override_policies = [
        policy
        for name, policy in args.parameter_overrides.items()
        if name.startswith("Norm_W_")
    ]
    blep_override_policies = [
        policy
        for name, policy in args.parameter_overrides.items()
        if name.startswith("Norm_bLep_")
    ]
    args.use_ttbar_sl_norm_factors = default_use_ttbar_sl_norms
    args.use_w_probe_norm_factors = default_use_ttbar_sl_norms and (
        parameter_policies["Norm_W"] != "off"
        or any(policy != "off" for policy in w_probe_override_policies)
    )
    args.use_blep_norm_factors = default_use_ttbar_sl_norms and (
        parameter_policies["Norm_bLep"] != "off"
        or any(policy != "off" for policy in blep_override_policies)
    )
    args.fix_w_probe_norms = parameter_policies["Norm_W"] != "float"
    args.fix_blep_norms = parameter_policies["Norm_bLep"] != "float"
    args._conflicting_w_probe_norm_settings = False
    args._conflicting_blep_norm_settings = False
    args.float_w_probe_norm_factors = has_ttbar_sl_samples and (
        parameter_policies["Norm_W"] == "float"
        or any(policy == "float" for policy in w_probe_override_policies)
    )
    args.float_blep_norm_factors = has_ttbar_sl_samples and (
        parameter_policies["Norm_bLep"] == "float"
        or any(policy == "float" for policy in blep_override_policies)
    )
    args.constrain_benhanced_charm_norms = config.getboolean(
        "constraints", "constrain_benhanced_charm_norms", fallback=False
    )
    args.benhanced_charm_norm_tau = config.getfloat(
        "constraints", "benhanced_charm_norm_tau", fallback=0.05
    )

    # Optional: float per-flavor/merged flavor normalization factors
    # When true, generated Norm_* blocks will be produced with Nominal=1.0
    # and not fixed (fit will float them). Useful to avoid pre-setting
    # nominal values to MC-truth for closure tests.
    args.float_flavour_norms = False
    args.float_flavour_norms_list = [
        flavour
        for flavour in ("b", "c", "l")
        if parameter_policies.get(f"Norm_Zll_{flavour}") == "float"
    ]
    
    args.apply_global_flavor_norm = False
    args.use_flavfrac = False
    args.use_flavour_fraction_model = False
    args.use_unitary_norm_model = False

    # Optional safety controls for the unitary Norm_* model.
    args.unitary_min_fl = 1e-6
    args.unitary_warn_on_unphysical = True

    # Optional: generate an extra config variant where per-flavour pT-binned
    # normalization factors are used in the POI header. When true, an
    # additional config will be written to <config_dir>_perflavptbins.
    args.emit_per_flav_ptbins_variant = False

    # Legacy: precomputed global normalization factor value (use if auto-compute is disabled)
    args.global_norm_factor_value = 1.0
    args.apply_global_norm_constant = False
    
    # 5. inputs for cdi comparison plot
    args.cdi_txt = config["cdi"]["base_dir"]
    args.local_cdi_txt = False
    args.b_jets_cdi = config["cdi"]["b_jets"]
    args.c_jets_cdi = config["cdi"]["c_jets"]
    args.l_jets_cdi = config["cdi"]["l_jets"]

    # 6. Optional plot flavor filtering (for single-flavor plots)
    args.plot_flavor = _config_get(config, "plotting", "plot_flavours", fallback="all").strip()
    args.plot_comparison, args.plot_comparison_resolved = _plot_comparison_from_config(
        config,
        target,
        alt_mc_source,
    )
    args.compare_cdi = args.plot_comparison_resolved == "cdi"
    args.compare_truth = args.plot_comparison_resolved == "truth"
    args.show_cdi_uncertainty = _config_getboolean(config, "plotting", "show_cdi_uncertainty", fallback=True)
    args.output_format = _config_get(config, "plotting", "output_format", fallback="pdf").strip()
    args.use_manifest_for_plotting = _config_getboolean(config, "plotting", "use_manifest", fallback=False)

    args.enable_electron_mlb_splits = _config_getboolean(
        config, "region_splits", "enable_electron_mlb_splits", fallback=False
    )
    args.electron_mlb_split_mode = _choice(
        config,
        "region_splits",
        "electron_mlb_split_mode",
        ELECTRON_SPLIT_MODES,
        "none",
    )
    args.enable_electron_mult3_splits = _config_getboolean(
        config, "region_splits", "enable_electron_mult3_splits", fallback=False
    )
    args.electron_mult3_split_mode = _choice(
        config,
        "region_splits",
        "electron_mult3_split_mode",
        ELECTRON_SPLIT_MODES,
        "none",
    )
    args.enable_muon_gn2_splits = _config_getboolean(
        config, "region_splits", "enable_muon_gn2_splits", fallback=False
    )
    args.muon_gn2_split_basis = _choice(
        config,
        "region_splits",
        "muon_gn2_split_basis",
        MUON_GN2_SPLIT_BASES,
        "none",
    )
    args.muon_gn2_split_mode = _choice(
        config,
        "region_splits",
        "muon_gn2_split_mode",
        MUON_GN2_SPLIT_MODES,
        "low_high",
    )
    args.enable_muon_65wp_gn2_splits = _config_getboolean(
        config, "region_splits", "enable_muon_65wp_gn2_splits", fallback=False
    )
    muon_65wp_split_wps_raw = _config_get(
        config, "region_splits", "muon_65wp_split_wps", fallback="all"
    )
    args.muon_65wp_split_wps = (
        normalize_muon_65wp_split_wps(muon_65wp_split_wps_raw)
        if args.enable_muon_65wp_gn2_splits
        else []
    )
    args.region_splits = {
        "enable_electron_mlb_splits": args.enable_electron_mlb_splits,
        "electron_mlb_split_mode": args.electron_mlb_split_mode,
        "enable_electron_mult3_splits": args.enable_electron_mult3_splits,
        "electron_mult3_split_mode": args.electron_mult3_split_mode,
        "enable_muon_gn2_splits": args.enable_muon_gn2_splits,
        "muon_gn2_split_basis": args.muon_gn2_split_basis,
        "muon_gn2_split_mode": args.muon_gn2_split_mode,
        "enable_muon_65wp_gn2_splits": args.enable_muon_65wp_gn2_splits,
        "muon_65wp_split_wps": list(args.muon_65wp_split_wps),
    }

    # Optional: compare fitted SFs to an external reference CDI/text file
    args.compare_external_sf = False
    args.external_sf_file = ""
    args.external_sf_label = "External reference"

    _validate_mode_combinations(args)
    return args


def _validate_removed_options(config):
    """Reject removed generator modes instead of silently ignoring them."""
    if not config.has_section("special"):
        return

    for option in sorted(UNSUPPORTED_TRUE_SPECIAL_OPTIONS):
        if not config.has_option("special", option):
            continue
        try:
            enabled = config["special"].getboolean(option, fallback=False)
        except ValueError:
            enabled = bool(config.get("special", option, fallback="").strip())
        if enabled:
            raise ValueError(
                f"special.{option}=true is no longer supported by genconfig. "
                "Use prebuilt input templates for that workflow or remove the setting."
            )


def _validate_deprecated_aliases(config):
    """Reject migrated legacy aliases even when they are set false."""
    if not config.has_section("special"):
        return

    for option, message in DEPRECATED_SPECIAL_OPTIONS.items():
        if config.has_option("special", option):
            raise ValueError(f"special.{message}; remove special.{option}.")


def _validate_mode_combinations(args):
    if not hasattr(args, "fit_model"):
        args.fit_model = resolve_fit_model(args)
    if getattr(args, "disable_ttbar_sl_norm_factors", False) and getattr(
        args, "use_ttbar_sl_norm_factors", False
    ):
        raise ValueError(
            "Use either disable_ttbar_sl_norm_factors=true or "
            "use_ttbar_sl_norm_factors=true, not both."
        )
    if getattr(args, "_conflicting_light_norm_settings", False):
        raise ValueError(
            "Cannot fix and float Norm_l: use either fix_light_norms=true or "
            "float_light_norm_factors=true, not both."
        )
    if getattr(args, "_conflicting_w_probe_norm_settings", False):
        raise ValueError(
            "Cannot fix and float Norm_W: use either fix_w_probe_norms=true or "
            "float_w_probe_norm_factors=true, not both."
        )
    if getattr(args, "_conflicting_blep_norm_settings", False):
        raise ValueError(
            "Cannot fix and float Norm_bLep: use either fix_blep_norms=true or "
            "float_blep_norm_factors=true, not both."
        )

    if getattr(args, "benhanced_charm_norm_tau", 0.05) <= 0:
        raise ValueError("constraints.benhanced_charm_norm_tau must be > 0")

    if getattr(args, "per_flavor_norm_wp", False):
        raise ValueError(
            "special.per_flavor_norm_wp=true is no longer supported; use "
            "per_flavor_norm_ptbins=true or an explicit Norm_l/Norm_b/Norm_c policy."
        )

    if getattr(args, "per_flavor_norm", False) and getattr(
        args, "per_flavor_norm_ptbins", False
    ):
        raise ValueError(
            "Choose one normalization mode: per_flavor_norm or "
            "per_flavor_norm_ptbins, not both."
        )


def parser_arguments():
    parser = argparse.ArgumentParser(
        description="Input arguments defined in settings.ini file"
    )
    parser.add_argument(
        "--settings_file",
        "--settings",
        type=str,
        required=True,
        dest="settings_file",
        help="Configuration files with script settings in ini standard",
    )

    return parser
