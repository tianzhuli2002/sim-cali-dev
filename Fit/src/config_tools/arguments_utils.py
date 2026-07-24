import argparse
import ast
import configparser
import re

from .fit_model import has_ttbar_sl_samples, has_zll_samples, resolve_fit_model
from .parameter_policy import (
    W_PROBE_FLAVOUR_COMBOS,
    W_PROBE_OVERRIDE_GROUPS,
    parse_parameter_policy,
)
from .histonames import CANONICAL_FLAVOURS
from . import region_splits
from .fit_paths import resolve_fit_paths
from .region_splits import normalize_muon_65wp_split_wps


CANONICAL_SECTIONS = {
    "fit",
    "paths",
    "samples",
    "parameters",
    "constraints",
    "norm_factors",
    "cdi",
    "working_points",
    "jet_pt",
    "plotting",
    "region_splits",
}
ALLOWED_KEYS = {
    "fit": {"fit_name", "target", "profile", "alt_mc_source", "reco_alg", "run_period", "config_file", "do_lhscan", "zll_tagger", "zll_flav_frac", "only_ptbin", "only_wp"},
    "paths": {"input_dir", "split_dir", "config_dir", "fit_dir"},
    "samples": {"ttbar_sl", "zll", "zll_pseudodata_file"},
    "constraints": {"exclude_wprobe_norm_combos", "exclude_wprobe_norm_bins", "merge_sfl_tail_bins", "fix_sfl_65_0_to_one", "merge_wprobe_light_charm_norms"},
    "norm_factors": {"blep_mlb_flavours"},
    "cdi": {"base_dir", "b_jets", "c_jets", "l_jets", "cdi_fixing_strategy", "compare_external_sf"},
    "working_points": {"wp"},
    "plotting": {"comparison", "output_format", "plot_flavours", "show_cdi_uncertainty"},
    "region_splits": {"electron_mlb", "electron_mult3", "electron_100wp_gn2", "muon_65wp_gn2", "zll_65wp_gn2", "zll_100_mzj", "zll_100_gn2"},
}

CANONICAL_ONLY_ERROR = "Only canonical settings are supported."
FIT_TARGETS = {"data", "alt_mc", "asimov"}
CALIBRATION_PROFILES = {"combined", "ttbar_sl", "zll"}
ALT_MC_SOURCES = {"none", "auto", "herwig", "madgraph"}
ELECTRON_SPLIT_MODES = {"none", "two_bin", "four_bin"}
CDI_FIXING_STRATEGIES = {"ordered", "explicit_range", "max_overlap", "first_overlap", "mc_weighted_overlap"}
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

    raise ValueError(
        "fit.only_ptbin={!r} did not match configured jet_pt bins: {}".format(
            raw, list(jet_pt_dict)
        )
    )


def args_from_config(args, parser):
    """Read settings from args.settings_file without reparsing process argv."""

    config = configparser.ConfigParser()
    settings_file = getattr(args, "settings_file", None)
    if not settings_file:
        raise ValueError("A settings file path is required")
    if not config.read(settings_file):
        raise FileNotFoundError(f"Could not read settings file: {settings_file}")

    if not _looks_canonical(config):
        raise ValueError(CANONICAL_ONLY_ERROR)
    return _args_from_canonical_config(args, config, settings_file)


def _looks_canonical(config):
    if any(section not in CANONICAL_SECTIONS for section in config.sections()):
        return False
    return config.has_section("fit") and config.has_section("paths")


def _validate_settings_keys(config):
    for section in config.sections():
        if section in {"jet_pt", "parameters"}:
            continue
        allowed = ALLOWED_KEYS.get(section, set())
        for key in config[section]:
            if key not in allowed:
                raise ValueError(f"Unknown settings key {section}.{key}")


def _require_sections(config, sections):
    missing = [section for section in sections if not config.has_section(section)]
    if missing:
        raise ValueError(
            "Canonical settings are missing required sections: "
            + ", ".join(f"[{section}]" for section in missing)
        )


def _literal_section(config, section):
    values = {}
    for key, value in config.items(section):
        values[key] = ast.literal_eval(value)
    return values


def _csv(value):
    return ",".join(_csv_tokens(value))


def _parse_excluded_w_probe_norms(config):
    if config.has_section("wprobe"):
        raise ValueError(
            "Only canonical settings are supported. Use "
            "[constraints] exclude_wprobe_norm_combos instead of [wprobe]."
        )
    raw = _config_get(config, "constraints", "exclude_wprobe_norm_combos", fallback="")
    combos = []
    seen = set()
    valid = set(W_PROBE_FLAVOUR_COMBOS)
    for combo in _csv_tokens(raw):
        combo = combo.lower()
        if combo not in valid:
            raise ValueError(
                "constraints.exclude_wprobe_norm_combos must contain only "
                f"{list(W_PROBE_FLAVOUR_COMBOS)}; got {combo!r}"
            )
        if combo in seen:
            continue
        seen.add(combo)
        combos.append(combo)
    if len(combos) == len(W_PROBE_FLAVOUR_COMBOS):
        raise ValueError("Cannot exclude all W-probe NormFactor combinations")
    return combos


def _pt_labels_from_config(config):
    labels = set()
    if not config.has_section("jet_pt"):
        return labels
    for _key, value in config.items("jet_pt"):
        parsed = ast.literal_eval(value)
        if parsed and isinstance(parsed[0], list):
            pairs = parsed
        else:
            pairs = [parsed]
        for pair in pairs:
            if len(pair) >= 2:
                labels.add(f"{int(pair[0])}_{int(pair[1])}")
    return labels


def _parse_excluded_w_probe_norm_bins(config):
    raw = _config_get(config, "constraints", "exclude_wprobe_norm_bins", fallback="")
    excluded = []
    seen = set()
    valid_combos = set(W_PROBE_FLAVOUR_COMBOS)
    valid_pt = _pt_labels_from_config(config)
    for token in _csv_tokens(raw):
        parts = [part.strip().lower() for part in token.split(":")]
        if len(parts) != 3:
            raise ValueError(
                "constraints.exclude_wprobe_norm_bins entries must use "
                "combo:ptW1:ptW2, for example ll:140_400:140_400"
            )
        combo, pt1, pt2 = parts
        if combo not in valid_combos:
            raise ValueError(
                "constraints.exclude_wprobe_norm_bins has invalid combo "
                f"{combo!r}; expected one of {list(W_PROBE_FLAVOUR_COMBOS)}"
            )
        if pt1 not in valid_pt or pt2 not in valid_pt:
            raise ValueError(
                "constraints.exclude_wprobe_norm_bins has invalid pT label "
                f"{pt1!r}:{pt2!r}; expected labels from [jet_pt]: {sorted(valid_pt)}"
            )
        item = (combo, pt1, pt2)
        if item in seen:
            continue
        seen.add(item)
        excluded.append(item)
    return tuple(excluded)


def _parse_electron_split_mode(config, option):
    old_enable = f"enable_{option}_splits"
    old_mode = f"{option}_split_mode"
    if config.has_option("region_splits", old_enable) or config.has_option("region_splits", old_mode):
        raise ValueError(
            "Old electron split settings are removed. Use "
            f"region_splits.{option} = off|two_bin|four_bin|true."
        )

    raw = _config_get(config, "region_splits", option, fallback="off")
    value = str(raw).strip().lower()

    if value == "true":
        value = "four_bin"
    if value == "false":
        value = "off"

    if value == "off":
        return False, "none"

    if value not in {"two_bin", "four_bin"}:
        raise ValueError(
            f"Unsupported region_splits.{option}: {raw!r}. "
            "Use off, two_bin, four_bin, or true."
        )

    return True, value


def _parse_muon_65wp_gn2_split(config):
    old_options = ("enable_muon_65wp_gn2_splits", "muon_65wp_split_wps")
    if any(config.has_option("region_splits", option) for option in old_options):
        raise ValueError(
            "Only canonical region_splits syntax is supported. Use "
            "region_splits.muon_65wp_gn2 = off|all|PCBT65_PCBT100[,PCBT65_PCBT85]."
        )
    raw = _config_get(config, "region_splits", "muon_65wp_gn2", fallback="off")
    value = str(raw).strip().lower()
    if value in {"off", "false", "none", ""}:
        return False, []
    if value == "true":
        value = "all"
    return True, normalize_muon_65wp_split_wps(value)


def _parse_zll_65wp_gn2_split(config):
    raw = _config_get(config, "region_splits", "zll_65wp_gn2", fallback="off")
    value = str(raw).strip().lower()

    if value in {"off", "false", "none", ""}:
        return False, "none"

    if value == "true":
        value = "two_bin"

    if value != "two_bin":
        raise ValueError(
            f"Unsupported region_splits.zll_65wp_gn2: {raw!r}. "
            "Use off, two_bin, or true."
        )

    return True, value


def _parse_zll_100_mzj_split(config):
    raw = _config_get(config, "region_splits", "zll_100_mzj", fallback="off")
    value = str(raw).strip().lower()
    if value in {"off", "false", "none", ""}:
        return False, "none"
    if value == "true":
        value = "four_bin"
    if value != "four_bin":
        raise ValueError(
            f"Unsupported region_splits.zll_100_mzj: {raw!r}. "
            "Use off or four_bin."
        )
    return True, value


def _normalise_zll_tagger(raw):
    value = str(raw or "GN2v01").strip()
    if value not in {"GN2v01", "GN2Flip"}:
        raise ValueError(
            f"Unsupported fit.zll_tagger: {raw!r}. Use GN2v01 or GN2Flip."
        )
    return value


def _parse_zll_tagger(config):
    """Parse the one supported Zll tagger setting."""
    return _normalise_zll_tagger(
        _config_get(config, "fit", "zll_tagger", fallback="GN2v01")
    )


def _parse_two_bin_split(config, option):
    raw = _config_get(config, "region_splits", option, fallback="off")
    value = str(raw).strip().lower()
    if value in {"off", "false", "none", ""}:
        return False, "none"
    if value == "true":
        value = "two_bin"
    if value != "two_bin":
        raise ValueError(
            f"Unsupported region_splits.{option}: {raw!r}. "
            "Use off or two_bin."
        )
    return True, value


def _parse_blep_mlb_flavours(config):
    if config.has_option("constraints", "blep_norm_mlb_splits"):
        raise ValueError(
            "constraints.blep_norm_mlb_splits is removed; use "
            "[norm_factors] blep_mlb_flavours = l"
        )
    raw = _config_get(config, "norm_factors", "blep_mlb_flavours", fallback="").strip()
    if not raw or raw.lower() in {"off", "false", "none"}:
        return []
    flavours = []
    seen = set()
    for token in _csv_tokens(raw):
        flavour = token.lower()
        if flavour not in CANONICAL_FLAVOURS:
            raise ValueError(
                "norm_factors.blep_mlb_flavours must contain only b,c,l; "
                f"got {token!r}"
            )
        if flavour in seen:
            continue
        seen.add(flavour)
        flavours.append(flavour)
    return flavours


def _config_get(config, section, option, fallback=None):
    if not config.has_section(section):
        return fallback
    return config.get(section, option, fallback=fallback)


def _config_getboolean(config, section, option, fallback=False):
    if not config.has_section(section):
        return fallback
    return config.getboolean(section, option, fallback=fallback)


def _plot_comparison_from_config(config, target, alt_mc_source):
    if config.has_option("cdi", "compare"):
        raise ValueError("Only canonical settings are supported. Use [plotting] comparison.")
    if config.has_option("cdi", "local"):
        raise ValueError("Only canonical settings are supported. Use explicit [cdi] file paths.")

    if config.has_option("plotting", "comparison"):
        requested = config.get("plotting", "comparison").strip().lower()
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
    value = config.get("parameters", name, fallback=fallback)
    return parse_parameter_policy(
        name,
        value,
        allow_off=name.startswith("Norm_"),
    )


def _override_policy(config, name, value):
    return parse_parameter_policy(
        name,
        value,
        allow_off=True,
    )

def _canonical_norm_override_name(raw_name):
    name = raw_name.strip()
    valid_blep = {f"Norm_bLep_{flavour}" for flavour in ("b", "c", "l")}
    valid_w = {f"Norm_W_{combo}" for combo in W_PROBE_FLAVOUR_COMBOS}
    valid_groups = set(W_PROBE_OVERRIDE_GROUPS)

    for canonical in valid_blep | valid_w | valid_groups:
        if canonical.lower() == name.lower():
            return canonical, "group"

    for pattern, prefix in (
        (r"norm_blep_([bcl])_(\d+)_(\d+)$", "Norm_bLep"),
        (r"norm_zll_([bcl])_(\d+)_(\d+)$", "Norm_Zll"),
        (r"norm_w_([bcl]{2})_(\d+)_(\d+)_(\d+)_(\d+)$", "Norm_W"),
    ):
        match = re.fullmatch(pattern, name.lower())
        if not match:
            continue
        if prefix == "Norm_W":
            combo = match.group(1)
            if combo not in W_PROBE_FLAVOUR_COMBOS:
                break
            return (
                f"{prefix}_{combo}_{int(match.group(2))}_{int(match.group(3))}_"
                f"{int(match.group(4))}_{int(match.group(5))}",
                "exact",
            )
        return (
            f"{prefix}_{match.group(1)}_{int(match.group(2))}_{int(match.group(3))}",
            "exact",
        )
    return name, None


def _canonical_sf_override_name(raw_name):
    name = raw_name.strip()
    lowered = name.lower()
    for pattern in (
        r"sf_([bcl])_pcbt(\d+)(?:_(\d+)_(\d+))?$",
        r"sf([bcl])_pcbt(\d+)(?:_(\d+)_(\d+))?$",
    ):
        match = re.fullmatch(pattern, lowered)
        if not match:
            continue
        flavour, wp = match.group(1), int(match.group(2))
        if match.group(3) is None:
            return f"SF{flavour}_pcbt{wp}", "wp"
        return (
            f"SF{flavour}_pcbt{wp}_{int(match.group(3))}_{int(match.group(4))}",
            "exact",
        )
    return name, None


def _expand_parameter_override(raw_name, raw_value, config, overrides, source):
    """Add one native ttbar SL category override to overrides."""
    name, override_kind = _canonical_norm_override_name(raw_name)
    policy = _override_policy(config, name, raw_value)

    if name in W_PROBE_OVERRIDE_GROUPS:
        expanded_names = [f"Norm_W_{combo}" for combo in W_PROBE_OVERRIDE_GROUPS[name]]
    elif override_kind in {"group", "exact"}:
        expanded_names = [name]
    else:
        raise ValueError(
            f"Unsupported normalization parameter '{raw_name}'. Use "
            "Norm_bLep_b/c/l, Norm_bLep_<flavour>_<pt>, "
            "Norm_Zll_<flavour>_<pt>, Norm_W_b/c/l, concrete Norm_W_<ij>, "
            "or exact Norm_W_<ij>_<ptW1>_<ptW2> names."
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


def _parse_sf_parameter_overrides(config, *, merge_sfl_tail_bins):
    overrides = {}
    if not config.has_section("parameters"):
        return overrides

    for raw_name, raw_value in config.items("parameters"):
        if raw_name.upper() in {"SF_B", "SF_C", "SF_L"}:
            continue
        name, override_kind = _canonical_sf_override_name(raw_name)
        if override_kind is None:
            if str(raw_name).lower().startswith("sf"):
                raise ValueError(
                    f"Invalid SF override name '{raw_name}'. Use SF_b/c/l, "
                    "SF_<flavour>_pcbt<wp>, or "
                    "SF_<flavour>_pcbt<wp>_<pt_low>_<pt_high>."
                )
            continue
        if merge_sfl_tail_bins and re.fullmatch(r"SFl_pcbt65(?:_\d+_\d+)?", name):
            raise ValueError(
                f"Invalid SF override '{raw_name}' with "
                "constraints.merge_sfl_tail_bins=true: the emitted SFl tail "
                "parameter is merged onto SFl_pcbt70, so a per-65 override is ambiguous."
            )
        policy = parse_parameter_policy(name, raw_value, allow_off=False)
        previous = overrides.get(name)
        if previous is not None and previous != policy:
            raise ValueError(
                f"Conflicting SF parameter override for {name}: "
                f"{previous} vs {policy} from [parameters]."
            )
        overrides[name] = policy
    return overrides


def _is_native_ttbar_override_name(name):
    _canonical, override_kind = _canonical_norm_override_name(name)
    return override_kind is not None


def _bool_from_run_period(value):
    run_period = value.strip().lower()
    if run_period == "run2":
        return True
    if run_period == "run3":
        return False
    raise ValueError("fit.run_period must be run2 or run3")


def _validate_norm_policy(name, policy):
    parse_parameter_policy(name, policy, allow_off=True)


def _policy_kind(policy):
    """Return the policy keyword without any value suffix."""
    return str(policy).strip().split(":", 1)[0].lower()


def _validate_reference_policy_compatibility(args):
    """Reject settings that fix SFs to the wrong reference for the fit target.

    Alt-MC closure should use generator truth/reference SFs, not CDI.
    Data/asimov fits should not use generator-truth fixed SFs.
    """

    target = getattr(args, "fit_target", "")
    policies = dict(getattr(args, "parameter_policies", {}) or {})
    policies.update(getattr(args, "sf_parameter_overrides", {}) or {})

    for name, policy in policies.items():
        if not str(name).startswith("SF"):
            continue

        kind = _policy_kind(policy)

        if target == "alt_mc" and kind in {"fix_to_cdi", "fix_to_reference"}:
            raise ValueError(
                f"{name}={policy} is incompatible with fit.target=alt_mc. "
                "Alt-MC closure should use fix_to_truth for fixed SF references, "
                "or float/constrain for fitted SFs."
            )

        if target in {"data", "asimov"} and kind == "fix_to_truth":
            raise ValueError(
                f"{name}=fix_to_truth is incompatible with fit.target={target}. "
                "Generator-truth SF references are only meaningful for alt-MC closure. "
                "Use fix/fix_to_cdi/fix_to_reference, float, or constrain instead."
            )


def _args_from_canonical_config(args, config, settings_file):
    _validate_settings_keys(config)
    _require_sections(
        config,
        ["fit", "paths", "samples", "parameters","working_points", "jet_pt"], # "constraints", "cdi", 
    )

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
    args.alt_mc_source = alt_mc_source

    args.input_dir = config.get("paths", "input_dir")
    args.split_dir = config.get("paths", "split_dir", fallback="").strip()
    args.config_dir = config.get("paths", "config_dir")
    args.fit_dir = config.get("paths", "fit_dir")
    args.fit_paths = resolve_fit_paths(args)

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
    parameter_policies = {name: _policy(config, name) for name in sf_names}
    parameter_policies.update({name: _policy(config, name, fallback="off") for name in family_norm_names})
    args.zll_flav_frac = _config_getboolean(config, "fit", "zll_flav_frac", fallback=False)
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
    args.parameter_policies = parameter_policies
    args.parameter_overrides = _parse_parameter_overrides(config)
    args.sf_parameter_overrides = _parse_sf_parameter_overrides(
        config,
        merge_sfl_tail_bins=args.merge_SFl_65_70_PCBT,
    )
    for name in family_norm_names:
        _validate_norm_policy(name, parameter_policies[name])

    sf_b = parameter_policies["SF_b"]
    sf_c = parameter_policies["SF_c"]
    sf_l = parameter_policies["SF_l"]
    for name, policy in (("SF_b", sf_b), ("SF_c", sf_c), ("SF_l", sf_l)):
        if policy == "off":
            raise ValueError(f"parameters.{name}=off is not supported for shared SFs")

    _validate_reference_policy_compatibility(args)

    args.zll_fake_data_file = config.get("samples", "zll_pseudodata_file", fallback="").strip() or None

    # Zll sample names are always emitted in the unified namespace
    # (`Zll_b_jets*`, `Zll_c_jets*`, `Zll_light_jets*`).

    # Optional: use SFl(70-65) central values for SFl(65-0) in post-fit plotting
    args.use_sfl65_from_7065 = args.merge_SFl_65_70_PCBT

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

    # Optional: restrict config to a single working point (e.g., "90")
    args.only_wp = config.get("fit", "only_wp", fallback=None)
    if args.only_wp:
        args.only_wp = str(args.only_wp).strip()
    
    args.fit_model = resolve_fit_model(args)
    has_ttbar_sl_samples = args.fit_model.ttbar_sl.enabled
    has_zll_samples = args.fit_model.zll.enabled
    if args.zll_flav_frac and not has_zll_samples:
        raise ValueError("fit.zll_flav_frac=true requires active Zll samples.")
    args.has_ttbar_sl_samples = has_ttbar_sl_samples
    args.has_zll_samples = has_zll_samples
    args.exclude_w_probe_norms = _parse_excluded_w_probe_norms(config)
    args.exclude_w_probe_norm_bins = set(_parse_excluded_w_probe_norm_bins(config))
    args.merge_wprobe_light_charm_norms = _config_getboolean(
        config, "constraints", "merge_wprobe_light_charm_norms", fallback=False
    )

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
    if config.has_option("constraints", "constrain_benhanced_charm_norms") or config.has_option(
        "constraints", "benhanced_charm_norm_tau"
    ):
        raise ValueError(
            "Only canonical settings are supported. Use "
            "[parameters] Norm_bLep_c = constrain:<tau>."
        )

    args.use_flavfrac = False
    args.use_flavour_fraction_model = False
    
    # 5. inputs for cdi comparison plot
    args.cdi_txt = config["cdi"]["base_dir"]
    args.b_jets_cdi = config["cdi"]["b_jets"]
    args.c_jets_cdi = config["cdi"]["c_jets"]
    args.l_jets_cdi = config["cdi"]["l_jets"]
    args.cdi_fixing_strategy = _choice(
        config,
        "cdi",
        "cdi_fixing_strategy",
        CDI_FIXING_STRATEGIES,
        fallback="ordered",
    )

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
    args.enable_electron_mlb_splits, args.electron_mlb_split_mode = _parse_electron_split_mode(
        config, "electron_mlb"
    )
    args.blep_mlb_flavours = _parse_blep_mlb_flavours(config)
    if args.blep_mlb_flavours and (
        not args.enable_electron_mlb_splits
        or args.electron_mlb_split_mode != "four_bin"
    ):
        raise ValueError(
            "norm_factors.blep_mlb_flavours requires "
            "region_splits.electron_mlb = four_bin"
        )
    args.enable_electron_mult3_splits, args.electron_mult3_split_mode = _parse_electron_split_mode(
        config, "electron_mult3"
    )
    if any(
        config.has_option("region_splits", option)
        for option in ("enable_muon_gn2_splits", "muon_gn2_split_basis", "muon_gn2_split_mode")
    ):
        raise ValueError(
            "Generic diagnostic muon_gn2 split settings are not supported in the "
            "canonical workflow. Use region_splits.muon_65wp_gn2 = "
            "off|all|PCBT65_PCBT100[,PCBT65_PCBT90] instead."
        )

    args.enable_muon_gn2_splits = False
    args.muon_gn2_split_basis = "none"
    args.muon_gn2_split_mode = "none"
    args.enable_muon_65wp_gn2_splits, args.muon_65wp_split_wps = _parse_muon_65wp_gn2_split(config)
    args.zll_tagger = _parse_zll_tagger(config)
    args.enable_zll_65wp_gn2_splits, args.zll_65wp_gn2_split_mode = _parse_zll_65wp_gn2_split(config)
    args.enable_zll_100_mzj_splits, args.zll_100_mzj_split_mode = _parse_zll_100_mzj_split(config)
    args.enable_electron_100_gn2_splits, args.electron_100_gn2_split_mode = _parse_two_bin_split(
        config, "electron_100wp_gn2"
    )
    args.enable_zll_100_gn2_splits, args.zll_100_gn2_split_mode = _parse_two_bin_split(
        config, "zll_100_gn2"
    )
    args.region_splits = {
        "electron_mlb": args.electron_mlb_split_mode if args.enable_electron_mlb_splits else "off",
        "electron_100wp_gn2": args.electron_100_gn2_split_mode if args.enable_electron_100_gn2_splits else "off",
        "electron_mult3": args.electron_mult3_split_mode if args.enable_electron_mult3_splits else "off",
        "muon_65wp_gn2": list(args.muon_65wp_split_wps) if args.enable_muon_65wp_gn2_splits else "off",
        "zll_65wp_gn2": args.zll_65wp_gn2_split_mode if args.enable_zll_65wp_gn2_splits else "off",
        "zll_100_mzj": args.zll_100_mzj_split_mode if args.enable_zll_100_mzj_splits else "off",
        "zll_100_gn2": args.zll_100_gn2_split_mode if args.enable_zll_100_gn2_splits else "off",
    }

    # Optional: compare fitted SFs to an external reference CDI/text file
    args.compare_external_sf = False
    args.external_sf_file = ""
    args.external_sf_label = "External reference"

    region_splits.validate_region_split_settings(args)
    _validate_mode_combinations(args)
    return args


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
    parser.add_argument("--mode", choices=("production", "development"), default="production")
    parser.add_argument("--dry-run", action="store_true")

    return parser
