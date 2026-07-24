from dataclasses import dataclass
import os


TTBAR_SL_NOMINAL = "ttbar_nonallhad"
TTBAR_SL_HERWIG = "ttbar_nonallhad_herwig"
ZLL_ZJETS_NOMINAL = "Zll_Z_jets"
ZLL_ZJETS_MADGRAPH = "Zll_Z_jets_MadGraph"
TTBAR_SL_BACKGROUNDS = ("W_jets", "Z_jets", "single_top")


@dataclass(frozen=True)
class RegimeSamples:
    enabled: bool
    observed_samples: tuple[str, ...]
    nominal_samples: tuple[str, ...]
    custom_observed: bool = False


@dataclass(frozen=True)
class FitModel:
    fit_target: str
    alt_mc_source: str
    calibration_profile: str
    ttbar_sl: RegimeSamples
    zll: RegimeSamples


@dataclass(frozen=True)
class SampleInfo:
    raw: str
    base: str
    role: str
    generator: str


def sample_tokens(samples):
    return tuple(sample.strip() for sample in str(samples).split(",") if sample.strip())


def strip_run_tag(sample):
    sample = str(sample).strip()
    for suffix in ("_run2", "_run3"):
        if sample.endswith(suffix):
            return sample[: -len(suffix)]
    return sample


def classify_sample(sample):
    """Classify a configured sample once, before fit-model routing."""
    raw = str(sample).strip()
    base = strip_run_tag(raw)
    generator = "madgraph" if "_MadGraph" in base else "nominal"

    if base == "Zll_data" or base.startswith("Zll_data_"):
        role = "zll_data"
    elif base == "data" or base.startswith("data_"):
        role = "ttbar_data"
    elif base == TTBAR_SL_NOMINAL:
        role = "ttbar_signal"
    elif base == TTBAR_SL_HERWIG:
        role = "ttbar_signal_alt"
        generator = "herwig"
    elif base in TTBAR_SL_BACKGROUNDS:
        role = "ttbar_background"
    elif base == ZLL_ZJETS_NOMINAL:
        role = "zll_zjets"
    elif base == ZLL_ZJETS_MADGRAPH:
        role = "zll_zjets_alt"
    elif base.startswith("Zll_"):
        role = "zll_background"
    else:
        role = "other"

    return SampleInfo(raw=raw, base=base, role=role, generator=generator)


def sample_infos(samples):
    return tuple(classify_sample(sample) for sample in sample_tokens(samples))


def run_tag(is_run2):
    return "run2" if is_run2 else "run3"


def with_run_tag(sample, is_run2):
    if not sample:
        return ""
    if sample.endswith("_run2") or sample.endswith("_run3"):
        return sample
    return f"{sample}_{run_tag(is_run2)}"


def join_with_run_tag(samples, is_run2):
    return ",".join(with_run_tag(sample, is_run2) for sample in samples if sample)


def run_tagged_list(samples, is_run2):
    return [with_run_tag(sample, is_run2) for sample in samples if sample]


def as_trex_histofile_stem(file_value):
    file_value = (file_value or "").strip()
    if not file_value:
        return ""
    if file_value.startswith("root://"):
        file_value = file_value.rsplit("/", 1)[-1]
    elif "/" in file_value:
        file_value = os.path.basename(file_value)
    if file_value.endswith(".root"):
        file_value = file_value[: -len(".root")]
    return file_value


def has_ttbar_sl_samples(samples):
    infos = sample_infos(samples)
    return any(
        info.role in {"ttbar_signal", "ttbar_signal_alt", "ttbar_background", "ttbar_data"}
        for info in infos
    )


def has_zll_samples(samples):
    return any(info.role.startswith("zll_") for info in sample_infos(samples))


def _infer_or_keep(tokens, nominal, alternative):
    bases = tuple(strip_run_tag(token) for token in tokens)
    if alternative in bases:
        return alternative
    if nominal in bases:
        return alternative
    return ""


def _ttbar_nominal_samples(tokens):
    return tuple(
        info.base
        for info in sample_infos(",".join(tokens))
        if info.role in {"ttbar_signal", "ttbar_background"}
    )


def _ttbar_observed_samples(tokens, fit_target, alt_mc_source):
    if fit_target == "alt_mc" and alt_mc_source in {"auto", "herwig"}:
        selected = []
        alt_ttbar = _infer_or_keep(tokens, TTBAR_SL_NOMINAL, TTBAR_SL_HERWIG)
        if alt_ttbar:
            selected.append(alt_ttbar)
        selected.extend(
            info.base
            for info in sample_infos(",".join(tokens))
            if info.role == "ttbar_background"
        )
        return tuple(selected)
    return tuple(
        info.base for info in sample_infos(",".join(tokens)) if info.role == "ttbar_data"
    )


def _zll_nominal_samples(tokens):
    return tuple(
        info.base
        for info in sample_infos(",".join(tokens))
        if info.role in {"zll_zjets", "zll_background"} and info.generator == "nominal"
    )


def _zll_observed_samples(tokens, fit_target, alt_mc_source, explicit_file):
    explicit = as_trex_histofile_stem(explicit_file)
    if explicit:
        return (explicit,), True
    if fit_target == "alt_mc" and alt_mc_source in {"auto", "madgraph"}:
        selected = []
        alt_zjets = _infer_or_keep(tokens, ZLL_ZJETS_NOMINAL, ZLL_ZJETS_MADGRAPH)
        if alt_zjets:
            selected.append(alt_zjets)
        selected.extend(
            info.base
            for info in sample_infos(",".join(tokens))
            if info.role == "zll_background" and info.generator == "nominal"
        )
        return tuple(selected), False
    return tuple(
        info.base for info in sample_infos(",".join(tokens)) if info.role == "zll_data"
    ), False


def resolve_fit_model(args):
    fit_target = getattr(args, "fit_target", "data")
    raw_alt_source = getattr(args, "alt_mc_source", "none")

    valid_targets = {"data", "alt_mc", "asimov"}
    valid_alt_sources = {"none", "auto", "herwig", "madgraph"}
    if fit_target not in valid_targets:
        raise ValueError(f"fit.target must be one of {sorted(valid_targets)}")
    if raw_alt_source not in valid_alt_sources:
        raise ValueError(
            f"fit.alt_mc_source must be one of {sorted(valid_alt_sources)}"
        )
    if fit_target != "alt_mc" and raw_alt_source != "none":
        raise ValueError("fit.alt_mc_source must be none unless fit.target=alt_mc")
    if fit_target == "alt_mc" and raw_alt_source == "none":
        raise ValueError("fit.target=alt_mc requires alt_mc_source=auto, herwig, or madgraph")

    tokens = sample_tokens(getattr(args, "samples", ""))
    ttbar_nominal = _ttbar_nominal_samples(tokens)
    ttbar_observed = _ttbar_observed_samples(tokens, fit_target, raw_alt_source)
    zll_nominal = _zll_nominal_samples(tokens)
    zll_observed, zll_custom = _zll_observed_samples(
        tokens, fit_target, raw_alt_source, getattr(args, "zll_fake_data_file", None)
    )

    has_ttbar = bool(ttbar_nominal or ttbar_observed)
    has_zll = bool(zll_nominal or zll_observed)
    if has_ttbar and has_zll:
        calibration_profile = "combined"
    elif has_ttbar:
        calibration_profile = "ttbar_sl"
    elif has_zll:
        calibration_profile = "zll"
    else:
        calibration_profile = "none"

    requested_profile = getattr(args, "calibration_profile", None)
    if requested_profile:
        if requested_profile not in {"combined", "ttbar_sl", "zll"}:
            raise ValueError(
                "fit.profile must be one of ['combined', 'ttbar_sl', 'zll']"
            )
        if requested_profile != calibration_profile:
            raise ValueError(
                f"fit.profile={requested_profile} does not match resolved samples "
                f"({calibration_profile})"
            )

    return FitModel(
        fit_target=fit_target,
        alt_mc_source=raw_alt_source,
        calibration_profile=calibration_profile,
        ttbar_sl=RegimeSamples(
            enabled=has_ttbar,
            observed_samples=ttbar_observed,
            nominal_samples=ttbar_nominal,
        ),
        zll=RegimeSamples(
            enabled=has_zll,
            observed_samples=zll_observed,
            nominal_samples=zll_nominal,
            custom_observed=zll_custom,
        ),
    )


def get_fit_model(args):
    model = getattr(args, "fit_model", None)
    if model is None:
        model = resolve_fit_model(args)
        args.fit_model = model
    return model


def uses_alt_ttbar_sample(args):
    model = get_fit_model(args)
    return model.fit_target == "alt_mc" and model.alt_mc_source in {"auto", "herwig"}


def uses_alt_zll_sample(args):
    model = get_fit_model(args)
    return model.fit_target == "alt_mc" and model.alt_mc_source in {"auto", "madgraph"}


def config_output_dir(args):
    config_dir = getattr(args, "config_dir", "")
    if not config_dir.endswith("_pcbt"):
        return config_dir + "_pcbt"
    return config_dir


def config_path(args, wp):
    from config_tools.fit_paths import fit_tag

    return os.path.join(
        config_output_dir(args),
        f"config_{fit_tag(args)}.config",
    )


def fit_tag(args, fit_name=None):
    from config_tools.fit_paths import fit_tag as settings_fit_tag

    if fit_name is not None and fit_name != args.fit_name:
        raise ValueError("Alternate fit-name path guessing is removed; resolve paths from its settings file")
    return settings_fit_tag(args)


def fit_output_dir(args, fit_name=None):
    return os.path.join(args.fit_dir, fit_tag(args, fit_name))


def fit_results_path(args, fit_name=None):
    tag = fit_tag(args, fit_name)
    return os.path.join(args.fit_dir, tag, "Fits", f"{tag}.txt")
