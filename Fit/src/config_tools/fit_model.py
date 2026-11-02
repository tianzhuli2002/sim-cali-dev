"""Explicit topology-local source routing for calibration configurations."""

from dataclasses import dataclass
import os
from pathlib import Path
import re

from sample_naming import (
    TTBAR_FIT_BACKGROUND_STEMS,
    fit_primary_source_stems,
    is_mapped_primary_stem,
)


TTBAR_SL_NOMINAL = "ttbar_nonallhad"
ZLL_ZJETS_NOMINAL = "Zll_Z_jets_Sherpa"
TTBAR_PRIMARY_SOURCES = fit_primary_source_stems("ttbar")
ZLL_PRIMARY_SOURCES = fit_primary_source_stems("zll")
TTBAR_SL_BACKGROUNDS = TTBAR_FIT_BACKGROUND_STEMS
ZLL_BACKGROUNDS = (
    "Zll_VBS",
    "Zll_W_jets_Sherpa",
    "Zll_ttbar",
    "Zll_ZZ",
    "Zll_WZ",
    "Zll_single_top",
)


@dataclass(frozen=True)
class RegimeSamples:
    enabled: bool
    observed_samples: tuple[str, ...]
    nominal_samples: tuple[str, ...]
    nominal_source: str = ""
    alternative_source: str = ""
    custom_observed: bool = False


@dataclass(frozen=True)
class FitModel:
    fit_target: str
    calibration_profile: str
    ttbar_sl: RegimeSamples
    zll: RegimeSamples


@dataclass(frozen=True)
class SampleInfo:
    raw: str
    base: str
    role: str
    generator: str = "nominal"


def sample_tokens(samples):
    return tuple(sample.strip() for sample in str(samples).split(",") if sample.strip())


def strip_run_tag(sample):
    sample = str(sample).strip()
    if sample.endswith(".root"):
        sample = os.path.basename(sample)[:-5]
    for suffix in ("_run2", "_run3"):
        if sample.endswith(suffix):
            return sample[: -len(suffix)]
    return sample


_SOURCE_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_+.-]*$")


def source_stem(source: str) -> str:
    """Validate and return one explicit generator-family sample stem.

    Source settings deliberately omit both the run-period suffix and ``.root``.
    The configured ``fit.run_period`` supplies the only allowed run suffix.
    Paths, extensions, and already-tagged values are rejected rather than
    normalised or guessed.
    """
    value = str(source).strip()
    if not value:
        raise ValueError("sample source must not be empty")
    if Path(value).is_absolute() or "/" in value or "\\" in value:
        raise ValueError(
            f"sample source must be a basename stem, not a path: {value!r}"
        )
    if value.endswith(".root"):
        raise ValueError(
            f"sample source must omit the .root extension: {value!r}"
        )
    if value.endswith(("_run2", "_run3")):
        raise ValueError(
            f"sample source must omit the run-period suffix: {value!r}"
        )
    if not _SOURCE_RE.fullmatch(value):
        raise ValueError(f"invalid sample source stem: {value!r}")
    return value


def resolved_source_stem(source: str, is_run2: bool) -> str:
    """Return the exact TREx HistoFiles stem for the configured run period."""
    return with_run_tag(source_stem(source), is_run2)


def resolve_source_path(input_dir: str, source: str, is_run2: bool) -> Path:
    """Return ``input_dir/<source>_<run>.root`` with no discovery or fallback."""
    return Path(input_dir) / f"{resolved_source_stem(source, is_run2)}.root"


def classify_sample(sample):
    raw = str(sample).strip()
    base = strip_run_tag(raw)
    if base == "Zll_data":
        role = "zll_data"
    elif base == "data":
        role = "ttbar_data"
    elif base in TTBAR_PRIMARY_SOURCES or is_mapped_primary_stem(base, "ttbar"):
        role = "ttbar_signal"
    elif base in TTBAR_SL_BACKGROUNDS:
        role = "ttbar_background"
    elif (
        base in ZLL_PRIMARY_SOURCES
        or base == "Zll_Z_jets_MAPPED_to_MG"
        or is_mapped_primary_stem(base, "zll")
    ):
        role = "zll_zjets"
    elif base in ZLL_BACKGROUNDS:
        role = "zll_background"
    else:
        role = "other"
    return SampleInfo(raw=raw, base=base, role=role)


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


def _backgrounds(tokens, prefix):
    return tuple(info.base for info in sample_infos(",".join(tokens)) if info.role == prefix)


def _data(tokens, role):
    return tuple(info.base for info in sample_infos(",".join(tokens)) if info.role == role)


def resolve_fit_model(args=None, *, fit_target=None, calibration_profile=None, sample_groups=None, sample_sources=None):
    fit_target = fit_target if fit_target is not None else getattr(args, "fit_target", "data")
    if fit_target not in {"data", "alt_mc", "asimov"}:
        raise ValueError("fit.target must be one of ['alt_mc', 'asimov', 'data']")
    ttbar_tokens = sample_tokens((sample_groups if sample_groups is not None else getattr(args, "sample_groups", {})).get("ttbar_sl", ""))
    zll_tokens = sample_tokens((sample_groups if sample_groups is not None else getattr(args, "sample_groups", {})).get("zll", ""))
    profile = calibration_profile if calibration_profile is not None else getattr(args, "calibration_profile", "")
    enabled_ttbar = profile in {"ttbar_sl", "combined"}
    enabled_zll = profile in {"zll", "combined"}
    sources = sample_sources if sample_sources is not None else getattr(args, "sample_sources", {})

    def validate_tokens(topology, tokens, allowed_roles):
        duplicates = sorted({token for token in tokens if tokens.count(token) > 1})
        if duplicates:
            raise ValueError(
                f"samples.{topology} contains duplicate entries: {duplicates}"
            )
        invalid = [
            token
            for token in tokens
            if classify_sample(token).role not in allowed_roles
        ]
        if invalid:
            raise ValueError(
                f"samples.{topology} contains unknown or topology-incompatible "
                f"samples: {invalid}"
            )

    validate_tokens("ttbar_sl", ttbar_tokens, {"ttbar_data", "ttbar_background"})
    validate_tokens("zll", zll_tokens, {"zll_data", "zll_background"})

    def pair(topology):
        nominal = str(sources.get(f"{topology}_nominal", "")).strip()
        alternative = str(sources.get(f"{topology}_alternative", "")).strip()
        if not nominal or (fit_target == "alt_mc" and not alternative):
            raise ValueError(
                f"Enabled {topology} requires a nominal source; target=alt_mc "
                "also requires an alternative source"
            )
        allowed = TTBAR_PRIMARY_SOURCES if topology == "ttbar" else ZLL_PRIMARY_SOURCES
        nominal = source_stem(nominal)
        alternative = source_stem(alternative) if alternative else ""
        invalid = [
            value
            for value in (nominal, alternative)
            if value
            and value not in allowed
            and not is_mapped_primary_stem(value, topology)
        ]
        if invalid:
            raise ValueError(
                f"sample_sources for {topology} contain non-canonical or "
                f"topology-incompatible stems {invalid}; expected one of {list(allowed)}"
            )
        if alternative and nominal == alternative:
            raise ValueError(
                f"sample_sources requires distinct {topology}_nominal and "
                f"{topology}_alternative stems, got {nominal!r}"
            )
        return nominal, alternative

    tt_nominal, tt_alternative = pair("ttbar") if enabled_ttbar else ("", "")
    z_nominal, z_alternative = pair("zll") if enabled_zll else ("", "")
    tt_backgrounds = _backgrounds(ttbar_tokens, "ttbar_background")
    if enabled_ttbar and tt_backgrounds != TTBAR_SL_BACKGROUNDS:
        raise ValueError(
            "samples.ttbar_sl backgrounds must match the maintained fit composition "
            f"exactly: expected {TTBAR_SL_BACKGROUNDS}, got {tt_backgrounds}"
        )
    z_backgrounds = _backgrounds(zll_tokens, "zll_background")
    if enabled_zll and z_backgrounds != ZLL_BACKGROUNDS:
        raise ValueError(
            "samples.zll backgrounds must match the maintained fit composition "
            f"exactly: expected {ZLL_BACKGROUNDS}, got {z_backgrounds}"
        )
    tt_nominal_samples = ((source_stem(tt_nominal),) + tt_backgrounds) if enabled_ttbar else ()
    z_nominal_samples = ((source_stem(z_nominal),) + z_backgrounds) if enabled_zll else ()

    if fit_target == "data":
        tt_observed = _data(ttbar_tokens, "ttbar_data") if enabled_ttbar else ()
        z_observed = _data(zll_tokens, "zll_data") if enabled_zll else ()
        if (enabled_ttbar and not tt_observed) or (enabled_zll and not z_observed):
            raise ValueError(
                "target=data requires the real data sample in each enabled [samples] topology"
            )
    elif fit_target == "alt_mc":
        if _data(ttbar_tokens, "ttbar_data") or _data(zll_tokens, "zll_data"):
            raise ValueError(
                "target=alt_mc must not list real data in [samples]; observed data "
                "are built from the configured alternative primary and nominal backgrounds"
            )
        tt_observed = ((source_stem(tt_alternative),) + tt_backgrounds) if enabled_ttbar else ()
        z_observed = ((source_stem(z_alternative),) + z_backgrounds) if enabled_zll else ()
    elif fit_target == "asimov":
        if _data(ttbar_tokens, "ttbar_data") or _data(zll_tokens, "zll_data"):
            raise ValueError(
                "target=asimov must not list real data in [samples]; Asimov data "
                "are built from the nominal primary and nominal backgrounds"
            )
        tt_observed = tt_nominal_samples
        z_observed = z_nominal_samples
    return FitModel(
        fit_target=fit_target, calibration_profile=profile,
        ttbar_sl=RegimeSamples(enabled_ttbar, tt_observed, tt_nominal_samples, tt_nominal, tt_alternative),
        zll=RegimeSamples(enabled_zll, z_observed, z_nominal_samples, z_nominal, z_alternative),
    )


def get_fit_model(args):
    model = getattr(args, "fit_model", None)
    if model is None:
        model = resolve_fit_model(args)
        args.fit_model = model
    return model


def uses_alt_ttbar_sample(args):
    return get_fit_model(args).fit_target == "alt_mc" and get_fit_model(args).ttbar_sl.enabled


def uses_alt_zll_sample(args):
    return get_fit_model(args).fit_target == "alt_mc" and get_fit_model(args).zll.enabled


def config_output_dir(args):
    # ``config_dir`` is derived once from [paths].output_root by the strict
    # settings parser.  Do not append a historical ``_pcbt`` suffix here:
    # generated configuration paths must be deterministic from the INI.
    return str(args.config_dir)


def config_path(args, wp):
    from config_tools.fit_paths import fit_tag
    from .fit_paths import resolve_generated_config
    return str(resolve_generated_config(args))


def fit_tag(args, fit_name=None):
    from config_tools.fit_paths import fit_tag as settings_fit_tag
    if fit_name is not None and fit_name != args.fit_name:
        raise ValueError("Alternate fit-name path guessing is removed; resolve paths from its settings file")
    return settings_fit_tag(args)


def fit_output_dir(args, fit_name=None):
    from .fit_paths import resolve_trex_output_dir
    fit_tag(args, fit_name)
    return str(resolve_trex_output_dir(args))


def fit_results_path(args, fit_name=None):
    from .fit_paths import resolve_fit_result_file
    fit_tag(args, fit_name)
    return str(resolve_fit_result_file(args))
