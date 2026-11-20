"""Central path resolution for Fit config generation."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path


# The maintained example settings and their fit directories:
#   Fit/settings/<data|mc-mc>/<name>.ini  ->  [paths].output_root = Fit/trex-output-sim/<data|mc-mc>/<name>/
#       configs/      generated TREx config and a copy of the settings (settings.ini)
#       trex-output/  TREx OutputDir: the TREx job <fit tag>/ (Fits, Histograms, RooStats, NativeRefit, ...)
TREX_OUTPUT = "trex-output"
FIT_ROOT = Path(__file__).resolve().parents[2]
MAINTAINED_SETTINGS = FIT_ROOT / "settings"
MAINTAINED_OUTPUT = FIT_ROOT / "trex-output-sim"
MAINTAINED_TARGETS = ("data", "mc-mc")


def canonical_fit_dir(settings_file) -> Path | None:
    """Fit directory of a maintained settings file (None for any other settings file)."""
    settings = Path(settings_file).expanduser().absolute()
    if settings.parent.parent != MAINTAINED_SETTINGS or settings.parent.name not in MAINTAINED_TARGETS:
        return None
    return MAINTAINED_OUTPUT / settings.parent.name / settings.stem


def require_canonical_output_root(settings_file, output_root) -> None:
    """A maintained settings file writes only to its own fit directory, and nothing else writes there."""
    expected = canonical_fit_dir(settings_file)
    out = Path(output_root)
    reserved = any(out == MAINTAINED_OUTPUT / t or MAINTAINED_OUTPUT / t in out.parents for t in MAINTAINED_TARGETS)
    if expected is None and reserved:
        raise ValueError(f"[paths].output_root {out} belongs to the maintained example fits; {settings_file} is not one")
    if expected is not None and out != expected:
        raise ValueError(f"[paths].output_root must be the fit directory of this settings file:\n"
                         f"  expected {expected}\n  got      {out}")


@dataclass(frozen=True)
class FitPaths:
    input_dir: Path
    split_dir: Path
    config_dir: Path
    fit_dir: Path


def fit_tag(settings_or_args) -> str:
    """Return the one explicit human-readable TREx name for these settings."""
    args = _args_from_settings(settings_or_args)
    fit_name = str(getattr(args, "fit_name", "")).strip()
    tagger = str(args.zll_parent_tagger).strip()
    reco_alg = str(getattr(args, "reco_alg", "")).strip()
    if not fit_name or not tagger or not reco_alg:
        raise ValueError(
            "fit_name, zll_parent_tagger and reco_alg are required to construct the fit path"
        )
    # The settings-defined fit_name is the complete analysis identity.
    # ttbar_b_enh_sel controls electron ROOT routing only and must not
    # silently alter config, TREx output, workspace or result names.
    return f"SIM_CAL_{tagger}_PCBT_{reco_alg}_{fit_name}"


def resolve_fit_paths(args) -> FitPaths:
    postprocess_root = str(getattr(args, "postprocess_root", "")).strip()
    if postprocess_root:
        input_dir = Path(postprocess_root) / "all"
        split_dir = Path(postprocess_root) / "splitByPt"
    else:
        input_dir = Path(getattr(args, "input_dir", ""))
        split_dir_value = str(getattr(args, "split_dir", "")).strip()
        if not split_dir_value:
            raise ValueError("paths.split_dir is required; path inference is not supported")
        split_dir = Path(split_dir_value)
    config_dir = Path(getattr(args, "config_dir", ""))
    fit_dir = Path(getattr(args, "fit_dir", ""))
    return FitPaths(
        input_dir=input_dir,
        split_dir=split_dir,
        config_dir=config_dir,
        fit_dir=fit_dir,
    )


def fit_paths_for_args(args) -> FitPaths:
    paths = getattr(args, "fit_paths", None)
    if paths is None:
        paths = resolve_fit_paths(args)
        setattr(args, "fit_paths", paths)
    return paths


def input_dir_for_args(args) -> str:
    return str(fit_paths_for_args(args).input_dir)


def split_dir_for_args(args) -> str:
    return str(fit_paths_for_args(args).split_dir)


def _args_from_settings(settings):
    if not isinstance(settings, (str, Path)):
        return settings

    from config_tools import arguments_utils

    parser = arguments_utils.parser_arguments()
    args = parser.parse_args(["--settings", str(settings)])
    return arguments_utils.args_from_config(args, parser)


def resolve_generated_config(settings_or_args) -> Path:
    """Return the generated TRExFitter config path for settings/args."""
    args = _args_from_settings(settings_or_args)
    return fit_paths_for_args(args).config_dir / f"config_{fit_tag(args)}.config"


def resolve_trex_output_dir(settings_or_args, *, must_exist: bool = False) -> Path:
    """Return the one settings-derived TREx output directory."""
    args = _args_from_settings(settings_or_args)
    result = Path(getattr(args, "fit_dir", "")) / fit_tag(args)
    if must_exist and not result.is_dir():
        raise FileNotFoundError(f"TREx output directory not found for settings identity: {result}")
    return result


def resolve_histograms_dir(settings_or_args, *, must_exist: bool = False) -> Path:
    output_dir = resolve_trex_output_dir(settings_or_args, must_exist=must_exist)
    histograms_dir = output_dir / "Histograms"
    if must_exist and not histograms_dir.exists():
        raise FileNotFoundError(f"Histograms directory not found: {histograms_dir}")
    return histograms_dir


def resolve_roostats_dir(settings_or_args, *, must_exist: bool = False) -> Path:
    output_dir = resolve_trex_output_dir(settings_or_args, must_exist=must_exist)
    result = output_dir / "RooStats"
    if must_exist and not result.is_dir():
        raise FileNotFoundError(f"RooStats directory not found: {result}")
    return result


def resolve_workspace_file(settings_or_args, *, must_exist: bool = False) -> Path:
    output_dir = resolve_trex_output_dir(settings_or_args, must_exist=must_exist)
    tag = output_dir.name
    result = output_dir / "RooStats" / f"{tag}_combined_{tag}_model.root"
    if must_exist and not result.is_file():
        raise FileNotFoundError(f"Workspace not found for settings identity: {result}")
    return result


def resolve_fit_result_file(settings_or_args, *, must_exist: bool = False) -> Path:
    args = _args_from_settings(settings_or_args)
    output_dir = resolve_trex_output_dir(args, must_exist=must_exist)
    tag = output_dir.name
    result = output_dir / "Fits" / f"{tag}.txt"
    if result.exists() or not must_exist:
        return result

    raise FileNotFoundError(f"Fit result file not found for settings identity: {result}")
