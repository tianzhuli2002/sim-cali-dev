"""Paths of one fit, all derived from its settings.

    <output_root>/configs/config_<fit tag>.config      generated TREx config
    <output_root>/trex-output/<fit tag>/               TREx job (Histograms, RooStats, Fits, NativeRefit, ...)

The fit tag is SIM_CAL_<tagger>_PCBT_HyPER_<[fit] name>.
"""

from __future__ import annotations

from pathlib import Path

FIT_ROOT = Path(__file__).resolve().parents[2]


def resolve_generated_config(settings) -> Path:
    return Path(settings.config_dir) / f"config_{settings.fit_tag}.config"


def resolve_trex_output_dir(settings, *, must_exist: bool = False) -> Path:
    return _checked(Path(settings.fit_dir) / settings.fit_tag, must_exist, "TREx output directory")


def resolve_histograms_dir(settings, *, must_exist: bool = False) -> Path:
    return _checked(resolve_trex_output_dir(settings) / "Histograms", must_exist, "Histograms directory")


def resolve_roostats_dir(settings, *, must_exist: bool = False) -> Path:
    return _checked(resolve_trex_output_dir(settings) / "RooStats", must_exist, "RooStats directory")


def resolve_workspace_file(settings, *, must_exist: bool = False) -> Path:
    tag = settings.fit_tag
    return _checked(resolve_trex_output_dir(settings) / "RooStats" / f"{tag}_combined_{tag}_model.root", must_exist,
                    "workspace")


def resolve_fit_result_file(settings, *, must_exist: bool = False) -> Path:
    return _checked(resolve_trex_output_dir(settings) / "Fits" / f"{settings.fit_tag}.txt", must_exist, "fit result")


def _checked(path: Path, must_exist: bool, what: str) -> Path:
    if must_exist and not path.exists():
        raise FileNotFoundError(f"{what} not found: {path}")
    return path
