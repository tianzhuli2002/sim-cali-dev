"""Semantic snapshots for resolved Fit/TREx models.

This is test-side infrastructure.  It records the generated model blocks and
the physical settings that select them without importing or changing Fit
production code.
"""

from __future__ import annotations

from dataclasses import asdict, is_dataclass
from pathlib import Path


def _json_value(value):
    if is_dataclass(value):
        return _json_value(asdict(value))
    if isinstance(value, Path):
        return str(value)
    if isinstance(value, dict):
        return {
            str(key): _json_value(item)
            for key, item in value.items()
        }
    if isinstance(value, (list, tuple)):
        return [_json_value(item) for item in value]
    if isinstance(value, set):
        return sorted(_json_value(item) for item in value)
    return value


def snapshot_model(args, model) -> dict:
    """Return a JSON-serialisable semantic representation of one model."""
    settings = {
        "settings_file": getattr(args, "settings_file", None),
        "fit_name": getattr(args, "fit_name", None),
        "fit_target": getattr(args, "fit_target", None),
        "calibration_profile": getattr(args, "calibration_profile", None),
        "reco_alg": getattr(args, "reco_alg", None),
        "run2": bool(getattr(args, "isRun2", False)),
        "postprocess_root": getattr(args, "postprocess_root", None),
        "input_dir": getattr(args, "input_dir", None),
        "split_dir": getattr(args, "split_dir", None),
        "output_root": getattr(args, "output_root", None),
        "sample_groups": getattr(args, "sample_groups", {}),
        "sample_sources": getattr(args, "sample_sources", {}),
        "fit_model": getattr(args, "fit_model", None),
        "jet_pt": getattr(args, "jet_pt", {}),
        "working_points": getattr(args, "working_points", ()),
        "scale_factor_settings": getattr(args, "scale_factor_settings", {}),
        "blep_norms": getattr(args, "blep_norms", None),
        "wprobe_norms": getattr(args, "wprobe_norms", None),
        "zll_norms": getattr(args, "zll_norms", None),
        "ttbar_b_enh_sel": getattr(args, "ttbar_b_enh_sel", None),
        "electron_fail90_mlb": getattr(args, "electron_fail90_mlb", None),
        "wprobe_gn2_pairs": getattr(args, "wprobe_gn2_pairs", ()),
        "zll_parent_tagger": getattr(args, "zll_parent_tagger", None),
        "zll_score_split": getattr(args, "zll_score_split", None),
        "wprobe_score_split": getattr(args, "wprobe_score_split", None),
        "d1c_migration": getattr(args, "d1c_migration", None),
    }
    return _json_value({
        "fit_job_name": model.job.get("Job"),
        "topology": getattr(args, "calibration_profile", None),
        "calibration_profile": getattr(args, "calibration_profile", None),
        "source_model": getattr(args, "fit_model", None),
        "settings": settings,
        "job": model.job,
        "fit": model.fit,
        "regions": model.regions,
        "samples": model.samples,
        "norm_factors": model.norm_factors,
    })
