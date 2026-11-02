"""Read and validate the common q/g diagnostic grid."""

from __future__ import annotations

import math
from pathlib import Path

import yaml


CAMPAIGN = Path(__file__).resolve().parents[1]
CONFIG_PATH = CAMPAIGN / "configs" / "qg_binning.yml"


def read_edges(settings: dict, key: str) -> tuple[float, ...]:
    raw = settings.get(key)
    if not isinstance(raw, list) or len(raw) < 2:
        raise ValueError(f"{CONFIG_PATH} must define at least two {key}")
    edges = tuple(float(value) for value in raw)
    if any(not math.isfinite(value) for value in edges):
        raise ValueError(f"{CONFIG_PATH} contains non-finite {key}: {raw}")
    if any(high <= low for low, high in zip(edges, edges[1:])):
        raise ValueError(f"{CONFIG_PATH} {key} must increase strictly: {raw}")
    return edges


if not CONFIG_PATH.is_file():
    raise FileNotFoundError(f"missing common q/g binning settings: {CONFIG_PATH}")
_SETTINGS = yaml.safe_load(CONFIG_PATH.read_text())
if not isinstance(_SETTINGS, dict):
    raise ValueError(f"invalid q/g binning settings in {CONFIG_PATH}")
PARENT_PT_EDGES = read_edges(_SETTINGS, "parent_pt_edges_GeV")
PARENT_ETA_EDGES = read_edges(_SETTINGS, "parent_abs_eta_edges")
PT_EDGES = read_edges(_SETTINGS, "analysis_pt_edges_GeV")
ETA_EDGES = read_edges(_SETTINGS, "analysis_abs_eta_edges")
for axis_name, parent, analysis, expected_low, expected_high in (
    ("pT", PARENT_PT_EDGES, PT_EDGES, 20.0, 10000.0),
    ("|eta|", PARENT_ETA_EDGES, ETA_EDGES, 0.0, 2.5),
):
    if parent[0] != expected_low or parent[-1] != expected_high:
        raise ValueError(f"q/g {axis_name} parent range must retain {expected_low}--{expected_high}: {parent}")
    if analysis[0] != parent[0] or analysis[-1] != parent[-1]:
        raise ValueError(f"q/g {axis_name} analysis range must match the stored parent range: {analysis} vs {parent}")
    if not set(analysis) <= set(parent):
        raise ValueError(f"q/g {axis_name} analysis edges must merge complete parent bins: {analysis} vs {parent}")
    if axis_name == "pT" and analysis != parent:
        raise ValueError(f"q/g pT analysis edges must retain the exact common pT grid: {parent}")
