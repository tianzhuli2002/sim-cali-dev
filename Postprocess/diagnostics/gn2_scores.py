"""Common GN2 physics score definitions and exact weighted partitions."""

from __future__ import annotations

from dataclasses import dataclass
import math
from types import MappingProxyType

from diagnostics.schemas import SCORE_DEFINITIONS


@dataclass(frozen=True)
class ScoreDefinition:
    key: str
    display_name: str
    required_inputs: tuple[str, ...]
    valid_domain: str
    invalid_policy: str
    plotting_limits: tuple[float, float]
    increasing_is_more_charm: bool = True
    fit_category_permitted: bool = False
    canonical_fit_category: bool = False
    comparison_only: bool = False
    formula: str = ""
    axis_name: str = ""


SCORE_REGISTRY = MappingProxyType({
    "pc": ScoreDefinition(
        "pc", SCORE_DEFINITIONS["pc"]["display_name"], ("pc",), "0 <= pc <= 1", "exclude_and_count", SCORE_DEFINITIONS["pc"]["domain"]
    ),
    "cvsb": ScoreDefinition(
        "cvsb", SCORE_DEFINITIONS["cvsb"]["display_name"], ("pb", "pc"),
        "pb >= 0, pc >= 0, pb + pc > 0", "exclude_and_count", SCORE_DEFINITIONS["cvsb"]["domain"]
    ),
    "log_c_over_b": ScoreDefinition(
        "log_c_over_b", SCORE_DEFINITIONS["log_c_over_b"]["display_name"], ("pb", "pc"),
        "pb > 0, pc > 0", "exclude_and_count", SCORE_DEFINITIONS["log_c_over_b"]["domain"]
    ),
    "c_vs_light": ScoreDefinition(
        "c_vs_light", SCORE_DEFINITIONS["c_vs_light"]["display_name"], ("pc", "plight"),
        "pc >= 0, plight >= 0, pc + plight > 0", "exclude_and_count", SCORE_DEFINITIONS["c_vs_light"]["domain"],
        fit_category_permitted=True, canonical_fit_category=True,
        formula="pc / (pc + plight), plight = pu + ptau",
        axis_name="jet_Zll_probe_GN2_c_vs_light",
    ),
    "c_vs_u": ScoreDefinition(
        "c_vs_u", r"$p_c/(p_c+p_u)$", ("pc", "pu"),
        "pc >= 0, pu >= 0, pc + pu > 0", "exclude_and_count", (0.0, 1.0),
        comparison_only=True, formula="pc / (pc + pu)",
        axis_name="jet_Zll_probe_GN2_c_vs_u",
    ),
    "log_c_over_light": ScoreDefinition(
        "log_c_over_light", r"$\log(p_c/p_{light})$", ("pc", "plight"),
        "pc > 0, plight > 0", "exclude_and_count", (-12.0, 12.0),
        comparison_only=True, formula="log(pc / plight), plight = pu + ptau",
        axis_name="jet_Zll_probe_GN2_log_c_over_light",
    ),
})


def score_value(
    name: str, *, pb: float = 0.0, pc: float, plight: float | None = None,
    pu: float | None = None, ptau: float = 0.0,
) -> float | None:
    if name not in SCORE_REGISTRY:
        raise KeyError(f"Unknown GN2 score definition: {name}")
    if plight is None:
        if pu is None:
            raise ValueError("plight or pu is required")
        plight = pu + ptau
    values = (pb, pc, plight) + (() if pu is None else (pu,))
    if not all(math.isfinite(value) for value in values):
        return None
    if any(value < 0.0 or value > 1.0 for value in values):
        return None
    if name == "pc":
        return pc
    if name == "cvsb":
        denominator = pb + pc
        return pc / denominator if denominator > 0.0 else None
    if name == "log_c_over_b":
        return math.log(pc / pb) if pb > 0.0 and pc > 0.0 else None
    if name == "c_vs_light":
        denominator = pc + plight
        return pc / denominator if denominator > 0.0 else None
    if name == "c_vs_u":
        if pu is None:
            raise ValueError("c_vs_u requires pu")
        denominator = pc + pu
        return pc / denominator if denominator > 0.0 else None
    if name == "log_c_over_light":
        return math.log(pc / plight) if pc > 0.0 and plight > 0.0 else None
    raise AssertionError(name)


def partition_weighted(entries, score: str, threshold: float) -> dict:
    """Partition entries without histogram subtraction, preserving Sumw2 exactly.

    Each entry is a mapping containing pb, pc, plight, weight and optional
    sumw2 (default weight**2).  Invalid entries are returned separately.
    """
    if not math.isfinite(float(threshold)):
        raise ValueError(f"Non-finite score threshold: {threshold}")
    totals = {
        key: {"sumw": 0.0, "sumw2": 0.0, "count": 0}
        for key in ("low", "high", "invalid")
    }
    for entry in entries:
        weight = float(entry["weight"])
        variance = float(entry.get("sumw2", weight * weight))
        if not math.isfinite(weight) or not math.isfinite(variance) or variance < 0.0:
            raise ValueError(f"Invalid weighted score entry: {entry}")
        value = score_value(
            score, pb=float(entry["pb"]), pc=float(entry["pc"]),
            plight=float(entry["plight"]),
        )
        category = "invalid" if value is None else "low" if value < threshold else "high"
        totals[category]["sumw"] += weight
        totals[category]["sumw2"] += variance
        totals[category]["count"] += 1
    totals["valid_parent"] = {
        "sumw": totals["low"]["sumw"] + totals["high"]["sumw"],
        "sumw2": totals["low"]["sumw2"] + totals["high"]["sumw2"],
        "count": totals["low"]["count"] + totals["high"]["count"],
    }
    return totals
