"""Common GN2 physics score definitions and exact weighted partitions."""

from __future__ import annotations

from dataclasses import dataclass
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


