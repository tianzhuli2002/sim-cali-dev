"""Physics meaning of every supported generated normalisation parameter."""

from __future__ import annotations

from dataclasses import dataclass
import re


@dataclass(frozen=True)
class NormFactorDescription:
    name: str
    topology: str
    family: str
    category: str
    parameter_kind: str
    pt_low: int
    pt_high: int
    second_pt_low: int | None = None
    second_pt_high: int | None = None
    subcategory: str = ""


_BLEP = re.compile(r"^Norm_bLep_([bcl])_(\d+)_(\d+)(?:_(.+))?$")
_W_DIRECT = re.compile(r"^Norm_W_(lcl|lb|bl)_(\d+)_(\d+)_(\d+)_(\d+)$")
_W_BASE = re.compile(r"^Norm_W_recoPair_lead(\d+)_(\d+)_sub(\d+)_(\d+)$")
_W_CHARM = re.compile(r"^Ratio_W_1c_c(\d+)_(\d+)$")
_ZLL_DIRECT = re.compile(r"^Norm_Zll_([bcl])_(\d+)_(\d+)(?:_(.+))?$")
_ZLL_RATE = re.compile(r"^Norm_Zll_rate_(\d+)_(\d+)$")
_ZLL_RATIO = re.compile(r"^(Ratio_Zll_(c|b)_over_l)_(\d+)_(\d+)$")


def describe_normfactor(name: str) -> NormFactorDescription:
    """Return strict physics metadata for one supported generated NF name."""
    match = _BLEP.fullmatch(name)
    if match:
        flavour, low, high, subcategory = match.groups()
        return NormFactorDescription(
            name, "electron_blep", f"Norm_bLep_{flavour}", flavour,
            "direct_flavour", int(low), int(high), subcategory=subcategory or "",
        )

    match = _W_DIRECT.fullmatch(name)
    if match:
        category, lead_low, lead_high, sub_low, sub_high = match.groups()
        return NormFactorDescription(
            name, "muon_wprobe", f"Norm_W_{category}", category,
            "direct_pair", int(lead_low), int(lead_high),
            int(sub_low), int(sub_high),
        )

    match = _W_BASE.fullmatch(name)
    if match:
        lead_low, lead_high, sub_low, sub_high = match.groups()
        return NormFactorDescription(
            name, "muon_wprobe", "Norm_W_recoPair", "ll/lc/cl",
            "pair_base", int(lead_low), int(lead_high),
            int(sub_low), int(sub_high),
        )

    match = _W_CHARM.fullmatch(name)
    if match:
        low, high = match.groups()
        return NormFactorDescription(
            name, "muon_wprobe", "Ratio_W_1c", "charm",
            "relative_flavour", int(low), int(high),
        )

    match = _ZLL_DIRECT.fullmatch(name)
    if match:
        flavour, low, high, subcategory = match.groups()
        return NormFactorDescription(
            name, "zll", f"Norm_Zll_{flavour}", flavour,
            "direct_flavour", int(low), int(high), subcategory=subcategory or "",
        )

    match = _ZLL_RATE.fullmatch(name)
    if match:
        low, high = match.groups()
        return NormFactorDescription(
            name, "zll", "Norm_Zll_rate", "light/base",
            "rate", int(low), int(high),
        )

    match = _ZLL_RATIO.fullmatch(name)
    if match:
        family, flavour, low, high = match.groups()
        return NormFactorDescription(
            name, "zll", family, flavour,
            "relative_flavour", int(low), int(high),
        )

    raise ValueError(
        f"Unsupported normalisation parameter {name!r}; its physics semantics "
        "must be defined before it can be generated or diagnosed"
    )
