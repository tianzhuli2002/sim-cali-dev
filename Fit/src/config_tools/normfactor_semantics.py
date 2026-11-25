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
    pcbt_wp: int | None = None


_BLEP = re.compile(r"^Norm_bLep_([bcl])_(\d+)_(\d+)(?:_(.+))?$")
_W_DIRECT = re.compile(r"^Norm_W_([bcl]{2}|lcl)_(\d+)_(\d+)_(\d+)_(\d+)$")
_W_BASE = re.compile(r"^Norm_W_recoPair_lead(\d+)_(\d+)_sub(\d+)_(\d+)$")
_W_CHARM = re.compile(r"^Ratio_W_1c_c(\d+)_(\d+)$")
_W_ROLE_CHARM = re.compile(r"^Ratio_W_(lc|cl)_c(\d+)_(\d+)$")
_ZLL_DIRECT = re.compile(r"^Norm_Zll_([bcl])_(\d+)_(\d+)(?:_(.+))?$")
_ZLL_RATE = re.compile(r"^Norm_Zll_rate_(\d+)_(\d+)$")
_ZLL_HEAVY_BASE = re.compile(r"^Norm_Zll_heavy_base_(\d+)_(\d+)$")
_ZLL_RATIO = re.compile(r"^(Ratio_Zll_(c|b)_over_l)_(\d+)_(\d+)$")
_ZLL_RATIO_CB = re.compile(r"^(Ratio_Zll_c_over_b)_(\d+)_(\d+)$")
_ZLL_COMPOSITION_DENOMINATOR = re.compile(
    r"^ZllCompositionDenominator_(?:(.+)_)?(\d+)_(\d+)$"
)
_D1C_GLOBAL = re.compile(r"^D1cMig$")
_D1C_PARENT = re.compile(r"^D1cMig_PCBT(\d+)_PCBT(\d+)$")
_SCALE_FACTOR = re.compile(
    r"^SF_?([bcl])(?:_)?(?:pcbt|PCBTWP|WP)?(\d+)_(\d+)_(\d+)$", re.I
)


def describe_normfactor(name: str) -> NormFactorDescription:
    """Return strict physics metadata for one supported generated NF name."""
    match = re.fullmatch(r"Rb([WZ])_(\d+)_(\d+)", name)
    if match:
        target, low, high = match.groups()
        # Measured by the tight bLep score control, then transferred to W/Z.
        # These change conditional allocation, never total bottom yields.
        return NormFactorDescription(
            name, "electron_blep", f"Rb{target}", "b", "migration",
            int(low), int(high), subcategory=f"{target} bottom-score allocation",
        )
    # Bottom-response parameters ([response.bottom_db]): conditional allocations and transfers with reference 1 = the
    # nominal generator's response; no alternative/nominal yield ratio defines them (correlation and summary only).
    match = re.fullmatch(r"d([WZ])_(\d+)_(\d+)", name)
    if match:
        target, low, high = match.groups()
        return NormFactorDescription(name, "electron_blep", f"d{target}", "b", "migration",
                                     int(low), int(high), subcategory=f"bLep-to-{target} bottom-response transfer")
    match = re.fullmatch(r"Tmlb_(lt|ge)_(\d+)_(\d+)", name)
    if match:
        category, low, high = match.groups()
        return NormFactorDescription(name, "electron_blep", f"Tmlb_{category}", "l", "migration",
                                     int(low), int(high), subcategory="light m_lb template tilt")
    match = _SCALE_FACTOR.fullmatch(name)
    if match:
        flavour, wp, low, high = match.groups()
        flavour = flavour.lower()
        return NormFactorDescription(
            name, "global", f"SF_{flavour}", flavour,
            "scale_factor", int(low), int(high), pcbt_wp=int(wp),
        )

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

    if name == "Norm_W_bb":
        # Global W bb-pair rate: every PCBT pair and W1/W2 pT cell.
        return NormFactorDescription(name, "muon_wprobe", "Norm_W_bb", "bb",
                                     "global_pair", 0, 0, subcategory="all W1/W2 pT cells")

    if name == "Norm_W_cb":
        # Global rate of the W pairs with one bottom and one charm candidate: every PCBT pair and W1/W2 pT cell.
        return NormFactorDescription(name, "muon_wprobe", "Norm_W_cb", "cb/bc",
                                     "global_pair", 0, 0, subcategory="all W1/W2 pT cells")

    if name == "Ratio_W_1c":
        return NormFactorDescription(name, "muon_wprobe", "Ratio_W_1c", "ll vs lc+cl",
                                     "relative_flavour", 20, 400, subcategory="inclusive")

    match = _W_CHARM.fullmatch(name)
    if match:
        low, high = match.groups()
        return NormFactorDescription(
            name, "muon_wprobe", "Ratio_W_1c", "charm",
            "relative_flavour", int(low), int(high),
        )

    match = _W_ROLE_CHARM.fullmatch(name)
    if match:
        role, low, high = match.groups()
        return NormFactorDescription(
            name, "muon_wprobe", f"Ratio_W_{role}", role,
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

    match = _ZLL_HEAVY_BASE.fullmatch(name)
    if match:
        low, high = match.groups()
        return NormFactorDescription(
            name, "zll", "Norm_Zll_heavy_base", "heavy/base",
            "rate", int(low), int(high),
        )

    match = _ZLL_RATIO.fullmatch(name)
    if match:
        family, flavour, low, high = match.groups()
        return NormFactorDescription(
            name, "zll", family, flavour,
            "relative_flavour", int(low), int(high),
        )

    match = _ZLL_RATIO_CB.fullmatch(name)
    if match:
        family, low, high = match.groups()
        return NormFactorDescription(
            name, "zll", family, "c/b",
            "relative_flavour", int(low), int(high),
        )

    match = _ZLL_COMPOSITION_DENOMINATOR.fullmatch(name)
    if match:
        subcategory, low, high = match.groups()
        return NormFactorDescription(
            name, "zll", "ZllCompositionDenominator", "light/charm/bottom",
            "composition_correction", int(low), int(high),
            subcategory=subcategory or "",
        )

    if _D1C_GLOBAL.fullmatch(name):
        return NormFactorDescription(
            name, "muon_wprobe", "D1cMig", "global",
            "migration", 0, 0,
        )

    match = _D1C_PARENT.fullmatch(name)
    if match:
        first, second = match.groups()
        return NormFactorDescription(
            name, "muon_wprobe", "D1cMig", "PCBT",
            "migration", 0, 0,
            subcategory=f"PCBT {first}\N{MULTIPLICATION SIGN}{second}",
        )

    raise ValueError(
        f"Unsupported normalisation parameter {name!r}; its physics semantics "
        "must be defined before it can be generated or diagnosed"
    )
