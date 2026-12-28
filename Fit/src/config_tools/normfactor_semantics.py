"""Physics meaning of every supported generated normalisation parameter."""

from __future__ import annotations

from dataclasses import dataclass, replace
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
_ZLL_DIRECT = re.compile(r"^Norm_Zll_([bcl])_(\d+)_(\d+)(?:_(.+))?$")
_DILEPTON_DIRECT = re.compile(r"^Norm_Dilepton_([bcl])_(\d+)_(\d+)$")
_WC = re.compile(r"^(Norm_Wc_(?:c|b)_(?:OS|SS)|Norm_Wc_(?:cc|l)|A_Wc_l|T_Wc)_(\d+)_(\d+)$")
_SCALE_FACTOR = re.compile(r"^SF([bcl])_pcbt(\d+)_(\d+)_(\d+)$")


def describe_normfactor(name: str) -> NormFactorDescription:
    """Return strict physics metadata for one generated NF name."""
    # Bottom D_b response ([response.bottom_db]): measured in the bLep 65-0 D_b subdivisions and transferred to the
    # W and Z probes. They redistribute bottom jets inside PCBT 65-0 and never change the total bottom yield.
    match = re.fullmatch(r"(Rb|d)([WZ])_(\d+)_(\d+)", name)
    if match:
        kind, target, low, high = match.groups()
        what = "bottom D_b response" if kind == "Rb" else "bLep-to-" + target + " bottom-response transfer"
        return NormFactorDescription(name, "electron_blep", f"{kind}{target}", "b", "migration",
                                     int(low), int(high), subcategory=what)
    match = re.fullmatch(r"Tmlb_(lt|ge)_(\d+)_(\d+)", name)
    if match:
        category, low, high = match.groups()
        return NormFactorDescription(name, "electron_blep", f"Tmlb_{category}", "l", "migration",
                                     int(low), int(high), subcategory="light m_lb template tilt")
    match = _SCALE_FACTOR.fullmatch(name)
    if match:
        flavour, wp, low, high = match.groups()
        return NormFactorDescription(name, "global", f"SF_{flavour}", flavour, "scale_factor", int(low), int(high),
                                     pcbt_wp=int(wp))
    match = _BLEP.fullmatch(name)
    if match:
        flavour, low, high, subcategory = match.groups()
        return NormFactorDescription(name, "electron_blep", f"Norm_bLep_{flavour}", flavour, "direct_flavour",
                                     int(low), int(high), subcategory=subcategory or "")
    match = _DILEPTON_DIRECT.fullmatch(name)
    if match:
        flavour, low, high = match.groups()
        return NormFactorDescription(name, "dilepton", f"Norm_Dilepton_{flavour}", flavour, "direct_flavour",
                                     int(low), int(high))
    match = _WC.fullmatch(name)
    if match:
        family, low, high = match.groups()
        if family == "T_Wc":
            return NormFactorDescription(name, "wc", family, "c", "transfer", int(low), int(high),
                                         subcategory="tagged W+c charm")
        if family == "A_Wc_l":
            return NormFactorDescription(name, "wc", family, "l", "charge_asymmetry", int(low), int(high),
                                         subcategory="OS, compensated in SS")
        flavour, _, sign = family.removeprefix("Norm_Wc_").partition("_")
        return NormFactorDescription(name, "wc", family, flavour, "direct_flavour", int(low), int(high),
                                     subcategory=sign or "OS and SS")
    match = _W_DIRECT.fullmatch(name)
    if match:
        category, lead_low, lead_high, sub_low, sub_high = match.groups()
        return NormFactorDescription(name, "muon_wprobe", f"Norm_W_{category}", category, "direct_pair",
                                     int(lead_low), int(lead_high), int(sub_low), int(sub_high))
    if name.startswith("Norm_We_"):
        # The same rate in the electron channel of the W probes.
        muon = describe_normfactor(name.replace("Norm_We_", "Norm_W_", 1))
        return replace(muon, name=name, topology="electron_wprobe", family=muon.family.replace("Norm_W_", "Norm_We_", 1))
    match = re.fullmatch(r"Norm_W_charm_(cl|lc)_(\d+)_(\d+)", name)
    if match:
        # Abundance of the cl (lc) pairs relative to ll, on top of the shared Norm_W_lcl; one factor per W1 pT bin.
        pair, low, high = match.groups()
        return NormFactorDescription(name, "muon_wprobe", f"Norm_W_charm_{pair}", pair, "pair_abundance",
                                     int(low), int(high), subcategory="all W2 pT bins")
    if name == "Norm_W_bb":
        # Global W bb-pair rate: every PCBT pair and W1/W2 pT cell.
        return NormFactorDescription(name, "muon_wprobe", "Norm_W_bb", "bb",
                                     "global_pair", 0, 0, subcategory="all W1/W2 pT cells")
    if name == "Norm_W_cb":
        # Global rate of the W pairs with one bottom and one charm candidate: every PCBT pair and W1/W2 pT cell.
        return NormFactorDescription(name, "muon_wprobe", "Norm_W_cb", "cb/bc",
                                     "global_pair", 0, 0, subcategory="all W1/W2 pT cells")
    match = _ZLL_DIRECT.fullmatch(name)
    if match:
        flavour, low, high, subcategory = match.groups()
        return NormFactorDescription(name, "zll", f"Norm_Zll_{flavour}", flavour, "direct_flavour",
                                     int(low), int(high), subcategory=subcategory or "")
    raise ValueError(f"Unsupported normalisation parameter {name!r}; its physics semantics must be defined before "
                     "it can be generated or diagnosed")
