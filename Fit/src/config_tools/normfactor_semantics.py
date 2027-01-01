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
_WC = re.compile(r"^(Norm_Wc_(?:c|b)_(?:OS|SS)_(?:el|mu)|Norm_Wc_(?:cc|l)_(?:el|mu)|Norm_Wc_(?:c|l)_CR_(?:el|mu)"
                 r"|Norm_Wc_p_mu|R_Wc_b_(?:el|mu)|A_Wc_l|T_Wc_(?:c|l)|T_Wc_c_(?:90|85|77|70|65)|T_Wc_b_(?:90|85|77|70|65)|TC_Wc_c)"
                 r"_(\d+)_(\d+)$")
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
    match = re.fullmatch(r"K_W_(\d+)_(\d+)", name)
    if match:
        # Scale of the correct ll, lc and cl W pairs, all W2 pT bins; the wrong pairs compensate in every cell.
        low, high = match.groups()
        return NormFactorDescription(name, "muon_wprobe", "K_W", "correct", "pair_purity", int(low), int(high),
                                     subcategory="all W2 pT bins")
    match = re.fullmatch(r"(T_tt_l|T_W_b)_(\d+)_(\d+)", name)
    if match:
        # Constrained factor on the loose (90-85, 85-77, 77-70) SFs: light of ttbar, or bottom of the W pairs.
        family, low, high = match.groups()
        topology, flavour, what = (("global", "l", "loose light SFs of ttbar") if family == "T_tt_l" else
                                   ("muon_wprobe", "b", "loose bottom SFs of the W pairs"))
        return NormFactorDescription(name, topology, family, flavour, "transfer", int(low), int(high), subcategory=what)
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
        pt = int(low), int(high)
        if family.startswith("T_Wc_"):
            flavour, _, wp = family.removeprefix("T_Wc_").partition("_")
            jets = {"c": "single and double charm", "l": "light and prompt muon", "b": "bottom"}[flavour]
            return NormFactorDescription(name, "wc", family, flavour, "transfer", *pt,
                                         subcategory=f"tagged W+c {jets}", pcbt_wp=int(wp) if wp else None)
        if family == "TC_Wc_c":
            return NormFactorDescription(name, "wc", family, "c", "transfer", *pt,
                                         subcategory="tagged W+c single and double charm, common to the intervals")
        if family == "A_Wc_l":
            return NormFactorDescription(name, "wc", family, "l", "charge_asymmetry", *pt,
                                         subcategory="OS, compensated in SS")
        parts = family.split("_")                       # Norm|R, Wc, flavour, [OS|SS|CR|mu], [lepton]
        flavour = parts[2]
        if parts[0] == "R":
            return NormFactorDescription(name, "wc", family, flavour, "control_ratio", *pt,
                                         subcategory=f"control over signal region, {parts[3]}")
        return NormFactorDescription(name, "wc", family, flavour, "direct_flavour", *pt,
                                     subcategory=" ".join(parts[3:]))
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
