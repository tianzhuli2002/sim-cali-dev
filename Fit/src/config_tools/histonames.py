"""Pure naming and sample-pattern builders for canonical config generation."""

from __future__ import annotations

from typing import Optional

from . import region_splits


CANONICAL_FLAVOURS = ("b", "c", "l")
CONFIG_FLAVOUR_NAME = {"b": "b", "c": "c", "l": "light"}
REGION_NORM_PREFIX = {
    "zll": "Norm_Zll",
}
W_PROBE_FLAVOUR_COMBOS = region_splits.W_PROBE_PAIR_FLAVOURS
W_PROBE_SAMPLE_VARIANTS = {
    # fill_line_PCBT strips the historical "x" marker from 1B sample names, so
    # generated CL-enhanced samples use the canonical two-letter combination.
    combo: (combo,) for combo in W_PROBE_FLAVOUR_COMBOS
}
ELECTRON_MLB_SPLIT_SUFFIXES = {
    "four_bin": ("mLB_0_60", "mLB_60_100", "mLB_100_150", "mLB_150_inf"),
}


def dedupe_preserve_order(items):
    seen = set()
    out = []
    for item in items:
        if item in seen:
            continue
        seen.add(item)
        out.append(item)
    return out


def check_flavour(flavour: str) -> str:
    flavour = str(flavour).strip()
    if flavour not in CANONICAL_FLAVOURS:
        raise ValueError(f"Unsupported flavour '{flavour}'")
    return flavour


def config_flavour_name(flavour: str) -> str:
    return CONFIG_FLAVOUR_NAME[check_flavour(flavour)]


def pt_label(bin_lo: int, bin_hi: int) -> str:
    return f"{bin_lo}_{bin_hi}"


def pt_suffix(bin_lo: int, bin_hi: int) -> str:
    return f"{bin_lo}{bin_hi}"


def zll_sample_pattern(
    flav_pattern: str, bin_lo: Optional[int] = None, bin_hi: Optional[int] = None
) -> str:
    """Return the unified Zll sample pattern for a flavor."""
    if bin_lo is None or bin_hi is None:
        return f"Zll_{flav_pattern}_jets*"
    return f"Zll_{flav_pattern}_jets*_{bin_lo}_{bin_hi}*"


def samples_for_zll_normfactor(
    flavour: str, bin_lo: Optional[int] = None, bin_hi: Optional[int] = None
) -> str:
    """Samples for Zll-only flavour normalization factors."""
    return zll_sample_pattern(config_flavour_name(flavour), bin_lo, bin_hi)


def zll_normfactor_name(flavour: str, bin_lo: Optional[int] = None, bin_hi: Optional[int] = None) -> str:
    flavour = check_flavour(flavour)
    name = f"{REGION_NORM_PREFIX['zll']}_{flavour}"
    if bin_lo is not None and bin_hi is not None:
        name += f"_{bin_lo}_{bin_hi}"
    return name


def samples_for_blep_normfactor(
    flavour: str,
    bin_lo: int,
    bin_hi: int,
    include_split: bool = False,
    include_fail: bool = True,
) -> str:
    """Samples for ttbar SL electron b-leptonic-probe normalization factors."""
    flav_name = config_flavour_name(flavour)
    samples = [f"{flav_name}_jets_pass_pcbt*_{bin_lo}_{bin_hi}"]
    if include_fail:
        samples.append(f"{flav_name}_jets_fail_{bin_lo}_{bin_hi}")
    if include_split:
        samples.append(f"{flav_name}_jets_fail_split_*_{bin_lo}_{bin_hi}")
    return ", ".join(samples)


def samples_for_blep_normfactor_children(
    flavour: str,
    children: tuple[tuple[int, int], ...],
    *,
    categories=(),
    include_split: bool = False,
    include_fail: bool = True,
) -> str:
    """Exact bLep NF attachments for fine pT children and WMax categories."""
    patterns = []
    suffixes = [""] if not categories else [f"_{category.token}" for category in categories]
    for low, high in children:
        for suffix in suffixes:
            flavour_name = config_flavour_name(flavour)
            patterns.append(f"{flavour_name}_jets_pass_pcbt*_{low}_{high}{suffix}")
            if include_fail:
                patterns.append(f"{flavour_name}_jets_fail_{low}_{high}{suffix}")
            if include_split:
                patterns.append(f"{flavour_name}_jets_fail_split_*_{low}_{high}{suffix}")
    return ", ".join(dedupe_preserve_order(patterns))


def samples_for_blep_mlb_normfactor(
    flavour: str,
    bin_lo: int,
    bin_hi: int,
    mlb_suffix: str,
    *,
    categories=(),
) -> str:
    """Sample owned by an electron mLB-split b-leptonic-probe NormFactor."""
    flav_name = config_flavour_name(flavour)
    suffixes = [""] if not categories else [f"_{category.token}" for category in categories]
    return ", ".join(
        f"{flav_name}_jets_fail_split_{mlb_suffix}_{bin_lo}_{bin_hi}{suffix}"
        for suffix in suffixes
    )


def samples_for_blep_mlb_normfactor_children(
    flavour: str,
    children,
    mlb_suffix: str,
    *,
    categories=(),
) -> str:
    """Exact mLB-split attachments for every constituent fine pT bin."""
    return ", ".join(
        dedupe_preserve_order(
            samples_for_blep_mlb_normfactor(
                flavour, low, high, mlb_suffix, categories=categories
            )
            for low, high in children
        )
    )


def blep_mlb_normfactor_name(flavour: str, bin_lo: int, bin_hi: int, mlb_suffix: str) -> str:
    """Name for an electron mLB-split bLep NormFactor."""
    return f"Norm_bLep_{check_flavour(flavour)}_{pt_label(bin_lo, bin_hi)}_{mlb_suffix}"


def samples_for_w_probe_normfactor(combo: str, pt1: tuple, pt2: tuple) -> str:
    """Samples for ttbar SL muon W-probe flavour-combination NormFactors."""
    if combo not in W_PROBE_SAMPLE_VARIANTS:
        raise ValueError(f"Unsupported W-probe flavour combo '{combo}'")
    probe_pt_suffix = f"{pt_suffix(pt1[0], pt1[1])}_{pt_suffix(pt2[0], pt2[1])}"
    # The one wildcard family deliberately covers ordinary, GN2 and D1c child
    # samples.  Listing child names again makes the same parameter match a
    # sample twice without changing its physical attachment domain.
    samples = [
        f"clenh_PCBT*_PCBT*_{variant}_{probe_pt_suffix}"
        for variant in W_PROBE_SAMPLE_VARIANTS[combo]
    ]
    return ", ".join(dedupe_preserve_order(samples))
