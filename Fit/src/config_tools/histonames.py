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
    flav_pattern: str, bin_lo: Optional[int] = None, bin_hi: Optional[int] = None,
    component: str | None = None,
) -> str:
    """Return the unified Zll sample pattern for a flavor."""
    prefix = f"Zll_{component}_" if component else "Zll_"
    if component not in {None, "source", "background"}:
        raise ValueError(f"Unsupported Zll sample component {component!r}")
    if bin_lo is None or bin_hi is None:
        return f"{prefix}{flav_pattern}_jets*"
    return f"{prefix}{flav_pattern}_jets*_{bin_lo}_{bin_hi}*"


def samples_for_zll_normfactor(
    flavour: str, bin_lo: Optional[int] = None, bin_hi: Optional[int] = None,
    component: str | None = None,
) -> str:
    """Samples for Zll-only flavour normalization factors."""
    return zll_sample_pattern(config_flavour_name(flavour), bin_lo, bin_hi, component)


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
    pass_parents: tuple[str, ...] | None = None,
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

            # A broad ``pass_pcbt*`` selector also matches score children such
            # as ``pass_pcbt90_CvsB_low_*``. Once a physical pass parent is
            # replaced by score children, enumerate only the surviving
            # unsplit pass parents here. The replaced parent is attached
            # separately through its exact low/high/invalid score children.
            if pass_parents is None:
                patterns.append(
                    f"{flavour_name}_jets_pass_pcbt*_{low}_{high}{suffix}"
                )
            else:
                patterns.extend(
                    f"{flavour_name}_jets_pass_pcbt{str(parent)}_{low}_{high}{suffix}"
                    for parent in pass_parents
                )

            if include_fail:
                patterns.append(f"{flavour_name}_jets_fail_{low}_{high}{suffix}")
            if include_split:
                patterns.append(f"{flavour_name}_jets_fail_split_*_{low}_{high}{suffix}")
    return ", ".join(dedupe_preserve_order(patterns))


def samples_for_blep_score_normfactor_children(
    flavour: str,
    children: tuple[tuple[int, int], ...],
    parents: tuple[str, ...],
    categories: tuple[str, ...],
    mlb_suffixes: tuple[str, ...] = (),
    wmax_categories=(),
) -> str:
    """Attach one physical bLep NF to every configured score child.

    The score category is an observation split, so it changes the sample
    pattern but never the NormFactor name.  PCBT100 uses the existing fail
    stem; when mLB is active its score children carry the mLB child between
    ``fail_split`` and the score category.
    """
    flavour_name = config_flavour_name(flavour)
    patterns = []
    wmax_suffixes = [""] if not wmax_categories else [
        f"_{category.token}" for category in wmax_categories
    ]
    for low, high in children:
        for parent in parents:
            parent = str(parent)
            for category in categories:
                for wmax_suffix in wmax_suffixes:
                    if parent == "100":
                        if mlb_suffixes:
                            patterns.extend(
                                f"{flavour_name}_jets_fail_split_{mlb}_{category}_{low}_{high}{wmax_suffix}"
                                for mlb in mlb_suffixes
                            )
                        else:
                            patterns.append(
                                f"{flavour_name}_jets_fail_{category}_{low}_{high}{wmax_suffix}"
                            )
                    else:
                        patterns.append(
                            f"{flavour_name}_jets_pass_pcbt{parent}_{category}_{low}_{high}{wmax_suffix}"
                        )
    return ", ".join(dedupe_preserve_order(patterns))


def samples_for_blep_mlb_normfactor(
    flavour: str,
    bin_lo: int,
    bin_hi: int,
    mlb_suffix: str,
    *,
    categories=(),
    score_categories=(),
) -> str:
    """Sample owned by an electron mLB-split b-leptonic-probe NormFactor."""
    flav_name = config_flavour_name(flavour)
    suffixes = [""] if not categories else [f"_{category.token}" for category in categories]
    patterns = [
        f"{flav_name}_jets_fail_split_{mlb_suffix}_{bin_lo}_{bin_hi}{suffix}"
        for suffix in suffixes
    ]
    patterns.extend(
        f"{flav_name}_jets_fail_split_{mlb_suffix}_{category}_{bin_lo}_{bin_hi}"
        for category in score_categories
    )
    return ", ".join(dedupe_preserve_order(patterns))


def samples_for_blep_mlb_normfactor_children(
    flavour: str,
    children,
    mlb_suffix: str,
    *,
    categories=(),
    score_categories=(),
) -> str:
    """Exact mLB-split attachments for every constituent fine pT bin."""
    return ", ".join(
        dedupe_preserve_order(
            samples_for_blep_mlb_normfactor(
                flavour, low, high, mlb_suffix,
                categories=categories, score_categories=score_categories,
            )
            for low, high in children
        )
    )


def blep_mlb_normfactor_name(flavour: str, bin_lo: int, bin_hi: int, mlb_suffix: str) -> str:
    """Name for an electron mLB-split bLep NormFactor."""
    return f"Norm_bLep_{check_flavour(flavour)}_{pt_label(bin_lo, bin_hi)}_{mlb_suffix}"


def blep_score_sample_name(
    flavour: str,
    working_point: str | int,
    category: str,
    pt: tuple[int, int],
    mlb: str | None = None,
) -> str:
    """Canonical Fit sample name for one bLep score child.

    PCBT100 is the untagged exclusive parent and therefore uses the existing
    ``fail`` stem.  All tighter intervals retain their ordinary pass stem;
    only the configured parent is replaced by score children.
    """
    sample_flavour = {
        "b": "b", "c": "c", "l": "light", "data": "data",
    }.get(str(flavour))
    if sample_flavour is None:
        raise ValueError(f"Unsupported bLep sample flavour {flavour!r}")
    if not category or any(character in category for character in "/\\{}[]()"):
        raise ValueError(f"Unsupported bLep score category {category!r}")
    wp = str(working_point)
    stem = (
        f"{sample_flavour}_jets_fail" if wp == "100"
        else f"{sample_flavour}_jets_pass_pcbt{wp}"
    )
    if mlb is not None:
        stem += f"_split_{mlb}"
    return f"{stem}_{category}_{int(pt[0])}_{int(pt[1])}"


def blep_score_histoname(
    args,
    working_point: str | int,
    category: str,
    flavour: str | None,
    pt: tuple[int, int],
    mlb: str | None = None,
) -> str:
    """Canonical ROOT histogram path for one bLep score child."""
    path = region_splits.blep_score_histoname(
        args, str(working_point), category, flavour, pt, mlb
    )
    # The maintained score production publishes Base crossed with WMax90.
    # WAnti90 is exactly its rank-zero A90 cell, even in a no-complement fit.
    # Keep the logical selected-region identity and route only the ROOT input.
    settings = region_splits.blep_score_split(args)
    if (args.ttbar_b_enh_sel == "WAnti90" and settings.score == "cvsb"
            and not region_splits.active_ttbar_b_enh_partition(args)):
        path = path.replace(
            "Electron_basic_final_HyPER_B_WAnti90",
            "Electron_basic_final_HyPER_B_WMax2_lt_WP90",
        )
    return path


def samples_for_w_probe_normfactor(combo: str, pt1: tuple, pt2: tuple) -> str:
    """Samples for ttbar SL muon W-probe flavour-combination NormFactors."""
    if combo not in W_PROBE_SAMPLE_VARIANTS:
        raise ValueError(f"Unsupported W-probe flavour combo '{combo}'")
    probe_pt_suffix = f"{pt_suffix(pt1[0], pt1[1])}_{pt_suffix(pt2[0], pt2[1])}"
    # The second PCBT wildcard intentionally spans the optional raw-GN2 or
    # charm-score category, so one physical flavour pattern covers ordinary,
    # raw-GN2 and score-child samples without duplicate attachments.
    samples = [
        f"clenh_PCBT*_PCBT*_{variant}_{probe_pt_suffix}"
        for variant in W_PROBE_SAMPLE_VARIANTS[combo]
    ]
    return ", ".join(dedupe_preserve_order(samples))
