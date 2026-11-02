from __future__ import annotations

from dataclasses import dataclass
import itertools
import re
from typing import Dict, Optional, Tuple, Union
import math


NumberOrText = Union[str, float]


@dataclass(frozen=True)
class SplitBin:
    key: str
    hist_suffix: str
    label: str
    low: Optional[NumberOrText] = None
    high: Optional[NumberOrText] = None


@dataclass(frozen=True)
class SplitScheme:
    key: str
    family: str
    variable: str
    bins: Tuple[SplitBin, ...]
    replaces_parent: bool = True


MUON_65WP_REFERENCE_WP = "65"
MUON_65WP_ALLOWED_OTHER_WPS = ("100", "90", "85", "77", "70")
MUON_65WP_GN2_STATES = ("GN2lt6", "GN2ge6")
MUON_65WP_GN2_ND_OUTPUT_STATES = {
    "GN2lt6": "GN2_lt6",
    "GN2ge6": "GN2_ge6",
    "GN2_lt6": "GN2_lt6",
    "GN2_ge6": "GN2_ge6",
}
W_PROBE_PAIR_FLAVOURS = ("ll", "lc", "cl", "cc", "lb", "bl", "cb", "bc", "bb")
SCORE_CATEGORY_STATES = ("low", "high", "invalid")
ZLL_GN2_SPLIT_WP = "65"
ZLL_GN2_STATES = ("GN2lt3p5", "GN2ge3p5")
ZLL_GN2_INVALID_STATES = ("GN2invalid3p5",)
ZLL_HIER3_RAW_GN2_THRESHOLD = 3.5
ZLL_HIER3_CATEGORIES = ("RAW_HIGH", "RAW_LOW_C_HIGH", "RAW_LOW_C_LOW")
ZLL_GN2FLIP_STATES = ("GN2Fliplt3p5", "GN2Flipge3p5")
ZLL_MZJ_SPLIT_WP = "100"
ZLL_MZJ_STATES = ("MZJ_0_150", "MZJ_150_250", "MZJ_250_400", "MZJ_400_inf")
ZLL_100_GN2_SPLIT_WP = "100"
ZLL_100_GN2_STATES = ("GN2_ltm3", "GN2_m3tom1p34")
ZLL_100_GN2FLIP_STATES = ("GN2Flip_ltm3", "GN2Flip_m3tom1p34")
ZLL_FLAVOURS = ("b", "c", "l")
ZLL_GN2_TAGGERS = ("GN2v01", "GN2Flip")
# The physical PCBT parent and the auxiliary discriminant are deliberately
# distinct concepts.  Both maintained response coordinates carry the nominal
# GN2 c_vs_light score, but their PCBT ranks are not interchangeable.
ZLL_AUXILIARY_SCORE_CAPABILITIES = {
    "GN2v01": frozenset(("c_vs_light",)),
    "GN2Flip": frozenset(("c_vs_light",)),
}
ELECTRON_MLB_STATES = ("mLB_0_60", "mLB_60_100", "mLB_100_150", "mLB_150_inf")
ELECTRON_MLB_TWO_BIN_STATES = ("mLB_low", "mLB_high")
ELECTRON_100_GN2_STATES = ("GN2_ltm3", "GN2_m3tom1p34")
ELECTRON_100_GN2_HIGH = -1.34
ELECTRON_100_GN2_AXIS_LOW = -9.0
ELECTRON_100_GN2_AXIS_STEP = 0.2
ELECTRON_MULT3_TWO_BIN_STATES = ("HyPERScore_low", "HyPERScore_high")
ELECTRON_MULT3_FOUR_BIN_STATES = (
    "mult3Score_0_025",
    "mult3Score_025_05",
    "mult3Score_05_075",
    "mult3Score_075_1",
)
from selection_catalogue import (
    BLEP_SCORE_PCBT_PARENTS,
    blep_score_category_tokens as catalogue_blep_score_category_tokens,
    blep_score_histoname as catalogue_blep_score_histoname,
    require_blep_parent,
    require_selection,
    score_category_tokens as catalogue_score_category_tokens,
    wmax_partition_categories,
    wprobe_score_label,
    score_fold_low_token,
    ZLL_PCBT_INTERVALS,
)

BLEP_SCORE_PARENTS = BLEP_SCORE_PCBT_PARENTS

SPLIT_HIST_LABELS = {
    "mLB_low": ("mLB", "low"),
    "mLB_high": ("mLB", "high"),
    "mLB_0_60": ("mLB", "0to60"),
    "mLB_60_100": ("mLB", "60to100"),
    "mLB_100_150": ("mLB", "100to150"),
    "mLB_150_inf": ("mLB", "150toinf"),
    "GN2lt6": ("GN2", "lt6"),
    "GN2ge6": ("GN2", "ge6"),
    "GN2lt3p5": ("GN2", "lt3p5"),
    "GN2ge3p5": ("GN2", "ge3p5"),
    "GN2invalid3p5": ("GN2", "invalid3p5"),
    "GN2_ltm3": ("GN2", "ltm3"),
    "GN2_m3tom1p34": ("GN2", "m3tom1p34"),
    "GN2Fliplt6": ("GN2Flip", "lt6"),
    "GN2Flipge6": ("GN2Flip", "ge6"),
    "GN2Fliplt3p5": ("GN2Flip", "lt3p5"),
    "GN2Flipge3p5": ("GN2Flip", "ge3p5"),
    "GN2Flip_ltm3": ("GN2Flip", "ltm3"),
    "GN2Flip_m3tom1p34": ("GN2Flip", "m3tom1p34"),
    "MZJ_0_150": ("MZJ", "0to150"),
    "MZJ_150_250": ("MZJ", "150to250"),
    "MZJ_250_400": ("MZJ", "250to400"),
    "MZJ_400_inf": ("MZJ", "400toinf"),
    "HyPERScore_low": ("HyPERScore", "low"),
    "HyPERScore_high": ("HyPERScore", "high"),
    "mult3Score_0_025": ("mult3Score", "0to025"),
    "mult3Score_025_05": ("mult3Score", "025to05"),
    "mult3Score_05_075": ("mult3Score", "05to075"),
    "mult3Score_075_1": ("mult3Score", "075to1"),
}


def normalize_ttbar_b_enh_sel(value: str) -> str:
    return require_selection(value, fit_approved=True).token


def apply_ttbar_b_enh_selection(value: str, token: str) -> str:
    """Map one Fit-approved token onto an exact ROOT or TREx logical name."""
    selection = require_selection(token, fit_approved=True)
    if "Electron_basic_final_HyPER_B" in value:
        if selection.token == "base":
            return value
        # Split histogram references contain the ROOT region in both the
        # directory and object name; both must select the derived region.
        return value.replace("Electron_basic_final_HyPER_B", selection.root_region)
    # Keep TREx logical region identities independent of the selected
    # electron ROOT source.  The selection token changes histogram routing,
    # not the statistical-model region names.
    return value


def active_ttbar_b_enh_partition(args):
    """Return the optional exhaustive WMax partition for the valid Base sample."""
    wps = tuple(getattr(args, "ttbar_b_enh_partition_wps", ()) or ())
    return wmax_partition_categories(wps) if wps else ()


def category_root_region(value: str, category) -> str:
    """Route a base electron ROOT name to one directly projected category."""
    stem = "Electron_basic_final_HyPER_B"
    if stem not in value:
        return value
    return value.replace(stem, f"{stem}_{category.root_region_suffix}")


def category_logical_region(value: str, category) -> str:
    """Keep TREx region identities distinct while retaining shared parameters."""
    return f"{value}_{category.token}"


def blep_partition_keeps_region(args, region: str, category) -> bool:
    """An optional score replacement consumes its parent only in the selected WMax cells."""
    score = blep_score_split(args)
    scope = score.wmax_categories if score else ()
    if not scope:
        return True
    if region.startswith("B_ENHANCED_SCORE_"):
        return category.token in scope
    match = re.match(r"B_ENHANCED_PASSPCBT(\d+)_", region)
    return not (match and match[1] in score.parents and category.token in scope)


ELECTRON_MLB_TWO_BIN_SCHEME = SplitScheme(
    key="electron_mlb_two_bin",
    family="electron_fail",
    variable="mLB",
    bins=(
        SplitBin("mLB_low", "mLB_low", "mBL low"),
        SplitBin("mLB_high", "mLB_high", "mBL high"),
    ),
)

ELECTRON_MLB_FOUR_BIN_SCHEME = SplitScheme(
    key="electron_mlb_four_bin",
    family="electron_fail",
    variable="mLB",
    bins=(
        SplitBin("mLB_0_60", "mLB_0to60", "mBL [0,60]", 0.0, 60.0),
        SplitBin("mLB_60_100", "mLB_60to100", "mBL [60,100]", 60.0, 100.0),
        SplitBin("mLB_100_150", "mLB_100to150", "mBL [100,150]", 100.0, 150.0),
        SplitBin("mLB_150_inf", "mLB_150toinf", "mBL > 150", 150.0, None),
    ),
)

ELECTRON_100_GN2_TWO_BIN_SCHEME = SplitScheme(
    key="electron_100wp_gn2_two_bin",
    family="electron_fail",
    variable="raw_GN2",
    bins=(
        SplitBin("GN2_ltm3", "GN2_ltm3", "GN2 < -3", None, -3.0),
        SplitBin("GN2_m3tom1p34", "GN2_m3tom1p34", "-3 < GN2 < -1.34", -3.0, -1.34),
    ),
)


def _score_token(value: float) -> str:
    text = f"{abs(value):g}".replace(".", "p")
    return ("m" if value < 0 else "p") + text


def validate_electron_100_gn2_cuts(cuts) -> None:
    for cut in cuts:
        if not (ELECTRON_100_GN2_AXIS_LOW < cut < ELECTRON_100_GN2_HIGH):
            raise ValueError(
                "ttbar_electron_100wp_gn2_cuts edge "
                f"{cut:g} lies outside PCBT100-90 ({ELECTRON_100_GN2_AXIS_LOW:g}, "
                f"{ELECTRON_100_GN2_HIGH:g})"
            )
        coordinate = (cut - ELECTRON_100_GN2_AXIS_LOW) / ELECTRON_100_GN2_AXIS_STEP
        if not math.isclose(coordinate, round(coordinate), abs_tol=1.0e-10):
            raise ValueError(
                "ttbar_electron_100wp_gn2_cuts edge "
                f"{cut:g} is not an exact live parent-axis edge (spacing 0.2)"
            )


def electron_100_gn2_scheme(cuts) -> SplitScheme:
    cuts = tuple(float(cut) for cut in cuts)
    validate_electron_100_gn2_cuts(cuts)
    boundaries = (None,) + cuts + (ELECTRON_100_GN2_HIGH,)
    bins = []
    for low, high in zip(boundaries, boundaries[1:]):
        if low is None:
            label = f"lt{_score_token(high)}"
        else:
            label = f"{_score_token(low)}to{_score_token(high)}"
        bins.append(
            SplitBin(f"GN2_{label}", f"GN2_{label}", f"GN2 [{low}, {high})", low, high)
        )
    return SplitScheme(
        key="electron_100wp_gn2_custom",
        family="electron_fail",
        variable="raw_GN2",
        bins=tuple(bins),
    )

ELECTRON_MULT3_TWO_BIN_SCHEME = SplitScheme(
    key="electron_mult3_two_bin",
    family="electron_fail",
    variable="HyPERScore",
    bins=tuple(SplitBin(state, state, state) for state in ELECTRON_MULT3_TWO_BIN_STATES),
)

ELECTRON_MULT3_FOUR_BIN_SCHEME = SplitScheme(
    key="electron_mult3_four_bin",
    family="electron_fail",
    variable="mult3Score",
    bins=tuple(SplitBin(state, state, state) for state in ELECTRON_MULT3_FOUR_BIN_STATES),
)

MUON_65WP_GN2_SCHEME = SplitScheme(
    key="muon_65wp_gn2_two_bin",
    family="muon_wprobe",
    variable="GN2",
    bins=(
        SplitBin("GN2lt6", "GN2_lt6", "GN2 < 6"),
        SplitBin("GN2ge6", "GN2_ge6", "GN2 >= 6"),
    ),
)

ZLL_65WP_GN2_SCHEME = SplitScheme(
    key="zll_65wp_gn2_two_bin",
    family="zll_PCBT65",
    variable="GN2",
    bins=tuple(SplitBin(state, state, state) for state in ZLL_GN2_STATES),
)

ZLL_65WP_GN2FLIP_SCHEME = SplitScheme(
    key="zll_65wp_gn2flip_two_bin",
    family="zll_PCBT65",
    variable="GN2Flip",
    bins=tuple(SplitBin(state, state, state) for state in ZLL_GN2FLIP_STATES),
)

ZLL_100_MZJ_SCHEME = SplitScheme(
    key="zll_100_mzj_four_bin",
    family="zll_PCBT100",
    variable="mZJ",
    bins=tuple(SplitBin(state, state, state) for state in ZLL_MZJ_STATES),
)

ZLL_100_GN2_SCHEME = SplitScheme(
    key="zll_100_gn2_two_bin",
    family="zll_PCBT100",
    variable="raw_GN2",
    bins=tuple(SplitBin(state, state, state) for state in ZLL_100_GN2_STATES),
)

ZLL_100_GN2FLIP_SCHEME = SplitScheme(
    key="zll_100_gn2flip_two_bin",
    family="zll_PCBT100",
    variable="raw_GN2Flip",
    bins=tuple(SplitBin(state, state, state) for state in ZLL_100_GN2FLIP_STATES),
)


def _tokens(value) -> list[str]:
    if value is None:
        return []
    if isinstance(value, str):
        return [
            token.strip()
            for token in value.replace("|", ",").split(",")
            if token.strip()
        ]
    return [str(token).strip() for token in value if str(token).strip()]


def _is_enabled(value) -> bool:
    return str(value or "").strip().lower() not in {"", "off", "false", "none"}


def _electron_scheme_for_mode(option: str, mode: str) -> Optional[SplitScheme]:
    mode = str(mode or "none").strip().lower()
    if mode in {"", "off", "false", "none"}:
        return None
    if option == "electron_mlb":
        if mode == "two_bin":
            return ELECTRON_MLB_TWO_BIN_SCHEME
        if mode == "four_bin":
            return ELECTRON_MLB_FOUR_BIN_SCHEME
    if option == "electron_100wp_gn2":
        if mode == "custom":
            raise ValueError("custom electron GN2 scheme requires explicit cuts")
        if mode in {"true", "two_bin"}:
            return ELECTRON_100_GN2_TWO_BIN_SCHEME
    if option == "electron_mult3":
        if mode == "two_bin":
            return ELECTRON_MULT3_TWO_BIN_SCHEME
        if mode == "four_bin":
            return ELECTRON_MULT3_FOUR_BIN_SCHEME
    raise ValueError(f"Unsupported {option} split mode: {mode!r}")


def active_electron_fail_split(args) -> Optional[SplitScheme]:
    return _electron_scheme_for_mode("electron_mlb", args.electron_fail90_mlb)


def active_muon_wprobe_splits(args) -> Dict[Tuple[str, str], SplitScheme]:
    return {
        tuple(pair.split("x", 1)): MUON_65WP_GN2_SCHEME
        for pair in args.wprobe_gn2_pairs
    }


def _normalize_wp(wp) -> str:
    value = str(wp).strip()
    if value.upper().startswith("PCBT"):
        value = value[4:]
    return value


def active_zll_split(args, wp) -> Optional[SplitScheme]:
    # Historical static Zll GN2/mZJ split controls are no longer Fit settings.
    return None


def electron_fail_parent_replaced(args) -> bool:
    scheme = active_electron_fail_split(args)
    return bool(scheme and scheme.replaces_parent)


def blep_score_split(args):
    """Return the optional generic bLep observation split settings."""
    return getattr(args, "blep_score_split", None)


def blep_score_parent_replaced(args, wp: str) -> bool:
    settings = blep_score_split(args)
    if not settings:
        return False
    parent = require_blep_parent(str(wp))
    return parent in settings.parents


def electron_parent_replaced(args, wp: str) -> bool:
    """Whether an exclusive bLep PCBT parent is represented by child templates."""
    return (
        blep_score_parent_replaced(args, wp)
        or (str(wp) == "100" and electron_fail_parent_replaced(args))
    )


def muon_parent_replaced(args, wp1, wp2) -> bool:
    return (_normalize_wp(wp1), _normalize_wp(wp2)) in active_muon_wprobe_splits(args)


def zll_parent_replaced(args, wp) -> bool:
    scheme = active_zll_split(args, wp)
    return bool(scheme and scheme.replaces_parent)


def _enabled_split_text(args, key: str, mode_attr: str) -> Optional[str]:
    value = getattr(args, mode_attr, "none")
    if _is_enabled(value):
        return f"{key}={value}"
    return None


def validate_region_split_settings(args) -> None:
    active_electron_fail_split(args)
    active_ttbar_b_enh_partition(args)
    settings = blep_score_split(args)
    if settings:
        for parent in settings.parents:
            require_blep_parent(parent)


def electron_fail_split_sample_suffix(split_bin: SplitBin) -> str:
    return split_bin.key


def electron_fail_split_region_suffix(split_bin: SplitBin) -> str:
    return split_bin.key


def split_hist_suffix(split_bin: SplitBin) -> str:
    return split_bin.hist_suffix


def normalize_muon_65wp_split_wps(value) -> list[str]:
    """Return ordered non-65 PCBT WPs for the 65WP raw-GN2 split.

    Accepted tokens are ``all``, bare non-65 WPs kept for existing settings,
    or order-agnostic pair tokens such as ``PCBT65_PCBT100``. The fit-ready
    split is only defined for exactly one W probe in PCBTWP65 and the other
    probe in one configured looser PCBT bin.
    """
    tokens = _tokens(value)
    if not tokens:
        return []

    allowed = set(MUON_65WP_ALLOWED_OTHER_WPS)
    normalised = []
    for token in tokens:
        token = token.strip()
        lower_token = token.lower()
        if lower_token == "all":
            normalised.extend(MUON_65WP_ALLOWED_OTHER_WPS)
            continue
        pair_match = re.fullmatch(r"PCBT(?P<w1>\d+)_PCBT(?P<w2>\d+)", token, flags=re.IGNORECASE)
        if pair_match:
            w1 = pair_match.group("w1")
            w2 = pair_match.group("w2")
            if w1 == w2 or MUON_65WP_REFERENCE_WP not in {w1, w2}:
                raise ValueError(
                    "region_splits.muon_65wp_gn2 pair tokens must have exactly "
                    "one PCBT65 side, for example PCBT65_PCBT100"
                )
            other = w2 if w1 == MUON_65WP_REFERENCE_WP else w1
            if other not in allowed:
                allowed_text = ", ".join(
                    f"PCBT65_PCBT{wp}" for wp in MUON_65WP_ALLOWED_OTHER_WPS
                )
                raise ValueError(
                    f"Unsupported region_splits.muon_65wp_gn2 pair '{token}'. "
                    f"Allowed pairings: {allowed_text}"
                )
            normalised.append(other)
            continue
        if token == MUON_65WP_REFERENCE_WP:
            raise ValueError(
                "region_splits.muon_65wp_gn2 does not support PCBT65_PCBT65; "
                "list pairings like PCBT65_PCBT100 or use all"
            )
        if token not in allowed:
            allowed_text = ", ".join(
                ("all",)
                + tuple(f"PCBT65_PCBT{wp}" for wp in MUON_65WP_ALLOWED_OTHER_WPS)
            )
            raise ValueError(
                f"Unsupported region_splits.muon_65wp_gn2 token '{token}'. "
                f"Allowed values: {allowed_text}"
            )
        normalised.append(token)

    return list(dict.fromkeys(normalised))


def muon_65wp_ordered_pairs(wps) -> list[tuple[str, str]]:
    pairs = []
    for wp in normalize_muon_65wp_split_wps(wps):
        pairs.append((MUON_65WP_REFERENCE_WP, wp))
        pairs.append((wp, MUON_65WP_REFERENCE_WP))
    return pairs


def is_active_muon_65wp_split_pair(w1_wp: str, w2_wp: str, split_wps) -> bool:
    """Return true when a parent W-probe pairing is replaced by GN2 splits."""
    w1_wp = str(w1_wp)
    w2_wp = str(w2_wp)
    if w1_wp == w2_wp:
        return False
    active_other_wps = set(normalize_muon_65wp_split_wps(split_wps))
    return (
        (w1_wp == MUON_65WP_REFERENCE_WP and w2_wp in active_other_wps)
        or (w2_wp == MUON_65WP_REFERENCE_WP and w1_wp in active_other_wps)
    )


def muon_65wp_gn2_specs(enabled: bool, wps) -> list[tuple[str, str, str, str]]:
    # TREx region/sample labels keep the historical GN2lt6/GN2ge6 state
    # tokens, but HistoNames are rendered against canonical ND parent-region
    # outputs via muon_histoname().
    if not enabled:
        return []
    return [
        (w1_wp, w2_wp, state, pair)
        for w1_wp, w2_wp in muon_65wp_ordered_pairs(wps)
        for state in MUON_65WP_GN2_STATES
        for pair in W_PROBE_PAIR_FLAVOURS
    ]


def compact_pt_label(pt_pair: tuple[int, int]) -> str:
    return f"{int(pt_pair[0])}{int(pt_pair[1])}"


def w_probe_pt_pairs_from_jet_pt(jet_pt: dict) -> list[tuple[tuple[int, int], tuple[int, int]]]:
    """Return W1/W2 pT pairs in the existing CL-enhanced sample order."""
    pairs = []
    for pT_perm in itertools.combinations_with_replacement(jet_pt.keys(), 2):
        w1_pt = tuple(jet_pt[pT_perm[1]])
        w2_pt = tuple(jet_pt[pT_perm[0]])
        pairs.append((w1_pt, w2_pt))
    return pairs


def split_variable_for_order(w1_wp: str, w2_wp: str) -> str:
    w1_wp = str(w1_wp)
    w2_wp = str(w2_wp)
    if w1_wp == MUON_65WP_REFERENCE_WP and w2_wp != MUON_65WP_REFERENCE_WP:
        return "probe_W1_HyPER_GN2_NOSYS"
    if w2_wp == MUON_65WP_REFERENCE_WP and w1_wp != MUON_65WP_REFERENCE_WP:
        return "probe_W2_HyPER_GN2_NOSYS"
    raise ValueError(
        f"Muon 65WP GN2 split requires exactly one PCBTWP65 side, got {w1_wp}/{w2_wp}"
    )


def fastframes_muon_region_suffix(w1_wp: str, w2_wp: str, state: str, pair: str) -> str:
    return f"PCBTWP{w1_wp}_PCBTWP{w2_wp}_{state}_{pair}"


def fastframes_muon_region_name(reco_alg: str, w1_wp: str, w2_wp: str, state: str, pair: str) -> str:
    return (
        f"Muon_basic_final_{reco_alg}_B_"
        f"{fastframes_muon_region_suffix(w1_wp, w2_wp, state, pair)}"
    )


def fastframes_muon_parent_region_suffix(w1_wp: str, w2_wp: str, pair: str | None = None) -> str:
    suffix = f"PCBTWP{w1_wp}_PCBTWP{w2_wp}"
    if pair:
        suffix = f"{suffix}_{pair}"
    return suffix


def fastframes_muon_parent_region_name(
    reco_alg: str,
    w1_wp: str,
    w2_wp: str,
    pair: str | None = None,
) -> str:
    return (
        f"Muon_basic_final_{reco_alg}_B_"
        f"{fastframes_muon_parent_region_suffix(w1_wp, w2_wp, pair)}"
    )


def muon_nd_output_state(state: str) -> str:
    try:
        return MUON_65WP_GN2_ND_OUTPUT_STATES[state]
    except KeyError as exc:
        raise ValueError(f"Unsupported muon GN2 split state for ND output: {state!r}") from exc


def trex_muon_region_name(
    w1_wp: str, w2_wp: str, state: str, w1_pt: tuple[int, int], w2_pt: tuple[int, int]
) -> str:
    return (
        f"CL_ENHANCED_PCBT{w1_wp}_PCBT{w2_wp}_{state}_"
        f"{int(w1_pt[0])}_{int(w1_pt[1])}_{int(w2_pt[0])}_{int(w2_pt[1])}"
    )


def compact_muon_sample_name(
    w1_wp: str,
    w2_wp: str,
    state: str,
    pair: str,
    w1_pt: tuple[int, int],
    w2_pt: tuple[int, int],
) -> str:
    return (
        f"clenh_PCBT{w1_wp}_PCBT{w2_wp}_{state}_{pair}_"
        f"{compact_pt_label(w1_pt)}_{compact_pt_label(w2_pt)}"
    )


def wprobe_d1c_pairs(args) -> tuple[tuple[str, str], ...]:
    """Backward-compatible name for the selected W-score parent pairs."""
    return wprobe_score_pairs(args)


def wprobe_score_pairs(args) -> tuple[tuple[str, str], ...]:
    """Return ordered parent pairs for the selected W score family."""
    settings = getattr(
        args, "wprobe_score_split", getattr(args, "wprobe_d1c_split", None)
    )
    if not settings:
        return ()
    return tuple(tuple(token.split("x", 1)) for token in settings.parents)


def score_categories(prefix: str, settings) -> tuple[str, ...]:
    if prefix == "D1c":
        label = wprobe_score_label(getattr(settings, "score", "d1c_max"))
    else:
        label = prefix
    edges = getattr(settings, "edges", ()) or (
        () if getattr(settings, "threshold", None) is None
        else (settings.threshold,)
    )
    return catalogue_score_category_tokens(
        label, getattr(settings, "mode", "binary"), edges
    )


def wprobe_d1c_categories(args) -> tuple[str, ...]:
    """Backward-compatible name for selected W-score categories."""
    return wprobe_score_categories(args)


def wprobe_score_categories(args) -> tuple[str, ...]:
    """Render categories for the selected explicit W score variant."""
    settings = getattr(
        args, "wprobe_score_split", getattr(args, "wprobe_d1c_split", None)
    )
    return score_categories("D1c", settings) if settings else ()


def blep_score_categories(args) -> tuple[str, ...]:
    settings = blep_score_split(args)
    if not settings:
        return ()
    categories = catalogue_blep_score_category_tokens(
        settings.score, settings.mode, settings.category_edges
    )
    if settings.invalid == "omit_if_zero":
        return tuple(
            category for category in categories
            if "_invalid_" not in f"_{category}_"
        )
    return categories


def blep_score_mlb_bins(args, wp: str):
    if str(wp) != "100":
        return (None,)
    scheme = active_electron_fail_split(args)
    return tuple(scheme.bins) if scheme else (None,)


def blep_score_trex_region_name(
    args, wp: str, category: str, pt: tuple[int, int], mlb_suffix: str | None = None,
) -> str:
    if not blep_score_parent_replaced(args, wp):
        raise ValueError(f"bLep score split is not active for PCBT{wp}")
    if any(character in category for character in "/\\{}[]()"):
        raise ValueError(f"Unsupported bLep score category {category!r}")
    suffix = "inclusive" if mlb_suffix is None else str(mlb_suffix)
    return (
        f"B_ENHANCED_SCORE_PCBT{str(wp)}_{category}_{suffix}_"
        f"{int(pt[0])}_{int(pt[1])}"
    )


def blep_score_histoname(
    args, wp: str, category: str, flavour: str | None,
    pt: tuple[int, int], mlb_suffix: str | None = None,
) -> str:
    settings = blep_score_split(args)
    if not settings:
        raise ValueError("bLep score split is disabled")
    mlb_label = None
    if mlb_suffix is not None:
        scheme = active_electron_fail_split(args)
        if scheme is None:
            raise ValueError("An mLB child was requested while mLB splitting is disabled")
        mlb_label = next(
            split_bin.hist_suffix.removeprefix("mLB_")
            for split_bin in scheme.bins
            if split_bin.key == mlb_suffix
        )
    return catalogue_blep_score_histoname(
        args.reco_alg,
        args.ttbar_b_enh_sel,
        wp,
        category,
        flavour,
        pt,
        mlb_label,
    )


def zll_score_categories(args) -> tuple[str, ...]:
    settings = args.zll_score_split
    if not settings:
        return ()
    categories = score_categories("C", settings)
    if settings.invalid == "omit_if_zero":
        return tuple(
            category for category in categories
            if "_invalid_" not in f"_{category}_"
        )
    if settings.invalid == "separate":
        return categories
    if settings.invalid == "fold_low":
        if settings.mode != "binary":
            raise ValueError("Zll invalid=fold_low requires mode=binary")
        return (score_fold_low_token("C", settings.category_edges), categories[1])
    raise ValueError(f"Unsupported Zll invalid policy {settings.invalid!r}")


def zll_raw_gn2_split(args):
    """Return the optional PCBT65 raw nominal-GN2 split settings."""
    return getattr(args, "zll_raw_gn2_split", None)


def zll_raw_gn2_categories(args) -> tuple[str, ...]:
    settings = zll_raw_gn2_split(args)
    if not settings:
        return ()
    threshold = settings.threshold
    token = f"{abs(float(threshold)):g}".replace(".", "p")
    prefix = "GN2"
    categories = (f"{prefix}lt{token}", f"{prefix}ge{token}")
    if settings.invalid == "separate":
        categories += (f"{prefix}invalid{token}",)
    elif settings.invalid != "omit_if_zero":
        raise ValueError(
            f"Unsupported Zll raw-GN2 invalid policy {settings.invalid!r}"
        )
    return categories


def zll_raw_gn2_trex_region_name(category: str, pt: tuple[int, int]) -> str:
    if not category or any(character in category for character in "/\\{}[]()"):
        raise ValueError(f"Unsupported Zll raw-GN2 category {category!r}")
    return f"Zll_PASSPCBT65_RAWGN2_{category}_{int(pt[0])}_{int(pt[1])}"


def zll_raw_gn2_parent_replaced(args, wp: str, pt: tuple[int, int]) -> bool:
    settings = zll_raw_gn2_split(args)
    if not settings or str(wp) != "65":
        return False
    return not settings.pt_bins or tuple(map(int, pt)) in settings.pt_bins


def zll_raw_gn2_state_for_category(args, category: str) -> tuple[str, str]:
    settings = zll_raw_gn2_split(args)
    if not settings:
        raise ValueError("Zll raw-GN2 split is disabled")
    token = f"{abs(float(settings.threshold)):g}".replace(".", "p")
    expected = {
        f"GN2lt{token}": "low",
        f"GN2ge{token}": "high",
        f"GN2invalid{token}": "invalid",
    }
    try:
        return expected[category], token
    except KeyError as exc:
        raise ValueError(f"Unknown Zll raw-GN2 category {category!r}") from exc


def zll_raw_gn2_region_name(
    args, category: str, pt: tuple[int, int], flavour: str | None = None,
) -> str:
    if not zll_raw_gn2_parent_replaced(args, "65", pt):
        raise ValueError(f"Raw-GN2 split is not active for Zll pT bin {pt}")
    region = (
        f"Zll_basic_final_{normalize_zll_gn2_tagger(getattr(args, 'zll_parent_tagger', 'GN2v01'))}"
        "_passPCBTWP65_pcbt65_raw_gn2"
    )
    if flavour:
        region += f"_{flavour}"
    return region


def zll_raw_gn2_sample_name(
    args, flavour: str, category: str, pt: tuple[int, int],
) -> str:
    sample_flavour = {"l": "light", "c": "c", "b": "b", "data": "data"}[flavour]
    return f"Zll_{sample_flavour}_jets_pass_pcbt65_{category}_{int(pt[0])}_{int(pt[1])}"


def zll_component_sample_name(sample_name: str, component: str) -> str:
    """Name a Zll primary/background sample block in composition trials."""
    if component not in {"source", "background"}:
        raise ValueError(f"Unsupported Zll sample component {component!r}")
    name = str(sample_name)
    if not name.startswith("Zll_") or name.startswith(("Zll_source_", "Zll_background_")):
        raise ValueError(f"Cannot apply Zll component to sample name {name!r}")
    return f"Zll_{component}_" + name[len("Zll_"):]


def zll_raw_gn2_histoname(
    args, category: str, flavour: str | None, pt: tuple[int, int],
) -> str:
    region = zll_raw_gn2_region_name(args, category, pt, flavour)
    return (
        f"pTSplits/{region}/jet1_SV_mass_pt{int(pt[0])}to{int(pt[1])}_"
        f"{category}_pcbt65_raw_gn2_{region}"
    )


def zll_hier3_split(args):
    """Return the named, joint PCBT65 HIER3 region model, when enabled."""
    return getattr(args, "zll_hier3_split", None)


def zll_hier3_categories(args) -> tuple[str, ...]:
    return ZLL_HIER3_CATEGORIES if zll_hier3_split(args) else ()


def zll_hier3_parent_replaced(args, wp: str, pt: tuple[int, int]) -> bool:
    settings = zll_hier3_split(args)
    return bool(
        settings
        and str(wp) == "65"
        and (not settings.pt_bins or tuple(map(int, pt)) in settings.pt_bins)
    )


def zll_hier3_trex_region_name(category: str, pt: tuple[int, int]) -> str:
    if category not in ZLL_HIER3_CATEGORIES:
        raise ValueError(f"Unknown Zll HIER3 category {category!r}")
    return f"Zll_HIER3_{category}_{int(pt[0])}_{int(pt[1])}"


def zll_hier3_sample_name(flavour: str, category: str, pt: tuple[int, int]) -> str:
    if category not in ZLL_HIER3_CATEGORIES:
        raise ValueError(f"Unknown Zll HIER3 category {category!r}")
    sample_flavour = {"b": "b", "c": "c", "l": "light", "data": "data"}.get(flavour)
    if sample_flavour is None:
        raise ValueError(f"Unknown Zll HIER3 flavour {flavour!r}")
    return (
        f"Zll_{sample_flavour}_jets_pass_pcbt65_HIER3_{category}_"
        f"{int(pt[0])}_{int(pt[1])}"
    )


def zll_hier3_histoname(category: str, flavour: str | None, pt: tuple[int, int]) -> str:
    if category not in ZLL_HIER3_CATEGORIES:
        raise ValueError(f"Unknown Zll HIER3 category {category!r}")
    suffix = f"_{flavour}" if flavour in {"b", "c", "l"} else ""
    return (
        f"pTSplits/ZllCalibrationJoint65/jet1_SV_mass_pt"
        f"{int(pt[0])}to{int(pt[1])}_{category}{suffix}"
    )


def wprobe_d1c_parent_replaced(args, w1_wp: str, w2_wp: str) -> bool:
    return wprobe_score_parent_replaced(args, w1_wp, w2_wp)


def wprobe_score_parent_replaced(args, w1_wp: str, w2_wp: str) -> bool:
    return (str(w1_wp), str(w2_wp)) in wprobe_score_pairs(args)


def trex_wprobe_d1c_region_name(
    w1_wp: str, w2_wp: str, category: str,
    w1_pt: tuple[int, int], w2_pt: tuple[int, int],
) -> str:
    if not category or any(character in category for character in "/\\{}[]()"):
        raise ValueError(f"Unsupported W-probe score category {category!r}")
    return (
        f"CL_ENHANCED_PCBT{w1_wp}_PCBT{w2_wp}_{category}_"
        f"{int(w1_pt[0])}_{int(w1_pt[1])}_{int(w2_pt[0])}_{int(w2_pt[1])}"
    )


def trex_wprobe_score_region_name(
    w1_wp: str, w2_wp: str, category: str,
    w1_pt: tuple[int, int], w2_pt: tuple[int, int],
) -> str:
    """Name a W-score region; the category carries score/mode identity."""
    return trex_wprobe_d1c_region_name(w1_wp, w2_wp, category, w1_pt, w2_pt)


def compact_wprobe_d1c_sample_name(
    w1_wp: str, w2_wp: str, category: str, pair: str,
    w1_pt: tuple[int, int], w2_pt: tuple[int, int],
) -> str:
    if not category or any(character in category for character in "/\\{}[]()"):
        raise ValueError(f"Unsupported W-probe score category {category!r}")
    return (
        f"clenh_PCBT{w1_wp}_PCBT{w2_wp}_{category}_{pair}_"
        f"{compact_pt_label(w1_pt)}_{compact_pt_label(w2_pt)}"
    )


def compact_wprobe_score_sample_name(
    w1_wp: str, w2_wp: str, category: str, pair: str,
    w1_pt: tuple[int, int], w2_pt: tuple[int, int],
) -> str:
    return compact_wprobe_d1c_sample_name(
        w1_wp, w2_wp, category, pair, w1_pt, w2_pt
    )


def wprobe_d1c_histoname(
    reco_alg: str, w1_wp: str, w2_wp: str, category: str,
    pair: str | None, w1_pt: tuple[int, int], w2_pt: tuple[int, int],
) -> str:
    region = fastframes_muon_parent_region_name(reco_alg, w1_wp, w2_wp, pair)
    return (
        f"pTSplits/{region}/average_SV_mass_Wjets_HyPER_"
        f"ptW1_{int(w1_pt[0])}to{int(w1_pt[1])}_"
        f"ptW2_{int(w2_pt[0])}to{int(w2_pt[1])}_{category}_{region}"
    )


def wprobe_score_histoname(
    reco_alg: str, w1_wp: str, w2_wp: str, category: str,
    pair: str | None, w1_pt: tuple[int, int], w2_pt: tuple[int, int],
) -> str:
    return wprobe_d1c_histoname(
        reco_alg, w1_wp, w2_wp, category, pair, w1_pt, w2_pt
    )


def muon_histoname(
    reco_alg: str,
    w1_wp: str,
    w2_wp: str,
    state: str,
    pair: str | None,
    w1_pt: tuple[int, int],
    w2_pt: tuple[int, int],
    variable: str = "average_SV_mass_Wjets_HyPER",
) -> str:
    region = fastframes_muon_parent_region_name(reco_alg, w1_wp, w2_wp, pair)
    nd_state = muon_nd_output_state(state)
    return (
        f"pTSplits/{region}/"
        f"{variable}_ptW1_{int(w1_pt[0])}to{int(w1_pt[1])}_"
        f"ptW2_{int(w2_pt[0])}to{int(w2_pt[1])}_{nd_state}_{region}"
    )


def normalize_zll_gn2_tagger(tagger: str | None) -> str:
    value = str(tagger or "GN2v01").strip()
    if value not in ZLL_GN2_TAGGERS:
        raise ValueError(
            f"Unsupported Zll GN2 tagger {tagger!r}; allowed values: "
            + ", ".join(ZLL_GN2_TAGGERS)
        )
    return value


def require_zll_auxiliary_score(tagger: str | None, score: str) -> str:
    """Validate one auxiliary score against an explicit physical response.

    This is a capability contract, not an implication that GN2v01 and
    GN2Flip PCBT bins have the same physical coordinate.  A caller selects the
    PCBT parent through ``tagger`` and may then ask for an independently
    stored nominal-GN2 score only when that parent supports it.
    """
    response = normalize_zll_gn2_tagger(tagger)
    if score not in ZLL_AUXILIARY_SCORE_CAPABILITIES[response]:
        raise ValueError(
            f"Zll response {response} has no supported auxiliary score "
            f"{score!r}; supported scores: "
            + ", ".join(sorted(ZLL_AUXILIARY_SCORE_CAPABILITIES[response]))
        )
    return response


def zll_gn2_specs(enabled: bool, tagger: str | None = "GN2v01") -> list[str]:
    if not enabled:
        return []
    if normalize_zll_gn2_tagger(tagger) == "GN2Flip":
        return list(ZLL_GN2FLIP_STATES)
    return list(ZLL_GN2_STATES)


def zll_mzj_specs(mode: str) -> list[str]:
    mode = str(mode).strip().lower()
    if mode in {"off", "false", "none", ""}:
        return []
    if mode != "four_bin":
        raise ValueError(f"Unsupported Zll MZJ split mode: {mode!r}")
    return list(ZLL_MZJ_STATES)


def zll_100_gn2_specs(mode: str, tagger: str | None = "GN2v01") -> list[str]:
    mode = str(mode).strip().lower()
    if mode in {"off", "false", "none", ""}:
        return []
    if mode == "true":
        mode = "two_bin"
    if mode != "two_bin":
        raise ValueError(f"Unsupported Zll PCBT100 GN2 split mode: {mode!r}")
    if normalize_zll_gn2_tagger(tagger) == "GN2Flip":
        return list(ZLL_100_GN2FLIP_STATES)
    return list(ZLL_100_GN2_STATES)


def is_zll_gn2_split_region(name: str) -> bool:
    states = ZLL_GN2_STATES + ZLL_GN2FLIP_STATES + ZLL_100_GN2_STATES + ZLL_100_GN2FLIP_STATES
    return any(f"_{state}_" in f"{name}_" for state in states)


def is_zll_mzj_split_region(name: str) -> bool:
    return any(f"_{state}_" in f"{name}_" for state in ZLL_MZJ_STATES)


def parent_zll_region_replaced_by_split(wp: str, args) -> bool:
    return zll_parent_replaced(args, wp)


def zll_score_parent_replaced(args, parent: str, pt: tuple[int, int]) -> bool:
    settings = args.zll_score_split
    # Fit sample/region fillers use the compact ``PCBT90`` token, while the
    # score configuration is deliberately written with the physical interval
    # label ``90-85``.  Resolve that representation at this boundary so a
    # score split replaces the ordinary parent everywhere, not only in the
    # yield-contract code that already uses interval labels.
    parent_token = str(parent)
    if parent_token == "FAILWP90":
        parent_token = "100-90"
    elif parent_token.startswith("PCBT"):
        wp = parent_token.removeprefix("PCBT")
        matches = [item.label for item in ZLL_PCBT_INTERVALS if str(item.pass_wp) == wp]
        if len(matches) == 1:
            parent_token = matches[0]
    return bool(
        settings
        and parent_token in settings.parents
        and (not settings.pt_bins or tuple(map(int, pt)) in settings.pt_bins)
    )


def zll_score_parent_wp(parent: str) -> tuple[str, bool]:
    from selection_catalogue import require_zll_pcbt_interval

    interval = require_zll_pcbt_interval(parent)
    return str(interval.pass_wp), interval.fit_token == "FAILWP90"


def zll_score_region_name(parent: str, category: str, pt: tuple[int, int]) -> str:
    safe_parent = parent.replace("-", "_")
    return f"Zll_SCORE_{safe_parent}_{category}_{int(pt[0])}_{int(pt[1])}"


def zll_score_sample_name(flavour: str, parent: str, category: str, pt: tuple[int, int]) -> str:
    sample_flavour = {"l": "light", "c": "c", "b": "b", "data": "data"}[flavour]
    wp, _ = zll_score_parent_wp(parent)
    # 100-90 is stored in the established passPCBTWP100 parent.  Its score
    # children keep that storage/sample identity; zll_score_parent_wp() is
    # what selects AntiSF rather than an ordinary PCBT100 SF attachment.
    return (
        f"Zll_{sample_flavour}_jets_pass_pcbt{wp}_"
        f"{int(pt[0])}_{int(pt[1])}_{category}"
    )


def zll_score_histoname(
    args, parent: str, category: str, flavour: str | None, pt: tuple[int, int]
) -> str:
    wp, fail = zll_score_parent_wp(parent)
    # The configured tagger names the physical PCBT response; category is the
    # independent nominal-GN2 c_vs_light subdivision.
    tagger = require_zll_auxiliary_score(
        getattr(args, "zll_parent_tagger", "GN2Flip"), "c_vs_light"
    )
    state = "pass"
    region = f"Zll_basic_final_{tagger}_{state}PCBTWP{wp}"
    if flavour:
        region += f"_{flavour}"
    return (
        f"pTSplits/{region}/jet1_SV_mass_pt{int(pt[0])}to{int(pt[1])}_"
        f"{category}_{region}"
    )


def fastframes_zll_region_name(
    wp: str,
    state: str,
    flavour: str | None = None,
    tagger: str | None = "GN2v01",
) -> str:
    tagger = normalize_zll_gn2_tagger(tagger)
    region = f"Zll_basic_final_{tagger}_passPCBTWP{wp}"
    if state:
        region = f"{region}_{state}"
    if flavour:
        region = f"{region}_{flavour}"
    return region


def trex_zll_region_name(wp: str, state: str, pt: tuple[int, int]) -> str:
    return f"Zll_PASSPCBT{wp}_{state}_{int(pt[0])}_{int(pt[1])}"


def compact_zll_sample_name(
    flavour: str, wp: str, state: str, pt: tuple[int, int]
) -> str:
    flavour_name = {"b": "b", "c": "c", "l": "light", "data": "data"}[flavour]
    return f"Zll_{flavour_name}_jets_pass_pcbt{wp}_{state}_{int(pt[0])}_{int(pt[1])}"


def zll_histoname(
    wp: str,
    state: str,
    flavour: str | None,
    pt: tuple[int, int],
    variable: str = "jet1_SV_mass",
    tagger: str | None = "GN2v01",
) -> str:
    region = fastframes_zll_region_name(wp, "", flavour, tagger).rstrip("_")
    split_name, split_label = SPLIT_HIST_LABELS[state]
    return (
        f"pTSplits/{region}/"
        f"{variable}_pt{int(pt[0])}to{int(pt[1])}_{split_name}_{split_label}_{region}"
    )


def electron_100_gn2_specs(mode: str) -> list[str]:
    mode = str(mode).strip().lower()
    if mode in {"off", "false", "none", ""}:
        return []
    if mode == "true":
        mode = "two_bin"
    if mode != "two_bin":
        raise ValueError(f"Unsupported electron PCBT100 GN2 split mode: {mode!r}")
    return list(ELECTRON_100_GN2_STATES)


def electron_split_histoname(
    reco_alg: str,
    state: str,
    flavour: str | None,
    pt: tuple[int, int],
    variable: str = "jet_bLep_SV_mass",
) -> str:
    region = f"Electron_basic_final_{reco_alg}_B_passPCBTWP100"
    if flavour:
        region = f"{region}_{flavour}"
    split_name, split_label = SPLIT_HIST_LABELS[state]
    return (
        f"pTSplits/{region}/"
        f"{variable}_pt{int(pt[0])}to{int(pt[1])}_{split_name}_{split_label}_{region}"
    )


def tagged_mlb_active(args, wp, pt):
    """Experimental tagged replacement; universal SF and parent NF are inherited."""
    return (str(wp) in getattr(args, "tagged_mlb_parents", ())
            and tuple(map(int, pt)) in getattr(args, "tagged_mlb_pt_bins", ()))


def tagged_mlb_sample(flavour, wp, split_bin, pt):
    flavour = "light" if flavour == "l" else flavour
    return f"{flavour}_jets_pass_pcbt{wp}_{split_bin.key}_{pt[0]}_{pt[1]}"


def tagged_mlb_region(wp, split_bin, pt):
    return f"B_ENHANCED_SPLIT_PCBT{wp}_{split_bin.key}_{pt[0]}_{pt[1]}"


def tagged_mlb_histoname(args, wp, split_bin, flavour, pt):
    return apply_ttbar_b_enh_selection(
        electron_split_histoname(args.reco_alg, split_bin.key, flavour, pt)
        .replace("passPCBTWP100", f"passPCBTWP{wp}"), args.ttbar_b_enh_sel)
