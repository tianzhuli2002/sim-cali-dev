from dataclasses import dataclass
import itertools
import re
from typing import Dict, Optional, Tuple, Union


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
ZLL_GN2_SPLIT_WP = "65"
ZLL_GN2_STATES = ("GN2lt6", "GN2ge6")
ZLL_GN2FLIP_STATES = ("GN2Fliplt6", "GN2Flipge6")
ZLL_MZJ_SPLIT_WP = "100"
ZLL_MZJ_STATES = ("MZJ_0_150", "MZJ_150_250", "MZJ_250_400", "MZJ_400_inf")
ZLL_100_GN2_SPLIT_WP = "100"
ZLL_100_GN2_STATES = ("GN2_ltm3", "GN2_m3tom1p34")
ZLL_100_GN2FLIP_STATES = ("GN2Flip_ltm3", "GN2Flip_m3tom1p34")
ZLL_FLAVOURS = ("b", "c", "l")
ZLL_GN2_TAGGERS = ("GN2v01", "GN2Flip")
ELECTRON_MLB_STATES = ("mLB_0_60", "mLB_60_100", "mLB_100_150", "mLB_150_inf")
ELECTRON_MLB_TWO_BIN_STATES = ("mLB_low", "mLB_high")
ELECTRON_100_GN2_STATES = ("GN2_ltm3", "GN2_m3tom1p34")
ELECTRON_MULT3_TWO_BIN_STATES = ("HyPERScore_low", "HyPERScore_high")
ELECTRON_MULT3_FOUR_BIN_STATES = (
    "mult3Score_0_025",
    "mult3Score_025_05",
    "mult3Score_05_075",
    "mult3Score_075_1",
)

SPLIT_HIST_LABELS = {
    "mLB_low": ("mLB", "low"),
    "mLB_high": ("mLB", "high"),
    "mLB_0_60": ("mLB", "0to60"),
    "mLB_60_100": ("mLB", "60to100"),
    "mLB_100_150": ("mLB", "100to150"),
    "mLB_150_inf": ("mLB", "150toinf"),
    "GN2lt6": ("GN2", "lt6"),
    "GN2ge6": ("GN2", "ge6"),
    "GN2_ltm3": ("GN2", "ltm3"),
    "GN2_m3tom1p34": ("GN2", "m3tom1p34"),
    "GN2Fliplt6": ("GN2Flip", "lt6"),
    "GN2Flipge6": ("GN2Flip", "ge6"),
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
        if mode in {"true", "two_bin"}:
            return ELECTRON_100_GN2_TWO_BIN_SCHEME
    if option == "electron_mult3":
        if mode == "two_bin":
            return ELECTRON_MULT3_TWO_BIN_SCHEME
        if mode == "four_bin":
            return ELECTRON_MULT3_FOUR_BIN_SCHEME
    raise ValueError(f"Unsupported {option} split mode: {mode!r}")


def active_electron_fail_split(args) -> Optional[SplitScheme]:
    enabled = []
    if getattr(args, "enable_electron_mlb_splits", False):
        enabled.append(
            _electron_scheme_for_mode(
                "electron_mlb", getattr(args, "electron_mlb_split_mode", "none")
            )
        )
    if getattr(args, "enable_electron_100_gn2_splits", False):
        enabled.append(
            _electron_scheme_for_mode(
                "electron_100wp_gn2",
                getattr(args, "electron_100_gn2_split_mode", "none"),
            )
        )
    if getattr(args, "enable_electron_mult3_splits", False):
        enabled.append(
            _electron_scheme_for_mode(
                "electron_mult3", getattr(args, "electron_mult3_split_mode", "none")
            )
        )
    enabled = [scheme for scheme in enabled if scheme is not None]
    if len(enabled) > 1:
        validate_region_split_settings(args)
    return enabled[0] if enabled else None


def active_muon_wprobe_splits(args) -> Dict[Tuple[str, str], SplitScheme]:
    if not getattr(args, "enable_muon_65wp_gn2_splits", False):
        return {}
    split_wps = getattr(args, "muon_65wp_split_wps", []) or []
    return {
        tuple(pair): MUON_65WP_GN2_SCHEME
        for pair in muon_65wp_ordered_pairs(split_wps)
    }


def _normalize_wp(wp) -> str:
    value = str(wp).strip()
    if value.upper().startswith("PCBT"):
        value = value[4:]
    return value


def active_zll_split(args, wp) -> Optional[SplitScheme]:
    wp = _normalize_wp(wp)
    tagger = normalize_zll_gn2_tagger(getattr(args, "zll_tagger", "GN2v01"))
    if wp == "65" and getattr(args, "enable_zll_65wp_gn2_splits", False):
        return ZLL_65WP_GN2FLIP_SCHEME if tagger == "GN2Flip" else ZLL_65WP_GN2_SCHEME
    if wp == "100":
        if bool(zll_mzj_specs(getattr(args, "zll_100_mzj_split_mode", "none"))):
            return ZLL_100_MZJ_SCHEME
        if bool(
            zll_100_gn2_specs(
                getattr(args, "zll_100_gn2_split_mode", "none"),
                tagger,
            )
        ):
            return ZLL_100_GN2FLIP_SCHEME if tagger == "GN2Flip" else ZLL_100_GN2_SCHEME
    return None


def electron_fail_parent_replaced(args) -> bool:
    scheme = active_electron_fail_split(args)
    return bool(scheme and scheme.replaces_parent)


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
    electron_enabled = []
    if getattr(args, "enable_electron_mlb_splits", False):
        electron_enabled.append(_enabled_split_text(args, "electron_mlb", "electron_mlb_split_mode"))
    if getattr(args, "enable_electron_100_gn2_splits", False):
        electron_enabled.append(
            _enabled_split_text(args, "electron_100wp_gn2", "electron_100_gn2_split_mode")
        )
    if getattr(args, "enable_electron_mult3_splits", False):
        electron_enabled.append(_enabled_split_text(args, "electron_mult3", "electron_mult3_split_mode"))
    electron_enabled = [item for item in electron_enabled if item]
    if len(electron_enabled) > 1:
        raise ValueError(
            "Only one electron fail/PCBT100 split can be active at once. "
            f"Enabled: {', '.join(electron_enabled)}. "
            "Choose one split variable unless a true 2D split is implemented."
        )

    if getattr(args, "enable_zll_100_mzj_splits", False) and getattr(
        args, "enable_zll_100_gn2_splits", False
    ):
        raise ValueError(
            "Only one Zll PCBT100 split can be active at once. "
            "Enabled: zll_100_mzj and zll_100_gn2. "
            "Choose one split variable unless a true 2D split is implemented."
        )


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
