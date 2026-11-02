"""Small catalogue of finite calibration selection conventions.

Postprocess consumes the explicit cuts below.  Fit consumes only the token,
label and ROOT/logical region names.  Score comparisons are strict and all
non-finite values fail selection.
"""

from __future__ import annotations

from dataclasses import dataclass
from decimal import Decimal, InvalidOperation
import math
from types import MappingProxyType


BASE_ROOT_REGION = "Electron_basic_final_HyPER_B"
# Raw-score boundaries used by the maintained reconstructed-W anti-tag
# catalogue.  Keep this as the single source for both postprocessing and Fit
# category rendering; the integer WP labels are not histogram coordinates.
WMAX_WP_THRESHOLDS = {"90": -1.34, "85": -0.378, "77": 0.844}
PCBT_WORKING_POINTS = ("90", "85", "77", "70", "65")

# max_W_HyPER_GN2_WP_rank is monotonic in b-likeness.  The -1 sentinel is
# deliberately outside the diagnostic Base population and is reported as an
# invalid assignment rather than folded into a physical selection.
WMAX_VALID_RANKS = (0, 1, 2, 3)
WMAX_RANK_LABELS = MappingProxyType({
    -1: "invalid W assignment",
    0: "both W jets fail WP90",
    1: "passes WP90 only",
    2: "passes WP85",
    3: "passes WP77",
})


@dataclass(frozen=True)
class DiagnosticSelection:
    token: str
    label: str
    selection_key: str
    ranks: tuple[int, ...]
    complement: str | None
    order: int
    fit_approved: bool
    output_token: str

    def accepts_rank(self, rank: int | float) -> bool:
        return int(round(float(rank))) in self.ranks


DIAGNOSTIC_SELECTIONS = MappingProxyType({
    "Base": DiagnosticSelection(
        "Base", "Base", "base", WMAX_VALID_RANKS,
        None, 0, True, "Base",
    ),
    "WAnti90": DiagnosticSelection(
        "WAnti90", "WAnti90", "WAnti90", (0,),
        "WAnti90Complement", 1, True, "WAnti90",
    ),
    "WAnti90Complement": DiagnosticSelection(
        "WAnti90Complement", "Base minus WAnti90", "base", (1, 2, 3),
        "WAnti90", 2, False, "WAnti90Complement",
    ),
})


# The physical Zll calibration rank is selected by the physical tagger:
# jet_Zll_probe_GN2Flip_pcbt_rank for GN2Flip or
# jet_Zll_probe_GN2_pcbt_rank for direct nominal GN2. Both are evaluated at
# the same canonical probe index as pT/SV mass/truth flavour. Ranks 1--6 are
# the exclusive physical intervals below. The first interval is the positive
# passPCBTWP100 selection; failPCBTWP90 is a broad complement and must never
# be substituted for it.
ZLL_PCBT_VALID_RANKS = (1, 2, 3, 4, 5, 6)


@dataclass(frozen=True)
class PcbtInterval:
    label: str
    rank: int
    pass_wp: int
    fit_token: str

    def fastframes_region(self, tagger: str, flavour: str = "") -> str:
        suffix = f"_{flavour}" if flavour else ""
        return f"Zll_basic_final_{tagger}_passPCBTWP{self.pass_wp}{suffix}"


ZLL_PCBT_INTERVALS = (
    PcbtInterval("100-90", 1, 100, "FAILWP90"),
    PcbtInterval("90-85", 2, 90, "PCBT90"),
    PcbtInterval("85-77", 3, 85, "PCBT85"),
    PcbtInterval("77-70", 4, 77, "PCBT77"),
    PcbtInterval("70-65", 5, 70, "PCBT70"),
    PcbtInterval("65-0", 6, 65, "PCBT65"),
)
ZLL_PCBT_BY_LABEL = MappingProxyType({item.label: item for item in ZLL_PCBT_INTERVALS})
ZLL_PCBT_BY_RANK = MappingProxyType({item.rank: item for item in ZLL_PCBT_INTERVALS})
ZLL_PCBT_RANK_LABELS = MappingProxyType({
    rank: item.label for rank, item in ZLL_PCBT_BY_RANK.items()
})
PCBT_INTERVAL_ORDER = tuple(item.label for item in ZLL_PCBT_INTERVALS)
PCBT_INTERVAL_DISPLAY_LABELS = MappingProxyType({
    item.label: "PCBT " + item.label.replace("-", "–")
    for item in ZLL_PCBT_INTERVALS
})
PCBT_THRESHOLD_TO_INTERVAL = MappingProxyType({
    str(item.pass_wp): item.label for item in ZLL_PCBT_INTERVALS
})


def pt_interval_display_label(low: int | float, high: int | float, *, unit: bool = False) -> str:
    """Format one half-open pT interval with the suite-wide GeV convention."""
    lower, upper = float(low), float(high)
    if not (lower >= 0 and upper > lower):
        raise ValueError(f"Invalid pT interval [{low}, {high})")

    def number(value: float) -> str:
        return str(int(value)) if value.is_integer() else f"{value:g}"

    label = f"{number(lower)}\N{EN DASH}{number(upper)}"
    return f"{label} GeV" if unit else label
GENERATOR_DISPLAY_NAMES = MappingProxyType({
    "sherpa": "Sherpa",
    "powheg_pythia": "Powheg+Pythia",
    "powheg_herwig": "Powheg+Herwig",
    "madgraph_pythia": "MadGraph+Pythia",
    "madgraph": "MadGraph",
})
FLAVOUR_DISPLAY_NAMES = MappingProxyType({
    "b": "bottom", "bottom": "bottom",
    "c": "charm", "charm": "charm",
    "l": "light", "light": "light",
})
TOPOLOGY_DISPLAY_NAMES = MappingProxyType({
    "ttbar_blep": "ttbar electron bLep",
    "ttbar_wprobe": "ttbar muon W-probe",
    "zll": "Zll",
    "ttbar": "ttbar",
})


def pcbt_interval_display_label(value: str | int) -> str:
    """Return the canonical exclusive PCBT interval label for a rank/WP."""
    text = str(value).strip().replace("–", "-").replace("—", "-")
    if text.lower().startswith("pcbt"):
        text = text[4:].strip().lstrip("_- ")
    if text in PCBT_INTERVAL_DISPLAY_LABELS:
        return PCBT_INTERVAL_DISPLAY_LABELS[text]
    interval = PCBT_THRESHOLD_TO_INTERVAL.get(text)
    if interval is None:
        raise ValueError(f"Unknown PCBT interval or working point: {value!r}")
    return PCBT_INTERVAL_DISPLAY_LABELS[interval]


def public_parameter_display_name(name: str) -> str:
    """Map maintained renderer identifiers to concise public parameter names."""
    import re

    if name.startswith("Norm_bLep_"):
        return re.sub(r"^Norm_bLep_([bcl])_", r"BlepRate_\1_", name)
    if name.startswith("WAntiMigration_"):
        return name.replace("WAntiMigration_", "BlepWAnti90Transfer_", 1)
    if name.startswith("Norm_W_recoPair_lead"):
        match = re.fullmatch(r"Norm_W_recoPair_lead(\d+)_(\d+)_sub(\d+)_(\d+)", name)
        if match:
            return f"WProbeRate_{match[1]}_{match[2]}x{match[3]}_{match[4]}"
    if name.startswith("Ratio_W_1c_c"):
        return name.replace("Ratio_W_1c_c", "WProbeOneCharmRatio_", 1)
    return name
# Physical Zll response coordinates.  Auxiliary GN2v01 probability variables
# are shared by both choices; only this selected rank axis defines a physical
# calibration interval.
ZLL_PHYSICAL_TAGGERS = ("GN2Flip", "GN2v01")
ZLL_PHYSICAL_RANK_AXES = MappingProxyType({
    "GN2Flip": "jet_Zll_probe_GN2Flip_pcbt_rank",
    "GN2v01": "jet_Zll_probe_GN2_pcbt_rank",
})


def require_zll_physical_tagger(value: str) -> str:
    token = str(value).strip()
    if token not in ZLL_PHYSICAL_TAGGERS:
        raise ValueError(
            f"Unknown Zll physical tagger {value!r}; expected "
            + ", ".join(ZLL_PHYSICAL_TAGGERS)
        )
    return token


ZLL_NATIVE_PT_INTERVALS = ((20, 50), (50, 100), (100, 150), (150, 300))
ZLL_SCORE_AXIS_STEP = 0.02
# The signed nominal-GN2v01 b discriminant is stored on the shared Zll parent
# with this explicit regular axis.  The 3.5 development boundary is therefore
# an exact stored edge, rather than a split of already-projected templates.
ZLL_RAW_GN2_AXIS_LOW = -30.0
ZLL_RAW_GN2_AXIS_HIGH = 30.0
ZLL_RAW_GN2_AXIS_STEP = 0.1

# FastFrames stores W charm scores on this exact [0, 1] grid.  Fit and
# Postprocess import the same rule instead of rounding thresholds locally.
W_PROBE_SCORE_AXIS_LOW = 0.0
W_PROBE_SCORE_AXIS_HIGH = 1.0
W_PROBE_SCORE_AXIS_STEP = 0.025
W_PROBE_SCORE_TOKENS = (
    "d1c_max", "exact1c", "exact1c_vs_ll", "ordered_c_vs_light",
)
W_PROBE_SCORE_LABELS = MappingProxyType({
    "d1c_max": "D1c",
    "exact1c": "Exact1c",
    "exact1c_vs_ll": "Exact1cVsLl",
    "ordered_c_vs_light": "OrderedCvsLight",
})

# The electron bLep score parent is a joint FastFrames diagnostic parent.  Its
# CvsB axis is deliberately kept separate from the W-probe score catalogue so
# a W threshold can never be reused accidentally for a different physical
# response coordinate.
BLEP_SCORE_AXIS_LOW = 0.0
BLEP_SCORE_AXIS_HIGH = 1.0
BLEP_SCORE_AXIS_STEP = 0.025
BLEP_SCORE_TOKENS = ("cvsb",)
BLEP_SCORE_LABELS = MappingProxyType({"cvsb": "CvsB"})
BLEP_SCORE_PCBT_PARENTS = ("100", *PCBT_WORKING_POINTS)

# D1c is defined only in these ordered initial W-jet PCBT domains.  The order
# is physical (W1,W2); 100x90 and 90x100 are deliberately distinct.
D1C_PARENT_PAIRS = (
    "100x100", "100x90", "90x100", "100x85", "85x100",
    "90x90", "90x85", "85x90", "85x85", "100x77", "77x100",
)

# Ordered W-probe pairs for which the PCBT65-side raw GN2 discriminant is
# retained by MuonCalibrationRawGN2{Truth}Parent.  This is a production
# capability catalogue; individual Fit settings choose a subset.
RAW_GN2_PARENT_PAIRS = tuple(
    pair
    for other in ("100", "90", "85", "77", "70")
    for pair in (f"65x{other}", f"{other}x65")
)


def require_zll_pcbt_interval(label: str) -> PcbtInterval:
    try:
        return ZLL_PCBT_BY_LABEL[str(label).strip()]
    except KeyError as exc:
        raise ValueError(
            f"Unknown Zll PCBT interval {label!r}; expected "
            + ", ".join(ZLL_PCBT_BY_LABEL)
        ) from exc


def zll_pcbt_interval_labels(labels) -> tuple[str, ...]:
    """Resolve explicit Zll PCBT labels, accepting the single ``all`` token."""
    values = tuple(str(label).strip() for label in labels)
    if values == ("all",):
        return tuple(item.label for item in ZLL_PCBT_INTERVALS)
    if "all" in values:
        raise ValueError("Zll PCBT interval token 'all' cannot be combined with explicit labels")
    for value in values:
        require_zll_pcbt_interval(value)
    return values


def require_zll_raw_gn2_edge(value: float | str, *, interior: bool = True) -> float:
    """Validate one exact edge of the stored nominal-GN2 raw b axis."""
    try:
        edge = Decimal(str(value))
        low = Decimal(str(ZLL_RAW_GN2_AXIS_LOW))
        high = Decimal(str(ZLL_RAW_GN2_AXIS_HIGH))
        step = Decimal(str(ZLL_RAW_GN2_AXIS_STEP))
    except InvalidOperation as exc:
        raise ValueError(f"Invalid Zll raw-GN2 boundary {value!r}") from exc
    if not edge.is_finite() or edge < low or edge > high or (interior and edge in {low, high}):
        domain = f"({low},{high})" if interior else f"[{low},{high}]"
        raise ValueError(f"Zll raw-GN2 boundary {value!r} is outside {domain}")
    if (edge - low) / step != ((edge - low) / step).to_integral_value():
        raise ValueError(
            f"Zll raw-GN2 boundary {value!r} is not an exact "
            f"{ZLL_RAW_GN2_AXIS_STEP:g} stored-parent edge"
        )
    return float(edge)


def require_d1c_parent_pair(label: str) -> str:
    value = str(label).strip()
    if value not in D1C_PARENT_PAIRS:
        raise ValueError(
            f"Unknown D1c parent pair {label!r}; expected "
            + ", ".join(D1C_PARENT_PAIRS)
        )
    return value


def require_raw_gn2_parent_pair(label: str) -> str:
    value = str(label).strip()
    if value not in RAW_GN2_PARENT_PAIRS:
        raise ValueError(
            f"Unknown raw-GN2 parent pair {label!r}; expected "
            + ", ".join(RAW_GN2_PARENT_PAIRS)
        )
    return value


def require_wprobe_score_parent_pair(score: str, label: str) -> str:
    """Validate rich score capability separately from the PCBT65 raw split.

    The rich joint parent retains all ordered scores in the original scalar
    scope plus the C65 pilot orientations. Ordered CvsLight also preserves its
    previously supported PCBT65 orientations. Raw-GN2 discriminator scope is
    unchanged.
    """
    token = require_wprobe_score(score)
    allowed = tuple(dict.fromkeys(D1C_PARENT_PAIRS + (
        RAW_GN2_PARENT_PAIRS if token == "ordered_c_vs_light"
        else ("100x65", "65x100"))))
    value = str(label).strip()
    if value not in allowed:
        raise ValueError(f"Unsupported {token} parent pair {label!r}; expected "
                         + ", ".join(allowed))
    return value


def require_wprobe_score(token: str) -> str:
    value = str(token).strip()
    if value not in W_PROBE_SCORE_TOKENS:
        raise ValueError(
            f"Unknown W-probe score {token!r}; expected "
            + ", ".join(W_PROBE_SCORE_TOKENS)
        )
    return value


def require_wprobe_score_edge(value: float | str, *, interior: bool = True) -> float:
    """Validate one exact FastFrames W-score boundary without rounding it."""
    try:
        edge = Decimal(str(value))
        step = Decimal(str(W_PROBE_SCORE_AXIS_STEP))
    except InvalidOperation as exc:
        raise ValueError(f"Invalid W-probe score boundary {value!r}") from exc
    if not edge.is_finite():
        raise ValueError(f"W-probe score boundary must be finite, got {value!r}")
    low = Decimal(str(W_PROBE_SCORE_AXIS_LOW))
    high = Decimal(str(W_PROBE_SCORE_AXIS_HIGH))
    if edge < low or edge > high or (interior and edge in {low, high}):
        domain = "(0,1)" if interior else "[0,1]"
        raise ValueError(f"W-probe score boundary {value!r} is outside {domain}")
    index = edge / step
    if index != index.to_integral_value():
        raise ValueError(
            f"W-probe score boundary {value!r} is not an exact "
            f"{W_PROBE_SCORE_AXIS_STEP:g} FastFrames edge"
        )
    return float(edge)


def require_blep_score(token: str) -> str:
    value = str(token).strip()
    if value not in BLEP_SCORE_TOKENS:
        raise ValueError(
            f"Unknown bLep score {token!r}; expected "
            + ", ".join(BLEP_SCORE_TOKENS)
        )
    return value


def require_blep_parent(value: str | int) -> str:
    token = str(value).strip()
    if token not in BLEP_SCORE_PCBT_PARENTS:
        raise ValueError(
            f"Unknown bLep PCBT parent {value!r}; expected "
            + ", ".join(BLEP_SCORE_PCBT_PARENTS)
        )
    return token


def require_blep_score_edge(value: float | str, *, interior: bool = True) -> float:
    """Validate one exact edge of the joint bLep CvsB source axis."""
    try:
        edge = Decimal(str(value))
        step = Decimal(str(BLEP_SCORE_AXIS_STEP))
    except InvalidOperation as exc:
        raise ValueError(f"Invalid bLep score boundary {value!r}") from exc
    low = Decimal(str(BLEP_SCORE_AXIS_LOW))
    high = Decimal(str(BLEP_SCORE_AXIS_HIGH))
    if not edge.is_finite() or edge < low or edge > high or (
        interior and edge in {low, high}
    ):
        domain = "(0,1)" if interior else "[0,1]"
        raise ValueError(f"bLep score boundary {value!r} is outside {domain}")
    index = (edge - low) / step
    if index != index.to_integral_value():
        raise ValueError(
            f"bLep score boundary {value!r} is not an exact "
            f"{BLEP_SCORE_AXIS_STEP:g} FastFrames edge"
        )
    return float(edge)


def wprobe_score_label(token: str) -> str:
    return W_PROBE_SCORE_LABELS[require_wprobe_score(token)]


def blep_score_label(token: str) -> str:
    return BLEP_SCORE_LABELS[require_blep_score(token)]


def require_zll_score_edge(value: float | str, *, interior: bool = True) -> float:
    """Validate one exact Zll c-vs-light parent-axis boundary."""
    try:
        edge = Decimal(str(value))
        step = Decimal(str(ZLL_SCORE_AXIS_STEP))
    except InvalidOperation as exc:
        raise ValueError(f"Invalid Zll score boundary {value!r}") from exc
    low = Decimal("0")
    high = Decimal("1")
    if not edge.is_finite() or edge < low or edge > high or (interior and edge in {low, high}):
        domain = "(0,1)" if interior else "[0,1]"
        raise ValueError(f"Zll score boundary {value!r} is outside {domain}")
    if edge / step != (edge / step).to_integral_value():
        raise ValueError(
            f"Zll score boundary {value!r} is not an exact "
            f"{ZLL_SCORE_AXIS_STEP:g} parent-axis edge"
        )
    return float(edge)


def score_category_tokens(label: str, mode: str, edges: tuple[float, ...]) -> tuple[str, ...]:
    """Render deterministic physical child tokens for an explicit score cut."""
    if mode not in {"binary", "multi_bin", "ordered", "ordered_count"}:
        raise ValueError(f"Unsupported score category mode {mode!r}")
    edge_tokens = tuple(score_threshold_token(edge) for edge in edges)
    suffix = "_".join(edge_tokens)
    if mode == "binary":
        return (f"{label}_low_{suffix}", f"{label}_high_{suffix}", f"{label}_invalid_{suffix}")
    if mode == "multi_bin":
        return tuple(
            f"{label}_bin{index}_{suffix}" for index in range(len(edges) + 1)
        ) + (f"{label}_invalid_{suffix}",)
    if mode == "ordered_count":
        if len(edges) != 1:
            raise ValueError("counted ordered score categories require one edge")
        return tuple(
            f"{label}_count{count}_{suffix}" for count in range(3)
        ) + (f"{label}_invalid_{suffix}",)
    if len(edges) != 1:
        raise ValueError("ordered score categories require one edge")
    return tuple(
        f"{label}_{state}_{suffix}" for state in ("LL", "LH", "HL", "HH", "invalid")
    )


def score_family_token(
    score: str,
    parents: tuple[str, ...] | list[str],
    mode: str,
    edges: tuple[float, ...] | list[float],
) -> str:
    """Return a deterministic diagnostic identity for one score family.

    This is an audit/display token only.  ROOT paths remain keyed by the
    physical parent region and the canonical category token below; an
    arbitrary configuration alias can never change either one.
    """
    token = str(score).strip()
    if token in W_PROBE_SCORE_TOKENS:
        require_wprobe_score(token)
        label = wprobe_score_label(token)
    elif token in BLEP_SCORE_TOKENS:
        require_blep_score(token)
        label = blep_score_label(token)
    elif token == "c_vs_light":
        label = "C"
    else:
        raise ValueError(f"Unsupported score family {score!r}")
    parent_tokens = tuple(str(parent).strip() for parent in parents)
    if not parent_tokens or any(not parent for parent in parent_tokens):
        raise ValueError("A score family requires at least one physical parent")
    if len(parent_tokens) != len(set(parent_tokens)):
        raise ValueError(f"Duplicate physical parent in score family: {parent_tokens}")
    for parent in parent_tokens:
        if token in W_PROBE_SCORE_TOKENS:
            require_wprobe_score_parent_pair(token, parent)
        elif token in BLEP_SCORE_TOKENS:
            require_blep_parent(parent)
        elif token == "c_vs_light":
            require_zll_pcbt_interval(parent)
    if mode not in {"binary", "multi_bin", "ordered", "ordered_count"}:
        raise ValueError(f"Unsupported score family mode {mode!r}")
    edge_tokens = tuple(score_threshold_token(edge) for edge in edges)
    if not edge_tokens:
        raise ValueError("A score family requires at least one edge")
    return "_".join((token, *sorted(parent_tokens), mode, *edge_tokens))


def score_child_token(
    score: str,
    parent: str,
    mode: str,
    edges: tuple[float, ...] | list[float],
    category: str,
) -> str:
    """Resolve one physical score child through the single naming catalogue.

    The returned category is intentionally unchanged for existing ROOT/Fit
    compatibility.  ``parent`` is part of the surrounding physical region
    identity, while score/mode/edge/category are resolved here exactly once.
    """
    token = str(score).strip()
    if token in W_PROBE_SCORE_TOKENS:
        label = wprobe_score_label(token)
        require_wprobe_score_parent_pair(token, parent)
    elif token in BLEP_SCORE_TOKENS:
        label = blep_score_label(token)
        require_blep_parent(parent)
    elif token == "c_vs_light":
        label = "C"
        require_zll_pcbt_interval(parent)
    else:
        raise ValueError(f"Unsupported score {score!r}")
    categories = score_category_tokens(label, mode, tuple(float(edge) for edge in edges))
    if category not in categories:
        raise ValueError(
            f"Category {category!r} is not valid for {token}/{parent}/"
            f"{mode}/{tuple(edges)}"
        )
    return category


def blep_score_category_tokens(
    score: str, mode: str, edges: tuple[float, ...]
) -> tuple[str, ...]:
    """Return deterministic child tokens for one bLep score projection."""
    return score_category_tokens(blep_score_label(score), mode, edges)


def blep_score_root_region(
    selection: str,
    working_point: str | int,
    category: str,
    flavour: str | None = None,
    *,
    reco_alg: str = "HyPER",
) -> str:
    """Name the exact FastFrames region for one bLep score child."""
    require_selection(selection, fit_approved=True)
    parent = require_blep_parent(working_point)
    if not category or any(character in category for character in "/\\{}[]()"):
        raise ValueError(f"Unsupported bLep score category {category!r}")
    region = f"Electron_basic_final_{reco_alg}_B"
    if selection != "base":
        region += f"_{selection}"
    region += f"_passPCBTWP{parent}_{category}"
    if flavour:
        if flavour not in {"l", "c", "b"}:
            raise ValueError(f"Unsupported bLep truth flavour {flavour!r}")
        region += f"_{flavour}"
    return region


def blep_score_histoname(
    reco_alg: str,
    selection: str,
    working_point: str | int,
    category: str,
    flavour: str | None,
    pt: tuple[int, int] | tuple[float, float],
    mlb_label: str | None = None,
    *,
    variable: str = "jet_bLep_SV_mass",
) -> str:
    """Build the canonical pTSplits path for one bLep score child."""
    region = blep_score_root_region(
        selection, working_point, category, flavour, reco_alg=reco_alg
    )
    prefix = f"{variable}_pt{pt[0]:g}to{pt[1]:g}"
    if mlb_label is not None:
        prefix += f"_mLB_{mlb_label}"
    return f"pTSplits/{region}/{prefix}_{category}_{region}"



def score_fold_low_token(label: str, edges: tuple[float, ...]) -> str:
    'Return the derived binary category token rest = low(valid) + invalid.'
    if len(edges) != 1:
        raise ValueError("fold_low is defined only for one-edge binary score splits")
    return f"{label}_rest_{score_threshold_token(edges[0])}"

def score_threshold_token(value: float | str) -> str:
    """Return the unique child-name token for a parsed bounded score cut."""
    try:
        threshold = Decimal(str(value))
    except InvalidOperation as exc:
        raise ValueError(f"Invalid score threshold {value!r}") from exc
    if not threshold.is_finite() or threshold < 0 or threshold > 1:
        raise ValueError(f"Score threshold must be finite and within [0,1], got {value!r}")
    text = format(threshold.normalize(), "f")
    if "." in text:
        text = text.rstrip("0").rstrip(".")
    if "." in text:
        integer, fraction = text.split(".", 1)
        # Keep the human-facing two-decimal convention for values such as
        # 0.70, while retaining all significant digits for 0.625/0.025.
        text = f"{integer}.{fraction.ljust(2, '0')}"
    return "t" + text.replace(".", "p")

ZLL_DIAGNOSTIC_SELECTIONS = MappingProxyType({
    "Base": DiagnosticSelection(
        "Base", "Inclusive PCBT rank", "base", ZLL_PCBT_VALID_RANKS,
        None, 0, False, "Base",
    ),
    **{
        item.label: DiagnosticSelection(
            item.label, item.label, item.fit_token, (item.rank,), None,
            item.rank, False, item.label,
        )
        for item in ZLL_PCBT_INTERVALS
    },
})


def zll_diagnostic_selection(token: str) -> DiagnosticSelection:
    try:
        return ZLL_DIAGNOSTIC_SELECTIONS[str(token)]
    except KeyError as exc:
        raise ValueError(
            f"Unknown Zll diagnostic selection {token!r}; expected "
            + ", ".join(ZLL_DIAGNOSTIC_SELECTIONS)
        ) from exc


def validate_zll_diagnostic_selection_partition() -> None:
    base = set(zll_diagnostic_selection("Base").ranks)
    children = [
        set(zll_diagnostic_selection(label).ranks)
        for label in ZLL_PCBT_RANK_LABELS.values()
    ]
    if set().union(*children) != base or sum(map(len, children)) != len(base):
        raise RuntimeError("Zll PCBT diagnostic intervals are not exhaustive and disjoint")


validate_zll_diagnostic_selection_partition()


def diagnostic_selection(token: str) -> DiagnosticSelection:
    try:
        return DIAGNOSTIC_SELECTIONS[str(token)]
    except KeyError as exc:
        raise ValueError(
            f"Unknown diagnostic selection {token!r}; expected "
            + ", ".join(DIAGNOSTIC_SELECTIONS)
        ) from exc


def validate_diagnostic_selection_partition() -> None:
    base = set(diagnostic_selection("Base").ranks)
    selected = set(diagnostic_selection("WAnti90").ranks)
    complement = set(diagnostic_selection("WAnti90Complement").ranks)
    if selected & complement or selected | complement != base:
        raise RuntimeError(
            "Diagnostic W-rank partition is not exhaustive and disjoint: "
            f"Base={sorted(base)}, WAnti90={sorted(selected)}, "
            f"complement={sorted(complement)}"
        )


validate_diagnostic_selection_partition()


@dataclass(frozen=True)
class DerivedSelection:
    token: str
    label: str
    build: bool
    fit_approved: bool
    wp_rank: str | None = None
    w_min_lt: float | None = None
    w_max_lt: float | None = None
    bhad_gt: float | None = None
    mult3_gt: float | None = None

    @property
    def root_region(self) -> str:
        return BASE_ROOT_REGION if self.token == "base" else f"{BASE_ROOT_REGION}_{self.token}"

    @property
    def logical_region(self) -> str:
        return "B_ENH" if self.token == "base" else f"B_ENH_{self.token}"

    def selects(
        self,
        *,
        bhad: float,
        min_w: float,
        max_w: float,
        mult3: float | None = None,
    ) -> bool:
        values = [bhad, min_w, max_w]
        if self.mult3_gt is not None:
            values.append(float("nan") if mult3 is None else mult3)
        if not all(math.isfinite(value) for value in values):
            return False
        return not (
            (self.bhad_gt is not None and bhad <= self.bhad_gt)
            or (self.w_min_lt is not None and min_w >= self.w_min_lt)
            or (self.w_max_lt is not None and max_w >= self.w_max_lt)
            or (self.mult3_gt is not None and mult3 <= self.mult3_gt)
        )


@dataclass(frozen=True)
class WMaxCategory:
    """One disjoint reconstructed-W-score interval for the b-enhanced fit."""

    token: str
    label: str
    low: float | None
    high: float | None

    @property
    def root_region_suffix(self) -> str:
        return self.token


def wmax_partition_categories(wps) -> tuple[WMaxCategory, ...]:
    """Build an exhaustive ordered raw-score partition from WP boundaries."""
    ordered = [str(wp).strip().removeprefix("WP") for wp in wps]
    if not ordered:
        raise ValueError("ttbar_b_enh_partition_wps must contain at least one WP")
    if len(set(ordered)) != len(ordered):
        raise ValueError(f"Duplicate WMax partition WPs: {ordered}")
    unknown = [wp for wp in ordered if wp not in WMAX_WP_THRESHOLDS]
    if unknown:
        raise ValueError(
            "Unknown WMax partition WP(s): " + ", ".join(unknown)
            + "; available=" + ", ".join(WMAX_WP_THRESHOLDS)
        )
    thresholds = [WMAX_WP_THRESHOLDS[wp] for wp in ordered]
    if any(right <= left for left, right in zip(thresholds, thresholds[1:])):
        raise ValueError(
            "ttbar_b_enh_partition_wps must be ordered from tighter to looser "
            f"anti-tag boundaries: {ordered}"
        )

    multiplicity = len(ordered) + 1
    categories = [
        WMaxCategory(
            f"WMax{multiplicity}_lt_WP{ordered[0]}",
            f"Both W jets fail WP{ordered[0]}",
            None,
            thresholds[0],
        )
    ]
    for left_wp, right_wp, low, high in zip(
        ordered, ordered[1:], thresholds, thresholds[1:]
    ):
        categories.append(
            WMaxCategory(
                f"WMax{multiplicity}_WP{left_wp}_to_WP{right_wp}",
                f"At least one W jet passes WP{left_wp}; both fail WP{right_wp}",
                low,
                high,
            )
        )
    categories.append(
        WMaxCategory(
            f"WMax{multiplicity}_ge_WP{ordered[-1]}",
            f"At least one W jet passes WP{ordered[-1]}",
            thresholds[-1],
            None,
        )
    )
    return tuple(categories)


SELECTIONS = {
    item.token: item
    for item in (
        DerivedSelection("base", "Baseline", True, True),
        DerivedSelection("WAnti90", "Both W jets fail WP90", True, True,
                         wp_rank="WP90", w_max_lt=WMAX_WP_THRESHOLDS["90"]),
        # Historical anti-tag choices remain available to the diagnostic
        # studies, but WAnti90 is the only derived selection accepted by the
        # maintained Fit settings.
        DerivedSelection("WAnti85", "Both W jets fail WP85", True, False,
                         wp_rank="WP85", w_max_lt=WMAX_WP_THRESHOLDS["85"]),
        DerivedSelection("WAnti77", "Both W jets fail WP77", True, False,
                         wp_rank="WP77", w_max_lt=WMAX_WP_THRESHOLDS["77"]),
        DerivedSelection(
            "WAntiAsym90_77",
            "At least one W jet fails WP90; both fail WP77",
            True,
            False,
            w_min_lt=WMAX_WP_THRESHOLDS["90"],
            w_max_lt=WMAX_WP_THRESHOLDS["77"],
        ),
        DerivedSelection("BHad6", "bHad raw score above 6", False, False,
                         bhad_gt=6.0),
        DerivedSelection(
            "BHad6_WAntiAsym90_77",
            "bHad above 6 with asymmetric W anti-tag",
            False,
            False,
            bhad_gt=6.0,
            w_min_lt=WMAX_WP_THRESHOLDS["90"],
            w_max_lt=WMAX_WP_THRESHOLDS["77"],
        ),
    )
}

SELECTION_ORDER = tuple(SELECTIONS)
FIT_APPROVED_TOKENS = tuple(
    token for token, selection in SELECTIONS.items() if selection.fit_approved
)
BUILT_DERIVED_TOKENS = tuple(
    token for token, selection in SELECTIONS.items()
    if selection.build and token != "base"
)
DIAGNOSTIC_ONLY_TOKENS = tuple(
    token for token, selection in SELECTIONS.items() if not selection.fit_approved
)

OBSOLETE_TOKENS = {
    "W0Tag90": "WAnti90",
    "W0Tag85": "WAnti85",
    "W0Tag77": "WAnti77",
    "raw_w_asymmetric_validation": "WAntiAsym90_77",
}


def require_selection(token: str, *, fit_approved: bool = False) -> DerivedSelection:
    value = str(token).strip()
    if value in OBSOLETE_TOKENS:
        raise ValueError(
            f"Obsolete b-enhanced selection {value!r}; use {OBSOLETE_TOKENS[value]!r}"
        )
    if value not in SELECTIONS:
        raise ValueError(
            f"Unknown b-enhanced selection {value!r}; expected "
            + ", ".join(FIT_APPROVED_TOKENS if fit_approved else SELECTION_ORDER)
        )
    selection = SELECTIONS[value]
    if fit_approved and not selection.fit_approved:
        raise ValueError(
            f"Selection {value!r} is diagnostic-only and is not approved for Fit"
        )
    return selection


@dataclass(frozen=True)
class MuonTagSideSelection:
    """Exclusive rank sets for assigned top-b jets; probes are untouched."""
    name: str
    blep_ranks: tuple[int, ...]
    bhad_ranks: tuple[int, ...]

    def accepts(self, blep_rank: int, bhad_rank: int) -> bool:
        return blep_rank in self.blep_ranks and bhad_rank in self.bhad_ranks


def muon_tag_side_selections(settings):
    """Resolve explicit baseline, tighter variants, and exhaustive nested shells."""
    if not isinstance(settings, dict) or set(settings) != {'baseline', 'variants', 'shells'}:
        raise ValueError('muon_tag_side requires exactly baseline, variants, shells')
    ranks = {'90':2, '85':3, '77':4, '70':5, '65':6}

    def minimum(wp):
        key = str(wp)
        if key not in ranks:
            raise ValueError(f'Unknown tag-side WP {wp!r}; allowed {tuple(ranks)}')
        return tuple(range(ranks[key],7))

    baseline = settings['baseline']
    if not isinstance(baseline, dict) or set(baseline) != {'blep_min_wp','bhad_min_wp'}:
        raise ValueError('muon_tag_side.baseline requires blep_min_wp and bhad_min_wp')
    base_l,base_h = minimum(baseline['blep_min_wp']),minimum(baseline['bhad_min_wp'])
    result = [MuonTagSideSelection('baseline',base_l,base_h)]
    if not isinstance(settings['variants'],list) or not isinstance(settings['shells'],list):
        raise ValueError('muon_tag_side variants and shells must be explicit lists')
    for row in settings['variants']:
        if not isinstance(row,dict) or set(row) != {'name','blep_min_wp','bhad_min_wp'}:
            raise ValueError('Each muon tag-side variant requires name, blep_min_wp, bhad_min_wp')
        l,h=minimum(row['blep_min_wp']),minimum(row['bhad_min_wp'])
        result.append(MuonTagSideSelection(row['name'],l,h))
    for row in settings['shells']:
        if not isinstance(row,dict) or set(row) != {'name','side','tight_wp'} or row['side'] not in ('blep','bhad'):
            raise ValueError('Each muon tag shell requires name, side=blep/bhad, tight_wp')
        tight=minimum(row['tight_wp']); base=base_l if row['side']=='blep' else base_h
        if not set(tight) < set(base):
            raise ValueError(f'Tag shell {row["name"]}: tight WP must be strictly inside baseline')
        shell=tuple(rank for rank in base if rank not in tight)
        result.append(MuonTagSideSelection(row['name'],shell if row['side']=='blep' else base_l,
                                         shell if row['side']=='bhad' else base_h))
    names=[s.name for s in result]
    if any(not isinstance(name,str) or not name or any(c not in 'abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789_' for c in name) for name in names) or len(names)!=len(set(names)):
        raise ValueError('Muon tag-side selection names must be unique nonempty letters/digits/underscores')
    return tuple(result)


def sf_parameter_name(flavour: str, working_point: str, low: int, high: int) -> str:
    """Stable external exclusive-PCBT SF identity shared by Fit and diagnostics."""
    if flavour not in ('b', 'c', 'l') or str(working_point) not in ('100', *PCBT_WORKING_POINTS):
        raise ValueError(f'Invalid SF coordinate: flavour={flavour}, PCBT={working_point}')
    if not low < high:
        raise ValueError(f'Invalid SF pT interval [{low},{high})')
    return f'SF{flavour}_pcbt{working_point}_{int(low)}_{int(high)}'
