"""ttbar and W-probe compact-parent projections."""

from __future__ import annotations

import math

from projections.core import (
    _projection_nd,
    _matching_edge_bin,
    _range,
    _read_parent,
    _read_wprobe_parent,
    WPROBE_REGION,
    _reset,
    _score_state,
    _assert_exact_zero,
    _assert_equal,
    _output_snapshot,
    _snapshot,
    _sum_snapshots,
    _value,
    _value_bin,
    _write_histogram,
    validate_saved_projection,
)
from selection_catalogue import (
    BLEP_SCORE_AXIS_HIGH,
    built_wmax_categories,
    wmax_partition_categories,
    blep_score_category_tokens,
    blep_score_histoname,
    blep_score_root_region,
    require_blep_parent,
    require_blep_score,
    require_blep_score_edge,
    W_PROBE_SCORE_AXIS_HIGH,
    score_category_tokens,
    score_child_token,
    wprobe_score_label,
)
from diagnostics.schemas import BLEP_GN2_SCORE_RECO, BLEP_GN2_SCORE_TRUTH


PCBT_RANK = {"100": 1, "90": 2, "85": 3, "77": 4, "70": 5, "65": 6}

W_FLAVOURS = ("ll", "lc", "lb", "cl", "cc", "cb", "bl", "bc", "bb")

ZLL_FLAVOURS = ("l", "c", "b")

GN2_PAIRS = (("65", "100"), ("100", "65"), ("65", "90"), ("90", "65"))

GN2_OUTPUT_STATE = {"GN2lt6": "GN2_lt6", "GN2ge6": "GN2_ge6"}

MLB_BINS = ((0.0, 60.0, "0to60"), (60.0, 100.0, "60to100"),
            (100.0, 150.0, "100to150"), (150.0, None, "150toinf"))

BLEP_DB_EDGES = (-1001.0, -999.0, 3.5, 6.0, 1000.0)
BLEP_DB_CHILDREN = ("L", "M", "H")
# Retain the established file path for the WAnti90 raw-D_b leaves.
BLEP_DB_REGION = "Electron_basic_final_HyPER_B_WMax2_lt_WP90_passPCBTWP65"

RAW_GN2_VARIABLES = (
    "average_SV_mass_Wjets_HyPER", "jet_W1_HyPER_pt", "jet_W2_HyPER_pt",
    "jet_W1_HyPER_PCBT_rank", "jet_W2_HyPER_PCBT_rank",
    "probe_W1_HyPER_GN2", "probe_W2_HyPER_GN2",
)

W_CHARM_VARIABLES = RAW_GN2_VARIABLES + (
    "probe_W1_HyPER_GN2_c_vs_light", "probe_W2_HyPER_GN2_c_vs_light",
    "probe_W1_HyPER_GN2_probability_status",
    "probe_W2_HyPER_GN2_probability_status",
    "probe_W_D1c", "probe_W_exact1c", "probe_W_exact1c_vs_ll",
    "probe_W_D1c_status",
)

W_CHARM_AXIS = {
    "w1_raw": 5, "w2_raw": 6, "w1_score": 7, "w2_score": 8,
    "w1_status": 9, "w2_status": 10, "d1c_max": 11,
    "exact1c": 12, "exact1c_vs_ll": 13, "event_status": 14,
}

def _ttbar_pt_cells(edges):
    """Yield the maintained triangular W1/W2 pT cells."""
    intervals = tuple(zip(edges, edges[1:]))
    for w1_index, (low1, high1) in enumerate(intervals):
        for w2_index, (low2, high2) in enumerate(intervals):
            if w2_index > w1_index:
                continue
            yield low1, high1, low2, high2

def _ttbar_w_reduced_parent(parent, low1, high1, low2, high2, is_data: bool):
    """Reduce one W pT cell to SV mass, PCBT ranks and optional fit flavour."""
    _reset(parent)
    _range(parent.GetAxis(1), low1, high1)
    _range(parent.GetAxis(2), low2, high2)
    dimensions = (0, 3, 4) + (() if is_data else (5,))
    reduced = _projection_nd(parent, dimensions, "ttbar W core")
    _reset(parent)
    axes = {"sv": 0, "rank1": 1, "rank2": 2}
    if not is_data:
        axes["flavour"] = 3
    return reduced, axes

def _ttbar_w_efficiency_reduced_parent(parent, jet: str):
    """Reduce the source parent once for one W efficiency marginal."""
    if jet == "W1":
        dimensions = (1, 3, 5)
    elif jet == "W2":
        dimensions = (2, 4, 5)
    else:
        raise ValueError(jet)
    _reset(parent)
    reduced = _projection_nd(parent, dimensions, f"ttbar {jet} efficiency")
    _reset(parent)
    return reduced, {"pt": 0, "rank": 1, "pair_flavour": 2}

def _w_auxiliary_dimensions(is_data: bool, raw_pair_tokens, score_splits):
    """Return the minimal rich-W reduced-axis union required by configured outputs."""
    names = ["sv", "rank1", "rank2"]
    source_axes = {
        "sv": 0,
        "rank1": 3,
        "rank2": 4,
        "w1_raw": W_CHARM_AXIS["w1_raw"],
        "w2_raw": W_CHARM_AXIS["w2_raw"],
        "w1_score": W_CHARM_AXIS["w1_score"],
        "w2_score": W_CHARM_AXIS["w2_score"],
        "d1c_max": W_CHARM_AXIS["d1c_max"],
        "exact1c": W_CHARM_AXIS["exact1c"],
        "exact1c_vs_ll": W_CHARM_AXIS["exact1c_vs_ll"],
        "event_status": W_CHARM_AXIS["event_status"],
    }

    if raw_pair_tokens:
        names.extend(("w1_raw", "w2_raw"))

    for score_spec in score_splits:
        if score_spec.mode in {"ordered", "ordered_count"}:
            required = ("w1_score", "w2_score", "event_status")
        else:
            if score_spec.score not in {"d1c_max", "exact1c", "exact1c_vs_ll"}:
                raise RuntimeError(
                    f"Unsupported scalar W score {score_spec.score!r} for reduced production"
                )
            required = (score_spec.score, "event_status")
        for name in required:
            if name not in names:
                names.append(name)

    if not is_data:
        names.append("flavour")
        source_axes["flavour"] = len(W_CHARM_VARIABLES)

    dimensions = tuple(source_axes[name] for name in names)
    return dimensions, {name: index for index, name in enumerate(names)}

def _ttbar_w_auxiliary_reduced_parent(parent, low1, high1, low2, high2,
                                        is_data: bool, raw_pair_tokens,
                                        score_splits):
    """Reduce one rich-W pT cell for every configured raw-GN2/score child."""
    _reset(parent)
    _range(parent.GetAxis(1), low1, high1)
    _range(parent.GetAxis(2), low2, high2)
    dimensions, axes = _w_auxiliary_dimensions(
        is_data, raw_pair_tokens, score_splits
    )
    reduced = _projection_nd(parent, dimensions, "ttbar W auxiliary")
    _reset(parent)
    return reduced, axes

def _ttbar_electron_reduced_parent(parent, low, high, is_data: bool):
    """Reduce one bLep pT cell for every configured electron selection."""
    _reset(parent)
    _range(parent.GetAxis(1), low, high)
    dimensions = (0, 2, 3, 4) + (() if is_data else (5,))
    reduced = _projection_nd(parent, dimensions, "ttbar electron")
    _reset(parent)
    axes = {"sv": 0, "rank": 1, "selection": 2, "mlb": 3}
    if not is_data:
        axes["flavour"] = 4
    return reduced, axes


def _ttbar_blep_score_reduced_parent(parent, low, high, is_data: bool, score: str):
    """Reduce the joint bLep score parent without separating its inputs."""
    schema = (BLEP_GN2_SCORE_RECO if is_data else BLEP_GN2_SCORE_TRUTH)[score]
    score_axis = schema.axis_index("score")
    status_axis = schema.axis_index("status")
    dimensions = (
        schema.axis_index("sv_mass"),
        schema.axis_index("pcbt"),
        schema.axis_index("mlb"),
        schema.axis_index("w_rank"),
        score_axis,
        status_axis,
    ) + (() if is_data else (schema.axis_index("truth_flavour"),))
    _reset(parent)
    _range(parent.GetAxis(schema.axis_index("pt")), low, high)
    reduced = _projection_nd(parent, dimensions, "ttbar bLep score")
    _reset(parent)
    axes = {
        "sv": 0, "pcbt": 1, "mlb": 2, "selection": 3,
        "score": 4, "status": 5,
    }
    if not is_data:
        axes["flavour"] = 6
    return reduced, axes

def _ttbar_w_efficiency_inputs(source, destination) -> int:
    """Project exact W1/W2 efficiency marginals from two reduced source views."""
    variables = (
        "average_SV_mass_Wjets_HyPER", "jet_W1_HyPER_pt", "jet_W2_HyPER_pt",
        "jet_W1_HyPER_PCBT_rank", "jet_W2_HyPER_PCBT_rank",
        "jet_W_HyPER_ordered_fit_flavour",
    )
    parent = _read_wprobe_parent(source, "TruthParent", variables, "muon")
    written = 0
    try:
        for jet in ("W1", "W2"):
            reduced, axes = _ttbar_w_efficiency_reduced_parent(parent, jet)
            try:
                for wp, rank in PCBT_RANK.items():
                    for flavour_code, flavour in enumerate(ZLL_FLAVOURS):
                        total = None
                        for other_code in range(3):
                            _reset(reduced)
                            _value(reduced.GetAxis(axes["rank"]), rank)
                            pair_code = (
                                3 * flavour_code + other_code
                                if jet == "W1"
                                else 3 * other_code + flavour_code
                            )
                            _value(reduced.GetAxis(axes["pair_flavour"]), pair_code)
                            projected = reduced.Projection(axes["pt"])
                            projected.SetDirectory(0)
                            if total is None:
                                total = projected
                            else:
                                total.Add(projected)
                                projected.Delete()
                        output_region = f"WProbe_{jet}_passPCBTWP{wp}_{flavour}"
                        name = f"jet_{jet}_HyPER_pt_{output_region}"
                        _write_histogram(
                            destination,
                            "pTSplits/efficiencyInputs",
                            output_region,
                            name,
                            total,
                        )
                        written += 1
            finally:
                reduced.Delete()
    finally:
        parent.Delete()
    return written

def _ttbar_w(source, destination, edges, is_data: bool, lepton: str) -> int:
    variables = (
        "average_SV_mass_Wjets_HyPER", "jet_W1_HyPER_pt", "jet_W2_HyPER_pt",
        "jet_W1_HyPER_PCBT_rank", "jet_W2_HyPER_PCBT_rank",
    ) + (() if is_data else ("jet_W_HyPER_ordered_fit_flavour",))
    parent = _read_wprobe_parent(source, "Parent" if is_data else "TruthParent", variables, lepton)
    written = 0
    try:
        flavours = ((None, None),) if is_data else (
            (None, None), *tuple(enumerate(W_FLAVOURS))
        )
        for low1, high1, low2, high2 in _ttbar_pt_cells(edges):
            reduced, axes = _ttbar_w_reduced_parent(
                parent, low1, high1, low2, high2, is_data
            )
            try:
                for wp1, rank1 in PCBT_RANK.items():
                    for wp2, rank2 in PCBT_RANK.items():
                        for flavour_code, flavour in flavours:
                            _reset(reduced)
                            _value(reduced.GetAxis(axes["rank1"]), rank1)
                            _value(reduced.GetAxis(axes["rank2"]), rank2)
                            if flavour_code is not None:
                                _value(reduced.GetAxis(axes["flavour"]), flavour_code)
                            suffix = "" if flavour is None else f"_{flavour}"
                            child = (
                                f"{WPROBE_REGION[lepton]}_PCBTWP{wp1}_PCBTWP{wp2}{suffix}"
                            )
                            name = (
                                f"jet_bLep_SV_mass_ptW1_{low1:g}to{high1:g}"
                                f"_ptW2_{low2:g}to{high2:g}_{child}"
                            )
                            _write_histogram(
                                destination, "pTSplits", child, name,
                                reduced.Projection(axes["sv"]),
                            )
                            written += 1
            finally:
                reduced.Delete()
    finally:
        parent.Delete()
    return written


W_PURITY_FLAVOURS = ("ll", "lc", "cl")          # split into correct and wrong pairs

# Axes of the MuonCalibrationMass(Truth) parents (electron twins alike): the raw D_b axes have one edge, at 6.
W_MASS_VARIABLES = (
    "average_SV_mass_Wjets_HyPER", "jet_W1_HyPER_pt", "jet_W2_HyPER_pt",
    "jet_W1_HyPER_PCBT_rank", "jet_W2_HyPER_PCBT_rank", "W_HyPER_mjj",
    "probe_W1_HyPER_GN2", "probe_W2_HyPER_GN2",
)
W_MASS_TRUTH_VARIABLES = W_MASS_VARIABLES + ("jet_W_HyPER_ordered_fit_flavour", "W_HyPER_pair_correct")


def mass_children(edges):
    """(low, high or None, name suffix) of the dijet-mass categories of the inner edges [GeV]."""
    full = (0, *edges, None)
    return [(low, high, f"_mjj_{low:g}to{'inf' if high is None else f'{high:g}'}")
            for low, high in zip(full, full[1:])]


def _ttbar_w_pairs(source, destination, edges, is_data: bool, lepton: str, mass_edges, matched: bool,
                   raw_pairs) -> int:
    """Dijet-mass categories of the 100-90 x 100-90 W pairs and, for MC, the correct and wrong components of the ll, lc
    and cl pairs of every PCBT pair (and of the raw-D_b children of `raw_pairs`). `matched`: the file's correct pairs
    are taken from W_HyPER_pair_correct; in any other file (backgrounds) all pairs are wrong.
    """
    variables = W_MASS_VARIABLES if is_data else W_MASS_TRUTH_VARIABLES
    parent = _read_wprobe_parent(source, "MassParent" if is_data else "MassTruthParent", variables, lepton)
    flavours = ((None, None),) if is_data else ((None, None), *enumerate(W_FLAVOURS))
    dimensions = (0, 3, 4, 5, 6, 7) + (() if is_data else (8, 9))          # all but the two pT axes
    sv, rank1_axis, rank2_axis, mass_axis, db1_axis, db2_axis, flavour_axis, correct_axis = range(8)
    written = 0
    try:
        for low1, high1, low2, high2 in _ttbar_pt_cells(edges):
            _reset(parent)
            _range(parent.GetAxis(1), low1, high1)
            _range(parent.GetAxis(2), low2, high2)
            cell = _projection_nd(parent, dimensions, "ttbar W dijet mass")
            pts = f"_ptW1_{low1:g}to{high1:g}_ptW2_{low2:g}to{high2:g}"
            try:
                for wp1, rank1 in PCBT_RANK.items():
                    for wp2, rank2 in PCBT_RANK.items():
                        both = wp1 == wp2 == "100"
                        for code, flavour in flavours:
                            matching = flavour in W_PURITY_FLAVOURS
                            if not both and not matching:
                                continue
                            child = (f"{WPROBE_REGION[lepton]}_PCBTWP{wp1}_PCBTWP{wp2}"
                                     + ("" if flavour is None else f"_{flavour}"))
                            # (stem, suffix, mass range or None, D_b axis and state or None)
                            parts = []
                            if both:
                                parts = [(f"jet_bLep_SV_mass{pts}", suffix, (low, high), None)
                                         for low, high, suffix in mass_children(mass_edges)]
                            else:
                                parts = [(f"jet_bLep_SV_mass{pts}", "", None, None)]
                                if (wp1, wp2) in raw_pairs:
                                    db_axis = db1_axis if wp1 == "65" else db2_axis
                                    parts += [(f"average_SV_mass_Wjets_HyPER{pts}_{output}", "", None, (db_axis, state))
                                              for state, output in GN2_OUTPUT_STATE.items()]
                            for stem, suffix, mass, db in parts:
                                _reset(cell)
                                _value(cell.GetAxis(rank1_axis), rank1)
                                _value(cell.GetAxis(rank2_axis), rank2)
                                if code is not None:
                                    _value(cell.GetAxis(flavour_axis), code)
                                if mass:                # underflow in the first and overflow in the last category
                                    _mass_range(cell.GetAxis(mass_axis), *mass)
                                if db:
                                    _score_state(cell.GetAxis(db[0]), db[1])
                                histograms = []
                                if mass:                # the unsplit templates themselves are written by _ttbar_w
                                    histograms.append((suffix, cell.Projection(sv)))
                                    histograms[-1][1].SetDirectory(0)
                                if matching and not is_data:
                                    for flag, tag in ((1, "_correct"), (0, "_wrong")):
                                        if matched:
                                            _value(cell.GetAxis(correct_axis), flag)
                                        histogram = cell.Projection(sv)
                                        histogram.SetDirectory(0)
                                        if not matched and flag == 1:
                                            histogram.Reset()
                                        histograms.append((suffix + tag, histogram))
                                        cell.GetAxis(correct_axis).SetRange(0, 0)
                                for extension, histogram in histograms:
                                    _write_histogram(destination, "pTSplits", child, f"{stem}{extension}_{child}",
                                                     histogram)
                                    written += 1
            finally:
                cell.Delete()
    finally:
        _reset(parent)
        parent.Delete()
    return written


def _mass_range(axis, low, high) -> None:
    first = 0 if low == 0 else _matching_edge_bin(axis, low, upper=False)
    last = int(axis.GetNbins()) + 1 if high is None else _matching_edge_bin(axis, high, upper=True)
    axis.SetRange(first, last)


# Hadronic taus (truth label 15) inside the light templates: the parts of each W-pair flavour with a light leg (tau on
# W1, on W2, on both; a charm or bottom leg is never a tau) and of the light b-enhanced probe.
TAU_PARTS = {
    "ll": ("tau0", "tau1", "tau2", "tau12"),
    "lc": ("tau0", "tau1"), "lb": ("tau0", "tau1"),
    "cl": ("tau0", "tau2"), "bl": ("tau0", "tau2"),
}
TAU_STATE = {"tau0": 0, "tau1": 1, "tau2": 2, "tau12": 3}          # jet_W_HyPER_tau_state
BLEP_TAU_PARTS = {"tau0": 0, "tau": 1}                              # jet_bLep_HyPER_is_tau
W_TAU_VARIABLES = W_MASS_TRUTH_VARIABLES + ("jet_W_HyPER_tau_state",)
BLEP_TAU_VARIABLES = (
    "jet_bLep_HyPER_SV_mass", "jet_bLep_HyPER_pt", "jet_bLep_HyPER_GN2_quantile", "max_W_HyPER_GN2_WP_rank",
    "probe_HyPER_m_lb", "jet_bLep_HyPER_fit_flavour", "jet_bLep_HyPER_GN2_b_discriminant_child",
    "jet_bLep_HyPER_is_tau",
)


def wprobe_tau_templates(low1, high1, low2, high2, lepton: str, mass_edges, raw_pairs):
    """Every W-pair template of one pT cell with a light leg that the other projections write, as
    (PCBT pair, flavour, ROOT directory, stem, extension, dijet-mass range or None, raw-D_b (W, state) or None,
    correct flag or None). The histogram is {stem}{extension}_{directory}."""
    pts = f"_ptW1_{low1:g}to{high1:g}_ptW2_{low2:g}to{high2:g}"
    for wp1 in PCBT_RANK:
        for wp2 in PCBT_RANK:
            both = wp1 == wp2 == "100"
            for flavour in TAU_PARTS:
                directory = f"{WPROBE_REGION[lepton]}_PCBTWP{wp1}_PCBTWP{wp2}_{flavour}"
                stems = [(f"jet_bLep_SV_mass{pts}", None)]
                if (wp1, wp2) in raw_pairs:
                    jet = "W1" if wp1 == "65" else "W2"
                    stems += [(f"average_SV_mass_Wjets_HyPER{pts}_{output}", (jet, state))
                              for state, output in GN2_OUTPUT_STATE.items()]
                masses = [(suffix, (low, high)) for low, high, suffix in mass_children(mass_edges)] \
                    if both and mass_edges else []
                for stem, db in stems:
                    parts = [("", None, None)] + [(suffix, mass, None) for suffix, mass in masses]
                    if mass_edges and flavour in W_PURITY_FLAVOURS:       # the 100-90 pairs only in mass categories
                        parts += [(suffix + tag, mass, flag) for suffix, mass in (masses if both else [("", None)])
                                  for flag, tag in ((1, "_correct"), (0, "_wrong"))]
                    for extension, mass, flag in parts:
                        yield (wp1, wp2), flavour, directory, stem, extension, mass, db, flag


def _ttbar_w_tau(source, destination, edges, lepton: str, mass_edges, matched: bool, raw_pairs) -> int:
    """The tau parts of the light W-pair templates (MC). `matched` as in _ttbar_w_pairs."""
    parent = _read_wprobe_parent(source, "TauTruthParent", W_TAU_VARIABLES, lepton)
    dimensions = (0, 3, 4, 5, 6, 7, 8, 9, 10)                              # all but the two pT axes
    sv, rank1_axis, rank2_axis, mass_axis, db1_axis, db2_axis, flavour_axis, correct_axis, tau_axis = range(9)
    written = 0
    try:
        for low1, high1, low2, high2 in _ttbar_pt_cells(edges):
            _reset(parent)
            _range(parent.GetAxis(1), low1, high1)
            _range(parent.GetAxis(2), low2, high2)
            cell = _projection_nd(parent, dimensions, "ttbar W tau")
            try:
                for (wp1, wp2), flavour, directory, stem, extension, mass, db, flag in wprobe_tau_templates(
                        low1, high1, low2, high2, lepton, mass_edges, raw_pairs):
                    for tau in TAU_PARTS[flavour]:
                        _reset(cell)
                        _value(cell.GetAxis(rank1_axis), PCBT_RANK[wp1])
                        _value(cell.GetAxis(rank2_axis), PCBT_RANK[wp2])
                        _value(cell.GetAxis(flavour_axis), W_FLAVOURS.index(flavour))
                        _value(cell.GetAxis(tau_axis), TAU_STATE[tau])
                        if mass:
                            _mass_range(cell.GetAxis(mass_axis), *mass)
                        if db:
                            _score_state(cell.GetAxis(db1_axis if db[0] == "W1" else db2_axis), db[1])
                        if flag is not None and matched:
                            _value(cell.GetAxis(correct_axis), flag)
                        histogram = cell.Projection(sv)
                        histogram.SetDirectory(0)
                        if flag == 1 and not matched:                  # backgrounds: every pair is wrong
                            histogram.Reset()
                        _write_histogram(destination, "pTSplits", directory,
                                         f"{stem}{extension}_{tau}_{directory}", histogram)
                        written += 1
            finally:
                cell.Delete()
    finally:
        _reset(parent)
        parent.Delete()
    return written


def blep_tau_templates(low, high, selection_tokens):
    """(selection, PCBT WP, ROOT directory, stem, m_lb range or None) of the light b-enhanced SV templates."""
    for token in selection_tokens:
        region = "Electron_basic_final_HyPER_B" + ("" if token == "base" else f"_{token}")
        for wp in PCBT_RANK:
            directory = f"{region}_passPCBTWP{wp}_l"
            stem = f"jet_bLep_SV_mass_pt{low:g}to{high:g}"
            if wp == "100":
                for mlb_low, mlb_high, label in MLB_BINS:
                    yield token, wp, directory, f"{stem}_mLB_{label}", (mlb_low, mlb_high)
            else:
                yield token, wp, directory, stem, None


def _ttbar_blep_tau(source, destination, edges, selection_tokens, blep_db: bool) -> int:
    """The tau and non-tau parts of the light b-enhanced templates (MC), with blep_db also of the raw-D_b children."""
    import ROOT
    from selection_catalogue import require_selection

    parent = _read_parent(source, "ElectronCalibrationTauTruthParent", BLEP_TAU_VARIABLES)
    sv, pt, rank_axis, wmax, mlb, flavour_axis, db_axis, tau_axis = range(8)
    written = 0

    def select(low, high, rank, tau):
        _reset(parent)
        _range(parent.GetAxis(pt), low, high)
        _value(parent.GetAxis(rank_axis), rank)
        _value(parent.GetAxis(flavour_axis), ZLL_FLAVOURS.index("l"))
        _value(parent.GetAxis(tau_axis), BLEP_TAU_PARTS[tau])

    try:
        for low, high in zip(edges, edges[1:]):
            for token, wp, directory, stem, mlb_range in blep_tau_templates(low, high, selection_tokens):
                for tau in BLEP_TAU_PARTS:
                    select(low, high, PCBT_RANK[wp], tau)
                    _set_electron_selection_range(parent, require_selection(token, fit_approved=True), wmax)
                    if mlb_range:
                        _range(parent.GetAxis(mlb), *mlb_range)
                    _write_histogram(destination, "pTSplits", directory, f"{stem}_{tau}_{directory}",
                                     parent.Projection(sv, "E"))
                    written += 1
            if not blep_db:
                continue
            for tau in BLEP_TAU_PARTS:
                select(low, high, PCBT_RANK["65"], tau)
                _value(parent.GetAxis(wmax), 0)
                projected = parent.Projection(db_axis, "E")
                projected.SetDirectory(0)
                try:
                    for child, source_bin in zip(BLEP_DB_CHILDREN, (2, 3, 4)):
                        directory = f"{BLEP_DB_REGION}_Db{child}_l"
                        name = f"jet_bLep_Db_pt{low:g}to{high:g}_{tau}_{directory}"
                        histogram = ROOT.TH1D(name, name, 1, 0.0, 1.0)
                        histogram.SetDirectory(0)
                        ROOT.SetOwnership(histogram, False)
                        histogram.Sumw2()
                        histogram.SetBinContent(1, projected.GetBinContent(source_bin))
                        histogram.SetBinError(1, projected.GetBinError(source_bin))
                        _write_histogram(destination, "pTSplits", directory, name, histogram)
                        written += 1
                finally:
                    projected.Delete()
    finally:
        _reset(parent)
        parent.Delete()
    return written


def _wprobe_score_category_selections(score_spec, category_index: int):
    """Return exact axis selections for one disjoint W-score category.

    Most categories need one selection.  ``exact1c_vs_ll`` has one additional
    representable invalid value (the valid per-W inputs can still give a zero
    ``P_1c + P_ll`` denominator), so its invalid category is the union of two
    disjoint selections.  Keeping that exception here makes the invalid
    population explicit without adding a redundant status axis.
    """
    from selection_catalogue import require_wprobe_score

    score = require_wprobe_score(score_spec.score)
    invalid_index = len(score_spec.edges) + 1
    if score_spec.mode in {"ordered", "ordered_count"}:
        if score != "ordered_c_vs_light":
            raise RuntimeError(
                "Only ordered_c_vs_light can use ordered W-score categories"
            )
        if score_spec.mode == "ordered_count":
            if len(score_spec.edges) != 1:
                raise RuntimeError("Counted ordered W-score categories require one threshold")
            groups = (
                (("low", "low"),),
                (("low", "high"), ("high", "low")),
                (("high", "high"),),
            )
            if category_index == len(groups):
                return (((1, 3), ()),)
            if category_index > len(groups):
                raise RuntimeError(f"Invalid counted ordered W score category index {category_index}")
            selections = []
            for w1_state, w2_state in groups[category_index]:
                selectors = []
                for axis_name, state in (("w1_score", w1_state), ("w2_score", w2_state)):
                    selectors.append((
                        "range", axis_name,
                        0.0 if state == "low" else score_spec.edges[0],
                        score_spec.edges[0] if state == "low" else 1.0,
                    ))
                selections.append(((0, 0), tuple(selectors)))
            return tuple(selections)
        states = (("low", "low"), ("low", "high"), ("high", "low"), ("high", "high"))
        if category_index == len(states):
            return (((1, 3), ()),)
        if category_index > len(states):
            raise RuntimeError(f"Invalid ordered W score category index {category_index}")
        w1_state, w2_state = states[category_index]
        selectors = []
        for axis_name, state in (("w1_score", w1_state), ("w2_score", w2_state)):
            selectors.append((
                "range", axis_name,
                0.0 if state == "low" else score_spec.edges[0],
                score_spec.edges[0] if state == "low" else 1.0,
            ))
        return (((0, 0), tuple(selectors)),)

    score_axis_name = {
        "d1c_max": "d1c_max", "exact1c": "exact1c",
        "exact1c_vs_ll": "exact1c_vs_ll",
    }.get(score)
    if score_axis_name is None or score_spec.mode not in {"binary", "multi_bin"}:
        raise RuntimeError(
            f"Score {score!r} is not a scalar event score; use binary or multi_bin "
            "for scalar W-score categories"
        )
    if category_index == invalid_index:
        selections = [((1, 3), ())]
        if score == "exact1c_vs_ll":
            selections.append((
                (0, 0), (("value", score_axis_name, -1.0, None),)
            ))
        return tuple(selections)
    if category_index > invalid_index:
        raise RuntimeError(f"Invalid W score category index {category_index}")
    boundaries = (0.0, *score_spec.edges, 1.0)
    low, high = boundaries[category_index:category_index + 2]
    return (((0, 0), (("range", score_axis_name, low, high),)),)

def _apply_wprobe_score_category_selection(parent, selection, axis_map=W_CHARM_AXIS) -> None:
    status_range, selectors = selection
    event_status = parent.GetAxis(axis_map["event_status"])
    event_status.SetRange(
        _value_bin(event_status, status_range[0]),
        _value_bin(event_status, status_range[1]),
    )
    for selector_type, axis_name, low, high in selectors:
        axis = parent.GetAxis(axis_map[axis_name])
        if selector_type == "value":
            _value(axis, low)
        else:
            # ROOT stores a value exactly equal to the final axis edge in
            # overflow.  The physical W-score domain is closed at 1.0, so the
            # terminal score category must include that overflow cell.
            include_overflow = (
                high is not None
                and math.isclose(
                    float(high),
                    W_PROBE_SCORE_AXIS_HIGH,
                    rel_tol=0.0,
                    abs_tol=1.0e-12,
                )
            )
            _range(
                axis,
                low,
                high,
                include_overflow=include_overflow,
            )


def _blep_score_category_selections(score_spec, category_index: int):
    """Return exact status/score selections for one bLep score category."""
    score = require_blep_score(score_spec.score)
    invalid_index = len(score_spec.edges) + 1
    if category_index == invalid_index:
        # FastFrames normally marks invalid probabilities on the status axis.
        # Keep a valid-status score underflow explicit as well: it is a
        # malformed/sentinel score and must not disappear between children.
        return (
            ((1, 5), ()),
            ((0, 0), (("underflow", "score", None, None),)),
        )
    if category_index > invalid_index:
        raise RuntimeError(f"Invalid bLep score category index {category_index}")
    boundaries = (0.0, *score_spec.edges, BLEP_SCORE_AXIS_HIGH)
    low, high = boundaries[category_index:category_index + 2]
    return (((0, 0), (("range", "score", low, high),)),)


def _apply_blep_score_category_selection(parent, selection, axis_map) -> None:
    status_range, selectors = selection
    status = parent.GetAxis(axis_map["status"])
    status.SetRange(_value_bin(status, status_range[0]), _value_bin(status, status_range[1]))
    for selector_type, axis_name, low, high in selectors:
        axis = parent.GetAxis(axis_map[axis_name])
        if selector_type == "underflow":
            axis.SetRange(-1, 0)
            continue
        if selector_type != "range":
            raise RuntimeError(f"Unsupported bLep score selector {selector_type!r}")
        include_overflow = math.isclose(
            float(high), BLEP_SCORE_AXIS_HIGH, rel_tol=0.0, abs_tol=1.0e-12
        )
        _range(axis, low, high, include_overflow=include_overflow)


def _ttbar_w_auxiliary(source, destination, edges, is_data: bool,
                        raw_pair_tokens: tuple[str, ...] | None = None,
                        score_splits=(), *, lepton: str) -> dict[str, int]:
    """Publish all configured raw-GN2 and W-score children from one rich-parent pass."""
    from selection_catalogue import (
        require_raw_gn2_parent_pair,
        require_wprobe_score_edge,
    )

    if raw_pair_tokens is None:
        raw_pair_tokens = tuple("x".join(pair) for pair in GN2_PAIRS)
    raw_pairs = tuple(
        tuple(require_raw_gn2_parent_pair(token).split("x", 1))
        for token in raw_pair_tokens
    )
    for score_spec in score_splits:
        for edge in score_spec.edges:
            require_wprobe_score_edge(edge)

    if not raw_pairs and not score_splits:
        return {"raw_gn2": 0, "score": 0, "source_reductions": 0}

    variables = W_CHARM_VARIABLES + (() if is_data else ("jet_W_HyPER_ordered_fit_flavour",))
    parent = _read_wprobe_parent(source, "RawGN2Parent" if is_data else "RawGN2TruthParent", variables, lepton)
    raw_written = 0
    score_written = 0
    source_reductions = 0
    written_score_paths = set()
    flavours = ((None, None),) if is_data else (
        (None, None), *tuple(enumerate(W_FLAVOURS))
    )

    try:
        for low1, high1, low2, high2 in _ttbar_pt_cells(edges):
            reduced, axes = _ttbar_w_auxiliary_reduced_parent(
                parent, low1, high1, low2, high2, is_data,
                raw_pair_tokens, score_splits,
            )
            source_reductions += 1
            try:
                for wp1, wp2 in raw_pairs:
                    score_axis_name = "w1_raw" if wp1 == "65" else "w2_raw"
                    for flavour_code, flavour in flavours:
                        for state in ("GN2lt6", "GN2ge6"):
                            _reset(reduced)
                            _value(reduced.GetAxis(axes["rank1"]), PCBT_RANK[wp1])
                            _value(reduced.GetAxis(axes["rank2"]), PCBT_RANK[wp2])
                            if flavour_code is not None:
                                _value(reduced.GetAxis(axes["flavour"]), flavour_code)
                            _score_state(reduced.GetAxis(axes[score_axis_name]), state)
                            suffix = "" if flavour is None else f"_{flavour}"
                            child = (
                                f"{WPROBE_REGION[lepton]}_PCBTWP{wp1}_PCBTWP{wp2}{suffix}"
                            )
                            output_state = GN2_OUTPUT_STATE[state]
                            name = (
                                f"average_SV_mass_Wjets_HyPER_ptW1_{low1:g}to{high1:g}"
                                f"_ptW2_{low2:g}to{high2:g}_{output_state}_{child}"
                            )
                            _write_histogram(
                                destination, "pTSplits", child, name,
                                reduced.Projection(axes["sv"]),
                            )
                            raw_written += 1

                for score_spec in score_splits:
                    label = wprobe_score_label(score_spec.score)
                    categories = score_category_tokens(
                        label, score_spec.mode, score_spec.edges
                    )
                    for pair_token in score_spec.parents:
                        wp1, wp2 = pair_token.split("x", 1)
                        for flavour_code, flavour in flavours:
                            for category_index, category in enumerate(categories):
                                score_child_token(
                                    score_spec.score, pair_token,
                                    score_spec.mode, score_spec.edges, category,
                                )
                                projected_total = None
                                for selection in _wprobe_score_category_selections(
                                    score_spec, category_index
                                ):
                                    _reset(reduced)
                                    _value(
                                        reduced.GetAxis(axes["rank1"]),
                                        PCBT_RANK[wp1],
                                    )
                                    _value(
                                        reduced.GetAxis(axes["rank2"]),
                                        PCBT_RANK[wp2],
                                    )
                                    if not is_data:
                                        flavour_axis = axes["flavour"]
                                        if flavour_code is None:
                                            reduced.GetAxis(flavour_axis).SetRange(
                                                _value_bin(reduced.GetAxis(flavour_axis), 0),
                                                _value_bin(reduced.GetAxis(flavour_axis), 8),
                                            )
                                        else:
                                            _value(
                                                reduced.GetAxis(flavour_axis),
                                                flavour_code,
                                            )
                                    _apply_wprobe_score_category_selection(
                                        reduced, selection, axes
                                    )
                                    projected = reduced.Projection(axes["sv"])
                                    projected.SetDirectory(0)
                                    if projected_total is None:
                                        projected_total = projected
                                    else:
                                        projected_total.Add(projected)
                                        projected.Delete()
                                suffix = "" if flavour is None else f"_{flavour}"
                                child = (
                                    f"{WPROBE_REGION[lepton]}_PCBTWP{wp1}_PCBTWP{wp2}{suffix}"
                                )
                                name = (
                                    f"average_SV_mass_Wjets_HyPER_ptW1_{low1:g}to{high1:g}"
                                    f"_ptW2_{low2:g}to{high2:g}_{category}_{child}"
                                )
                                output_key = (child, name)
                                if output_key in written_score_paths:
                                    if (
                                        score_spec.mode not in {"ordered", "ordered_count"}
                                        or not category.startswith(f"{label}_invalid_")
                                    ):
                                        raise RuntimeError(
                                            "Duplicate W-score projection outside the shared "
                                            f"ordered invalid category: {output_key}"
                                        )
                                    # The ordered and count-only controls share the exact
                                    # invalid-event population and ROOT child name. Publish
                                    # that physical category once; each fit mode still reads
                                    # and validates the same category in its own partition.
                                    continue
                                _write_histogram(
                                    destination, "pTSplits", child, name,
                                    projected_total,
                                )
                                written_score_paths.add(output_key)
                                score_written += 1
            finally:
                reduced.Delete()
    finally:
        parent.Delete()

    return {
        "raw_gn2": raw_written,
        "score": score_written,
        "source_reductions": source_reductions,
    }


_WMAX_PARENT_RANK = {"WP90": 0, "WP85": 1, "WP77": 2}

def _set_electron_selection_range(parent, selection, axis_index: int = 3) -> None:
    axis = parent.GetAxis(axis_index)
    if selection.token == "base":
        low, high = 0, 3
    elif selection.wp_rank in _WMAX_PARENT_RANK:
        low, high = 0, _WMAX_PARENT_RANK[selection.wp_rank]
    else:
        raise RuntimeError(
            f"Selection {selection.token!r} is incompatible with the ttbar "
            "ElectronCalibration parent: required W-jet axes are absent"
        )
    axis.SetRange(_value_bin(axis, low), _value_bin(axis, high))


def _set_electron_wmax_category_range(parent, category, partition_wps, axis_index: int = 3) -> None:
    """Select one exact WMax interval on the categorical rank axis."""
    ordered = tuple(str(value).removeprefix("WP") for value in partition_wps)
    rank_at_boundary = {"90": 0, "85": 1, "77": 2}
    if not ordered or any(value not in rank_at_boundary for value in ordered):
        raise RuntimeError(f"Unsupported electron WMax partition: {partition_wps!r}")

    categories = wmax_partition_categories(ordered)
    try:
        index = categories.index(category)
    except ValueError as exc:
        raise RuntimeError(
            f"WMax category {category.token!r} is not in partition {ordered!r}"
        ) from exc
    if index == 0:
        low, high = 0, 0
    elif index < len(ordered):
        low = rank_at_boundary[ordered[index - 1]] + 1
        high = rank_at_boundary[ordered[index]]
    else:
        low, high = rank_at_boundary[ordered[-1]] + 1, 3
    axis = parent.GetAxis(axis_index)
    axis.SetRange(_value_bin(axis, low), _value_bin(axis, high))


def _electron_category_root_region(region: str, category) -> str:
    stem = "Electron_basic_final_HyPER_B"
    if stem not in region:
        raise RuntimeError(f"Cannot attach WMax category to electron region {region!r}")
    return region.replace(stem, f"{stem}_{category.root_region_suffix}", 1)


def _ttbar_electron_single(source, destination, edges, is_data: bool,
                           selection_tokens: tuple[str, ...] | None = None,
                           wmax_category=None, wmax_partition=(),
                           projection_writer=_write_histogram) -> int:
    from selection_catalogue import require_selection

    region = "ElectronCalibrationParent" if is_data else "ElectronCalibrationTruthParent"
    variables = (
        "jet_bLep_HyPER_SV_mass", "jet_bLep_HyPER_pt",
        "jet_bLep_HyPER_GN2_quantile", "max_W_HyPER_GN2_WP_rank",
        "probe_HyPER_m_lb",
    ) + (() if is_data else ("jet_bLep_HyPER_fit_flavour",))
    parent = _read_parent(source, region, variables)
    if selection_tokens is None:
        selection_tokens = ("WAnti90",)
    selections = tuple(
        require_selection(token, fit_approved=True) for token in selection_tokens
    )
    written = 0
    flavours = ((None, None),) if is_data else (
        (None, None), *tuple(enumerate(ZLL_FLAVOURS))
    )
    try:
        for low, high in zip(edges, edges[1:]):
            reduced, axes = _ttbar_electron_reduced_parent(
                parent, low, high, is_data
            )
            try:
                for selection in selections:
                    output_region = (
                        "Electron_basic_final_HyPER_B"
                        if selection.token == "base"
                        else f"Electron_basic_final_HyPER_B_{selection.token}"
                    )
                    if wmax_category is not None:
                        output_region = _electron_category_root_region(
                            output_region, wmax_category
                        )
                    for wp, rank in PCBT_RANK.items():
                        for flavour_code, flavour in flavours:
                            suffix = "" if flavour is None else f"_{flavour}"
                            child = f"{output_region}_passPCBTWP{wp}{suffix}"
                            if wp == "100":
                                for mlb_low, mlb_high, label in MLB_BINS:
                                    _reset(reduced)
                                    _set_electron_selection_range(
                                        reduced, selection, axes["selection"]
                                    )
                                    if wmax_category is not None:
                                        _set_electron_wmax_category_range(
                                            reduced, wmax_category, wmax_partition,
                                            axes["selection"],
                                        )
                                    _value(reduced.GetAxis(axes["rank"]), rank)
                                    if flavour_code is not None:
                                        _value(
                                            reduced.GetAxis(axes["flavour"]),
                                            flavour_code,
                                        )
                                    _range(
                                        reduced.GetAxis(axes["mlb"]),
                                        mlb_low, mlb_high,
                                    )
                                    mlb_name = (
                                        f"jet_bLep_SV_mass_pt{low:g}to{high:g}"
                                        f"_mLB_{label}_{child}"
                                    )
                                    projection_writer(
                                        destination, "pTSplits", child, mlb_name,
                                        reduced.Projection(axes["sv"]),
                                    )
                                    written += 1
                            else:
                                _reset(reduced)
                                _set_electron_selection_range(
                                    reduced, selection, axes["selection"]
                                )
                                if wmax_category is not None:
                                    _set_electron_wmax_category_range(
                                        reduced, wmax_category, wmax_partition,
                                        axes["selection"],
                                    )
                                _value(reduced.GetAxis(axes["rank"]), rank)
                                if flavour_code is not None:
                                    _value(
                                        reduced.GetAxis(axes["flavour"]),
                                        flavour_code,
                                    )
                                name = (
                                    f"jet_bLep_SV_mass_pt{low:g}to{high:g}_{child}"
                                )
                                projection_writer(
                                    destination, "pTSplits", child, name,
                                    reduced.Projection(axes["sv"]),
                                )
                                written += 1
            finally:
                reduced.Delete()
    finally:
        parent.Delete()
    return written


def _ttbar_electron(source, destination, edges, is_data: bool,
                    selection_tokens: tuple[str, ...] | None = None) -> int:
    """Project the ordinary bLep selections (the WMax children are project_blep_wmax's)."""
    return _ttbar_electron_single(source, destination, edges, is_data, selection_tokens)


def _ttbar_blep_db_children(source, destination, edges, is_data: bool,
                            projection_writer=_write_histogram) -> int:
    """Project the tight bLep raw-D_b children into the ordinary fit input."""
    import ROOT

    region = "ElectronCalibrationParent" if is_data else "ElectronCalibrationTruthParent"
    variables = (
        "jet_bLep_HyPER_pt", "jet_bLep_HyPER_GN2_quantile",
        "max_W_HyPER_GN2_WP_rank", "jet_bLep_HyPER_GN2_b_discriminant_child",
    ) + (() if is_data else ("jet_bLep_HyPER_fit_flavour",))
    parent = _read_parent(source, region, variables)
    flavours = ((None, None),) if is_data else (
        (None, None), *tuple(enumerate(ZLL_FLAVOURS))
    )
    children = tuple(zip(BLEP_DB_CHILDREN, (2, 3, 4)))
    written = 0
    try:
        db_axis = parent.GetAxis(3)
        axis_edges = tuple(
            float(db_axis.GetBinLowEdge(i))
            for i in range(1, db_axis.GetNbins() + 2)
        )
        if axis_edges != BLEP_DB_EDGES:
            raise RuntimeError(
                f"Unexpected bLep D_b child edges in {region}: {axis_edges}"
            )

        for low, high in zip(edges, edges[1:]):
            for flavour_code, flavour in flavours:
                _reset(parent)
                _range(parent.GetAxis(0), low, high)
                _value(parent.GetAxis(1), PCBT_RANK["65"])
                _value(parent.GetAxis(2), 0)
                if flavour_code is not None:
                    _value(parent.GetAxis(4), flavour_code)
                elif not is_data:
                    flavour_axis = parent.GetAxis(4)
                    flavour_axis.SetRange(
                        _value_bin(flavour_axis, 0),
                        _value_bin(flavour_axis, 2),
                    )

                projected = parent.Projection(3, "E")
                if not projected:
                    raise RuntimeError(
                        f"bLep D_b projection failed for pT={low:g}-{high:g}, "
                        f"flavour={flavour or 'inclusive'}"
                    )
                projected.SetDirectory(0)
                try:
                    for bin_number in (0, 1, 5):
                        if (projected.GetBinContent(bin_number) != 0.0
                                or projected.GetBinError(bin_number) != 0.0):
                            raise RuntimeError(
                                f"bLep D_b invalid/flow content is nonzero at "
                                f"pT={low:g}-{high:g}, bin={bin_number}"
                            )
                    for child, source_bin in children:
                        output_region = (
                            f"{BLEP_DB_REGION}_Db{child}"
                            + ("" if flavour is None else f"_{flavour}")
                        )
                        name = f"jet_bLep_Db_pt{low:g}to{high:g}_{output_region}"
                        histogram = ROOT.TH1D(name, name, 1, 0.0, 1.0)
                        histogram.SetDirectory(0)
                        ROOT.SetOwnership(histogram, False)
                        histogram.Sumw2()
                        histogram.SetBinContent(1, projected.GetBinContent(source_bin))
                        histogram.SetBinError(1, projected.GetBinError(source_bin))
                        projection_writer(
                            destination, "pTSplits", output_region, name, histogram
                        )
                        written += 1
                finally:
                    projected.Delete()
    finally:
        parent.Delete()
    return written


def _ttbar_blep_score_single(
    source,
    destination,
    edges,
    is_data: bool,
    score_splits=(),
    wmax_category=None,
    wmax_partition=(),
    projection_writer=_write_histogram,
) -> int:
    """Publish additive bLep score children from the joint GN2 parent."""
    if not score_splits:
        return 0
    from selection_catalogue import require_selection

    written = 0
    flavours = ((None, None),) if is_data else (
        (None, None), *tuple(enumerate(ZLL_FLAVOURS))
    )
    for score_spec in score_splits:
        score = require_blep_score(score_spec.score)
        for edge in score_spec.edges:
            require_blep_score_edge(edge)
        schema = (BLEP_GN2_SCORE_RECO if is_data else BLEP_GN2_SCORE_TRUTH)[score]
        variables = schema.axes
        parent = _read_parent(source, schema.region, variables)
        selection = require_selection(score_spec.selection, fit_approved=True)
        if wmax_category is not None and selection.token != "base":
            raise RuntimeError("WMax-partitioned bLep score children require selection=base")
        try:
            for low, high in zip(edges, edges[1:]):
                reduced, axes = _ttbar_blep_score_reduced_parent(
                    parent, low, high, is_data, score
                )
                try:
                    categories = blep_score_category_tokens(
                        score, score_spec.mode, score_spec.edges
                    )
                    for wp in score_spec.parents:
                        parent_rank = PCBT_RANK[require_blep_parent(wp)]
                        mlb_bins = MLB_BINS if str(wp) == "100" else ((None, None, None),)
                        for mlb_low, mlb_high, mlb_label in mlb_bins:
                            for flavour_code, flavour in flavours:
                                for category_index, category in enumerate(categories):
                                    score_child_token(
                                        score, wp, score_spec.mode,
                                        score_spec.edges, category,
                                    )
                                    projected_total = None
                                    for category_selection in _blep_score_category_selections(
                                        score_spec, category_index
                                    ):
                                        _reset(reduced)
                                        _value(reduced.GetAxis(axes["pcbt"]), parent_rank)
                                        _set_electron_selection_range(
                                            reduced,
                                            selection,
                                            axes["selection"],
                                        )
                                        if wmax_category is not None:
                                            _set_electron_wmax_category_range(
                                                reduced, wmax_category, wmax_partition,
                                                axes["selection"],
                                            )
                                        if mlb_low is not None:
                                            _range(
                                                reduced.GetAxis(axes["mlb"]),
                                                mlb_low,
                                                mlb_high,
                                            )
                                        if flavour_code is not None:
                                            _value(
                                                reduced.GetAxis(axes["flavour"]),
                                                flavour_code,
                                            )
                                        elif not is_data:
                                            flavour_axis = reduced.GetAxis(axes["flavour"])
                                            flavour_axis.SetRange(
                                                _value_bin(flavour_axis, 0),
                                                _value_bin(flavour_axis, 2),
                                            )
                                        _apply_blep_score_category_selection(
                                            reduced, category_selection, axes
                                        )
                                        projected = reduced.Projection(axes["sv"])
                                        projected.SetDirectory(0)
                                        if projected_total is None:
                                            projected_total = projected
                                        else:
                                            projected_total.Add(projected)
                                            projected.Delete()
                                    if (
                                        score_spec.invalid == "omit_if_zero"
                                        and "_invalid_" in f"_{category}_"
                                    ):
                                        _assert_exact_zero(
                                            projected_total,
                                            f"bLep {score} selection={selection.token} "
                                            f"PCBT{wp} pT={low:g}-{high:g} "
                                            f"category={category}",
                                        )
                                        projected_total.Delete()
                                        continue
                                    region = blep_score_root_region(
                                        selection.token,
                                        wp,
                                        category,
                                        flavour,
                                    )
                                    base_name = blep_score_histoname(
                                        "HyPER",
                                        selection.token,
                                        wp,
                                        category,
                                        flavour,
                                        (low, high),
                                        mlb_label,
                                    ).rsplit("/", 1)[-1]
                                    name = base_name
                                    if wmax_category is not None:
                                        base_region = region
                                        region = _electron_category_root_region(
                                            region, wmax_category
                                        )
                                        name = base_name.replace(
                                            base_region, region, 1
                                        )
                                    projection_writer(
                                        destination,
                                        "pTSplits",
                                        region,
                                        name,
                                        projected_total,
                                    )
                                    written += 1
                finally:
                    reduced.Delete()
        finally:
            parent.Delete()
    return written


def _ttbar_blep_score(source, destination, edges, is_data: bool, score_splits=()) -> int:
    """Project the bLep score children (the WMax children are project_blep_wmax's)."""
    return _ttbar_blep_score_single(source, destination, edges, is_data, score_splits)


# Base WMax partitions: additive inputs for exhaustive partitions of the Base selection. The ordinary Base/selected
# inputs remain available; Fit chooses parent or children. All category and score geometry is owned by the
# projection functions above.
def configured_partitions(settings):
    return tuple(tuple(str(wp) for wp in entry)
                 for entry in settings.get('blep_wmax_partitions', ()))


def project_blep_wmax(source, output, is_data, partitions, edges,
                      score_splits=(), *, write=False):
    built_wmax_categories(partitions)
    if any(spec.selection != 'base' for spec in score_splits):
        raise ValueError('WMax bLep score projections require selection=base')

    def validate(destination, directory, region, name, hist):
        try:
            validate_saved_projection(destination, region, name, hist)
        finally:
            hist.Delete()

    writer = _write_histogram if write else validate
    count = 0
    checks = 0
    for partition in partitions:
        categories = wmax_partition_categories(partition)
        for category in categories:
            count += _ttbar_electron_single(
                source, output, edges, is_data, ('base',), category, partition,
                projection_writer=writer)
            count += _ttbar_blep_score_single(
                source, output, edges, is_data, score_splits, category, partition,
                projection_writer=writer)
        def validate_parent(destination, directory, region, name, hist):
            nonlocal checks
            try:
                children = []
                for category in categories:
                    child_region = _electron_category_root_region(region, category)
                    children.append(_output_snapshot(destination, child_region,
                                                     name.replace(region, child_region, 1)))
                _assert_equal(_snapshot(hist), _sum_snapshots(children),
                              f'Base = WMax children: {region}/{name}')
                checks += 1
            finally:
                hist.Delete()

        _ttbar_electron_single(source, output, edges, is_data, ('base',),
                               projection_writer=validate_parent)
        _ttbar_blep_score_single(source, output, edges, is_data, score_splits,
                                 projection_writer=validate_parent)
    return dict(histogram_objects=count, closure_checks=count+checks)
