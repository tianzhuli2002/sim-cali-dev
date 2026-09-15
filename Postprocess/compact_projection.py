"""Exact compact-parent projections for fit-ready calibration histograms."""

from __future__ import annotations

from pathlib import Path

from projection_core import (
    _assert_equal,
    _histogram_name,
    _matching_edge_bin,
    _output_snapshot,
    _projected_snapshot,
    _projection_nd,
    _range,
    _read_parent,
    _reset,
    _score_state,
    _snapshot,
    _sum_snapshots,
    _validate_flavours,
    _value,
    _value_bin,
    _verify_dense_axis,
    _write,
    _write_histogram,
)
from selection_catalogue import (
    score_category_tokens,
    score_fold_low_token,
    wprobe_score_label,
)
from ttbar_projection import (
    GN2_OUTPUT_STATE,
    GN2_PAIRS,
    MLB_BINS,
    PCBT_RANK,
    RAW_GN2_VARIABLES,
    W_CHARM_AXIS,
    W_CHARM_VARIABLES,
    W_FLAVOURS,
    ZLL_FLAVOURS,
    _WMAX_PARENT_RANK,
    _apply_wprobe_score_category_selection,
    _set_electron_selection_range,
    _ttbar_electron,
    _ttbar_electron_reduced_parent,
    _ttbar_gn2,
    _ttbar_pt_cells,
    _ttbar_w,
    _ttbar_w_auxiliary,
    _ttbar_w_auxiliary_reduced_parent,
    _ttbar_w_efficiency_inputs,
    _ttbar_w_efficiency_reduced_parent,
    _ttbar_w_reduced_parent,
    _ttbar_w_score,
    _wprobe_score_category_selections,
    _wprobe_score_reduced_parent,
)
from zll_projection import (
    DIRECT_COMMON_ZLL_AXIS,
    DIRECT_COMMON_ZLL_RECO_PARENT,
    DIRECT_COMMON_ZLL_TRUTH_PARENT,
    DIRECT_COMMON_ZLL_TRUTH_VARIABLES,
    DIRECT_COMMON_ZLL_VARIABLES,
    DIRECT_ZLL_AXIS,
    DIRECT_ZLL_TRUTH_VARIABLES,
    DIRECT_ZLL_VARIABLES,
    ZLL_AXIS,
    ZLL_TRUTH_VARIABLES,
    ZLL_VARIABLES,
    _direct_zll,
    _direct_zll_common,
    _direct_zll_reduced_parent,
    _direct_zll_common_reduced_parent,
    _project_zll_score_category,
    _set_zll_flavour,
    _write_zll_score_children_from_reduced,
    _zll,
    _zll_flavours,
    _zll_reduced_parent,
    _zll_score_variant_category_range,
)


def project_compact_parents(source_path: Path, output_path: Path, topology: str,
                            schemes, is_data: bool,
                            selections: tuple[str, ...] | None = None,
                            raw_gn2_pairs: tuple[str, ...] | None = None,
                            score_projections=(),
                            wprobe_score_splits=()) -> dict:
    """Project one explicit data or MC compact-parent contract."""
    import ROOT

    source = ROOT.TFile.Open(str(source_path), "READ")
    if not source or source.IsZombie():
        raise RuntimeError(f"Cannot open compact-parent source {source_path}")
    destination = ROOT.TFile.Open(str(output_path), "RECREATE")
    if not destination or destination.IsZombie():
        source.Close()
        raise RuntimeError(f"Cannot create compact projection output {output_path}")
    try:
        if topology == "ttbar":
            if len(schemes) != 1:
                raise RuntimeError("ttbar compact projection requires one pT scheme")
            auxiliary = _ttbar_w_auxiliary(
                source, destination, schemes[0].edges, is_data,
                raw_pair_tokens=raw_gn2_pairs,
                score_splits=wprobe_score_splits,
            )
            result = {
                "w_core": _ttbar_w(source, destination, schemes[0].edges, is_data),
                "w_raw_gn2": auxiliary["raw_gn2"],
                "w_score": auxiliary["score"],
                "electron": _ttbar_electron(
                    source, destination, schemes[0].edges, is_data, selections,
                ),
            }
            if not is_data:
                result["w_efficiency_inputs"] = _ttbar_w_efficiency_inputs(
                    source, destination
                )
        elif topology == "zll":
            zll_result = _zll(
                source,
                destination,
                schemes,
                is_data,
                score_projections=score_projections,
            )
            direct_result = _direct_zll(
                source,
                destination,
                schemes,
                is_data,
                score_projections=score_projections,
            )
            direct_common_result = _direct_zll_common(
                source,
                destination,
                schemes,
                is_data,
            )
            result = {
                "zll": {
                    "histograms": zll_result["histograms"],
                    "sparse_projections": zll_result["sparse_projections"],
                },
                "zll_score": zll_result["score_histograms"],
                "zll_direct": {
                    "histograms": direct_result["histograms"],
                    "sparse_projections": direct_result["sparse_projections"],
                },
                "zll_direct_score": direct_result["score_histograms"],
                "zll_direct_common": {
                    "histograms": direct_common_result["histograms"],
                    "sparse_projections": direct_common_result["sparse_projections"],
                },
                "zll_direct_common_score": direct_common_result["score_histograms"],
            }
        else:
            raise ValueError(f"Unknown topology {topology!r}")
        destination.Write()
        return result
    finally:
        destination.Close()
        source.Close()

def _validate_wprobe_score_children(source, output, edges, is_data: bool,
                                    score_splits=()) -> int:
    """Check each configured W score partition against independent source projections."""
    if not score_splits:
        return 0
    parent_region = (
        "MuonCalibrationRawGN2Parent" if is_data
        else "MuonCalibrationRawGN2TruthParent"
    )
    variables = W_CHARM_VARIABLES + (() if is_data else ("jet_W_HyPER_ordered_fit_flavour",))
    parent = _read_parent(source, parent_region, variables)
    expected_paths = set()
    category_markers = set()
    checks = 0
    try:
        for score_spec in score_splits:
            label = wprobe_score_label(score_spec.score)
            categories = score_category_tokens(label, score_spec.mode, score_spec.edges)
            category_markers.update(f"_{category}_" for category in categories)
            for pair_token in score_spec.parents:
                wp1, wp2 = pair_token.split("x", 1)
                for category_index, category in enumerate(categories):
                    for flavour_code, flavour in (
                        ((None, None),) if is_data else
                        ((None, None), *tuple(enumerate(W_FLAVOURS)))
                    ):
                        for w1_index, (low1, high1) in enumerate(zip(edges, edges[1:])):
                            for w2_index, (low2, high2) in enumerate(zip(edges, edges[1:])):
                                # Match the ordinary W output's triangular pT convention.
                                if w2_index > w1_index:
                                    continue
                                expected = []
                                for selection in _wprobe_score_category_selections(
                                    score_spec, category_index
                                ):
                                    _reset(parent)
                                    _range(parent.GetAxis(1), low1, high1)
                                    _range(parent.GetAxis(2), low2, high2)
                                    _value(parent.GetAxis(3), PCBT_RANK[wp1])
                                    _value(parent.GetAxis(4), PCBT_RANK[wp2])
                                    if flavour_code is not None:
                                        _value(parent.GetAxis(len(W_CHARM_VARIABLES)), flavour_code)
                                    _apply_wprobe_score_category_selection(parent, selection)
                                    expected.append(_projected_snapshot(parent))
                                expected = _sum_snapshots(expected)
                                suffix = "" if flavour is None else f"_{flavour}"
                                child = (
                                    f"Muon_basic_final_HyPER_B_PCBTWP{wp1}_PCBTWP{wp2}{suffix}"
                                )
                                name = (
                                    f"average_SV_mass_Wjets_HyPER_ptW1_{low1:g}to{high1:g}"
                                    f"_ptW2_{low2:g}to{high2:g}_{category}_{child}"
                                )
                                actual = _output_snapshot(output, child, name)
                                _assert_equal(
                                    expected, actual,
                                    f"W score source projection {pair_token} "
                                    f"pT {low1:g}-{high1:g}/{low2:g}-{high2:g} {category}",
                                )
                                expected_paths.add(f"pTSplits/{child}/{name}")
                                if not is_data and flavour is None:
                                    _validate_flavours(output, child, name, W_FLAVOURS)
                                checks += 1

                # The configured score categories are exhaustive and disjoint;
                # check their Sumw/Sumw2 closure against the ordinary parent.
                for w1_index, (low1, high1) in enumerate(zip(edges, edges[1:])):
                    for w2_index, (low2, high2) in enumerate(zip(edges, edges[1:])):
                        if w2_index > w1_index:
                            continue
                        for flavour_code, flavour in (
                            ((None, None),) if is_data else
                            ((None, None), *tuple(enumerate(W_FLAVOURS)))
                        ):
                            suffix = "" if flavour is None else f"_{flavour}"
                            child = (
                                f"Muon_basic_final_HyPER_B_PCBTWP{wp1}_PCBTWP{wp2}{suffix}"
                            )
                            parts = []
                            for category in categories:
                                name = (
                                    f"average_SV_mass_Wjets_HyPER_ptW1_{low1:g}to{high1:g}"
                                    f"_ptW2_{low2:g}to{high2:g}_{category}_{child}"
                                )
                                parts.append(_output_snapshot(output, child, name))
                            ordinary = (
                                f"jet_bLep_SV_mass_ptW1_{low1:g}to{high1:g}"
                                f"_ptW2_{low2:g}to{high2:g}_{child}"
                            )
                            _assert_equal(
                                _output_snapshot(output, child, ordinary),
                                _sum_snapshots(parts),
                                f"W score partition closure {pair_token} "
                                f"pT {low1:g}-{high1:g}/{low2:g}-{high2:g}{suffix}",
                            )
    finally:
        parent.Delete()

    split = output.GetDirectory("pTSplits")
    actual_paths = set()
    for region_key in split.GetListOfKeys() or []:
        region_name = str(region_key.GetName())
        directory = split.GetDirectory(region_name)
        if not directory:
            continue
        for key in directory.GetListOfKeys() or []:
            name = str(key.GetName())
            if any(marker in f"_{name}_" for marker in category_markers):
                actual_paths.add(f"pTSplits/{region_name}/{name}")
    if actual_paths != expected_paths:
        raise RuntimeError(
            "W-probe score child inventory mismatch: "
            f"missing={sorted(expected_paths - actual_paths)}, "
            f"extra={sorted(actual_paths - expected_paths)}"
        )
    return checks

def _validate_ttbar(source, output, edges, is_data: bool,
                    selection_tokens: tuple[str, ...] | None = None,
                    raw_pair_tokens: tuple[str, ...] | None = None,
                    wprobe_score_splits=()) -> dict[str, int]:
    from selection_catalogue import require_raw_gn2_parent_pair, require_selection

    if selection_tokens is None:
        selection_tokens = ("WAnti90",)
    if len(selection_tokens) != len(set(selection_tokens)):
        raise RuntimeError(f"Duplicate ttbar derived selections: {selection_tokens}")
    selections = tuple(
        require_selection(token, fit_approved=True) for token in selection_tokens
    )
    if raw_pair_tokens is None:
        raw_pair_tokens = tuple(f"{wp1}x{wp2}" for wp1, wp2 in GN2_PAIRS)
    if len(raw_pair_tokens) != len(set(raw_pair_tokens)):
        raise RuntimeError(f"Duplicate raw-GN2 parent pairs: {raw_pair_tokens}")
    raw_pairs = tuple(
        require_raw_gn2_parent_pair(token) for token in raw_pair_tokens
    )
    core_region = "MuonCalibrationParent" if is_data else "MuonCalibrationTruthParent"
    core_variables = (
        "average_SV_mass_Wjets_HyPER", "jet_W1_HyPER_pt", "jet_W2_HyPER_pt",
        "jet_W1_HyPER_PCBT_rank", "jet_W2_HyPER_PCBT_rank",
    ) + (() if is_data else ("jet_W_HyPER_ordered_fit_flavour",))
    core = _read_parent(source, core_region, core_variables)
    checks = 0
    try:
        for w1_index, (low1, high1) in enumerate(zip(edges, edges[1:])):
            for w2_index, (low2, high2) in enumerate(zip(edges, edges[1:])):
                if w2_index > w1_index:
                    continue
                _range(core.GetAxis(1), low1, high1)
                _range(core.GetAxis(2), low2, high2)
                core.GetAxis(3).SetRange(
                    core.GetAxis(3).FindFixBin(1), core.GetAxis(3).FindFixBin(6)
                )
                core.GetAxis(4).SetRange(
                    core.GetAxis(4).FindFixBin(1), core.GetAxis(4).FindFixBin(6)
                )
                expected = _projected_snapshot(core)
                parts = []
                for wp1 in PCBT_RANK:
                    for wp2 in PCBT_RANK:
                        region = f"Muon_basic_final_HyPER_B_PCBTWP{wp1}_PCBTWP{wp2}"
                        stem = (
                            f"jet_bLep_SV_mass_ptW1_{low1:g}to{high1:g}"
                            f"_ptW2_{low2:g}to{high2:g}"
                        )
                        name = f"{stem}_{region}"
                        parts.append(_output_snapshot(output, region, name))
                        if not is_data:
                            _validate_flavours(output, region, name, W_FLAVOURS)
                _assert_equal(expected, _sum_snapshots(parts), "W PCBT partition closure")
                checks += 1
                _reset(core)
    finally:
        core.Delete()

    raw_region = "MuonCalibrationRawGN2Parent" if is_data else "MuonCalibrationRawGN2TruthParent"
    raw_variables = W_CHARM_VARIABLES + (() if is_data else ("jet_W_HyPER_ordered_fit_flavour",))
    raw = _read_parent(source, raw_region, raw_variables)
    try:
        for pair in raw_pairs:
            wp1, wp2 = pair.split("x")
            for w1_index, (low1, high1) in enumerate(zip(edges, edges[1:])):
                for w2_index, (low2, high2) in enumerate(zip(edges, edges[1:])):
                    if w2_index > w1_index:
                        continue
                    _range(raw.GetAxis(1), low1, high1)
                    _range(raw.GetAxis(2), low2, high2)
                    _value(raw.GetAxis(3), PCBT_RANK[wp1])
                    _value(raw.GetAxis(4), PCBT_RANK[wp2])
                    expected = _projected_snapshot(raw)
                    region = f"Muon_basic_final_HyPER_B_PCBTWP{wp1}_PCBTWP{wp2}"
                    pieces = []
                    for state in ("GN2lt6", "GN2ge6"):
                        name = (
                            f"average_SV_mass_Wjets_HyPER_ptW1_{low1:g}to{high1:g}"
                            f"_ptW2_{low2:g}to{high2:g}_{GN2_OUTPUT_STATE[state]}_{region}"
                        )
                        pieces.append(_output_snapshot(output, region, name))
                    _assert_equal(expected, _sum_snapshots(pieces), "raw GN2 threshold closure")
                    ordinary_name = (
                        f"jet_bLep_SV_mass_ptW1_{low1:g}to{high1:g}"
                        f"_ptW2_{low2:g}to{high2:g}_{region}"
                    )
                    _assert_equal(
                        _output_snapshot(output, region, ordinary_name),
                        _sum_snapshots(pieces),
                        "raw GN2 children to ordinary W-template closure",
                    )
                    if not is_data:
                        for state in ("GN2lt6", "GN2ge6"):
                            name = (
                                f"average_SV_mass_Wjets_HyPER_ptW1_{low1:g}to{high1:g}"
                                f"_ptW2_{low2:g}to{high2:g}_{GN2_OUTPUT_STATE[state]}_{region}"
                            )
                            _validate_flavours(output, region, name, W_FLAVOURS)
                    checks += 1
                    _reset(raw)
    finally:
        raw.Delete()

    score_checks = _validate_wprobe_score_children(
        source, output, edges, is_data, wprobe_score_splits,
    )

    electron_region = "ElectronCalibrationParent" if is_data else "ElectronCalibrationTruthParent"
    electron_variables = (
        "jet_bLep_HyPER_SV_mass", "jet_bLep_HyPER_pt",
        "jet_bLep_HyPER_GN2_quantile", "max_W_HyPER_GN2_WP_rank",
        "probe_HyPER_m_lb",
    ) + (() if is_data else ("jet_bLep_HyPER_fit_flavour",))
    electron = _read_parent(source, electron_region, electron_variables)
    try:
        output_file = output
        split = output_file.GetDirectory("pTSplits")
        if not split:
            raise RuntimeError("Missing pTSplits while validating ttbar electron selections")
        expected_regions = set()
        for selection in selections:
            output_region = (
                "Electron_basic_final_HyPER_B"
                if selection.token == "base"
                else f"Electron_basic_final_HyPER_B_{selection.token}"
            )
            flavour_suffixes = ("",) if is_data else ("", "_l", "_c", "_b")
            expected_regions.update(
                f"{output_region}_passPCBTWP{wp}{suffix}"
                for wp in PCBT_RANK
                for suffix in flavour_suffixes
            )
        actual_regions = {
            str(key.GetName())
            for key in split.GetListOfKeys() or []
            if str(key.GetName()).startswith("Electron_basic_final_HyPER_B")
        }
        if actual_regions != expected_regions:
            raise RuntimeError(
                "ttbar electron selection inventory mismatch: "
                f"missing={sorted(expected_regions - actual_regions)}, "
                f"extra={sorted(actual_regions - expected_regions)}"
            )
        for low, high in zip(edges, edges[1:]):
            for selection in selections:
                _range(electron.GetAxis(1), low, high)
                electron.GetAxis(2).SetRange(
                    electron.GetAxis(2).FindFixBin(1), electron.GetAxis(2).FindFixBin(6)
                )
                _set_electron_selection_range(electron, selection)
                expected = _projected_snapshot(electron)
                rank_parts = []
                output_region = (
                    "Electron_basic_final_HyPER_B"
                    if selection.token == "base"
                    else f"Electron_basic_final_HyPER_B_{selection.token}"
                )
                for wp in PCBT_RANK:
                    region = f"{output_region}_passPCBTWP{wp}"
                    if wp == "100":
                        mlb_parts = []
                        for _, _, label in MLB_BINS:
                            name = (
                                f"jet_bLep_SV_mass_pt{low:g}to{high:g}_mLB_{label}_{region}"
                            )
                            mlb_parts.append(_output_snapshot(output, region, name))
                            if not is_data:
                                _validate_flavours(output, region, name, ZLL_FLAVOURS)
                        rank_parts.append(_sum_snapshots(mlb_parts))
                    else:
                        name = f"jet_bLep_SV_mass_pt{low:g}to{high:g}_{region}"
                        rank_parts.append(_output_snapshot(output, region, name))
                        if not is_data:
                            _validate_flavours(output, region, name, ZLL_FLAVOURS)
                _assert_equal(expected, _sum_snapshots(rank_parts), "electron PCBT/mLB closure")
                checks += 1
                _reset(electron)
    finally:
        electron.Delete()
    return {"closure_checks": checks + score_checks}

def _validate_zll(source, output, schemes, is_data: bool) -> dict[str, int]:
    region = "ZllCalibrationGN2FlipParent" if is_data else "ZllCalibrationGN2FlipTruthParent"
    variables = ZLL_VARIABLES if is_data else ZLL_TRUTH_VARIABLES
    parent = _read_parent(source, region, variables)
    checks = 0
    try:
        for scheme in schemes:
            for low, high in zip(scheme.edges, scheme.edges[1:]):
                _range(parent.GetAxis(1), low, high)
                parent.GetAxis(3).SetRange(
                    parent.GetAxis(3).FindFixBin(1), parent.GetAxis(3).FindFixBin(6)
                )
                expected = _projected_snapshot(parent)
                parts = []
                for wp in PCBT_RANK:
                    child = f"Zll_basic_final_GN2Flip_passPCBTWP{wp}"
                    name = f"jet1_SV_mass_pt{low:g}to{high:g}_{child}"
                    parts.append(_output_snapshot(output, child, name))
                    if not is_data:
                        _validate_flavours(output, child, name, ZLL_FLAVOURS)
                _assert_equal(expected, _sum_snapshots(parts), "Zll PCBT partition closure")
                checks += 1
                _reset(parent)
    finally:
        parent.Delete()
    return {"closure_checks": checks}


def _validate_direct_zll(source, output, schemes, is_data: bool) -> dict[str, int]:
    """Validate direct nominal-GN2 PCBT partitioning from its own parent."""
    native = [scheme for scheme in schemes if scheme.name == "native"]
    if len(native) != 1:
        raise RuntimeError(
            "Direct Zll validation requires exactly one pt_schemes.native entry"
        )
    native = native[0]
    region = (
        "Zll_basic_final_GN2DiagnosticsReco"
        if is_data
        else "Zll_basic_final_GN2DiagnosticsTruth"
    )
    variables = DIRECT_ZLL_VARIABLES if is_data else DIRECT_ZLL_TRUTH_VARIABLES
    parent = _read_parent(source, region, variables)
    checks = 0
    try:
        for interval_index, (low, high) in enumerate(
            zip(native.edges, native.edges[1:]), start=1
        ):
            _reset(parent)
            _value(parent.GetAxis(DIRECT_ZLL_AXIS["pt"]), interval_index)
            parent.GetAxis(DIRECT_ZLL_AXIS["rank"]).SetRange(
                parent.GetAxis(DIRECT_ZLL_AXIS["rank"]).FindFixBin(1),
                parent.GetAxis(DIRECT_ZLL_AXIS["rank"]).FindFixBin(6),
            )
            expected = _projected_snapshot(parent)
            parts = []
            for wp in PCBT_RANK:
                child = f"Zll_basic_final_GN2v01_passPCBTWP{wp}"
                name = f"jet1_SV_mass_pt{low:g}to{high:g}_{child}"
                parts.append(_output_snapshot(output, child, name))
                if not is_data:
                    _validate_flavours(output, child, name, ZLL_FLAVOURS)
            _assert_equal(
                expected,
                _sum_snapshots(parts),
                "Zll direct nominal-GN2 PCBT partition closure",
            )
            checks += 1
    finally:
        parent.Delete()
    return {"closure_checks": checks}


def _validate_direct_zll_common(source, output, schemes, is_data: bool) -> dict[str, int]:
    """Validate direct nominal-GN2 partitioning on the common pT parent."""
    common = [scheme for scheme in schemes if scheme.name == "common"]
    if not common:
        return {"closure_checks": 0}
    if len(common) != 1:
        raise RuntimeError(
            "Direct common-pT validation requires exactly one pt_schemes.common entry"
        )
    common = common[0]
    region = (
        DIRECT_COMMON_ZLL_RECO_PARENT
        if is_data
        else DIRECT_COMMON_ZLL_TRUTH_PARENT
    )
    variables = (
        DIRECT_COMMON_ZLL_VARIABLES
        if is_data
        else DIRECT_COMMON_ZLL_TRUTH_VARIABLES
    )
    parent = _read_parent(source, region, variables)
    checks = 0
    try:
        for low, high in zip(common.edges, common.edges[1:]):
            _reset(parent)
            _range(parent.GetAxis(DIRECT_COMMON_ZLL_AXIS["pt"]), low, high)
            parent.GetAxis(DIRECT_COMMON_ZLL_AXIS["rank"]).SetRange(
                parent.GetAxis(DIRECT_COMMON_ZLL_AXIS["rank"]).FindFixBin(1),
                parent.GetAxis(DIRECT_COMMON_ZLL_AXIS["rank"]).FindFixBin(6),
            )
            expected = _projected_snapshot(parent)
            parts = []
            for wp in PCBT_RANK:
                child = f"Zll_basic_final_GN2v01_passPCBTWP{wp}"
                name = f"jet1_SV_mass_pt{low:g}to{high:g}_{child}"
                parts.append(_output_snapshot(output, child, name))
                if not is_data:
                    _validate_flavours(output, child, name, ZLL_FLAVOURS)
            _assert_equal(
                expected,
                _sum_snapshots(parts),
                "Zll direct common-pT nominal-GN2 PCBT partition closure",
            )
            checks += 1
    finally:
        parent.Delete()
    return {"closure_checks": checks}

def _validate_zll_score_children(
    source,
    output,
    schemes,
    score_projections,
    is_data: bool,
) -> int:
    'Validate score children against the canonical GN2Flip parent.'
    from selection_catalogue import require_zll_pcbt_interval

    if not score_projections:
        return 0

    native = [scheme for scheme in schemes if scheme.name == "native"]
    if len(native) != 1:
        raise RuntimeError(
            "Zll score validation requires exactly one pt_schemes.native entry"
        )
    native = native[0]

    region = (
        "ZllCalibrationGN2FlipParent"
        if is_data
        else "ZllCalibrationGN2FlipTruthParent"
    )
    variables = ZLL_VARIABLES if is_data else ZLL_TRUTH_VARIABLES
    parent = _read_parent(source, region, variables)

    expected_paths = set()
    checks = 0
    try:
        for projection in score_projections:
            if projection.score != "c_vs_light":
                raise RuntimeError(
                    f"Unsupported Zll validation score {projection.score!r}"
                )

            for variant in projection.resolved_variants():
                categories = score_category_tokens(
                    "C", variant.mode, variant.edges
                )
                for parent_label in (variant.parents or projection.parents):
                    interval = require_zll_pcbt_interval(parent_label)

                    for low, high in zip(native.edges, native.edges[1:]):
                        for flavour_code, flavour in _zll_flavours(is_data):
                            expected_parts = []
                            output_parts = []
                            suffix = "" if flavour is None else f"_{flavour}"
                            child = (
                                f"Zll_basic_final_GN2Flip_"
                                f"passPCBTWP{interval.pass_wp}{suffix}"
                            )

                            for category_index, category in enumerate(categories):
                                _reset(parent)
                                _range(
                                    parent.GetAxis(ZLL_AXIS["pt"]),
                                    low,
                                    high,
                                )
                                _value(
                                    parent.GetAxis(ZLL_AXIS["rank"]),
                                    interval.rank,
                                )
                                if not is_data:
                                    _set_zll_flavour(
                                        parent.GetAxis(ZLL_AXIS["flavour"]),
                                        flavour_code,
                                    )
                                _zll_score_variant_category_range(
                                    parent,
                                    category_index,
                                    variant,
                                    score_axis_index=ZLL_AXIS["score"],
                                    status_axis_index=ZLL_AXIS["status"],
                                )
                                expected_category = _projected_snapshot(parent)
                                expected_parts.append(expected_category)

                                name = (
                                    f"jet1_SV_mass_pt{low:g}to{high:g}_"
                                    f"{category}_{child}"
                                )
                                output_category = _output_snapshot(
                                    output, child, name
                                )
                                output_parts.append(output_category)
                                _assert_equal(
                                    expected_category,
                                    output_category,
                                    f"Zll GN2Flip score source projection "
                                    f"{parent_label} pT {low:g}-{high:g} "
                                    f"{category}{suffix}",
                                )
                                expected_paths.add(
                                    f"pTSplits/{child}/{name}"
                                )

                                if flavour is None and not is_data:
                                    _validate_flavours(
                                        output,
                                        child,
                                        name,
                                        ZLL_FLAVOURS,
                                    )

                            expected_sum = _sum_snapshots(expected_parts)
                            output_sum = _sum_snapshots(output_parts)
                            _assert_equal(
                                expected_sum,
                                output_sum,
                                f"Zll score output closure {parent_label} "
                                f"pT {low:g}-{high:g}{suffix}",
                            )

                            ordinary_name = (
                                f"jet1_SV_mass_pt{low:g}to{high:g}_{child}"
                            )
                            ordinary = _output_snapshot(
                                output, child, ordinary_name
                            )
                            _assert_equal(
                                ordinary,
                                output_sum,
                                f"Zll GN2Flip parent = score partition "
                                f"{parent_label} pT {low:g}-{high:g}{suffix}",
                            )

                            if variant.mode == "binary":
                                rest_token = score_fold_low_token(
                                    "C", variant.edges
                                )
                                rest_name = (
                                    f"jet1_SV_mass_pt{low:g}to{high:g}_"
                                    f"{rest_token}_{child}"
                                )
                                rest = _output_snapshot(
                                    output, child, rest_name
                                )
                                expected_rest = _sum_snapshots(
                                    (expected_parts[0], expected_parts[-1])
                                )
                                _assert_equal(
                                    expected_rest,
                                    rest,
                                    f"Zll fold-low rest closure {parent_label} "
                                    f"pT {low:g}-{high:g}{suffix}",
                                )
                                expected_paths.add(
                                    f"pTSplits/{child}/{rest_name}"
                                )
                                if flavour is None and not is_data:
                                    _validate_flavours(
                                        output,
                                        child,
                                        rest_name,
                                        ZLL_FLAVOURS,
                                    )

                            checks += 1
    finally:
        parent.Delete()

    split = output.GetDirectory("pTSplits")
    actual_paths = set()
    for region_key in split.GetListOfKeys() or []:
        region_name = str(region_key.GetName())
        if not region_name.startswith("Zll_basic_final_GN2Flip_"):
            continue
        directory = split.GetDirectory(region_name)
        for key in directory.GetListOfKeys() or []:
            name = str(key.GetName())
            if "_C_" in f"_{name}_":
                actual_paths.add(f"pTSplits/{region_name}/{name}")

    if actual_paths != expected_paths:
        raise RuntimeError(
            "Zll score child inventory mismatch: "
            f"missing={sorted(expected_paths - actual_paths)}, "
            f"extra={sorted(actual_paths - expected_paths)}"
        )

    return checks


def _validate_direct_zll_score_children(
    source,
    output,
    schemes,
    score_projections,
    is_data: bool,
) -> int:
    """Validate direct score children without reinterpreting their PCBT rank."""
    from selection_catalogue import require_zll_pcbt_interval

    if not score_projections:
        return 0
    native = [scheme for scheme in schemes if scheme.name == "native"]
    if len(native) != 1:
        raise RuntimeError(
            "Direct Zll score validation requires exactly one pt_schemes.native entry"
        )
    native = native[0]
    region = (
        "Zll_basic_final_GN2DiagnosticsReco"
        if is_data
        else "Zll_basic_final_GN2DiagnosticsTruth"
    )
    variables = DIRECT_ZLL_VARIABLES if is_data else DIRECT_ZLL_TRUTH_VARIABLES
    parent = _read_parent(source, region, variables)
    expected_paths = set()
    checks = 0
    try:
        for projection in score_projections:
            if projection.score != "c_vs_light":
                raise RuntimeError(
                    f"Unsupported direct Zll validation score {projection.score!r}"
                )
            for variant in projection.resolved_variants():
                categories = score_category_tokens("C", variant.mode, variant.edges)
                for parent_label in (variant.parents or projection.parents):
                    interval = require_zll_pcbt_interval(parent_label)
                    for interval_index, (low, high) in enumerate(
                        zip(native.edges, native.edges[1:]), start=1
                    ):
                        for flavour_code, flavour in _zll_flavours(is_data):
                            expected_parts = []
                            output_parts = []
                            suffix = "" if flavour is None else f"_{flavour}"
                            child = (
                                "Zll_basic_final_GN2v01_"
                                f"passPCBTWP{interval.pass_wp}{suffix}"
                            )
                            for category_index, category in enumerate(categories):
                                _reset(parent)
                                _value(
                                    parent.GetAxis(DIRECT_ZLL_AXIS["pt"]),
                                    interval_index,
                                )
                                _value(
                                    parent.GetAxis(DIRECT_ZLL_AXIS["rank"]),
                                    interval.rank,
                                )
                                if not is_data:
                                    _set_zll_flavour(
                                        parent.GetAxis(DIRECT_ZLL_AXIS["flavour"]),
                                        flavour_code,
                                    )
                                _zll_score_variant_category_range(
                                    parent,
                                    category_index,
                                    variant,
                                    score_axis_index=DIRECT_ZLL_AXIS["score"],
                                    status_axis_index=DIRECT_ZLL_AXIS["status"],
                                )
                                expected_category = _projected_snapshot(parent)
                                expected_parts.append(expected_category)
                                name = (
                                    f"jet1_SV_mass_pt{low:g}to{high:g}_"
                                    f"{category}_{child}"
                                )
                                output_category = _output_snapshot(output, child, name)
                                output_parts.append(output_category)
                                _assert_equal(
                                    expected_category,
                                    output_category,
                                    "Zll direct score source projection "
                                    f"{parent_label} pT {low:g}-{high:g} "
                                    f"{category}{suffix}",
                                )
                                expected_paths.add(f"pTSplits/{child}/{name}")
                                if flavour is None and not is_data:
                                    _validate_flavours(output, child, name, ZLL_FLAVOURS)

                            expected_sum = _sum_snapshots(expected_parts)
                            output_sum = _sum_snapshots(output_parts)
                            _assert_equal(
                                expected_sum,
                                output_sum,
                                "Zll direct score output closure "
                                f"{parent_label} pT {low:g}-{high:g}{suffix}",
                            )
                            ordinary_name = (
                                f"jet1_SV_mass_pt{low:g}to{high:g}_{child}"
                            )
                            _assert_equal(
                                _output_snapshot(output, child, ordinary_name),
                                output_sum,
                                "Zll direct parent = score partition "
                                f"{parent_label} pT {low:g}-{high:g}{suffix}",
                            )
                            if variant.mode == "binary":
                                rest_token = score_fold_low_token("C", variant.edges)
                                rest_name = (
                                    f"jet1_SV_mass_pt{low:g}to{high:g}_"
                                    f"{rest_token}_{child}"
                                )
                                _assert_equal(
                                    _sum_snapshots(
                                        (expected_parts[0], expected_parts[-1])
                                    ),
                                    _output_snapshot(output, child, rest_name),
                                    "Zll direct fold-low rest closure "
                                    f"{parent_label} pT {low:g}-{high:g}{suffix}",
                                )
                                expected_paths.add(f"pTSplits/{child}/{rest_name}")
                                if flavour is None and not is_data:
                                    _validate_flavours(output, child, rest_name, ZLL_FLAVOURS)
                            checks += 1
    finally:
        parent.Delete()

    split = output.GetDirectory("pTSplits")
    actual_paths = set()
    for region_key in split.GetListOfKeys() or []:
        region_name = str(region_key.GetName())
        if not region_name.startswith("Zll_basic_final_GN2v01_"):
            continue
        directory = split.GetDirectory(region_name)
        for key in directory.GetListOfKeys() or []:
            name = str(key.GetName())
            if "_C_" in f"_{name}_":
                actual_paths.add(f"pTSplits/{region_name}/{name}")
    if actual_paths != expected_paths:
        raise RuntimeError(
            "Zll direct score child inventory mismatch: "
            f"missing={sorted(expected_paths - actual_paths)}, "
            f"extra={sorted(actual_paths - expected_paths)}"
        )
    return checks

def validate_compact_output(source_path: Path, output_path: Path, topology: str,
                            schemes, is_data: bool,
                            selections: tuple[str, ...] | None = None,
                            raw_gn2_pairs: tuple[str, ...] | None = None,
                            score_projections=(),
                            wprobe_score_splits=()) -> dict[str, int]:
    import ROOT

    source = ROOT.TFile.Open(str(source_path), "READ")
    output = ROOT.TFile.Open(str(output_path), "READ")
    if not source or source.IsZombie() or not output or output.IsZombie():
        raise RuntimeError(f"Cannot open compact projection validation files: {source_path}, {output_path}")
    try:
        if topology == "ttbar":
            return _validate_ttbar(
                source, output, schemes[0].edges, is_data, selections,
                raw_gn2_pairs,
                wprobe_score_splits,
            )
        if topology == "zll":
            result = _validate_zll(source, output, schemes, is_data)
            result["closure_checks"] += _validate_direct_zll(
                source, output, schemes, is_data
            )["closure_checks"]
            result["closure_checks"] += _validate_direct_zll_common(
                source, output, schemes, is_data
            )["closure_checks"]
            result["closure_checks"] += _validate_zll_score_children(
                source,
                output,
                schemes,
                score_projections,
                is_data,
            )
            result["closure_checks"] += _validate_direct_zll_score_children(
                source,
                output,
                schemes,
                score_projections,
                is_data,
            )
            return result
        raise ValueError(topology)
    finally:
        output.Close()
        source.Close()
