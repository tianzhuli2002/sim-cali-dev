"""Exact compact-parent projections for fit-ready calibration histograms."""

from __future__ import annotations

import math
from pathlib import Path

from projections.dilepton import project_dilepton, validate_dilepton
from projections.wc import project_wc, validate_wc
from projections.core import (
    _assert_equal,
    _assert_exact_zero_snapshot,
    _output_snapshot,
    _projected_snapshot,
    _range,
    _read_parent,
    _read_wprobe_parent,
    WPROBE_REGION,
    _reset,
    _sum_snapshots,
    _validate_flavours,
    _value,
    _value_bin,
)
from selection_catalogue import (
    blep_score_category_tokens,
    blep_score_histoname,
    blep_score_root_region,
    score_category_tokens,
    score_child_token,
    score_fold_low_token,
    wprobe_score_label,
)
from projections.ttbar import (
    BLEP_DB_CHILDREN,
    BLEP_DB_REGION,
    GN2_OUTPUT_STATE,
    GN2_PAIRS,
    MLB_BINS,
    PCBT_RANK,
    W_CHARM_VARIABLES,
    W_FLAVOURS,
    ZLL_FLAVOURS,
    _apply_wprobe_score_category_selection,
    _apply_blep_score_category_selection,
    _blep_score_category_selections,
    _set_electron_selection_range,
    _ttbar_electron,
    _ttbar_blep_db_children,
    _ttbar_blep_score_reduced_parent,
    _ttbar_blep_score,
    _ttbar_w,
    _ttbar_w_auxiliary,
    _ttbar_w_pairs,
    mass_children,
    W_PURITY_FLAVOURS,
    _ttbar_w_efficiency_inputs,
    _ttbar_w_tau,
    _ttbar_blep_tau,
    wprobe_tau_templates,
    blep_tau_templates,
    TAU_PARTS,
    BLEP_TAU_PARTS,
    _wprobe_score_category_selections,
    BLEP_GN2_SCORE_RECO,
    BLEP_GN2_SCORE_TRUTH,
)
from projections.zll import (
    DIRECT_COMMON_ZLL_AXIS,
    DIRECT_COMMON_ZLL_RECO_PARENT,
    DIRECT_COMMON_ZLL_TRUTH_PARENT,
    DIRECT_COMMON_ZLL_TRUTH_VARIABLES,
    DIRECT_COMMON_ZLL_VARIABLES,
    SHARED_ZLL_AXIS,
    SHARED_ZLL_RECO_PARENT,
    SHARED_ZLL_TRUTH_PARENT,
    SHARED_ZLL_VARIABLES,
    SHARED_ZLL_TRUTH_VARIABLES,
    _direct_zll,
    _set_zll_flavour,
    zll_parent_name,
    _zll,
    _zll_flavours,
    _zll_score_variant_category_range,
)


def project_compact_parents(source_path: Path, output_path: Path, topology: str,
                            schemes, is_data: bool,
                            selections: tuple[str, ...] | None = None,
                            raw_gn2_pairs: tuple[str, ...] | None = None,
                            score_projections=(),
                            wprobe_score_splits=(),
                            blep_score_splits=(),
                            nominal_only: bool = False,
                            blep_db: bool = False,
                            wprobe_leptons: tuple[str, ...] = ("muon",),
                            wc_selection: dict | None = None,
                            wprobe_mass_split: dict | None = None,
                            tau_split: bool = False,
                            balanced_pt_bins: tuple = ()) -> dict:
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
            auxiliary = {"raw_gn2": 0, "score": 0}
            for lepton in wprobe_leptons:
                written = _ttbar_w_auxiliary(
                    source, destination, schemes[0].edges, is_data,
                    raw_pair_tokens=raw_gn2_pairs,
                    score_splits=wprobe_score_splits,
                    lepton=lepton,
                )
                auxiliary = {key: auxiliary[key] + written[key] for key in auxiliary}
            result = {
                "w_core": sum(_ttbar_w(source, destination, schemes[0].edges, is_data, lepton)
                              for lepton in wprobe_leptons),
                "w_raw_gn2": auxiliary["raw_gn2"],
                "w_score": auxiliary["score"],
                "electron": _ttbar_electron(
                    source, destination, schemes[0].edges, is_data, selections,
                ),
            }
            if blep_db:
                result["electron_db_children"] = _ttbar_blep_db_children(
                    source, destination, schemes[0].edges, is_data,
                )
            if blep_score_splits:
                result["electron_score"] = _ttbar_blep_score(
                    source,
                    destination,
                    schemes[0].edges,
                    is_data,
                    blep_score_splits,
                )
            if not is_data:
                result["w_efficiency_inputs"] = _ttbar_w_efficiency_inputs(
                    source, destination
                )
            if wprobe_mass_split:
                raw_pairs = tuple(tuple(token.split("x")) for token in
                                  (raw_gn2_pairs if raw_gn2_pairs is not None else ("x".join(p) for p in GN2_PAIRS)))
                result["w_pairs"] = sum(_ttbar_w_pairs(
                    source, destination, schemes[0].edges, is_data, lepton, wprobe_mass_split["edges"],
                    Path(source_path).name in wprobe_mass_split["correct_pair_files"], raw_pairs)
                    for lepton in wprobe_leptons)
            if tau_split and not is_data:
                mass_edges, matched, raw_pairs = _tau_inputs(source_path, raw_gn2_pairs, wprobe_mass_split)
                result["w_tau"] = sum(_ttbar_w_tau(source, destination, schemes[0].edges, lepton, mass_edges,
                                                   matched, raw_pairs) for lepton in wprobe_leptons)
                result["electron_tau"] = _ttbar_blep_tau(
                    source, destination, schemes[0].edges,
                    ("WAnti90",) if selections is None else selections, blep_db)
        elif topology == "zll":
            if nominal_only and is_data:
                raise RuntimeError("nominal_only Zll projection is MC-only")
            zll_result = (
                {"histograms": 0, "score_histograms": 0, "sparse_projections": 0}
                if nominal_only
                else _zll(
                    source,
                    destination,
                    schemes,
                    is_data,
                    score_projections=score_projections,
                )
            )
            direct_result = _direct_zll(
                source,
                destination,
                schemes,
                is_data,
                score_projections=score_projections,
            )
            direct_common_result = _direct_zll(
                source,
                destination,
                schemes,
                is_data,
                score_projections=score_projections,
                scheme_name="common",
                balanced_pt_bins=balanced_pt_bins,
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
                "zll_nominal_only": nominal_only,
            }
        elif topology == "dilepton":
            if len(schemes) != 1:
                raise RuntimeError("dilepton compact projection requires one pT scheme")
            result = {"dilepton": project_dilepton(source, destination, schemes[0].edges, is_data)}
        elif topology == "wc":
            result = {"wc": project_wc(source, destination, schemes[0].edges, wc_selection, is_data)}
        else:
            raise ValueError(f"Unknown topology {topology!r}")
        destination.Write()
        return result
    finally:
        destination.Close()
        source.Close()

def _tau_inputs(source_path, raw_gn2_pairs, mass_split):
    """(dijet-mass edges or None, file has matched pairs, raw-D_b PCBT pairs) of the tau projections of one file."""
    tokens = raw_gn2_pairs if raw_gn2_pairs is not None else ("x".join(pair) for pair in GN2_PAIRS)
    raw_pairs = tuple(tuple(token.split("x")) for token in tokens)
    if not mass_split:
        return None, False, raw_pairs
    return mass_split["edges"], Path(source_path).name in mass_split["correct_pair_files"], raw_pairs


def _validate_ttbar_tau(output, edges, leptons, mass_edges, raw_pairs, selection_tokens, blep_db: bool) -> int:
    """The tau parts add up to their templates, bin by bin (sum of weights and of squared weights)."""
    checks = 0

    def closes(directory, stem, parts):
        _assert_equal(_output_snapshot(output, directory, f"{stem}_{directory}"),
                      _sum_snapshots([_output_snapshot(output, directory, f"{stem}_{tau}_{directory}")
                                      for tau in parts]), f"tau closure {directory}/{stem}")

    intervals = tuple(zip(edges, edges[1:]))
    for lepton in leptons:
        for w1_index, (low1, high1) in enumerate(intervals):
            for low2, high2 in intervals[:w1_index + 1]:
                for _, flavour, directory, stem, extension, _, _, _ in wprobe_tau_templates(
                        low1, high1, low2, high2, lepton, mass_edges, raw_pairs):
                    closes(directory, stem + extension, TAU_PARTS[flavour])
                    checks += 1
    for low, high in intervals:
        for _, _, directory, stem, _ in blep_tau_templates(low, high, selection_tokens):
            closes(directory, stem, BLEP_TAU_PARTS)
            checks += 1
        if blep_db:
            for child in BLEP_DB_CHILDREN:
                closes(f"{BLEP_DB_REGION}_Db{child}_l", f"jet_bLep_Db_pt{low:g}to{high:g}", BLEP_TAU_PARTS)
                checks += 1
    return checks


def _validate_wprobe_score_children(source, output, edges, is_data: bool,
                                    score_splits=(), *, lepton: str) -> int:
    """Check each configured W score partition against independent source projections."""
    if not score_splits:
        return 0
    variables = W_CHARM_VARIABLES + (() if is_data else ("jet_W_HyPER_ordered_fit_flavour",))
    parent = _read_wprobe_parent(source, "RawGN2Parent" if is_data else "RawGN2TruthParent", variables, lepton)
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
                    score_child_token(
                        score_spec.score, pair_token,
                        score_spec.mode, score_spec.edges, category,
                    )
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
                                    f"{WPROBE_REGION[lepton]}_PCBTWP{wp1}_PCBTWP{wp2}{suffix}"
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
                                f"{WPROBE_REGION[lepton]}_PCBTWP{wp1}_PCBTWP{wp2}{suffix}"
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


def _validate_blep_score_children(source, output, edges, is_data: bool,
                                  score_splits=(), blep_wmax_partitions=()) -> int:
    """Validate bLep score children against the independent joint parent."""
    if not score_splits:
        return 0
    from selection_catalogue import require_blep_parent, require_blep_score, require_selection

    expected_paths = set()
    category_markers = set()
    checks = 0
    flavours = ((None, None),) if is_data else (
        (None, None), *tuple(enumerate(ZLL_FLAVOURS))
    )

    for score_spec in score_splits:
        score = require_blep_score(score_spec.score)
        schema = (BLEP_GN2_SCORE_RECO if is_data else BLEP_GN2_SCORE_TRUTH)[score]
        parent = _read_parent(source, schema.region, schema.axes)
        selection = require_selection(score_spec.selection, fit_approved=True)
        categories = blep_score_category_tokens(
            score, score_spec.mode, score_spec.edges
        )
        category_markers.update(
            f"_{category}_" for category in categories
            if not (
                score_spec.invalid == "omit_if_zero"
                and "_invalid_" in f"_{category}_"
            )
        )
        try:
            for low, high in zip(edges, edges[1:]):
                reduced, axes = _ttbar_blep_score_reduced_parent(
                    parent, low, high, is_data, score
                )
                try:
                    for wp in score_spec.parents:
                        rank = PCBT_RANK[require_blep_parent(wp)]
                        mlb_bins = MLB_BINS if str(wp) == "100" else ((None, None, None),)
                        for _mlb_low, _mlb_high, mlb_label in mlb_bins:
                            for flavour_code, flavour in flavours:
                                parts = []
                                for category_index, category in enumerate(categories):
                                    score_child_token(
                                        score, wp, score_spec.mode,
                                        score_spec.edges, category,
                                    )
                                    expected_pieces = []
                                    for category_selection in _blep_score_category_selections(
                                        score_spec, category_index
                                    ):
                                        _reset(reduced)
                                        _value(reduced.GetAxis(axes["pcbt"]), rank)
                                        _set_electron_selection_range(
                                            reduced, selection, axes["selection"]
                                        )
                                        if mlb_label is not None:
                                            mlb_bin = next(
                                                item for item in MLB_BINS
                                                if item[2] == mlb_label
                                            )
                                            _range(
                                                reduced.GetAxis(axes["mlb"]),
                                                mlb_bin[0], mlb_bin[1],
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
                                        expected_pieces.append(_projected_snapshot(reduced))
                                    expected = _sum_snapshots(expected_pieces)
                                    if (
                                        score_spec.invalid == "omit_if_zero"
                                        and "_invalid_" in f"_{category}_"
                                    ):
                                        _assert_exact_zero_snapshot(
                                            expected,
                                            f"bLep {score} selection={selection.token} "
                                            f"PCBT{wp} pT={low:g}-{high:g} "
                                            f"category={category}",
                                        )
                                        continue
                                    region = blep_score_root_region(
                                        selection.token, wp, category, flavour
                                    )
                                    name = blep_score_histoname(
                                        "HyPER", selection.token, wp, category,
                                        flavour, (low, high), mlb_label,
                                    ).rsplit("/", 1)[-1]
                                    actual = _output_snapshot(output, region, name)
                                    _assert_equal(
                                        expected,
                                        actual,
                                        f"bLep {score} source projection "
                                        f"selection={selection.token} PCBT{wp} "
                                        f"pT={low:g}-{high:g} category={category}",
                                    )
                                    expected_paths.add(f"pTSplits/{region}/{name}")
                                    parts.append(actual)
                                    if not is_data and flavour is None:
                                        _validate_flavours(output, region, name, ZLL_FLAVOURS)
                                    checks += 1

                                ordinary_region = (
                                    "Electron_basic_final_HyPER_B"
                                    if selection.token == "base"
                                    else f"Electron_basic_final_HyPER_B_{selection.token}"
                                )
                                suffix = "" if flavour is None else f"_{flavour}"
                                ordinary_region += f"_passPCBTWP{wp}{suffix}"
                                ordinary_name = (
                                    f"jet_bLep_SV_mass_pt{low:g}to{high:g}"
                                )
                                if mlb_label is not None:
                                    ordinary_name += f"_mLB_{mlb_label}"
                                ordinary_name += f"_{ordinary_region}"
                                _assert_equal(
                                    _output_snapshot(output, ordinary_region, ordinary_name),
                                    _sum_snapshots(parts),
                                    f"bLep {score} child closure selection={selection.token} "
                                    f"PCBT{wp} pT={low:g}-{high:g}"
                                    f"{'' if mlb_label is None else f' mLB={mlb_label}'}"
                                    f"{suffix}",
                                )
                finally:
                    reduced.Delete()
        finally:
            parent.Delete()

    if blep_wmax_partitions:
        from selection_catalogue import built_wmax_categories
        stem = 'Electron_basic_final_HyPER_B'
        base_paths = tuple(p for p in expected_paths if f'/{stem}_passPCBTWP' in p)
        for category in built_wmax_categories(blep_wmax_partitions).values():
            expected_paths.update(p.replace(stem, stem+'_'+category.root_region_suffix)
                                  for p in base_paths)
    split = output.GetDirectory("pTSplits")
    actual_paths = set()
    for region_key in split.GetListOfKeys() or []:
        region_name = str(region_key.GetName())
        directory = split.GetDirectory(region_name)
        if not directory:
            continue
        for key in directory.GetListOfKeys() or []:
            name = str(key.GetName())
            if any(marker in f"_{region_name}_{name}_" for marker in category_markers):
                actual_paths.add(f"pTSplits/{region_name}/{name}")
    if actual_paths != expected_paths:
        raise RuntimeError(
            "bLep score child inventory mismatch: "
            f"missing={sorted(expected_paths - actual_paths)}, "
            f"extra={sorted(actual_paths - expected_paths)}"
        )
    return checks

def _validate_ttbar_w(source, output, edges, is_data: bool, raw_pairs, wprobe_score_splits, lepton: str) -> tuple[int, int]:
    """W-pair closures of one lepton channel: PCBT partition, raw-GN2 children and configured scores."""
    core_variables = (
        "average_SV_mass_Wjets_HyPER", "jet_W1_HyPER_pt", "jet_W2_HyPER_pt",
        "jet_W1_HyPER_PCBT_rank", "jet_W2_HyPER_PCBT_rank",
    ) + (() if is_data else ("jet_W_HyPER_ordered_fit_flavour",))
    core = _read_wprobe_parent(source, "Parent" if is_data else "TruthParent", core_variables, lepton)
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
                        region = f"{WPROBE_REGION[lepton]}_PCBTWP{wp1}_PCBTWP{wp2}"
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

    raw_variables = W_CHARM_VARIABLES + (() if is_data else ("jet_W_HyPER_ordered_fit_flavour",))
    raw = _read_wprobe_parent(source, "RawGN2Parent" if is_data else "RawGN2TruthParent", raw_variables, lepton)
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
                    region = f"{WPROBE_REGION[lepton]}_PCBTWP{wp1}_PCBTWP{wp2}"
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
        source, output, edges, is_data, wprobe_score_splits, lepton=lepton,
    )
    return checks, score_checks

def _validate_ttbar_w_pairs(output, edges, is_data: bool, raw_pairs, lepton: str, mass_edges) -> int:
    """Mass categories, and correct + wrong, close on the unsplit templates of the W pairs (bin by bin)."""
    checks = 0
    flavours = ("",) if is_data else ("", *(f"_{flavour}" for flavour in W_FLAVOURS))
    for w1_index, (low1, high1) in enumerate(zip(edges, edges[1:])):
        for low2, high2 in list(zip(edges, edges[1:]))[:w1_index + 1]:
            pts = f"_ptW1_{low1:g}to{high1:g}_ptW2_{low2:g}to{high2:g}"
            for wp1 in PCBT_RANK:
                for wp2 in PCBT_RANK:
                    for flavour in flavours:
                        both = wp1 == wp2 == "100"
                        split = flavour[1:] in W_PURITY_FLAVOURS
                        if not both and not split:
                            continue
                        region = f"{WPROBE_REGION[lepton]}_PCBTWP{wp1}_PCBTWP{wp2}{flavour}"
                        stems = [f"jet_bLep_SV_mass{pts}"]
                        if (wp1, wp2) in raw_pairs:
                            stems += [f"average_SV_mass_Wjets_HyPER{pts}_{state}" for state in
                                      GN2_OUTPUT_STATE.values()]
                        for stem in stems:
                            read = lambda suffix: _output_snapshot(output, region, f"{stem}{suffix}_{region}")
                            suffixes = [s for _, _, s in mass_children(mass_edges)] if both else [""]
                            if both:
                                _assert_equal(read(""), _sum_snapshots([read(s) for s in suffixes]),
                                              f"W dijet-mass closure {region}/{stem}")
                                checks += 1
                            if split and not is_data:
                                for suffix in suffixes:
                                    _assert_equal(read(suffix), _sum_snapshots(
                                        [read(suffix + tag) for tag in ("_correct", "_wrong")]),
                                        f"W correct + wrong closure {region}/{stem}{suffix}")
                                    checks += 1
    return checks


def _validate_ttbar(source, output, edges, is_data: bool,
                    selection_tokens: tuple[str, ...] | None = None,
                    raw_pair_tokens: tuple[str, ...] | None = None,
                    wprobe_score_splits=(),
                    blep_score_splits=(), blep_wmax_partitions=(),
                    *, blep_db: bool = False, leptons, mass_split: dict | None = None) -> dict[str, int]:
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
    checks = score_checks = 0
    for lepton in leptons:
        w_checks, w_score_checks = _validate_ttbar_w(source, output, edges, is_data, raw_pairs, wprobe_score_splits, lepton)
        checks += w_checks
        score_checks += w_score_checks
        if mass_split:
            checks += _validate_ttbar_w_pairs(output, edges, is_data, tuple(tuple(p.split("x")) for p in raw_pairs),
                                              lepton, mass_split["edges"])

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
            for score_spec in blep_score_splits:
                if score_spec.selection != selection.token:
                    continue
                categories = blep_score_category_tokens(
                    score_spec.score, score_spec.mode, score_spec.edges
                )
                if score_spec.invalid == "omit_if_zero":
                    categories = tuple(
                        category for category in categories
                        if "_invalid_" not in f"_{category}_"
                    )
                for wp in score_spec.parents:
                    for category in categories:
                        expected_regions.update(
                            blep_score_root_region(
                                selection.token,
                                wp,
                                category,
                                suffix.lstrip("_") or None,
                            )
                            for suffix in flavour_suffixes
                        )
        if blep_wmax_partitions:
            from selection_catalogue import built_wmax_categories
            from projections.ttbar import _electron_category_root_region
            base_regions = tuple(r for r in expected_regions
                                 if r.startswith('Electron_basic_final_HyPER_B_passPCBTWP'))
            for category in built_wmax_categories(blep_wmax_partitions).values():
                expected_regions.update(_electron_category_root_region(r, category)
                                        for r in base_regions)
        if blep_db:
            expected_regions.update(
                f"{BLEP_DB_REGION}_Db{child}{suffix}"
                for child in BLEP_DB_CHILDREN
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
    blep_checks = _validate_blep_score_children(
        source, output, edges, is_data, blep_score_splits, blep_wmax_partitions,
    )
    blep_db_checks = (_validate_blep_db_children(source, output, edges, is_data)
                      if blep_db else 0)
    return {"closure_checks": checks + score_checks + blep_checks + blep_db_checks}


def _validate_blep_db_children(source, output, edges, is_data: bool) -> int:
    """Check integrated raw-D_b projections and closure to the fit parent."""
    from projections.core import validate_saved_projection
    from selection_catalogue import require_selection

    def validate(destination, directory, region, name, expected):
        try:
            validate_saved_projection(destination, region, name, expected)
        finally:
            expected.Delete()

    count = _ttbar_blep_db_children(
        source, output, edges, is_data, projection_writer=validate,
    )
    if count == 0:
        raise RuntimeError("The ttbar raw-D_b projection produced no children")

    parent_region = require_selection("WAnti90", fit_approved=True).root_region + "_passPCBTWP65"
    flavours = (None,) if is_data else (None, "l", "c", "b")
    checks = 0
    for low, high in zip(edges, edges[1:]):
        for flavour in flavours:
            suffix = "" if flavour is None else f"_{flavour}"
            parent_name = (
                f"jet_bLep_SV_mass_pt{low:g}to{high:g}_"
                f"{parent_region}{suffix}"
            )
            parent = _output_snapshot(output, parent_region + suffix, parent_name)
            if any(axis[0] or axis[-1] for axis in parent):
                raise RuntimeError(
                    f"{source.GetName()}: bLep fit parent has SV flow yield or Sumw2 at pT={low:g}-{high:g}, "
                    f"flavour={flavour or 'inclusive'}"
                )
            child_values = []
            child_variances = []
            for child in BLEP_DB_CHILDREN:
                child_region = f"{BLEP_DB_REGION}_Db{child}{suffix}"
                child_name = f"jet_bLep_Db_pt{low:g}to{high:g}_{child_region}"
                snapshot = _output_snapshot(output, child_region, child_name)
                if any(axis[0] or axis[-1] for axis in snapshot):
                    raise RuntimeError(f"{source.GetName()}: bLep D_b child has flow yield or Sumw2: {child_name}")
                child_values.append(snapshot[0][1])
                child_variances.append(snapshot[1][1])

            parent_sumw = math.fsum(parent[0])
            parent_sumw2 = math.fsum(parent[1])
            child_sumw = math.fsum(child_values)
            child_sumw2 = math.fsum(child_variances)
            sumw_scale = max(abs(parent_sumw), math.sqrt(parent_sumw2), 1e-12)
            if abs(child_sumw - parent_sumw) > 2e-6 * sumw_scale:
                raise RuntimeError(
                    f"{source.GetName()}: bLep D_b SumW does not close for pT={low:g}-{high:g}, "
                    f"flavour={flavour or 'inclusive'}: {child_sumw} != {parent_sumw}"
                )
            sumw2_scale = max(parent_sumw2, 1e-12)
            if abs(child_sumw2 - parent_sumw2) > 2e-6 * sumw2_scale:
                raise RuntimeError(
                    f"{source.GetName()}: bLep D_b Sumw2 does not close for pT={low:g}-{high:g}, "
                    f"flavour={flavour or 'inclusive'}: {child_sumw2} != {parent_sumw2}"
                )
            checks += 1
    return checks

def _validate_zll(source, output, schemes, is_data: bool) -> dict[str, int]:
    region = SHARED_ZLL_RECO_PARENT if is_data else SHARED_ZLL_TRUTH_PARENT
    variables = SHARED_ZLL_VARIABLES if is_data else SHARED_ZLL_TRUTH_VARIABLES
    parent = _read_parent(source, region, variables)
    checks = 0
    try:
        for scheme in schemes:
            for low, high in zip(scheme.edges, scheme.edges[1:]):
                _range(parent.GetAxis(SHARED_ZLL_AXIS["pt"]), low, high)
                parent.GetAxis(SHARED_ZLL_AXIS["flip_rank"]).SetRange(
                    parent.GetAxis(SHARED_ZLL_AXIS["flip_rank"]).FindFixBin(1),
                    parent.GetAxis(SHARED_ZLL_AXIS["flip_rank"]).FindFixBin(6),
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


def _validate_direct_zll(source, output, schemes, is_data: bool, scheme_name="native",
                         balanced_pt_bins=()) -> dict[str, int]:
    """Validate direct nominal-GN2 PCBT partitioning on one pT scheme (native or common)."""
    selected = [scheme for scheme in schemes if scheme.name == scheme_name]
    if not selected:
        return {"closure_checks": 0}
    if len(selected) != 1:
        raise RuntimeError(
            f"Direct Zll validation requires exactly one pt_schemes.{scheme_name} entry"
        )
    scheme = selected[0]
    region = DIRECT_COMMON_ZLL_RECO_PARENT if is_data else DIRECT_COMMON_ZLL_TRUTH_PARENT
    variables = DIRECT_COMMON_ZLL_VARIABLES if is_data else DIRECT_COMMON_ZLL_TRUTH_VARIABLES
    parents = {}
    for pt_bin in zip(scheme.edges, scheme.edges[1:]):
        name = zll_parent_name(region, pt_bin, balanced_pt_bins)
        if name not in parents:
            parents[name] = _read_parent(source, name, variables)
    checks = 0
    try:
        for low, high in zip(scheme.edges, scheme.edges[1:]):
            parent = parents[zll_parent_name(region, (low, high), balanced_pt_bins)]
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
                f"Zll direct {scheme_name}-pT nominal-GN2 PCBT partition closure",
            )
            checks += 1
    finally:
        for parent in parents.values():
            parent.Delete()
    return {"closure_checks": checks}


def _validate_zll_score_children_for_tagger(
    source,
    output,
    schemes,
    score_projections,
    is_data: bool,
    physical_tagger: str,
    balanced_pt_bins=(),
) -> int:
    """Validate configured c-vs-light children on every requested pT grid."""
    from selection_catalogue import require_zll_pcbt_interval, zll_pcbt_interval_labels

    if not score_projections:
        return 0
    if physical_tagger == "GN2Flip":
        axis_map = SHARED_ZLL_AXIS
        region = SHARED_ZLL_RECO_PARENT if is_data else SHARED_ZLL_TRUTH_PARENT
        variables = SHARED_ZLL_VARIABLES if is_data else SHARED_ZLL_TRUTH_VARIABLES
        rank_axis = SHARED_ZLL_AXIS["flip_rank"]
    elif physical_tagger == "GN2v01":
        axis_map = DIRECT_COMMON_ZLL_AXIS
        region = DIRECT_COMMON_ZLL_RECO_PARENT if is_data else DIRECT_COMMON_ZLL_TRUTH_PARENT
        variables = DIRECT_COMMON_ZLL_VARIABLES if is_data else DIRECT_COMMON_ZLL_TRUTH_VARIABLES
        rank_axis = DIRECT_COMMON_ZLL_AXIS["rank"]
    else:
        raise RuntimeError(f"Unsupported Zll physical tagger {physical_tagger!r}")
    parents = {}

    def parent_of(pt_bin, scheme_name):
        # The balanced twins belong to the common-grid GN2v01 templates only, as in the projection.
        balanced = balanced_pt_bins if physical_tagger == "GN2v01" and scheme_name == "common" else ()
        name = zll_parent_name(region, pt_bin, balanced)
        if name not in parents:
            parents[name] = _read_parent(source, name, variables)
        return parents[name]

    expected_paths = set()
    checks = 0
    try:
        for projection in score_projections:
            if projection.score != "c_vs_light":
                raise RuntimeError(
                    f"Unsupported {physical_tagger} Zll validation score "
                    f"{projection.score!r}"
                )
            requested_schemes = tuple(
                getattr(projection, "pt_schemes", ("native",))
            )
            for variant in projection.resolved_variants():
                categories = score_category_tokens("C", variant.mode, variant.edges)
                parent_labels = zll_pcbt_interval_labels(
                    variant.parents or projection.parents
                )
                for parent_label in parent_labels:
                    interval = require_zll_pcbt_interval(parent_label)
                    for scheme in schemes:
                        if scheme.name not in requested_schemes:
                            continue
                        for low, high in zip(scheme.edges, scheme.edges[1:]):
                            for flavour_code, flavour in _zll_flavours(is_data):
                                expected_parts = []
                                output_parts = []
                                suffix = "" if flavour is None else f"_{flavour}"
                                child = (
                                    f"Zll_basic_final_{physical_tagger}_"
                                    f"passPCBTWP{interval.pass_wp}{suffix}"
                                )
                                for category_index, category in enumerate(categories):
                                    parent = parent_of((low, high), scheme.name)
                                    _reset(parent)
                                    _range(parent.GetAxis(axis_map["pt"]), low, high)
                                    _value(parent.GetAxis(rank_axis), interval.rank)
                                    if not is_data:
                                        _set_zll_flavour(
                                            parent.GetAxis(axis_map["flavour"]),
                                            flavour_code,
                                        )
                                    _zll_score_variant_category_range(
                                        parent,
                                        category_index,
                                        variant,
                                        score_axis_index=axis_map["score"],
                                        status_axis_index=axis_map["status"],
                                    )
                                    expected_category = _projected_snapshot(parent)
                                    expected_parts.append(expected_category)
                                    if (
                                        variant.invalid == "omit_if_zero"
                                        and "_invalid_" in f"_{category}_"
                                    ):
                                        _assert_exact_zero_snapshot(
                                            expected_category,
                                            f"Zll {physical_tagger} c-vs-light "
                                            f"PCBT{interval.pass_wp} "
                                            f"pT={low:g}-{high:g} invalid status",
                                        )
                                        continue
                                    name = (
                                        f"jet1_SV_mass_pt{low:g}to{high:g}_"
                                        f"{category}_{child}"
                                    )
                                    output_category = _output_snapshot(output, child, name)
                                    output_parts.append(output_category)
                                    _assert_equal(
                                        expected_category,
                                        output_category,
                                        f"Zll {physical_tagger} score source projection "
                                        f"{parent_label} {scheme.name} pT {low:g}-{high:g} "
                                        f"{category}{suffix}",
                                    )
                                    expected_paths.add(f"pTSplits/{child}/{name}")
                                    if flavour is None and not is_data:
                                        _validate_flavours(output, child, name, ZLL_FLAVOURS)

                                output_sum = _sum_snapshots(output_parts)
                                _assert_equal(
                                    _sum_snapshots(expected_parts),
                                    output_sum,
                                    f"Zll {physical_tagger} score output closure "
                                    f"{parent_label} {scheme.name} pT {low:g}-{high:g}{suffix}",
                                )
                                ordinary_name = (
                                    f"jet1_SV_mass_pt{low:g}to{high:g}_{child}"
                                )
                                _assert_equal(
                                    _output_snapshot(output, child, ordinary_name),
                                    output_sum,
                                    f"Zll {physical_tagger} parent = score partition "
                                    f"{parent_label} {scheme.name} pT {low:g}-{high:g}{suffix}",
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
                                        f"Zll {physical_tagger} fold-low rest closure "
                                        f"{parent_label} {scheme.name} pT {low:g}-{high:g}{suffix}",
                                    )
                                    expected_paths.add(f"pTSplits/{child}/{rest_name}")
                                    if flavour is None and not is_data:
                                        _validate_flavours(
                                            output, child, rest_name, ZLL_FLAVOURS
                                        )
                                checks += 1
    finally:
        for parent in parents.values():
            parent.Delete()

    split = output.GetDirectory("pTSplits")
    actual_paths = set()
    for region_key in split.GetListOfKeys() or []:
        region_name = str(region_key.GetName())
        if not region_name.startswith(f"Zll_basic_final_{physical_tagger}_"):
            continue
        directory = split.GetDirectory(region_name)
        for key in directory.GetListOfKeys() or []:
            name = str(key.GetName())
            if "_C_" in f"_{name}_":
                actual_paths.add(f"pTSplits/{region_name}/{name}")
    if actual_paths != expected_paths:
        raise RuntimeError(
            f"Zll {physical_tagger} score child inventory mismatch: "
            f"missing={sorted(expected_paths - actual_paths)}, "
            f"extra={sorted(actual_paths - expected_paths)}"
        )
    return checks


def _validate_zll_score_children(
    source,
    output,
    schemes,
    score_projections,
    is_data: bool,
) -> int:
    return _validate_zll_score_children_for_tagger(
        source, output, schemes, score_projections, is_data, "GN2Flip"
    )


def _validate_direct_zll_score_children(
    source,
    output,
    schemes,
    score_projections,
    is_data: bool,
    balanced_pt_bins=(),
) -> int:
    return _validate_zll_score_children_for_tagger(
        source, output, schemes, score_projections, is_data, "GN2v01", balanced_pt_bins
    )


def validate_compact_output(source_path: Path, output_path: Path, topology: str,
                            schemes, is_data: bool,
                            selections: tuple[str, ...] | None = None,
                            raw_gn2_pairs: tuple[str, ...] | None = None,
                            score_projections=(),
                            wprobe_score_splits=(),
                            blep_score_splits=(), blep_wmax_partitions=(),
                            nominal_only: bool = False,
                            blep_db: bool = False,
                            wprobe_leptons: tuple[str, ...] = ("muon",),
                            wc_selection: dict | None = None,
                            wprobe_mass_split: dict | None = None,
                            tau_split: bool = False,
                            balanced_pt_bins: tuple = ()) -> dict[str, int]:
    import ROOT

    source = ROOT.TFile.Open(str(source_path), "READ")
    output = ROOT.TFile.Open(str(output_path), "READ")
    if not source or source.IsZombie() or not output or output.IsZombie():
        raise RuntimeError(f"Cannot open compact projection validation files: {source_path}, {output_path}")
    try:
        if topology == "ttbar":
            result = _validate_ttbar(
                source, output, schemes[0].edges, is_data, selections,
                raw_gn2_pairs,
                wprobe_score_splits,
                blep_score_splits, blep_wmax_partitions, blep_db=blep_db,
                leptons=wprobe_leptons, mass_split=wprobe_mass_split,
            )
            if tau_split and not is_data:
                mass_edges, _, raw_pairs = _tau_inputs(source_path, raw_gn2_pairs, wprobe_mass_split)
                result["tau_closure_checks"] = _validate_ttbar_tau(
                    output, schemes[0].edges, wprobe_leptons, mass_edges, raw_pairs,
                    ("WAnti90",) if selections is None else selections, blep_db)
            return result
        if topology == "zll":
            if nominal_only:
                if is_data:
                    raise RuntimeError("nominal_only Zll validation is MC-only")
                result = {"closure_checks": 0}
                result["closure_checks"] += _validate_direct_zll(
                    source, output, schemes, is_data
                )["closure_checks"]
                result["closure_checks"] += _validate_direct_zll(
                    source, output, schemes, is_data, "common", balanced_pt_bins
                )["closure_checks"]
                result["closure_checks"] += _validate_direct_zll_score_children(
                    source, output, schemes, score_projections, is_data, balanced_pt_bins
                )
                return result
            result = _validate_zll(source, output, schemes, is_data)
            result["closure_checks"] += _validate_direct_zll(
                source, output, schemes, is_data
            )["closure_checks"]
            result["closure_checks"] += _validate_direct_zll(
                source, output, schemes, is_data, "common", balanced_pt_bins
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
                balanced_pt_bins,
            )
            return result
        if topology == "dilepton":
            return validate_dilepton(source, output, schemes[0].edges, is_data)
        if topology == "wc":
            return validate_wc(source, output, schemes[0].edges, wc_selection, is_data)
        raise ValueError(topology)
    finally:
        output.Close()
        source.Close()
