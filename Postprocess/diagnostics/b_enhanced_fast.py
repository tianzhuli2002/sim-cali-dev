"""Fast b-enhanced diagnostics built from compiled sparse aggregates.

The production path in this module never materialises a sparse cell in
Python.  ``BEnhancedSparseAggregator`` writes compact fixed-shape arrays; this
module only reads those arrays and performs vectorised cumulative operations
for the derived threshold products.
"""

from __future__ import annotations

import csv
import json
import math
import os
from pathlib import Path
import resource
import shutil
import tempfile
import time
from typing import Iterable

import numpy as np

from b_enh_selections import all_selections
from selection_catalogue import WMAX_WP_THRESHOLDS


SELECTION_ORDER = (
    "base", "WAnti90", "WAnti85", "WAnti77", "WAntiAsym90_77",
    "BHad6", "BHad6_WAntiAsym90_77",
)
SELECTION_LABELS = {
    "base": "Base",
    "WAnti90": "WAnti90",
    "WAnti85": "WAnti85",
    "WAnti77": "WAnti77",
    "WAntiAsym90_77": "WAntiAsym90_77",
    "BHad6": "BHad6",
    "BHad6_WAntiAsym90_77": "BHad6+WAntiAsym90_77",
}
GROUP_NAMES = (
    "inclusive", "bLep_b", "bLep_c", "bLep_l", "bHad_b", "bHad_c",
    "bHad_l", "joint_bb", "truth_b_in_W", "W_ll", "W_lc", "W_cl",
    "W_cc", "W_lb", "W_bl", "W_cb", "W_bc", "W_bb",
)
W_PAIRS = ("ll", "lc", "cl", "cc", "lb", "bl", "cb", "bc", "bb")
GROUP_INDEX = {name: index for index, name in enumerate(GROUP_NAMES)}
SCORE_VARIABLES = ("bHad", "w_min", "w_max")
SCORE_EDGES = np.array(
    (
        -15.0, -14.5, -14.0, -13.5, -13.0, -12.5, -12.0, -11.5,
        -11.0, -10.5, -10.0, -9.5, -9.0, -8.5, -8.0, -7.5,
        -7.0, -6.5, -6.0, -5.5, -5.0, -4.5, -4.0, -3.5,
        -3.0, -2.5, -2.0, -1.5, -1.34, -1.0, -0.5, -0.378,
        0.0, 0.5, 0.844, 1.0, 1.5, 1.892, 2.0, 2.5,
        2.669, 3.0, 3.5, 4.0, 4.5, 5.0, 5.5, 6.0,
        6.5, 7.0, 7.5, 8.0, 8.5, 9.0, 9.5, 10.0,
        10.5, 11.0, 11.5, 12.0, 12.5, 13.0, 13.5, 14.0,
        14.5, 15.0,
    ),
    dtype=np.float64,
)
SCORE_BINS = len(SCORE_EDGES) - 1
WP_THRESHOLDS = {
    f"WAnti{wp}": threshold for wp, threshold in WMAX_WP_THRESHOLDS.items()
}

TRUTH_PARENT = (
    "NOSYS/Electron_basic_final_HyPER_BQualityDiagnosticsTruth/"
    "hist_nd_jet_bLep_HyPER_pt_vs_jet_bHad_HyPER_pt_vs_"
    "jet_bLep_HyPER_GN2_quantile_vs_jet_bHad_HyPER_GN2_quantile_vs_"
    "ttbar_b_quality_nJets_vs_jet_bHad_HyPER_GN2_discriminant_vs_"
    "min_W_HyPER_GN2_discriminant_vs_max_W_HyPER_GN2_discriminant_vs_"
    "jet_bLep_HyPER_Flavour_vs_jet_bHad_HyPER_Flavour_vs_"
    "jet_W1_HyPER_Flavour_vs_jet_W2_HyPER_Flavour_"
    "Electron_basic_final_HyPER_BQualityDiagnosticsTruth"
)
RECO_PARENT = (
    "NOSYS/Electron_basic_final_HyPER_BQualityDiagnosticsReco/"
    "hist_nd_jet_bLep_HyPER_pt_vs_jet_bHad_HyPER_pt_vs_"
    "jet_bLep_HyPER_GN2_quantile_vs_jet_bHad_HyPER_GN2_quantile_vs_"
    "ttbar_b_quality_nJets_vs_jet_bHad_HyPER_GN2_discriminant_vs_"
    "min_W_HyPER_GN2_discriminant_vs_max_W_HyPER_GN2_discriminant_"
    "Electron_basic_final_HyPER_BQualityDiagnosticsReco"
)

NAMED_SHAPE = (7, 5, 3, 7, 18)
SCORE_SHAPE = (5, 3, 3, 3, SCORE_BINS)
SCAN_SHAPE = (5, 3, 3, SCORE_BINS, SCORE_BINS, SCORE_BINS)


def _rss_bytes() -> int:
    value = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return int(value * (1024 if os.uname().sysname != "Darwin" else 1))


def _json_equal(left: str, expected: dict) -> bool:
    try:
        return json.loads(left) == expected
    except (TypeError, json.JSONDecodeError):
        return False


def _compile_aggregator():
    import ROOT

    ROOT.gROOT.SetBatch(True)
    build_dir = Path(tempfile.gettempdir()) / f"simcali_benh_aclic-{os.getpid()}"
    build_dir.mkdir(parents=True, exist_ok=True)
    ROOT.gSystem.SetBuildDir(str(build_dir), True)
    source = Path(__file__).resolve().parents[1] / "PostprocessingCpp" / "BEnhancedSparseAggregator.cxx"
    if ROOT.gSystem.CompileMacro(str(source), "kO") == 0:
        raise RuntimeError(f"failed to compile {source}")
    return ROOT


def _expected_provenance(path: Path, parent_kind: str, pt_edges: tuple[float, ...], full_scan: bool) -> dict:
    stat = path.stat()
    return {
        "absolute_input_path": str(path.resolve()),
        "input_file_size": int(stat.st_size),
        "input_modification_time_ns": int(stat.st_mtime_ns),
        "parent_root_object": TRUTH_PARENT if parent_kind == "truth" else RECO_PARENT,
        "parent_dimensionality": 12 if parent_kind == "truth" else 8,
        "axis_bin_counts": [96, 5, 8, 8, 3, 65, 65, 65]
        + ([4, 4, 4, 4] if parent_kind == "truth" else []),
        "axis_edges": {
            "score": SCORE_EDGES.tolist(),
            "pT_category_edges": list(pt_edges),
        },
        "configured_pt_categorisation": [list(pair) for pair in zip(pt_edges, pt_edges[1:])],
        "truth_category_mapping": {"5": "b", "4": "c", "other": "l"},
        "score_binning": SCORE_EDGES.tolist(),
        "aggregation_format": "b_enhanced_sparse_v7",
        "full_scan": bool(full_scan),
    }


def _cache_state(path: Path, expected: dict, *, require_scan: bool) -> str | None:
    if not path.is_file():
        return None
    import ROOT

    root_file = ROOT.TFile.Open(str(path), "READ")
    if not root_file or root_file.IsZombie():
        if root_file:
            root_file.Close()
        return "STALE"
    try:
        provenance = root_file.Get("provenance_json")
        format_name = root_file.Get("aggregation_format")
        metadata = root_file.Get("metadata")
        if not provenance or not format_name or not metadata or metadata.GetEntries() != 1:
            return "STALE"
        recorded = json.loads(str(provenance.GetTitle()))
        expected_without_mode = {key: value for key, value in expected.items() if key != "full_scan"}
        recorded_without_mode = {key: value for key, value in recorded.items() if key != "full_scan"}
        if recorded_without_mode != expected_without_mode:
            return "STALE"
        if require_scan and not recorded.get("full_scan", False):
            return "STALE"
        if not root_file.Get("named") or not root_file.Get("scores") or not root_file.Get("overlap") or not root_file.Get("rank_raw"):
            return "STALE"
        if require_scan and not root_file.Get("scan"):
            return "STALE"
        return "HIT"
    except (TypeError, json.JSONDecodeError):
        return "STALE"
    finally:
        root_file.Close()


def _read_array_tree(path: Path, name: str, shape: tuple[int, ...]) -> tuple[np.ndarray, np.ndarray]:
    import ROOT

    root_file = ROOT.TFile.Open(str(path), "READ")
    if not root_file or root_file.IsZombie():
        raise RuntimeError(f"cannot open aggregate ROOT file: {path}")
    try:
        tree = root_file.Get(name)
        if not tree or tree.GetEntries() != 1:
            raise RuntimeError(f"aggregate {path} has no single {name} array entry")
        tree.GetEntry(0)
        sumw = np.array(np.asarray(tree.sumw), dtype=np.float64, copy=True)
        sumw2 = np.array(np.asarray(tree.sumw2), dtype=np.float64, copy=True)
        expected = int(np.prod(shape))
        if sumw.size != expected or sumw2.size != expected:
            raise RuntimeError(f"aggregate {path}:{name} has wrong array size")
        if not np.isfinite(sumw).all() or not np.isfinite(sumw2).all() or (sumw2 < 0).any():
            raise RuntimeError(f"aggregate {path}:{name} has non-finite values or negative Sumw2")
        return sumw.reshape(shape), sumw2.reshape(shape)
    finally:
        root_file.Close()


def _read_metadata(path: Path) -> dict:
    import ROOT

    root_file = ROOT.TFile.Open(str(path), "READ")
    if not root_file or root_file.IsZombie():
        raise RuntimeError(f"cannot open aggregate ROOT file: {path}")
    try:
        tree = root_file.Get("metadata")
        if not tree or tree.GetEntries() != 1:
            raise RuntimeError(f"aggregate metadata is missing: {path}")
        tree.GetEntry(0)
        return {
            "filled_cells": int(tree.filled_cells),
            "retained_cells": int(tree.retained_cells),
            "invalid_cells": int(tree.invalid_cells),
            "invalid_sumw": float(tree.invalid_sumw),
            "invalid_sumw2": float(tree.invalid_sumw2),
            "flow_sumw": float(tree.flow_sumw),
            "flow_sumw2": float(tree.flow_sumw2),
            "dimensions": int(tree.dimensions),
            "full_scan": bool(tree.full_scan),
        }
    finally:
        root_file.Close()


def _aggregate_sources(
    source_specs: list[tuple[str, Path, str]],
    aggregate_dir: Path,
    pt_edges: tuple[float, ...],
    *,
    full_scan: bool,
    rebuild_cache: bool,
    workers: int,
) -> tuple[dict[str, Path], list[dict], object | None]:
    if workers < 1:
        raise ValueError("--workers must be a positive integer")
    aggregate_dir.mkdir(parents=True, exist_ok=True)
    root = None
    reports = []
    aggregate_paths = {}
    for index, (role, input_path, parent_kind) in enumerate(source_specs, 1):
        if not input_path.is_file():
            raise FileNotFoundError(f"configured {role} b-enhanced input does not exist: {input_path}")
        output_path = aggregate_dir / {
            "nominal_ttbar": "nominal_ttbar_truth.root",
            "alternative_ttbar": "alternative_ttbar_truth.root",
            "data": "data_reco.root",
            "W_jets": "W_jets_reco.root",
            "Z_jets": "Z_jets_reco.root",
            "single_top": "single_top_reco.root",
            "diboson": "diboson_reco.root",
        }[role]
        expected = _expected_provenance(input_path, parent_kind, pt_edges, full_scan)
        state = _cache_state(output_path, expected, require_scan=full_scan)
        if state == "HIT" and rebuild_cache:
            # A full aggregate already contains the named products needed by a
            # named-only run; preserve it rather than needlessly destroying the
            # expensive continuous cache.
            if not full_scan:
                print(f"      cache: HIT (full aggregate satisfies named-only) {output_path.name}")
            else:
                state = "STALE"
        print(f"[{index}/{len(source_specs)}] {role}")
        print(f"      parent: {expected['parent_root_object']}")
        print(f"      cache: {state or 'MISS'}")
        start = time.perf_counter()
        if state != "HIT":
            if root is None:
                root = _compile_aggregator()
            temporary = aggregate_dir / f".{output_path.name}.tmp-{os.getpid()}"
            if temporary.exists():
                temporary.unlink()
            try:
                root.AggregateBEnhancedSparse(
                    str(input_path), str(temporary), parent_kind,
                    ",".join(f"{edge:.17g}" for edge in pt_edges), role,
                    json.dumps(expected, sort_keys=True, separators=(",", ":")),
                    bool(full_scan),
                )
                _read_metadata(temporary)
                _read_array_tree(temporary, "named", NAMED_SHAPE)
                _read_array_tree(temporary, "scores", SCORE_SHAPE)
                _read_array_tree(temporary, "overlap", (7, 7))
                _read_array_tree(temporary, "rank_raw", (7, 5, 18))
                if full_scan:
                    # Validate the large compact product before publication;
                    # the returned arrays are released immediately.
                    _read_array_tree(temporary, "scan", SCAN_SHAPE)
                os.replace(temporary, output_path)
                state = "REBUILT"
                print(f"      cache: REBUILT {output_path.name}")
            finally:
                if temporary.exists():
                    temporary.unlink()
        metadata = _read_metadata(output_path)
        aggregate_paths[role] = output_path
        reports.append({
            "source_role": role,
            "input_path": str(input_path.resolve()),
            "aggregate_path": str(output_path),
            "cache": state,
            "filled_sparse_cells": metadata["filled_cells"],
            "retained_sparse_cells": metadata["retained_cells"],
            "invalid_sparse_cells": metadata["invalid_cells"],
            "wall_time_seconds": time.perf_counter() - start,
            "peak_rss_bytes": _rss_bytes(),
            "aggregate_size_bytes": output_path.stat().st_size,
        })
        print(f"      filled cells: {metadata['filled_cells']:,}")
        print(f"      aggregation: {reports[-1]['wall_time_seconds']:.2f} s")
        print(f"      peak RSS: {reports[-1]['peak_rss_bytes'] / 1024**3:.2f} GB")
    return aggregate_paths, reports, root


def _array_index(selection: int, pt: int, jets: int, pcbt: int, group: int) -> int:
    return ((((selection * 5 + pt) * 3 + jets) * 7 + pcbt) * 18 + group)


def _ratio(num: float, num2: float, den: float, den2: float, *, subset: bool = True):
    if not all(math.isfinite(value) for value in (num, num2, den, den2)):
        raise RuntimeError("non-finite weighted ratio input")
    if den == 0:
        return None, None
    value = num / den
    covariance = num2 if subset else 0.0
    variance = num2 / den**2 + num**2 * den2 / den**4 - 2.0 * num * covariance / den**3
    if variance < -1e-8:
        raise RuntimeError(f"negative weighted-ratio variance {variance}")
    return value, math.sqrt(max(variance, 0.0))


def _physical_ratio(num: float, num2: float, den: float, den2: float):
    """Return a bounded efficiency/fraction, masking signed-weight cancellations.

    The signed ``Sumw`` and ``Sumw2`` values remain in the table.  A category
    whose signed numerator produces a value outside [0, 1] is not a physical
    efficiency or fraction, so its derived value is explicitly undefined
    rather than being silently clipped or replaced by zero.
    """
    value, uncertainty = _ratio(num, num2, den, den2)
    if value is None:
        return None, None, False, "zero_denominator"
    if value < 0.0 or value > 1.0:
        return None, None, False, "signed_weight_cancellation"
    return value, uncertainty, True, ""


def _pt_label(index: int, edges: tuple[float, ...]) -> tuple[str, float | None, float | None]:
    if index == 0:
        return "inclusive", None, None
    low, high = edges[index - 1:index + 1]
    return f"{low:g}-{high:g}", low, high


def _named_rows(named_by_role: dict[str, tuple[np.ndarray, np.ndarray]], pt_edges: tuple[float, ...], source_paths: dict[str, Path]):
    rows = []
    truth_roles = {"nominal_ttbar", "alternative_ttbar"}
    for role, (values, errors) in named_by_role.items():
        groups = range(18) if role in truth_roles else (0,)
        for selection, token in enumerate(SELECTION_ORDER):
            for pt in range(5):
                pt_name, pt_low, pt_high = _pt_label(pt, pt_edges)
                for jets, jet_name in enumerate(("all", "4", "5")):
                    for pcbt, pcbt_name in enumerate(("inclusive", "PCBT100", "PCBT90", "PCBT85", "PCBT77", "PCBT70", "PCBT65")):
                        for group in groups:
                            index = _array_index(selection, pt, jets, pcbt, group)
                            base_index = _array_index(0, pt, jets, pcbt, group)
                            efficiency, efficiency_error, valid, undefined_reason = _physical_ratio(
                                float(values.reshape(-1)[index]), float(errors.reshape(-1)[index]),
                                float(values.reshape(-1)[base_index]), float(errors.reshape(-1)[base_index]),
                            )
                            rows.append({
                                "source_role": role,
                                "selection_token": token,
                                "selection_label": SELECTION_LABELS[token],
                                "pT_category": pt_name,
                                "pt_low": pt_low,
                                "pt_high": pt_high,
                                "nJets_category": jet_name,
                                "probe_PCBT_category": pcbt_name,
                                "truth_category": GROUP_NAMES[group],
                                "sumw": float(values.reshape(-1)[index]),
                                "sumw2": float(errors.reshape(-1)[index]),
                                "baseline_sumw": float(values.reshape(-1)[base_index]),
                                "baseline_sumw2": float(errors.reshape(-1)[base_index]),
                                "efficiency": efficiency,
                                "efficiency_error": efficiency_error,
                                "valid": valid,
                                "undefined_reason": undefined_reason,
                                "input_root_path": str(source_paths[role]),
                            })
    return rows


def _total_named(named_by_role: dict[str, tuple[np.ndarray, np.ndarray]], roles: Iterable[str]):
    selected = [named_by_role[role] for role in roles]
    return (
        sum((pair[0] for pair in selected), np.zeros(NAMED_SHAPE, dtype=np.float64)),
        sum((pair[1] for pair in selected), np.zeros(NAMED_SHAPE, dtype=np.float64)),
    )


def _composition_rows(selection_rows: list[dict], groups: tuple[str, ...], truth_object: str) -> list[dict]:
    output = []
    by_key = {(row["source_role"], row["selection_token"], row["pT_category"], row["nJets_category"], row["probe_PCBT_category"], row["truth_category"]): row for row in selection_rows}
    roles = {row["source_role"] for row in selection_rows if row["source_role"] in {"nominal_ttbar", "alternative_ttbar"}}
    for role in roles:
        for selection in SELECTION_ORDER:
            for pt in {row["pT_category"] for row in selection_rows if row["source_role"] == role}:
                for jets in ("all", "4", "5"):
                    for pcbt in ("inclusive", "PCBT100", "PCBT90", "PCBT85", "PCBT77", "PCBT70", "PCBT65"):
                        denominator = by_key.get((role, selection, pt, jets, pcbt, "inclusive"))
                        if denominator is None:
                            continue
                        den = float(denominator["sumw"])
                        den2 = float(denominator["sumw2"])
                        for group in groups:
                            numerator = by_key.get((role, selection, pt, jets, pcbt, group))
                            if numerator is None:
                                continue
                            fraction, uncertainty, valid, undefined_reason = _physical_ratio(
                                float(numerator["sumw"]), float(numerator["sumw2"]), den, den2,
                            )
                            output.append({
                                "source_role": role,
                                "selection_token": selection,
                                "pT_category": pt,
                                "nJets_category": jets,
                                "probe_PCBT_category": pcbt,
                                "truth_object": truth_object,
                                "truth_category": group,
                                "sumw": numerator["sumw"],
                                "sumw2": numerator["sumw2"],
                                "denominator_sumw": den,
                                "denominator_sumw2": den2,
                                "fraction": fraction,
                                "fraction_error": uncertainty,
                                "valid": valid,
                                "undefined_reason": undefined_reason,
                            })
    return output


def _generator_rows(named_by_role, pt_edges):
    nominal_w, nominal_w2 = _total_named(named_by_role, ("nominal_ttbar", "W_jets", "Z_jets", "single_top", "diboson"))
    alternative_w, alternative_w2 = _total_named(named_by_role, ("alternative_ttbar", "W_jets", "Z_jets", "single_top", "diboson"))
    rows = []
    for selection, token in enumerate(SELECTION_ORDER):
        for pt in range(5):
            label, low, high = _pt_label(pt, pt_edges)
            ni = _array_index(selection, pt, 0, 0, 0)
            bi = _array_index(0, pt, 0, 0, 0)
            ne, nee = _ratio(nominal_w.reshape(-1)[ni], nominal_w2.reshape(-1)[ni], nominal_w.reshape(-1)[bi], nominal_w2.reshape(-1)[bi])
            ae, aee = _ratio(alternative_w.reshape(-1)[ni], alternative_w2.reshape(-1)[ni], alternative_w.reshape(-1)[bi], alternative_w2.reshape(-1)[bi])
            ratio, ratio_error = _ratio(ae or 0.0, (aee or 0.0) ** 2, ne or 0.0, (nee or 0.0) ** 2, subset=False) if ne not in (None, 0) and ae is not None else (None, None)
            rows.append({
                "selection_token": token, "selection_label": SELECTION_LABELS[token],
                "pT_category": label, "pt_low": low, "pt_high": high,
                "nominal_sumw": nominal_w.reshape(-1)[ni], "nominal_sumw2": nominal_w2.reshape(-1)[ni],
                "alternative_sumw": alternative_w.reshape(-1)[ni], "alternative_sumw2": alternative_w2.reshape(-1)[ni],
                "nominal_efficiency": ne, "nominal_efficiency_error": nee,
                "alternative_efficiency": ae, "alternative_efficiency_error": aee,
                "alternative_over_nominal_efficiency": ratio, "ratio_error": ratio_error,
            })
    return rows, (nominal_w, nominal_w2, alternative_w, alternative_w2)


def _score_rows(score_by_role: dict[str, tuple[np.ndarray, np.ndarray]], source_paths: dict[str, Path]):
    rows = []
    for role, (values, errors) in score_by_role.items():
        for variable_index, variable in enumerate(SCORE_VARIABLES):
            for score_bin, (low, high) in enumerate(zip(SCORE_EDGES, SCORE_EDGES[1:])):
                value = float(values[0, 0, variable_index, 0, score_bin])
                error2 = float(errors[0, 0, variable_index, 0, score_bin])
                rows.append({
                    "source_role": role, "score_variable": variable,
                    "score_bin_low": low, "score_bin_high": high,
                    "score_bin_centre": 0.5 * (low + high), "score_bin_width": high - low,
                    "sumw": value, "sumw2": error2,
                    "weighted_density": value / (high - low),
                    "weighted_density_error": math.sqrt(error2) / (high - low),
                    "input_root_path": str(source_paths[role]),
                })
    return rows


def _total_score(score_by_role, roles):
    values = sum((score_by_role[role][0] for role in roles), np.zeros(SCORE_SHAPE, dtype=np.float64))
    errors = sum((score_by_role[role][1] for role in roles), np.zeros(SCORE_SHAPE, dtype=np.float64))
    return values, errors


def _write_csv(path: Path, rows: list[dict]) -> None:
    if not rows:
        raise RuntimeError(f"refusing to write empty diagnostic table {path}")
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def _selection_definition_rows() -> list[dict]:
    """Export the exact canonical definitions behind the short plot labels."""
    rows = []
    for token, selection in all_selections().items():
        clauses = []
        if selection.bhad_gt is not None:
            clauses.append(f"D_b(bHad) > {selection.bhad_gt:g}")
        if selection.w_min_lt is not None:
            clauses.append(f"w_min < {selection.w_min_lt:g}")
        if selection.w_max_lt is not None:
            clauses.append(f"w_max < {selection.w_max_lt:g}")
        if selection.mult3_gt is not None:
            clauses.append(f"mult3 > {selection.mult3_gt:g}")
        rows.append({
            "selection_token": token,
            "short_label": SELECTION_LABELS[token],
            "canonical_label": selection.label,
            "full_definition": " and ".join(clauses) if clauses else "No additional diagnostic cut",
            "bhad_gt": selection.bhad_gt,
            "w_min_lt": selection.w_min_lt,
            "w_max_lt": selection.w_max_lt,
            "mult3_gt": selection.mult3_gt,
            "fit_approved": bool(selection.fit_approved),
            "built_in_splitByPt": bool(selection.build),
        })
    return rows


def _thresholds(bounds: tuple[float, float], named: Iterable[float]) -> tuple[np.ndarray, dict]:
    low, high = map(float, bounds)
    if not math.isfinite(low) or not math.isfinite(high) or high <= low:
        raise RuntimeError(f"invalid threshold scan range {bounds}")
    requested = [float(edge) for edge in SCORE_EDGES if low <= edge <= high]
    requested.extend(float(value) for value in named if low <= value <= high)
    for value in requested:
        if not np.any(SCORE_EDGES == value):
            raise RuntimeError(f"threshold {value:g} is not an exact retained score-axis edge")
    unique = np.array(sorted(set(requested)), dtype=np.float64)
    return unique, {
        "requested_threshold_count": len(requested),
        "unique_effective_threshold_count": len(unique),
        "duplicate_mappings_removed": len(requested) - len(unique),
        "named_threshold_mappings": {str(value): int(np.where(SCORE_EDGES == value)[0][0]) for value in named},
    }


def _upper_count(threshold: float) -> int:
    matches = np.where(SCORE_EDGES == threshold)[0]
    if len(matches) != 1:
        raise RuntimeError(f"threshold {threshold:g} has no exact score-axis mapping")
    return int(matches[0])


def _prefix_threshold(array: np.ndarray, thresholds: np.ndarray, axis: int) -> np.ndarray:
    cumulative = np.cumsum(array, axis=axis, dtype=np.float64)
    return np.stack([np.take(cumulative, _upper_count(float(value)) - 1, axis=axis) if _upper_count(float(value)) > 0 else np.zeros(cumulative.shape[:axis] + cumulative.shape[axis + 1:], dtype=np.float64) for value in thresholds])


def _scan_products(
    total_nom_w: np.ndarray, total_nom_w2: np.ndarray,
    total_alt_w: np.ndarray, total_alt_w2: np.ndarray,
    truth_nom_w: np.ndarray, truth_nom_w2: np.ndarray,
    truth_alt_w: np.ndarray, truth_alt_w2: np.ndarray,
    scans: dict, named_totals, table_dir: Path,
):
    wmax_values, wmax_report = _thresholds(tuple(scans["max_w_range"]), WP_THRESHOLDS.values())
    wmin_values, wmin_report = _thresholds(tuple(scans["min_w_range"]), (-1.34,))
    bhad_values, bhad_report = _thresholds(tuple(scans["bhad_range"]), (6.0,))
    reports = {"wmax": wmax_report, "wmin": wmin_report, "bhad": bhad_report}

    def one_dimensional(raw, thresholds):
        collapsed = raw[0, 0].sum(axis=(0, 1))
        return np.array([collapsed[:_upper_count(float(value))].sum() for value in thresholds], dtype=np.float64)

    def wmax_metric(raw, thresholds):
        collapsed = raw[0, 0].sum(axis=(0, 1))
        return np.array([collapsed[..., :_upper_count(float(value))].sum() for value in thresholds], dtype=np.float64)

    nominal_base = float(total_nom_w[0, 0].sum())
    alternative_base = float(total_alt_w[0, 0].sum())
    nominal_selected = wmax_metric(total_nom_w, wmax_values)
    nominal_selected2 = wmax_metric(total_nom_w2, wmax_values)
    alternative_selected = wmax_metric(total_alt_w, wmax_values)
    alternative_selected2 = wmax_metric(total_alt_w2, wmax_values)
    # ``truth_*_w`` and ``truth_*_w2`` are stacked as metric 1/2 by the caller.
    nominal_b_in_w = wmax_metric(truth_nom_w[1], wmax_values)
    alternative_b_in_w = wmax_metric(truth_alt_w[1], wmax_values)
    nominal_b_probe = wmax_metric(truth_nom_w[0], wmax_values)
    alternative_b_probe = wmax_metric(truth_alt_w[0], wmax_values)
    rows = []
    for index, threshold in enumerate(wmax_values):
        ne = nominal_selected[index] / nominal_base if nominal_base else None
        ae = alternative_selected[index] / alternative_base if alternative_base else None
        rows.append({
            "scan_type": "wmax_lt", "threshold": threshold,
            "threshold_low": None, "threshold_high": threshold,
            "nominal_sumw": nominal_selected[index], "nominal_sumw2": nominal_selected2[index],
            "alternative_sumw": alternative_selected[index], "alternative_sumw2": alternative_selected2[index],
            "nominal_efficiency": ne, "alternative_efficiency": ae,
            "probe_b_fraction_nominal": nominal_b_probe[index] / nominal_selected[index] if nominal_selected[index] else None,
            "probe_b_fraction_alternative": alternative_b_probe[index] / alternative_selected[index] if alternative_selected[index] else None,
            "truth_b_in_W_rejection_nominal": 1.0 - nominal_b_in_w[index] / nominal_selected[index] if nominal_selected[index] else None,
            "truth_b_in_W_rejection_alternative": 1.0 - alternative_b_in_w[index] / alternative_selected[index] if alternative_selected[index] else None,
            "alternative_over_nominal_efficiency": ae / ne if ne not in (None, 0) and ae is not None else None,
            "valid": bool(nominal_base and alternative_base),
        })
    _write_csv(table_dir / "wmax_threshold_scan.csv", rows)

    # The scan arrays are [pt, jets, metric, bHad, w_min, w_max].  Collapse
    # the plotted inclusive product once, then use prefix/reverse-prefix sums.
    nominal_all = total_nom_w[0, 0]
    alternative_all = total_alt_w[0, 0]
    nominal_b_probe_3d = truth_nom_w[0, 0, 0]
    alternative_b_probe_3d = truth_alt_w[0, 0, 0]
    nominal_b_in_w_3d = truth_nom_w[1, 0, 0]
    alternative_b_in_w_3d = truth_alt_w[1, 0, 0]

    def asym_map(raw, lows, highs):
        by_w = raw.sum(axis=0)  # w_min -> w_max after summing bHad
        prefix = np.cumsum(np.cumsum(by_w, axis=0), axis=1)
        result = np.empty((len(lows), len(highs)), dtype=np.float64)
        for i, low in enumerate(lows):
            nlow = _upper_count(float(low))
            for j, high in enumerate(highs):
                nhigh = _upper_count(float(high))
                result[i, j] = prefix[nlow - 1, nhigh - 1] if nlow and nhigh else 0.0
        return result

    def bhad_map(raw, lows, highs):
        by_w = raw.sum(axis=1)  # bHad -> w_max after summing w_min
        reverse_b = np.cumsum(by_w[::-1], axis=0)[::-1]
        result = np.empty((len(lows), len(highs)), dtype=np.float64)
        for i, low in enumerate(lows):
            start = _upper_count(float(low))
            for j, high in enumerate(highs):
                stop = _upper_count(float(high))
                result[i, j] = reverse_b[start, :stop].sum() if start < SCORE_BINS and stop else 0.0
        return result

    nominal_asym = asym_map(nominal_all, wmin_values, wmax_values)
    nominal_asym2 = asym_map(total_nom_w2[0, 0], wmin_values, wmax_values)
    alternative_asym = asym_map(alternative_all, wmin_values, wmax_values)
    alternative_asym2 = asym_map(total_alt_w2[0, 0], wmin_values, wmax_values)
    nominal_asym_b = asym_map(nominal_b_probe_3d, wmin_values, wmax_values)
    alternative_asym_b = asym_map(alternative_b_probe_3d, wmin_values, wmax_values)
    nominal_asym_wb = asym_map(nominal_b_in_w_3d, wmin_values, wmax_values)
    alternative_asym_wb = asym_map(alternative_b_in_w_3d, wmin_values, wmax_values)
    np.savez_compressed(
        table_dir / "wmin_wmax_threshold_scan.npz",
        wmin_thresholds=wmin_values, wmax_thresholds=wmax_values,
        nominal_sumw=nominal_asym, alternative_sumw=alternative_asym,
        nominal_sumw2=nominal_asym2, alternative_sumw2=alternative_asym2,
        nominal_efficiency=nominal_asym / nominal_base if nominal_base else np.full_like(nominal_asym, np.nan),
        alternative_efficiency=alternative_asym / alternative_base if alternative_base else np.full_like(alternative_asym, np.nan),
        nominal_probe_b_fraction=np.divide(nominal_asym_b, nominal_asym, out=np.full_like(nominal_asym, np.nan), where=nominal_asym != 0),
        alternative_probe_b_fraction=np.divide(alternative_asym_b, alternative_asym, out=np.full_like(alternative_asym, np.nan), where=alternative_asym != 0),
        nominal_truth_b_in_W_rejection=1.0 - np.divide(nominal_asym_wb, nominal_asym, out=np.full_like(nominal_asym, np.nan), where=nominal_asym != 0),
        alternative_truth_b_in_W_rejection=1.0 - np.divide(alternative_asym_wb, alternative_asym, out=np.full_like(alternative_asym, np.nan), where=alternative_asym != 0),
        valid=np.isfinite(nominal_asym) & np.isfinite(alternative_asym) & (nominal_asym != 0) & (alternative_asym != 0),
        axis_labels=np.array(["w_min", "w_max"]),
        selection=np.array("w_min < lower and w_max < upper"),
        metric_names=np.array([
            "nominal_sumw", "alternative_sumw", "nominal_sumw2", "alternative_sumw2",
            "nominal_efficiency", "alternative_efficiency",
            "nominal_probe_b_fraction", "alternative_probe_b_fraction",
            "nominal_truth_b_in_W_rejection", "alternative_truth_b_in_W_rejection",
        ]),
        threshold_report=np.array(json.dumps(reports, sort_keys=True)),
    )

    nominal_bhad = bhad_map(nominal_all, bhad_values, wmax_values)
    alternative_bhad = bhad_map(alternative_all, bhad_values, wmax_values)
    nominal_bhad_b = bhad_map(
        nominal_b_probe_3d,
        bhad_values,
        wmax_values,
    )
    alternative_bhad_b = bhad_map(
        alternative_b_probe_3d,
        bhad_values,
        wmax_values,
    )
    nominal_bhad_wb = bhad_map(
        nominal_b_in_w_3d,
        bhad_values,
        wmax_values,
    )
    alternative_bhad_wb = bhad_map(
        alternative_b_in_w_3d,
        bhad_values,
        wmax_values,
    )

    nominal_bhad_efficiency = (
        nominal_bhad / nominal_base
        if nominal_base
        else np.full_like(nominal_bhad, np.nan)
    )
    alternative_bhad_efficiency = (
        alternative_bhad / alternative_base
        if alternative_base
        else np.full_like(alternative_bhad, np.nan)
    )
    generator_ratio = np.divide(
        alternative_bhad_efficiency,
        nominal_bhad_efficiency,
        out=np.full_like(nominal_bhad_efficiency, np.nan),
        where=nominal_bhad_efficiency != 0,
    )
    nominal_b_purity = np.divide(
        nominal_bhad_b,
        nominal_bhad,
        out=np.full_like(nominal_bhad, np.nan),
        where=nominal_bhad != 0,
    )
    alternative_b_purity = np.divide(
        alternative_bhad_b,
        alternative_bhad,
        out=np.full_like(alternative_bhad, np.nan),
        where=alternative_bhad != 0,
    )
    nominal_w_rejection = 1.0 - np.divide(
        nominal_bhad_wb,
        nominal_bhad,
        out=np.full_like(nominal_bhad, np.nan),
        where=nominal_bhad != 0,
    )
    alternative_w_rejection = 1.0 - np.divide(
        alternative_bhad_wb,
        alternative_bhad,
        out=np.full_like(alternative_bhad, np.nan),
        where=alternative_bhad != 0,
    )

    valid_bhad = (
        np.isfinite(nominal_bhad)
        & np.isfinite(alternative_bhad)
        & np.isfinite(nominal_b_purity)
        & np.isfinite(generator_ratio)
        & np.isfinite(nominal_w_rejection)
    )

    np.savez_compressed(
        table_dir / "bhad_wmax_threshold_scan.npz",
        bhad_thresholds=bhad_values,
        wmax_thresholds=wmax_values,
        nominal_sumw=nominal_bhad,
        alternative_sumw=alternative_bhad,
        nominal_sumw2=np.zeros_like(nominal_bhad),
        alternative_sumw2=np.zeros_like(alternative_bhad),
        nominal_efficiency=nominal_bhad_efficiency,
        alternative_efficiency=alternative_bhad_efficiency,
        alternative_over_nominal_efficiency=generator_ratio,
        nominal_probe_b_sumw=nominal_bhad_b,
        alternative_probe_b_sumw=alternative_bhad_b,
        nominal_true_b_yield=nominal_bhad_b,
        alternative_true_b_yield=alternative_bhad_b,
        nominal_probe_b_fraction=nominal_b_purity,
        alternative_probe_b_fraction=alternative_b_purity,
        nominal_truth_b_in_W_rejection=nominal_w_rejection,
        alternative_truth_b_in_W_rejection=alternative_w_rejection,
        valid=valid_bhad,
        axis_labels=np.array(["bHad", "w_max"]),
        selection=np.array("bHad > lower and w_max < upper"),
        metric_names=np.array([
            "nominal_sumw",
            "alternative_sumw",
            "nominal_sumw2",
            "alternative_sumw2",
            "nominal_efficiency",
            "alternative_efficiency",
            "alternative_over_nominal_efficiency",
            "nominal_probe_b_sumw",
            "alternative_probe_b_sumw",
            "nominal_true_b_yield",
            "alternative_true_b_yield",
            "nominal_probe_b_fraction",
            "alternative_probe_b_fraction",
            "nominal_truth_b_in_W_rejection",
            "alternative_truth_b_in_W_rejection",
        ]),
        threshold_report=np.array(
            json.dumps(reports, sort_keys=True)
        ),
    )

    candidates = []
    for i, bhad_threshold in enumerate(bhad_values):
        for j, wmax_threshold in enumerate(wmax_values):
            candidates.append({
                "bhad_threshold": float(bhad_threshold),
                "wmax_threshold": float(wmax_threshold),
                "nominal_selected_sumw": float(nominal_bhad[i, j]),
                "alternative_selected_sumw": float(
                    alternative_bhad[i, j]
                ),
                "nominal_retained_efficiency": float(
                    nominal_bhad_efficiency[i, j]
                ),
                "alternative_retained_efficiency": float(
                    alternative_bhad_efficiency[i, j]
                ),
                "alternative_over_nominal_efficiency": float(
                    generator_ratio[i, j]
                ),
                "nominal_probe_b_purity": float(
                    nominal_b_purity[i, j]
                ),
                "alternative_probe_b_purity": float(
                    alternative_b_purity[i, j]
                ),
                "nominal_true_b_yield": float(
                    nominal_bhad_b[i, j]
                ),
                "alternative_true_b_yield": float(
                    alternative_bhad_b[i, j]
                ),
                "nominal_w_b_misassignment_rejection": float(
                    nominal_w_rejection[i, j]
                ),
                "alternative_w_b_misassignment_rejection": float(
                    alternative_w_rejection[i, j]
                ),
                "valid": bool(valid_bhad[i, j]),
            })

    finite_candidates = [
        row
        for row in candidates
        if row["valid"]
    ]
    for row in finite_candidates:
        pareto = not any(
            other["nominal_retained_efficiency"]
            >= row["nominal_retained_efficiency"]
            and other["nominal_probe_b_purity"]
            >= row["nominal_probe_b_purity"]
            and (
                other["nominal_retained_efficiency"]
                > row["nominal_retained_efficiency"]
                or other["nominal_probe_b_purity"]
                > row["nominal_probe_b_purity"]
            )
            for other in finite_candidates
        )
        row["pareto_efficiency_purity"] = pareto
        row["pareto_optimal"] = pareto

    for row in candidates:
        row.setdefault("pareto_efficiency_purity", False)
        row.setdefault("pareto_optimal", False)

    _write_csv(
        table_dir / "bhad_threshold_candidates.csv",
        candidates,
    )

    return {
        "resolved_scans": {
            key: value.tolist()
            for key, value in (
                ("wmax", wmax_values),
                ("wmin", wmin_values),
                ("bhad", bhad_values),
            )
        },
        "threshold_report": reports,
        "wmax_rows": len(rows),
        "bhad_candidate_rows": len(candidates),
    }

def _validate_named_and_cumulative(named_totals, scan_payload, pt_edges):
    if scan_payload is None:
        return {"checked": False}
    nominal_named, _ = named_totals[0]
    alternative_named, _ = named_totals[1]
    nominal_all = scan_payload[0][0, 0]
    alternative_all = scan_payload[1][0, 0]
    checks = []
    comparisons = []
    for named, continuous in ((nominal_named, nominal_all), (alternative_named, alternative_all)):
        for selection, threshold in ((1, -1.34), (2, -0.378), (3, 0.844)):
            direct = float(named.reshape(-1)[_array_index(selection, 0, 0, 0, 0)])
            cumulative = float(continuous[..., :_upper_count(threshold)].sum())
            checks.append(abs(direct - cumulative))
            comparisons.append((direct, cumulative))
        direct_asym = float(named.reshape(-1)[_array_index(4, 0, 0, 0, 0)])
        asym = continuous[:, :_upper_count(-1.34), :_upper_count(0.844)].sum()
        checks.append(abs(direct_asym - asym))
        comparisons.append((direct_asym, asym))
        direct_bhad = float(named.reshape(-1)[_array_index(6, 0, 0, 0, 0)])
        bhad = continuous[_upper_count(6.0):, :_upper_count(-1.34), :_upper_count(0.844)].sum()
        checks.append(abs(direct_bhad - bhad))
        comparisons.append((direct_bhad, bhad))
    maximum = max(checks) if checks else 0.0
    if any(not np.isclose(direct, cumulative, rtol=1e-12, atol=1e-10)
           for direct, cumulative in comparisons):
        raise RuntimeError(f"named/direct/continuous agreement failed: maximum discrepancy {maximum:.17g}")
    return {"checked": True, "maximum_sumw_discrepancy": maximum}


def _publish_directory(staged: Path, final: Path) -> None:
    previous = final.parent / f".{final.name}.old-{os.getpid()}"
    if previous.exists():
        shutil.rmtree(previous)
    moved = False
    try:
        if final.exists():
            os.replace(final, previous)
            moved = True
        os.replace(staged, final)
        if moved:
            shutil.rmtree(previous)
    except Exception:
        if final.exists() and final == staged:
            shutil.rmtree(final)
        if moved and previous.exists() and not final.exists():
            os.replace(previous, final)
        raise


def _stage_tables(output: Path, tables: dict[str, list[dict]], npz_paths: list[Path] | None = None) -> Path:
    staged = output / f".tables.tmp-{os.getpid()}"
    if staged.exists():
        shutil.rmtree(staged)
    staged.mkdir(parents=True)
    try:
        for name, rows in tables.items():
            _write_csv(staged / name, rows)
        if npz_paths:
            for path in npz_paths:
                shutil.copy2(path, staged / path.name)
        return staged
    except Exception:
        shutil.rmtree(staged)
        raise


def _validate_tables(table_dir: Path, expected: tuple[str, ...]) -> dict[str, int]:
    counts = {}
    for name in expected:
        path = table_dir / name
        if not path.is_file() or path.stat().st_size == 0:
            raise RuntimeError(f"required diagnostic table is missing or empty: {path}")
        if name.endswith(".csv"):
            with path.open(newline="") as stream:
                reader = csv.DictReader(stream)
                rows = list(reader)
            if not rows or not reader.fieldnames:
                raise RuntimeError(f"invalid diagnostic CSV: {path}")
            counts[name] = len(rows)
            for row in rows:
                for value in row.values():
                    if value in (None, "", "nan", "NaN", "inf", "-inf"):
                        continue
                    try:
                        if not math.isfinite(float(value)):
                            raise RuntimeError(f"non-finite value in {path}: {value}")
                    except ValueError:
                        pass
        else:
            with np.load(path, allow_pickle=False) as archive:
                required = {"valid"}
                missing = required - set(archive.files)
                if missing:
                    raise RuntimeError(f"{path} is missing arrays {sorted(missing)}")
                valid = archive["valid"].astype(bool)
                for key in archive.files:
                    array = archive[key]
                    if key in {"valid", "axis_labels", "selection", "metric_names", "threshold_report"} or key.endswith("thresholds"):
                        continue
                    if array.shape != valid.shape:
                        raise RuntimeError(f"{path}:{key} shape does not match validity mask")
                    if not np.isfinite(array[valid]).all():
                        raise RuntimeError(f"{path}:{key} contains non-finite valid values")
                    if key.endswith("sumw2") and (array[valid] < 0).any():
                        raise RuntimeError(f"{path}:{key} contains negative Sumw2")
                counts[name] = int(valid.size)
    return counts


def run_fast(
    *, sources: dict[str, Path], pt_edges: tuple[float, ...], scans: dict,
    output: Path, named_only: bool = False, tables_only: bool = False,
    plots_only: bool = False, workers: int = 1, rebuild_cache: bool = False,
) -> dict:
    output = Path(output)
    aggregate_dir = output / "aggregates"
    table_dir = output / "tables"
    plot_dir = output / "plots"
    logs_dir = output / "logs"
    for directory in (aggregate_dir, logs_dir):
        directory.mkdir(parents=True, exist_ok=True)
    if plots_only:
        from diagnostics.render_b_enhanced_fast import render_plots
        plot_stage = output / f".plots.tmp-{os.getpid()}"
        if plot_stage.exists():
            shutil.rmtree(plot_stage)
        plot_stage.mkdir(parents=True)
        try:
            report = render_plots(output, named_only=named_only, plot_dir=plot_stage)
            expected_plot_count = 16 if named_only else 23
            products = sorted(plot_stage.glob("*.png"))
            if len(products) != expected_plot_count or any(path.stat().st_size == 0 for path in products):
                raise RuntimeError(
                    f"plot inventory mismatch: {len(products)} != {expected_plot_count}"
                )
            _publish_directory(plot_stage, plot_dir)
            return report
        except Exception:
            if plot_stage.exists():
                shutil.rmtree(plot_stage)
            raise

    source_specs = [
        ("nominal_ttbar", sources["nominal"], "truth"),
        ("alternative_ttbar", sources["alternative"], "truth"),
        ("data", sources["data"], "reco"),
        ("W_jets", sources["W_jets"], "reco"),
        ("Z_jets", sources["Z_jets"], "reco"),
        ("single_top", sources["single_top"], "reco"),
        ("diboson", sources["diboson"], "reco"),
    ]
    print("B-enhanced diagnostics")
    print(f"Mode: {'named-only' if named_only else 'full'}")
    print(f"Sources: {len(source_specs)}")
    print(f"Workers: {workers}")
    aggregate_paths, aggregate_reports, _ = _aggregate_sources(
        source_specs, aggregate_dir, pt_edges, full_scan=not named_only,
        rebuild_cache=rebuild_cache, workers=workers,
    )

    named_by_role = {}
    score_by_role = {}
    overlap_by_role = {}
    source_paths = {role: path for role, path, _kind in source_specs}
    source_root_paths = {role: path for role, path, _kind in source_specs}
    scan_nominal = scan_alternative = None
    truth_nom = truth_alt = None
    truth_nom2 = truth_alt2 = None
    total_nom = total_nom2 = total_alt = total_alt2 = None
    for role, _input_path, _kind in source_specs:
        named_by_role[role] = _read_array_tree(aggregate_paths[role], "named", NAMED_SHAPE)
        score_by_role[role] = _read_array_tree(aggregate_paths[role], "scores", SCORE_SHAPE)
        overlap_by_role[role] = _read_array_tree(aggregate_paths[role], "overlap", (7, 7))
        if not named_only:
            scan_w, scan_w2 = _read_array_tree(aggregate_paths[role], "scan", SCAN_SHAPE)
            all_w, all_w2 = scan_w[:, :, 0], scan_w2[:, :, 0]
            if total_nom is None:
                total_nom = np.zeros_like(all_w); total_nom2 = np.zeros_like(all_w2)
                total_alt = np.zeros_like(all_w); total_alt2 = np.zeros_like(all_w2)
                truth_nom = np.zeros((2,) + all_w.shape); truth_nom2 = np.zeros((2,) + all_w2.shape)
                truth_alt = np.zeros((2,) + all_w.shape); truth_alt2 = np.zeros((2,) + all_w2.shape)
            background = role in {"W_jets", "Z_jets", "single_top", "diboson"}
            if role in {"nominal_ttbar", "W_jets", "Z_jets", "single_top", "diboson"}:
                total_nom += all_w; total_nom2 += all_w2
            if role in {"alternative_ttbar", "W_jets", "Z_jets", "single_top", "diboson"}:
                total_alt += all_w; total_alt2 += all_w2
            if role == "nominal_ttbar":
                truth_nom[0] = scan_w[:, :, 1]; truth_nom[1] = scan_w[:, :, 2]
                truth_nom2[0] = scan_w2[:, :, 1]; truth_nom2[1] = scan_w2[:, :, 2]
            if role == "alternative_ttbar":
                truth_alt[0] = scan_w[:, :, 1]; truth_alt[1] = scan_w[:, :, 2]
                truth_alt2[0] = scan_w2[:, :, 1]; truth_alt2[1] = scan_w2[:, :, 2]
            del scan_w, scan_w2, all_w, all_w2, background

    nominal_total = _total_named(named_by_role, ("nominal_ttbar", "W_jets", "Z_jets", "single_top", "diboson"))
    alternative_total = _total_named(named_by_role, ("alternative_ttbar", "W_jets", "Z_jets", "single_top", "diboson"))
    named_rows = _named_rows(named_by_role, pt_edges, source_root_paths)
    named_rows.extend(_named_rows({"nominal_total_mc": nominal_total, "alternative_total_mc": alternative_total}, pt_edges, {"nominal_total_mc": Path("configured_nominal_total_mc"), "alternative_total_mc": Path("configured_alternative_total_mc")}))
    # Combined total rows are intentionally limited to the inclusive truth
    # group because backgrounds do not carry truth parents.
    named_rows = [row for row in named_rows if row["source_role"] not in {"nominal_total_mc", "alternative_total_mc"} or row["truth_category"] == "inclusive"]
    probe_rows = _composition_rows(named_rows, ("bLep_b", "bLep_c", "bLep_l"), "bLep")
    w_truth_rows = _composition_rows(named_rows, tuple(f"W_{pair}" for pair in W_PAIRS), "reconstructed_W_truth_pair")
    generator_rows, total_named_arrays = _generator_rows(named_by_role, pt_edges)
    pt_rows = [row for row in generator_rows]
    score_rows = _score_rows(score_by_role, source_root_paths)
    nominal_score = _total_score(score_by_role, ("nominal_ttbar", "W_jets", "Z_jets", "single_top", "diboson"))
    alternative_score = _total_score(score_by_role, ("alternative_ttbar", "W_jets", "Z_jets", "single_top", "diboson"))
    score_rows.extend(_score_rows({"nominal_total_mc": nominal_score, "alternative_total_mc": alternative_score}, {"nominal_total_mc": Path("configured_nominal_total_mc"), "alternative_total_mc": Path("configured_alternative_total_mc")}))
    overlap_rows = []
    for role, (values, errors) in overlap_by_role.items():
        if role not in {"nominal_ttbar", "alternative_ttbar"}:
            continue
        base = float(values[0, 0])
        for left, left_token in enumerate(SELECTION_ORDER):
            for right, right_token in enumerate(SELECTION_ORDER):
                fraction, fraction_error = _ratio(float(values[left, right]), float(errors[left, right]), base, float(errors[0, 0]))
                overlap_rows.append({
                    "source_role": role, "selection_a": left_token, "selection_b": right_token,
                    "sumw": float(values[left, right]), "sumw2": float(errors[left, right]),
                    "fraction_of_base": fraction, "fraction_error": fraction_error,
                    "nested_expected": left == 0 or right == 0 or (left, right) in {(1, 2), (1, 3), (2, 3), (4, 3), (6, 4)},
                })

    tables = {
        "selection_summary.csv": named_rows,
        "probe_flavour_composition.csv": probe_rows,
        "w_truth_composition.csv": w_truth_rows,
        "generator_efficiency.csv": generator_rows,
        "pt_dependence.csv": pt_rows,
        "score_distributions.csv": score_rows,
        "selection_overlap.csv": overlap_rows,
        "selection_definitions.csv": _selection_definition_rows(),
    }
    if named_only:
        expected_names = tuple(tables) + ("wp_equivalence.csv",)
    else:
        expected_names = tuple(tables) + (
            "wp_equivalence.csv",
            "wmax_threshold_scan.csv",
            "wmin_wmax_threshold_scan.npz",
            "bhad_wmax_threshold_scan.npz",
            "bhad_threshold_candidates.csv",
        )

    stage = output / f".tables.tmp-{os.getpid()}"
    if stage.exists():
        shutil.rmtree(stage)
    stage.mkdir(parents=True)
    try:
        print("Writing tables")
        for name, rows in tables.items():
            _write_csv(stage / name, rows)
        from diagnostics.wp_antitag_equivalence import validate_rank_raw_equivalence_from_aggregate
        validate_rank_raw_equivalence_from_aggregate(
            {"nominal": aggregate_paths["nominal_ttbar"], "alternative": aggregate_paths["alternative_ttbar"]},
            {"nominal": source_root_paths["nominal_ttbar"], "alternative": source_root_paths["alternative_ttbar"]},
            pt_edges, output_table=stage / "wp_equivalence.csv",
        )
        scan_report = None
        agreement = {"checked": False}
        if not named_only:
            print("Building cumulative arrays")
            scan_report = _scan_products(
                total_nom, total_nom2, total_alt, total_alt2,
                truth_nom, truth_nom2, truth_alt, truth_alt2,
                scans, total_named_arrays, stage,
            )
            agreement = _validate_named_and_cumulative(
                (nominal_total, alternative_total),
                (total_nom, total_alt), pt_edges,
            )
        _validate_tables(stage, expected_names)
        _publish_directory(stage, table_dir)
    except Exception:
        if stage.exists():
            shutil.rmtree(stage)
        raise

    plot_report = None
    if not tables_only:
        print("Rendering plots")
        from diagnostics.render_b_enhanced_fast import render_plots
        plot_stage = output / f".plots.tmp-{os.getpid()}"
        if plot_stage.exists():
            shutil.rmtree(plot_stage)
        plot_stage.mkdir(parents=True)
        try:
            plot_report = render_plots(output, named_only=named_only, plot_dir=plot_stage)
            final_plot_count = len(list(plot_stage.glob("*.png")))
            expected_plot_count = 16 if named_only else 23
            if final_plot_count != expected_plot_count:
                raise RuntimeError(f"plot inventory mismatch: {final_plot_count} != {expected_plot_count}")
            _publish_directory(plot_stage, plot_dir)
        except Exception:
            if plot_stage.exists():
                shutil.rmtree(plot_stage)
            raise
    runtime = {
        "mode": "named-only" if named_only else "full",
        "workers": workers,
        "sources": aggregate_reports,
        "stages": {"aggregation": sum(item["wall_time_seconds"] for item in aggregate_reports)},
        "tables": {name: sum(1 for _ in csv.DictReader((table_dir / name).open())) if name.endswith(".csv") else None for name in expected_names},
        "plots": plot_report,
        "agreement": agreement,
        "peak_rss_bytes": _rss_bytes(),
        "full_scan": not named_only,
    }
    runtime_tmp = output / f".runtime_summary.tmp-{os.getpid()}.json"
    runtime_tmp.write_text(json.dumps(runtime, indent=2, sort_keys=True))
    os.replace(runtime_tmp, output / "runtime_summary.json")
    print("Validating outputs")
    print("B-ENHANCED DIAGNOSTICS: PASS")
    return runtime
