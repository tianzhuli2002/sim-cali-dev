"""Exact rank-versus-raw validation for fixed W-jet anti-tag selections."""

from __future__ import annotations

import csv
import math
from pathlib import Path

import numpy as np

from selection_catalogue import SELECTIONS
from diagnostics.b_enh_metrics import (
    TRUTH_AXES,
    TRUTH_REGION,
    _cut_equivalent_value,
    _pt_group_value,
    _read_cells,
    _truth_group_value,
    flavour,
)
from diagnostics.wp_antitag_reference import read_rank_totals, summed_rank_total

# The fixed anti-tag selections (WAnti90, WAnti85, WAnti77) whose rank and raw-score definitions are compared.
FIXED_SELECTIONS = tuple(selection for selection in SELECTIONS.values() if selection.wp_rank is not None)


TRUTH_PAIRS = ("ll", "lc", "cl", "cc", "lb", "bl", "cb", "bc", "bb")
PROBE_FLAVOURS = ("b", "c", "l")


def _pt_labels(pt_edges: tuple[float, ...]) -> tuple[tuple[str, float | None, float | None], ...]:
    return (("inclusive", pt_edges[0], pt_edges[-1]),) + tuple(
        (f"{low:g}-{high:g}", low, high)
        for low, high in zip(pt_edges, pt_edges[1:])
    )


def _raw_total(cells, selection, pt_low, pt_high, *, probe=None, pair=None):
    sumw = 0.0
    sumw2 = 0.0
    for cell in cells:
        pt = cell.values[0]
        if pt_low is not None and not (pt_low <= pt < pt_high):
            continue
        # The fine truth parent is intentionally booked before the fixed
        # bHad anchor; reproduce the base-region PCBT 65--0 requirement.
        if round(cell.values[3]) != 6:
            continue
        if probe is not None and flavour(cell.values[8]) != probe:
            continue
        if pair is not None and flavour(cell.values[10]) + flavour(cell.values[11]) != pair:
            continue
        if not selection.selects(
            bhad=cell.values[5], min_w=cell.values[6], max_w=cell.values[7]
        ):
            continue
        sumw += cell.sumw
        sumw2 += cell.sumw2
    return sumw, sumw2


def _input_metadata(path: Path) -> dict[str, int | str]:
    stat = path.stat()
    return {
        "input_root_path": str(path.resolve()),
        "input_size": int(stat.st_size),
        "input_mtime_ns": int(stat.st_mtime_ns),
    }


def validate_rank_raw_equivalence(
    sources: dict[str, Path],
    pt_edges: tuple[float, ...],
    *,
    output_table: Path | None = None,
    relative_tolerance: float = 1e-10,
    absolute_tolerance: float = 1e-8,
) -> dict:
    """Require the independent rank and fine raw parents to agree exactly."""
    required_roles = ("nominal", "alternative")
    missing_roles = [role for role in required_roles if role not in sources]
    if missing_roles:
        raise RuntimeError(f"Rank/raw validation is missing source roles: {missing_roles}")

    selections = {
        selection.wp_rank: selection
        for selection in FIXED_SELECTIONS
        if selection.wp_rank is not None
    }
    if set(selections) != {"WP90", "WP85", "WP77"}:
        raise RuntimeError("Expected exactly the WP90, WP85 and WP77 fixed selections")

    rows: list[dict] = []
    groupings = (("inclusive", None, None),) + tuple(
        (f"bLep_{probe}", probe, None) for probe in PROBE_FLAVOURS
    ) + tuple((f"W_{pair}", None, pair) for pair in TRUTH_PAIRS)

    for role in required_roles:
        path = Path(sources[role])
        if not path.is_file():
            raise FileNotFoundError(f"Rank/raw validation input does not exist: {path}")
        rank_totals, invalid_rank_sumw = read_rank_totals(path, pt_edges)
        fixed_cuts = tuple(
            selection.w_max_lt
            for selection in selections.values()
            if selection.w_max_lt is not None
        )
        raw_cells, raw_report = _read_cells(
            path,
            TRUTH_REGION,
            TRUTH_AXES,
            transforms={
                0: lambda value: _pt_group_value(value, pt_edges),
                **{index: (lambda _value: 0.0) for index in range(1, 8)},
                3: lambda value: float(round(value)),
                7: lambda value: _cut_equivalent_value(value, fixed_cuts),
                8: _truth_group_value,
                9: lambda _value: 0.0,
                10: _truth_group_value,
                11: _truth_group_value,
            },
            aggregate=True,
            reject_flow_dimensions={0, 3, 7},
        )
        metadata = _input_metadata(path)
        for pt_label, pt_low, pt_high in _pt_labels(pt_edges):
            for wp, selection in selections.items():
                for grouping, probe, pair in groupings:
                    rank_sumw, rank_sumw2 = summed_rank_total(
                        rank_totals, wp, pt_label, probe=probe, pair=pair
                    )
                    raw_sumw, raw_sumw2 = _raw_total(
                        raw_cells, selection, pt_low, pt_high, probe=probe, pair=pair
                    )
                    passed = math.isclose(
                        rank_sumw, raw_sumw, rel_tol=relative_tolerance,
                        abs_tol=absolute_tolerance,
                    ) and math.isclose(
                        rank_sumw2, raw_sumw2, rel_tol=relative_tolerance,
                        abs_tol=absolute_tolerance,
                    )
                    row = {
                        **metadata,
                        "source_role": role,
                        "selection": selection.token,
                        "working_point": wp,
                        "selection_label": selection.label,
                        "w_max_lt": selection.w_max_lt,
                        "pt_interval": pt_label,
                        "truth_group": grouping,
                        "rank_sumw": rank_sumw,
                        "raw_sumw": raw_sumw,
                        "difference_sumw": raw_sumw - rank_sumw,
                        "rank_sumw2": rank_sumw2,
                        "raw_sumw2": raw_sumw2,
                        "difference_sumw2": raw_sumw2 - rank_sumw2,
                        "invalid_rank_sumw": invalid_rank_sumw,
                        "raw_invalid_or_flow_sumw": raw_report["invalid_or_flow_sumw"],
                        "passed": passed,
                    }
                    rows.append(row)
                    if not passed:
                        raise RuntimeError(
                            "Rank/raw W-jet anti-tag mismatch: "
                            f"role={role} selection={selection.token} pt={pt_label} "
                            f"group={grouping} rank=({rank_sumw:.17g},{rank_sumw2:.17g}) "
                            f"raw=({raw_sumw:.17g},{raw_sumw2:.17g})"
                        )

    if not rows:
        raise RuntimeError("Rank/raw validation produced zero comparisons")
    if output_table is not None:
        output_table.parent.mkdir(parents=True, exist_ok=True)
        fields = list(rows[0])
        temporary = output_table.with_suffix(output_table.suffix + ".tmp")
        with temporary.open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=fields)
            writer.writeheader()
            writer.writerows(rows)
        temporary.replace(output_table)
    return {
        "rows": len(rows),
        "passed": len(rows),
        "table": str(output_table) if output_table is not None else None,
    }


def validate_rank_raw_equivalence_from_aggregate(
    aggregates: dict[str, Path],
    sources: dict[str, Path],
    pt_edges: tuple[float, ...],
    *,
    output_table: Path | None = None,
    relative_tolerance: float = 1e-10,
    absolute_tolerance: float = 1e-8,
) -> dict:
    """Compare the rank parent with the compiled raw aggregate.

    The rank parent is small.  The raw parent is not read here: its already
    validated compact named array is indexed directly, so the equivalence
    check retains all 390 comparisons without reintroducing Python sparse-cell
    traversal.
    """
    required_roles = ("nominal", "alternative")
    groups = ("inclusive",) + tuple(f"bLep_{value}" for value in PROBE_FLAVOURS) + tuple(
        f"W_{value}" for value in TRUTH_PAIRS
    )
    group_index = {name: index for index, name in enumerate((
        "inclusive", "bLep_b", "bLep_c", "bLep_l", "bHad_b", "bHad_c",
        "bHad_l", "joint_bb", "truth_b_in_W", "W_ll", "W_lc", "W_cl",
        "W_cc", "W_lb", "W_bl", "W_cb", "W_bc", "W_bb",
    ))}
    selection_index = {"WP90": 1, "WP85": 2, "WP77": 3}
    selection_by_wp = {
        selection.wp_rank: selection
        for selection in FIXED_SELECTIONS
        if selection.wp_rank is not None
    }
    if set(selection_by_wp) != set(selection_index):
        raise RuntimeError("compiled rank/raw validation requires WP90, WP85 and WP77")

    def read_named(path: Path) -> tuple[np.ndarray, np.ndarray]:
        import ROOT

        root_file = ROOT.TFile.Open(str(path), "READ")
        if not root_file or root_file.IsZombie():
            raise RuntimeError(f"cannot open compiled aggregate: {path}")
        try:
            tree = root_file.Get("rank_raw")
            if not tree or tree.GetEntries() != 1:
                raise RuntimeError(f"compiled aggregate has no rank/raw array: {path}")
            tree.GetEntry(0)
            sumw = np.array(np.asarray(tree.sumw), dtype=np.float64, copy=True)
            sumw2 = np.array(np.asarray(tree.sumw2), dtype=np.float64, copy=True)
            if sumw.size != 7 * 5 * 18 or sumw2.size != sumw.size:
                raise RuntimeError(f"compiled aggregate rank/raw array has wrong size: {path}")
            return sumw.reshape((7, 5, 18)), sumw2.reshape((7, 5, 18))
        finally:
            root_file.Close()

    def raw_value(array: np.ndarray, selection: int, pt: int, group: str) -> float:
        return float(array[selection, pt, group_index[group]])

    rows = []
    maximum_sumw = 0.0
    maximum_sumw2 = 0.0
    for role in required_roles:
        path = Path(sources[role]).resolve()
        if not path.is_file():
            raise FileNotFoundError(f"rank/raw input does not exist: {path}")
        rank_totals, invalid_rank_sumw = read_rank_totals(path, pt_edges)
        raw_sumw, raw_sumw2 = read_named(Path(aggregates[role]))
        metadata = _input_metadata(path)
        pt_labels = ("inclusive",) + tuple(f"{low:g}-{high:g}" for low, high in zip(pt_edges, pt_edges[1:]))
        for pt_index, pt_label in enumerate(pt_labels):
            for wp, selection_index_value in selection_index.items():
                selection = selection_by_wp[wp]
                for group in groups:
                    probe = group.removeprefix("bLep_") if group.startswith("bLep_") else None
                    pair = group.removeprefix("W_") if group.startswith("W_") else None
                    rank_w, rank_w2 = summed_rank_total(
                        rank_totals, wp, pt_label, probe=probe, pair=pair
                    )
                    raw_w = raw_value(raw_sumw, selection_index_value, pt_index, group)
                    raw_w2 = raw_value(raw_sumw2, selection_index_value, pt_index, group)
                    difference_w = raw_w - rank_w
                    difference_w2 = raw_w2 - rank_w2
                    passed = math.isclose(rank_w, raw_w, rel_tol=relative_tolerance, abs_tol=absolute_tolerance) and math.isclose(
                        rank_w2, raw_w2, rel_tol=relative_tolerance, abs_tol=absolute_tolerance
                    )
                    maximum_sumw = max(maximum_sumw, abs(difference_w))
                    maximum_sumw2 = max(maximum_sumw2, abs(difference_w2))
                    row = {
                        **metadata,
                        "source_role": role,
                        "selection": selection.token,
                        "working_point": wp,
                        "selection_label": selection.label,
                        "w_max_lt": selection.w_max_lt,
                        "pt_interval": pt_label,
                        "truth_group": group,
                        "rank_sumw": rank_w,
                        "raw_sumw": raw_w,
                        "difference_sumw": difference_w,
                        "rank_sumw2": rank_w2,
                        "raw_sumw2": raw_w2,
                        "difference_sumw2": difference_w2,
                        "invalid_rank_sumw": invalid_rank_sumw,
                        "raw_invalid_or_flow_sumw": 0.0,
                        "passed": passed,
                    }
                    rows.append(row)
                    if not passed:
                        raise RuntimeError(
                            "Rank/raw aggregate mismatch: "
                            f"role={role} selection={selection.token} pt={pt_label} group={group} "
                            f"rank=({rank_w:.17g},{rank_w2:.17g}) raw=({raw_w:.17g},{raw_w2:.17g})"
                        )
    if len(rows) != 390:
        raise RuntimeError(f"rank/raw aggregate comparison count is {len(rows)}, expected 390")
    if output_table is not None:
        output_table.parent.mkdir(parents=True, exist_ok=True)
        with output_table.open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
    return {
        "rows": len(rows),
        "passed": len(rows),
        "maximum_sumw_discrepancy": maximum_sumw,
        "maximum_sumw2_discrepancy": maximum_sumw2,
        "table": str(output_table) if output_table is not None else None,
    }


def validate_equivalence_table(
    path: Path,
    *,
    expected_sources: dict[str, Path] | None = None,
    pt_edges: tuple[float, ...] | None = None,
) -> dict:
    """Validate completeness, exact catalogue cuts, pass state and input freshness."""
    if not path.is_file():
        raise RuntimeError(f"Rank/raw equivalence table is missing: {path}")
    with path.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    if not rows:
        raise RuntimeError(f"Rank/raw equivalence table is empty: {path}")

    expected_roles = {"nominal", "alternative"}
    fixed = {
        selection.token: selection
        for selection in FIXED_SELECTIONS
        if selection.wp_rank is not None
    }
    expected_selections = set(fixed)
    expected_groups = {
        "inclusive",
        *(f"bLep_{value}" for value in PROBE_FLAVOURS),
        *(f"W_{value}" for value in TRUTH_PAIRS),
    }
    expected_pt = (
        {label for label, _low, _high in _pt_labels(pt_edges)}
        if pt_edges is not None
        else {row.get("pt_interval") for row in rows}
    )
    roles = {row.get("source_role") for row in rows}
    selections = {row.get("selection") for row in rows}
    groups = {row.get("truth_group") for row in rows}
    pt_intervals = {row.get("pt_interval") for row in rows}
    if roles != expected_roles:
        raise RuntimeError(f"Incomplete source roles in {path}: {sorted(roles)}")
    if selections != expected_selections:
        raise RuntimeError(f"Incomplete fixed selections in {path}: {sorted(selections)}")
    if groups != expected_groups:
        raise RuntimeError(f"Incomplete truth groups in {path}: {sorted(groups)}")
    if pt_intervals != expected_pt or None in pt_intervals:
        raise RuntimeError(
            f"Incomplete pT intervals in {path}: got={sorted(pt_intervals)}, "
            f"expected={sorted(expected_pt)}"
        )

    identities = set()
    metadata_by_role = {}
    expected_paths = (
        {role: Path(value).resolve() for role, value in expected_sources.items()}
        if expected_sources is not None
        else None
    )
    if expected_paths is not None and set(expected_paths) != expected_roles:
        raise RuntimeError(
            f"Expected rank/raw source roles must be {sorted(expected_roles)}; "
            f"got {sorted(expected_paths)}"
        )

    for row in rows:
        if str(row.get("passed", "")).lower() not in {"true", "1"}:
            raise RuntimeError(f"Rank/raw equivalence table contains a failed row: {row}")
        token = row["selection"]
        selection = fixed[token]
        if row.get("working_point") != selection.wp_rank:
            raise RuntimeError(f"Selection/working-point mismatch in {path}: {row}")
        if row.get("selection_label") != selection.label:
            raise RuntimeError(f"Selection label is stale in {path}: {row}")
        try:
            recorded_cut = float(row["w_max_lt"])
        except (KeyError, TypeError, ValueError) as exc:
            raise RuntimeError(f"Missing fixed-selection cut metadata in {path}: {row}") from exc
        if selection.w_max_lt is None or recorded_cut != selection.w_max_lt:
            raise RuntimeError(f"Selection cut is stale in {path}: {row}")

        identity = (
            row["source_role"], token, row["pt_interval"], row["truth_group"]
        )
        if identity in identities:
            raise RuntimeError(f"Duplicate rank/raw comparison in {path}: {identity}")
        identities.add(identity)

        input_path = Path(row["input_root_path"]).resolve()
        if not input_path.is_file():
            raise RuntimeError(f"Rank/raw input recorded in {path} is missing: {input_path}")
        if expected_paths is not None and input_path != expected_paths[row["source_role"]]:
            raise RuntimeError(
                f"Rank/raw table uses the wrong {row['source_role']} input: "
                f"recorded={input_path}, expected={expected_paths[row['source_role']]}"
            )
        stat = input_path.stat()
        metadata = (str(input_path), stat.st_size, stat.st_mtime_ns)
        recorded = (
            str(input_path), int(row["input_size"]), int(row["input_mtime_ns"])
        )
        if recorded != metadata:
            raise RuntimeError(
                f"Rank/raw equivalence table is stale for {input_path}; rerun validation"
            )
        previous = metadata_by_role.setdefault(row["source_role"], metadata)
        if previous != metadata:
            raise RuntimeError(
                f"Multiple input files recorded for role {row['source_role']} in {path}"
            )

    expected_count = (
        len(expected_roles) * len(expected_selections) * len(expected_pt)
        * len(expected_groups)
    )
    if len(rows) != expected_count:
        raise RuntimeError(
            f"Incomplete rank/raw table {path}: rows={len(rows)}, expected={expected_count}"
        )
    return {
        "rows": len(rows),
        "pt_intervals": sorted(pt_intervals),
        "table": str(path),
    }
