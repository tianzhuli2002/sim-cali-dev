"""Exact rank-versus-raw validation for fixed W-jet anti-tag selections."""

from __future__ import annotations

import csv
import math
from pathlib import Path

import numpy as np

from selection_catalogue import SELECTIONS
from diagnostics.wp_antitag_reference import read_rank_totals, summed_rank_total

# The fixed anti-tag selections (WAnti90, WAnti85, WAnti77) whose rank and raw-score definitions are compared.
FIXED_SELECTIONS = tuple(selection for selection in SELECTIONS.values() if selection.wp_rank is not None)


TRUTH_PAIRS = ("ll", "lc", "cl", "cc", "lb", "bl", "cb", "bc", "bb")
PROBE_FLAVOURS = ("b", "c", "l")


def _input_metadata(path: Path) -> dict[str, int | str]:
    stat = path.stat()
    return {
        "input_root_path": str(path.resolve()),
        "input_size": int(stat.st_size),
        "input_mtime_ns": int(stat.st_mtime_ns),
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


