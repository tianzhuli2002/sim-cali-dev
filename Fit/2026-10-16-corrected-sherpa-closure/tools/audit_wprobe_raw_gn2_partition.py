#!/usr/bin/env python3
"""Check the C65/100 raw-GN2 W-probe split against its source parents.

The current fit partitions the active C65 W jet at raw GN2 = 6 into ``<6``
and ``>=6``. This audit reads the unprojected sparse parents and requires the
omitted invalid/out-of-range states to have exactly zero SumW2. Run from
``Fit/`` after sourcing ``setup.sh``.
"""

from __future__ import annotations

import csv
import math
from array import array
from pathlib import Path

import ROOT

from build_ttbar_causal_diagnostics import SOURCES, open_parent, parent_key


CAMPAIGN = Path(__file__).resolve().parents[1]
RESULTS = CAMPAIGN / "results"
REGION = "MuonCalibrationRawGN2TruthParent"
RAW_W_AXES = (
    "average_SV_mass_Wjets_HyPER",
    "jet_W1_HyPER_pt",
    "jet_W2_HyPER_pt",
    "jet_W1_HyPER_PCBT_rank",
    "jet_W2_HyPER_PCBT_rank",
    "probe_W1_HyPER_GN2",
    "probe_W2_HyPER_GN2",
    "probe_W1_HyPER_GN2_c_vs_light",
    "probe_W2_HyPER_GN2_c_vs_light",
    "probe_W1_HyPER_GN2_probability_status",
    "probe_W2_HyPER_GN2_probability_status",
    "probe_W_D1c",
    "probe_W_exact1c",
    "probe_W_exact1c_vs_ll",
    "probe_W_D1c_status",
    "jet_W_HyPER_ordered_fit_flavour",
)
RANK_PAIRS = ((6, 1, 5), (1, 6, 6))
SCORE_INVALID = -1000.0
THRESHOLD = 6.0


def _add(totals: dict, key, value: float, variance: float) -> None:
    row = totals.setdefault(key, {"sumw": 0.0, "sumw2": 0.0})
    row["sumw"] += value
    row["sumw2"] += variance


def _check(value: float, variance: float, path: Path, parent: str, bin_index: int) -> None:
    if not math.isfinite(value) or not math.isfinite(variance) or variance < 0.0:
        raise RuntimeError(
            f"Invalid sparse bin: file={path}, parent={parent}, bin={bin_index}, "
            f"sumw={value}, sumw2={variance}"
        )


def audit_source(source: str, metadata: dict) -> list[dict]:
    path = Path(metadata["path"])
    root_file, hist, key = open_parent(path, REGION, RAW_W_AXES)
    rows = []
    coords = array("i", [0] * len(RAW_W_AXES))
    categories = ("lt6", "ge6", "invalid", "other")
    totals = {}
    try:
        if hist.GetAxis(3).GetNbins() != 8 or hist.GetAxis(4).GetNbins() != 8:
            raise RuntimeError(f"Unexpected W PCBT rank axes: file={path}, parent={key}")
        for axis_index in (5, 6):
            axis = hist.GetAxis(axis_index)
            threshold_bin = axis.FindBin(THRESHOLD)
            if (
                axis.GetNbins() != 152
                or axis.GetBinCenter(axis.FindBin(SCORE_INVALID)) != SCORE_INVALID
                or axis.GetBinLowEdge(threshold_bin) != THRESHOLD
            ):
                raise RuntimeError(
                    f"Unexpected raw-GN2 axis or missing exact threshold edge: "
                    f"file={path}, parent={key}, axis={axis_index}, threshold={THRESHOLD}"
                )

        for linear in range(int(hist.GetNbins())):
            value = float(hist.GetBinContent(linear, coords))
            variance = float(hist.GetBinError2(linear))
            _check(value, variance, path, key, linear)
            if value == 0.0 and variance == 0.0:
                continue

            rank1 = int(round(hist.GetAxis(3).GetBinCenter(coords[3])))
            rank2 = int(round(hist.GetAxis(4).GetBinCenter(coords[4])))
            if (rank1, rank2) == (6, 1):
                orientation, active_score_axis = "W1_rank6_W2_rank1", 5
            elif (rank1, rank2) == (1, 6):
                orientation, active_score_axis = "W1_rank1_W2_rank6", 6
            else:
                continue

            score_axis = hist.GetAxis(active_score_axis)
            score_bin = coords[active_score_axis]
            score = float(score_axis.GetBinCenter(score_bin))
            if score_bin == 0 or score_bin > score_axis.GetNbins():
                category = "other"
            elif score == SCORE_INVALID:
                category = "invalid"
            elif math.isfinite(score) and score_axis.GetBinLowEdge(score_bin) >= -15.0:
                category = "lt6" if score < THRESHOLD else "ge6"
            else:
                category = "other"

            _add(totals, (orientation, "selected"), value, variance)
            _add(totals, (orientation, category), value, variance)

        semantics = metadata["process"]
        for rank1, rank2, active_score_axis in RANK_PAIRS:
            label = f"W1_rank{rank1}_W2_rank{rank2}"
            total = totals.get((label, "selected"), {"sumw": 0.0, "sumw2": 0.0})
            category_rows = {
                category: totals.get((label, category), {"sumw": 0.0, "sumw2": 0.0})
                for category in categories
            }
            sumw_partition = math.fsum(category_rows[c]["sumw"] for c in categories)
            sumw2_partition = math.fsum(category_rows[c]["sumw2"] for c in categories)
            if not math.isclose(sumw_partition, total["sumw"], rel_tol=1.0e-10, abs_tol=1.0e-7):
                raise RuntimeError(
                    f"Raw-GN2 SumW does not close: file={path}, parent={key}, orientation={label}"
                )
            if not math.isclose(sumw2_partition, total["sumw2"], rel_tol=1.0e-10, abs_tol=1.0e-7):
                raise RuntimeError(
                    f"Raw-GN2 SumW2 does not close: file={path}, parent={key}, orientation={label}"
                )
            if total["sumw"] <= 0.0 or total["sumw2"] <= 0.0:
                raise RuntimeError(
                    f"C65/100 rank pair has no selected support: file={path}, orientation={label}"
                )
            if category_rows["invalid"]["sumw2"] != 0.0 or category_rows["other"]["sumw2"] != 0.0:
                raise RuntimeError(
                    f"Configured two-state raw-GN2 split is incomplete: file={path}, "
                    f"orientation={label}, invalid={category_rows['invalid']}, "
                    f"out_of_range={category_rows['other']}"
                )
            rows.append({
                "source": source,
                "process_semantics": semantics,
                "source_path": str(path),
                "resolved_source_path": str(path.resolve()),
                "parent_path": key,
                "selection_scope": "all stored selected-parent pT; contains the fit pT range",
                "rank_orientation": label,
                "active_score_axis": RAW_W_AXES[active_score_axis],
                "threshold": THRESHOLD,
                "selected_sumw": total["sumw"],
                "selected_sumw2": total["sumw2"],
                "lt6_sumw": category_rows["lt6"]["sumw"],
                "lt6_sumw2": category_rows["lt6"]["sumw2"],
                "ge6_sumw": category_rows["ge6"]["sumw"],
                "ge6_sumw2": category_rows["ge6"]["sumw2"],
                "invalid_sumw": category_rows["invalid"]["sumw"],
                "invalid_sumw2": category_rows["invalid"]["sumw2"],
                "out_of_range_sumw": category_rows["other"]["sumw"],
                "out_of_range_sumw2": category_rows["other"]["sumw2"],
                "content_closure_delta": sumw_partition - total["sumw"],
                "sumw2_closure_delta": sumw2_partition - total["sumw2"],
                "split_status": "closed; invalid and out-of-range SumW2 are zero",
            })
    finally:
        hist.Delete()
        root_file.Close()
    return rows


def main() -> None:
    output = RESULTS / "TTBAR_WPROBE_RAW_GN2_PARTITION_AUDIT.csv"
    if output.exists():
        raise FileExistsError(f"Refusing to overwrite existing result product: {output}")
    rows = []
    for source, metadata in SOURCES.items():
        print(f"Auditing {source}: {metadata['path']}", flush=True)
        rows.extend(audit_source(source, metadata))
    if len(rows) != 2 * len(SOURCES):
        raise RuntimeError(f"Expected {2 * len(SOURCES)} W rank-state rows, found {len(rows)}")
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print(f"Wrote {output} ({len(rows)} rows)")


if __name__ == "__main__":
    main()
