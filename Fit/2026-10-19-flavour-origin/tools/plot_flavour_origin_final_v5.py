#!/usr/bin/env python3
"""Render the Run-3 flavour-origin v5 presentation from validated CSV tables.

This is a table-only plotting and diagnostic pass. It does not open ROOT files
or launch production. The PP8/Sherpa topology and Zll MadGraph/Sherpa products
are read from their exact canonical common-pT, pT×|eta| cells.
"""

from __future__ import annotations

import argparse
import csv
import math
import shutil
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import TwoSlopeNorm
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle

import plot_flavour_origin_final_v3 as V
import plot_flavour_origin_final_v4 as P4


RESULTS = V.RESULTS
HARD_RESULTS = V.HARD_RESULTS
OUTPUT = Path("/data/leet/FF/campaign_outputs/flavour_origin_19_10/plots/final_v5")
ETA = P4.ETA
ETA_LABELS = P4.ETA_LABELS
ORIGIN_ORDER = P4.ORIGIN_ORDER
ORIGIN_LABEL = P4.ORIGIN_LABEL
ORIGIN_FILE = P4.ORIGIN_FILE
PRIMARY_POPS = P4.PRIMARY_POPS
POP_ORDER = P4.POP_ORDER
INVALID = V.INVALID_STATUSES
WEAK = V.WEAK_STATUSES
PAIR_PP8 = "PP8/Sherpa"
PAIR_MG = "MadGraph/Sherpa"
MIGRATION_CASES = (("light", 2, 20.0, 40.0), ("c", 4, 20.0, 40.0), ("c", 4, 40.0, 60.0))
GENERATOR_DECOMP_CASES = (("light", 2), ("c", 4))
DRIVER_POPS = ("tt_combined", "tt_e_blep", "tt_mu_wprobe")
MIGRATION_GENERATORS = (
    ("ttbar PP8", "tt_combined", PAIR_PP8, "alternative"),
    ("ttbar Sherpa", "tt_combined", PAIR_PP8, "reference"),
    ("Zll Powheg+Pythia8", "zll_leading", PAIR_PP8, "alternative"),
    ("Zll Sherpa", "zll_leading", PAIR_PP8, "reference"),
)
MIGRATION_MG_GENERATORS = (
    ("Zll MG+Pythia8", "zll_leading", PAIR_MG, "alternative"),
    ("Zll Sherpa (MG pair)", "zll_leading", PAIR_MG, "reference"),
)


def fnum(row: dict, key: str) -> float:
    return V.number(row, key)


def flavor_label(flavour: str) -> str:
    return next(item[1] for item in V.FLAVOURS if item[0] == flavour)


def canonical_index(rows: list[dict]) -> dict:
    return P4.canonical_index(rows)


def table_index(rows: list[dict], fields: tuple[str, ...]) -> dict:
    out = {}
    for row in rows:
        key = tuple(row[field] for field in fields)
        if key in out:
            raise ValueError(f"duplicate table cell {key}")
        out[key] = row
    return out


def rows_for_pair(canonical: list[dict], pair: str) -> list[dict]:
    return [row for row in canonical if row["period"] == "Run3" and row["generator_pair"] == pair]


def raw_index_key(pop, flavour, origin, rank, pt, eta):
    return (pop, flavour, origin, rank, pt[0], pt[1], eta[0], eta[1])


def nice_step(span: float, target_ticks: int = 5) -> float:
    raw = max(span / target_ticks, 1e-4)
    power = 10.0 ** math.floor(math.log10(raw))
    scaled = raw / power
    choices = (1.0, 2.0, 2.5, 5.0, 10.0)
    return next((item * power for item in choices if item >= scaled), 10.0 * power)


def asymmetric_limits(rows: list[dict]) -> tuple[float, float]:
    """Independent padded limits from VALID SF±error extents, rounded outward."""
    lows, highs = [], []
    for row in rows:
        if row["support_status"] != V.SUPPORTED:
            continue
        value, error = fnum(row, "transfer_sf"), fnum(row, "transfer_sf_error")
        if not math.isfinite(value) or not math.isfinite(error) or error < 0:
            raise ValueError(f"invalid VALID SF/error in {P4.cell_key(row)}")
        lows.append(value - error)
        highs.append(value + error)
    if not lows:
        raise ValueError("a primary figure has no VALID cells to define its range")
    data_low, data_high = min(lows), max(highs)
    span = max(data_high - data_low, 0.03)
    padding = 0.12 * span
    low, high = data_low - padding, data_high + padding
    low, high = min(low, 1.0), max(high, 1.0)
    step = nice_step(high - low)
    low = math.floor(low / step + 1e-12) * step
    high = math.ceil(high / step - 1e-12) * step
    if not low < 1.0 < high:
        low = min(low, 1.0 - step)
        high = max(high, 1.0 + step)
    return float(low), float(high)


def draw_state(row: dict, limits: tuple[float, float]) -> tuple[bool, str]:
    status = row["support_status"]
    if status in INVALID:
        return False, "invalid source cell"
    if status not in ({V.SUPPORTED} | WEAK):
        raise ValueError(f"unknown support status {status!r} in {P4.cell_key(row)}")
    value, error = fnum(row, "transfer_sf"), fnum(row, "transfer_sf_error")
    if not math.isfinite(value) or not math.isfinite(error) or error < 0:
        raise ValueError(f"non-finite drawable SF/error in {P4.cell_key(row)}")
    fits = limits[0] <= value - error and value + error <= limits[1]
    if status == V.SUPPORTED and not fits:
        raise ValueError(f"supported uncertainty clipped by computed axis in {P4.cell_key(row)}")
    if status in WEAK and not fits:
        return False, "low-support uncertainty outside VALID-point range"
    return True, ""


def draw_raw_point(ax, x: float, row: dict, *, color: str, marker: str = "o",
                   filled: bool = True, stability_edge: bool = False) -> None:
    value, error = fnum(row, "transfer_sf"), fnum(row, "transfer_sf_error")
    edge = V.TEXT if stability_edge else color
    ax.errorbar(
        [x], [value], yerr=[error], fmt=marker, linestyle="none", color=color,
        markerfacecolor=color if filled else "white", markeredgecolor=edge,
        markeredgewidth=1.15 if stability_edge else 0.9,
        ecolor=color, elinewidth=0.78, capsize=1.4, markersize=4.2, zorder=3,
    )


def add_record(records: list[dict], row: dict, *, family: str, figure: str,
               drawn: bool, reason: str, axis: tuple[float, float]) -> None:
    records.append({
        "family": family, "figure": figure, "population": row["probe_population"],
        "truth_flavour": row["truth_flavour"], "origin": row["origin"], "rank": int(row["rank"]),
        "pt_low": float(row["pt_low"]), "pt_high": float(row["pt_high"]),
        "eta_low": float(row["eta_low"]), "eta_high": float(row["eta_high"]),
        "value": fnum(row, "transfer_sf"), "error": fnum(row, "transfer_sf_error"),
        "status": row["support_status"], "source_generator_pair": row["generator_pair"],
        "source_table": "FULL_FLAVOUR_ORIGIN_SF_TABLE.csv", "drawn": int(drawn),
        "marker_alpha": 1.0 if drawn else "", "axis_low": axis[0], "axis_high": axis[1],
        "omission_reason": reason,
    })


def headline_figure(index: dict, output: Path, records: list[dict], omissions: list[dict],
                    flavour: str, rank: int, *, dumbbell: bool = True, prototype: bool = False) -> str:
    flabel = flavor_label(flavour)
    rows = P4.headline_rows(index, flavour, rank)
    limits = asymmetric_limits(rows)
    stem = f"{V.flavour_file(flavour)}_{V.wp_stem(rank)}"
    fig, axes = plt.subplots(1, 4, figsize=(15.8, 4.8), sharey=True)
    fig.subplots_adjust(left=0.065, right=0.995, top=0.82, bottom=0.26, wspace=0.08)
    fig.suptitle(f"{flabel} — PCBT {V.WPS[rank]}", x=0.065, y=0.965, ha="left",
                 fontsize=12.2, fontweight="semibold", color=V.TEXT)
    lookup = {P4.cell_key(row): row for row in rows}
    for eta_idx, (ax, (eta_low, eta_high)) in enumerate(zip(axes, ETA)):
        P4.add_panel_guides(ax)
        ax.set_title(ETA_LABELS[eta_idx], fontsize=8.8, pad=7, color=V.TEXT)
        ax.set_ylim(*limits)
        if eta_idx == 0:
            ax.set_ylabel("Transfer SF", labelpad=7)
        else:
            ax.tick_params(labelleft=False)
        for pt_idx, (pt_low, pt_high) in enumerate(V.PT):
            for origin in ORIGIN_ORDER:
                center = pt_idx + P4.HEADLINE_ASSOC_OFFSET[origin]
                color = V.ASSOC_COLOR[origin]
                pair_rows = {}
                states = {}
                for pop in PRIMARY_POPS:
                    row = lookup[raw_index_key(pop, flavour, origin, rank,
                                                (pt_low, pt_high), (eta_low, eta_high))]
                    drawn, reason = draw_state(row, limits)
                    x = center + (-P4.HEADLINE_PAIR_OFFSET if pop == "tt_combined" else P4.HEADLINE_PAIR_OFFSET)
                    pair_rows[pop] = (row, x, drawn)
                    states[pop] = (drawn, reason)
                if dumbbell and all(states[pop][0] for pop in PRIMARY_POPS):
                    left, right = pair_rows["tt_combined"], pair_rows["zll_leading"]
                    ax.plot([left[1], right[1]], [fnum(left[0], "transfer_sf"), fnum(right[0], "transfer_sf")],
                            color=color, alpha=0.24, linewidth=0.72, zorder=1)
                for pop in PRIMARY_POPS:
                    row, x, drawn = pair_rows[pop]
                    if drawn:
                        draw_raw_point(ax, x, row, color=color, filled=(pop == "tt_combined"),
                                       stability_edge=(row["support_status"] == "WEIGHT_STABILITY_UNVERIFIED"))
                    else:
                        omissions.append({"family": "headline_sf", "figure": stem,
                                          "population": pop, "truth_flavour": flavour, "origin": origin,
                                          "rank": rank, "pt_low": pt_low, "pt_high": pt_high,
                                          "eta_low": eta_low, "eta_high": eta_high,
                                          "value": fnum(row, "transfer_sf"), "error": fnum(row, "transfer_sf_error"),
                                          "status": row["support_status"], "axis_low": limits[0],
                                          "axis_high": limits[1], "reason": states[pop][1]})
                    add_record(records, row, family="headline_sf", figure=stem, drawn=drawn,
                               reason=states[pop][1], axis=limits)
    fig.supxlabel("Probe pT [GeV]", y=0.13, fontsize=8.8, color=V.TEXT)
    handles = [Line2D([0], [0], marker="o", linestyle="none", color=V.ASSOC_COLOR[o],
                      markerfacecolor=V.ASSOC_COLOR[o], markersize=5, label=ORIGIN_LABEL[o])
               for o in ORIGIN_ORDER]
    handles.extend((
        Line2D([0], [0], marker="o", linestyle="none", color=V.TEXT, markerfacecolor=V.TEXT,
               markersize=5, label="ttbar"),
        Line2D([0], [0], marker="o", linestyle="none", color=V.TEXT, markerfacecolor="white",
               markeredgewidth=0.95, markersize=5, label="Z→ll"),
    ))
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, 0.025), ncol=5,
               frameon=False, handletextpad=0.4, columnspacing=1.3, fontsize=8)
    directory = output / ("prototype_headline" if prototype else "headline_sf")
    save_stem = stem + ("_dumbbell" if prototype and dumbbell else "_plain" if prototype else "")
    V.save(fig, directory, save_stem)
    return save_stem


def region_figure(index: dict, output: Path, records: list[dict], omissions: list[dict],
                  flavour: str, rank: int, origin: str, *, prototype: bool = False) -> str:
    flabel = flavor_label(flavour)
    rows = P4.region_rows(index, flavour, rank, origin)
    limits = asymmetric_limits(rows)
    stem = f"{V.flavour_file(flavour)}_{V.wp_stem(rank)}_{ORIGIN_FILE[origin]}"
    fig, axes = plt.subplots(1, 4, figsize=(15.8, 4.8), sharey=True)
    fig.subplots_adjust(left=0.065, right=0.995, top=0.82, bottom=0.26, wspace=0.08)
    fig.suptitle(f"{flabel} — PCBT {V.WPS[rank]} — {ORIGIN_LABEL[origin]}", x=0.065, y=0.965,
                 ha="left", fontsize=12.2, fontweight="semibold", color=V.TEXT)
    lookup = {P4.cell_key(row): row for row in rows}
    for eta_idx, (ax, (eta_low, eta_high)) in enumerate(zip(axes, ETA)):
        P4.add_panel_guides(ax)
        ax.set_title(ETA_LABELS[eta_idx], fontsize=8.8, pad=7, color=V.TEXT)
        ax.set_ylim(*limits)
        if eta_idx == 0:
            ax.set_ylabel("Transfer SF", labelpad=7)
        else:
            ax.tick_params(labelleft=False)
        for pt_idx, (pt_low, pt_high) in enumerate(V.PT):
            for pop in POP_ORDER:
                row = lookup[raw_index_key(pop, flavour, origin, rank,
                                            (pt_low, pt_high), (eta_low, eta_high))]
                drawn, reason = draw_state(row, limits)
                if drawn:
                    draw_raw_point(ax, pt_idx + V.POP_OFFSET[pop] * 0.92, row,
                                   color=V.POP_COLOR[pop], marker=V.POP_MARKER[pop],
                                   stability_edge=(row["support_status"] == "WEIGHT_STABILITY_UNVERIFIED"))
                else:
                    omissions.append({"family": "region_split", "figure": stem,
                                      "population": pop, "truth_flavour": flavour, "origin": origin,
                                      "rank": rank, "pt_low": pt_low, "pt_high": pt_high,
                                      "eta_low": eta_low, "eta_high": eta_high,
                                      "value": fnum(row, "transfer_sf"), "error": fnum(row, "transfer_sf_error"),
                                      "status": row["support_status"], "axis_low": limits[0],
                                      "axis_high": limits[1], "reason": reason})
                add_record(records, row, family="region_split", figure=stem, drawn=drawn,
                           reason=reason, axis=limits)
    fig.supxlabel("Probe pT [GeV]", y=0.13, fontsize=8.8, color=V.TEXT)
    handles = [Line2D([0], [0], marker=V.POP_MARKER[p], linestyle="none", color=V.POP_COLOR[p],
                      markerfacecolor=V.POP_COLOR[p], markersize=5, label=V.POP_LABEL[p]) for p in POP_ORDER]
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, 0.025), ncol=4,
               frameon=False, handletextpad=0.45, columnspacing=1.6, fontsize=8)
    directory = output / "prototype_region" if prototype else output / "region_split" / V.flavour_file(flavour) / V.wp_stem(rank)
    V.save(fig, directory, stem)
    return stem


def mg_headline_figure(index: dict, output: Path, records: list[dict], omissions: list[dict],
                       flavour: str, rank: int, *, prototype: bool = False) -> str:
    flabel = flavor_label(flavour)
    rows = [index[raw_index_key("zll_leading", flavour, origin, rank, pt, eta)]
            for origin in ORIGIN_ORDER for pt in V.PT for eta in ETA]
    limits = asymmetric_limits(rows)
    stem = f"{V.flavour_file(flavour)}_{V.wp_stem(rank)}"
    fig, axes = plt.subplots(1, 4, figsize=(15.8, 4.8), sharey=True)
    fig.subplots_adjust(left=0.065, right=0.995, top=0.82, bottom=0.26, wspace=0.08)
    fig.suptitle(f"{flabel} — PCBT {V.WPS[rank]}", x=0.065, y=0.965, ha="left",
                 fontsize=12.2, fontweight="semibold", color=V.TEXT)
    for eta_idx, (ax, eta) in enumerate(zip(axes, ETA)):
        P4.add_panel_guides(ax)
        ax.set_title(ETA_LABELS[eta_idx], fontsize=8.8, pad=7, color=V.TEXT)
        ax.set_ylim(*limits)
        if eta_idx == 0:
            ax.set_ylabel("Transfer SF", labelpad=7)
        else:
            ax.tick_params(labelleft=False)
        for pt_idx, pt in enumerate(V.PT):
            for origin in ORIGIN_ORDER:
                row = index[raw_index_key("zll_leading", flavour, origin, rank, pt, eta)]
                drawn, reason = draw_state(row, limits)
                if drawn:
                    draw_raw_point(ax, pt_idx + P4.HEADLINE_ASSOC_OFFSET[origin], row,
                                   color=V.ASSOC_COLOR[origin], filled=True,
                                   stability_edge=(row["support_status"] == "WEIGHT_STABILITY_UNVERIFIED"))
                else:
                    omissions.append({"family": "zll_mg_sherpa_headline", "figure": stem,
                                      "population": "zll_leading", "truth_flavour": flavour,
                                      "origin": origin, "rank": rank, "pt_low": pt[0], "pt_high": pt[1],
                                      "eta_low": eta[0], "eta_high": eta[1], "value": fnum(row, "transfer_sf"),
                                      "error": fnum(row, "transfer_sf_error"), "status": row["support_status"],
                                      "axis_low": limits[0], "axis_high": limits[1], "reason": reason})
                records.append({
                    "family": "zll_mg_sherpa_headline", "figure": stem, "population": "zll_leading",
                    "truth_flavour": flavour, "origin": origin, "rank": rank, "pt_low": pt[0], "pt_high": pt[1],
                    "eta_low": eta[0], "eta_high": eta[1], "value": fnum(row, "transfer_sf"),
                    "error": fnum(row, "transfer_sf_error"), "status": row["support_status"],
                    "source_generator_pair": PAIR_MG, "source_table": "FULL_FLAVOUR_ORIGIN_SF_TABLE.csv",
                    "drawn": int(drawn), "marker_alpha": 1.0 if drawn else "",
                    "axis_low": limits[0], "axis_high": limits[1], "omission_reason": reason,
                })
    fig.supxlabel("Probe pT [GeV]", y=0.13, fontsize=8.8, color=V.TEXT)
    fig.text(0.995, 0.965, "Z→ll · MG+Pythia8/Sherpa", ha="right", va="top", fontsize=8.4, color=V.MUTED)
    handles = [Line2D([0], [0], marker="o", linestyle="none", color=V.ASSOC_COLOR[o],
                      markerfacecolor=V.ASSOC_COLOR[o], markersize=5, label=ORIGIN_LABEL[o]) for o in ORIGIN_ORDER]
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, 0.025), ncol=3,
               frameon=False, handletextpad=0.4, columnspacing=1.3, fontsize=8)
    V.save(fig, output / ("prototype_headline" if prototype else "headline_sf"), stem)
    return stem


def finite_ratio(tt: dict, z: dict) -> tuple[float, float, str]:
    return P4.ratio_cell(tt, z)


def diverging_limit(values: list[float], *, minimum: float = 5.0, cap: float | None = 30.0) -> float:
    valid = sorted(abs(value) for value in values if math.isfinite(value))
    if not valid:
        return minimum
    # These atlases are for navigation. A few sparse high-WP ratios otherwise
    # wash out the supported low-WP structure; clipped cells receive a marker
    # and retain their exact value in PLOTTED_VALUES.csv.
    q95 = valid[min(len(valid) - 1, int(0.95 * (len(valid) - 1)))]
    limit = max(minimum, math.ceil(q95 / 5.0) * 5.0)
    return min(limit, cap) if cap is not None else limit


def heatmap_panel(ax, matrix: np.ndarray, states: np.ndarray, *, norm, cmap,
                  tick_size: float = 6.2, annotate: bool = False):
    ax.set_facecolor("#F0F2F3")
    mesh = ax.imshow(np.ma.masked_invalid(matrix), origin="upper", cmap=cmap, norm=norm,
                     aspect="auto", interpolation="nearest")
    for yi in range(len(ETA)):
        for xi in range(len(V.PT)):
            state = states[yi, xi]
            if state in WEAK:
                ax.add_patch(Rectangle((xi - 0.5, yi - 0.5), 1, 1, facecolor="none",
                                       edgecolor="#35444B", linewidth=0.35, hatch="///"))
            if math.isfinite(matrix[yi, xi]) and abs(matrix[yi, xi]) > norm.vmax:
                ax.scatter([xi + 0.31], [yi - 0.31], marker="^" if matrix[yi, xi] > 0 else "v",
                           s=15, facecolor="white", edgecolor=V.TEXT, linewidth=0.5, zorder=4)
            if annotate and math.isfinite(matrix[yi, xi]):
                ax.text(xi, yi, f"{matrix[yi, xi]:+.0f}", ha="center", va="center",
                        fontsize=6.2, color=V.TEXT)
    ax.set_xticks(range(len(V.PT)), V.PT_LABELS, fontsize=tick_size)
    ax.set_yticks(range(len(ETA)), [f"{lo:.1f}–{hi:.1f}" for lo, hi in ETA], fontsize=tick_size)
    ax.set_xticks(np.arange(-0.5, len(V.PT), 1), minor=True)
    ax.set_yticks(np.arange(-0.5, len(ETA), 1), minor=True)
    ax.grid(which="minor", color="white", linewidth=0.85)
    ax.tick_params(which="both", length=0, pad=2)
    for spine in ax.spines.values():
        spine.set_visible(False)
    return mesh


def ratio_atlas(index: dict, output: Path, records: list[dict], *, flavour: str,
                regional: bool = False, origin_fixed: str | None = None) -> str:
    flabel = flavor_label(flavour)
    if regional:
        populations = DRIVER_POPS
        nrows, ncols = len(V.RANKS), len(populations)
        stem = f"{V.flavour_file(flavour)}_{ORIGIN_FILE[origin_fixed]}_regional_drivers"
        family = "regional_driver_atlas"
        val_label = "100 × (SFtt / SFZ − 1) [%]"
        candidate_origins = (origin_fixed,)
    else:
        populations = ("tt_combined",)
        nrows, ncols = len(V.RANKS), len(ORIGIN_ORDER)
        stem = f"{V.flavour_file(flavour)}_topology_residual_atlas"
        family = "topology_atlas"
        val_label = "100 × (SFtt / SFZ − 1) [%]"
        candidate_origins = ORIGIN_ORDER
    cells: dict[tuple, dict] = {}
    scale_values = []
    for rank in V.RANKS:
        for origin in candidate_origins:
            for pop in populations:
                zpop = "zll_leading"
                ttpop = pop
                for pt in V.PT:
                    for eta in ETA:
                        tt = index[raw_index_key(ttpop, flavour, origin, rank, pt, eta)]
                        z = index[raw_index_key(zpop, flavour, origin, rank, pt, eta)]
                        value, error, status = finite_ratio(tt, z)
                        cell = {"tt": tt, "z": z, "value": value, "error": error, "status": status}
                        cells[(rank, origin, pop, pt, eta)] = cell
                        if status == V.SUPPORTED and math.isfinite(value):
                            scale_values.append(value)
    limit = diverging_limit(scale_values, minimum=10.0, cap=30.0)
    norm = TwoSlopeNorm(vmin=-limit, vcenter=0, vmax=limit)
    if regional:
        fig, axes = plt.subplots(nrows, ncols, figsize=(12.8, 15.2), squeeze=False, sharex=True, sharey=True)
        fig.subplots_adjust(left=0.08, right=0.91, top=0.92, bottom=0.065, hspace=0.43, wspace=0.17)
        for col, pop in enumerate(populations):
            axes[0, col].set_title(V.RATIO_LABEL[pop], fontsize=9.2, pad=8)
    else:
        fig, axes = plt.subplots(nrows, ncols, figsize=(12.8, 15.2), squeeze=False, sharex=True, sharey=True)
        fig.subplots_adjust(left=0.08, right=0.91, top=0.92, bottom=0.065, hspace=0.43, wspace=0.17)
        for col, origin in enumerate(ORIGIN_ORDER):
            axes[0, col].set_title(ORIGIN_LABEL[origin], fontsize=9.2, pad=8)
    for row_i, rank in enumerate(V.RANKS):
        for col_i in range(ncols):
            ax = axes[row_i, col_i]
            origin = origin_fixed if regional else ORIGIN_ORDER[col_i]
            pop = populations[col_i] if regional else "tt_combined"
            matrix = np.full((len(ETA), len(V.PT)), np.nan)
            states = np.full(matrix.shape, "", dtype=object)
            for eta_i, eta in enumerate(ETA):
                for pt_i, pt in enumerate(V.PT):
                    cell = cells[(rank, origin, pop, pt, eta)]
                    value, status = cell["value"], cell["status"]
                    if status in ({V.SUPPORTED} | WEAK) and math.isfinite(value):
                        matrix[eta_i, pt_i] = value
                    states[eta_i, pt_i] = status
                    records.append({
                        "family": family, "figure": stem, "population": pop,
                        "truth_flavour": flavour, "origin": origin, "rank": rank,
                        "pt_low": pt[0], "pt_high": pt[1], "eta_low": eta[0], "eta_high": eta[1],
                        "value": value, "error": cell["error"], "status": status,
                        "numerator_sf": fnum(cell["tt"], "transfer_sf"),
                        "denominator_sf": fnum(cell["z"], "transfer_sf"),
                        "source_table": "FULL_FLAVOUR_ORIGIN_SF_TABLE.csv", "drawn": int(math.isfinite(matrix[eta_i, pt_i])),
                        "color_clipped": int(math.isfinite(value) and abs(value) > limit),
                        "marker_alpha": "", "axis_low": "", "axis_high": "",
                        "omission_reason": "invalid source cell" if status in INVALID else "",
                    })
            heatmap_panel(ax, matrix, states, norm=norm, cmap=V.RATIO_CMAP)
            if col_i == 0:
                ax.set_ylabel(f"PCBT {V.WPS[rank]}\n|η|", fontsize=7.4, labelpad=6)
            else:
                ax.tick_params(labelleft=False)
            if row_i != nrows - 1:
                ax.tick_params(labelbottom=False)
    fig.supxlabel("Probe pT [GeV]", y=0.024, fontsize=8.5)
    cax = fig.add_axes([0.93, 0.17, 0.018, 0.66])
    cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=V.RATIO_CMAP), cax=cax)
    cb.set_label(val_label, fontsize=8)
    cb.ax.tick_params(labelsize=7, length=0)
    cb.outline.set_visible(False)
    title = f"{flabel} — regional drivers: {ORIGIN_LABEL[origin_fixed]}" if regional else f"{flabel} — ttbar/Z→ll topology residual"
    fig.suptitle(title, x=0.08, y=0.985, ha="left", fontsize=12, fontweight="semibold", color=V.TEXT)
    directory = output / ("regional_driver_atlas" if regional else "topology_atlas")
    V.save(fig, directory, stem)
    return stem


def mg_transfer_atlas(index: dict, output: Path, records: list[dict], flavour: str) -> str:
    flabel = flavor_label(flavour)
    stem = f"{V.flavour_file(flavour)}_mgpy8_sherpa_transfer_atlas"
    matrix_cells = {}
    scales = []
    for rank in V.RANKS:
        for origin in ORIGIN_ORDER:
            for pt in V.PT:
                for eta in ETA:
                    row = index[raw_index_key("zll_leading", flavour, origin, rank, pt, eta)]
                    value = 100.0 * (fnum(row, "transfer_sf") - 1.0)
                    status = row["support_status"]
                    matrix_cells[(rank, origin, pt, eta)] = (row, value, status)
                    if status == V.SUPPORTED and math.isfinite(value):
                        scales.append(value)
    limit = diverging_limit(scales, minimum=10.0, cap=30.0)
    norm = TwoSlopeNorm(vmin=-limit, vcenter=0, vmax=limit)
    fig, axes = plt.subplots(6, 3, figsize=(12.8, 15.2), squeeze=False, sharex=True, sharey=True)
    fig.subplots_adjust(left=0.08, right=0.91, top=0.92, bottom=0.065, hspace=0.43, wspace=0.17)
    for col, origin in enumerate(ORIGIN_ORDER):
        axes[0, col].set_title(ORIGIN_LABEL[origin], fontsize=9.2, pad=8)
    for row_i, rank in enumerate(V.RANKS):
        for col_i, origin in enumerate(ORIGIN_ORDER):
            ax = axes[row_i, col_i]
            mat = np.full((len(ETA), len(V.PT)), np.nan)
            states = np.full(mat.shape, "", dtype=object)
            for yi, eta in enumerate(ETA):
                for xi, pt in enumerate(V.PT):
                    row, value, status = matrix_cells[(rank, origin, pt, eta)]
                    if status in ({V.SUPPORTED} | WEAK) and math.isfinite(value):
                        mat[yi, xi] = value
                    states[yi, xi] = status
                    records.append({
                        "family": "zll_mg_sherpa_transfer_atlas", "figure": stem,
                        "population": "zll_leading", "truth_flavour": flavour, "origin": origin,
                        "rank": rank, "pt_low": pt[0], "pt_high": pt[1], "eta_low": eta[0], "eta_high": eta[1],
                        "value": value, "error": 100.0 * fnum(row, "transfer_sf_error"), "status": status,
                        "source_generator_pair": PAIR_MG, "source_table": "FULL_FLAVOUR_ORIGIN_SF_TABLE.csv",
                        "drawn": int(math.isfinite(mat[yi, xi])), "marker_alpha": "", "axis_low": "", "axis_high": "",
                        "color_clipped": int(math.isfinite(value) and abs(value) > limit),
                        "omission_reason": "invalid source cell" if status in INVALID else "",
                    })
            heatmap_panel(ax, mat, states, norm=norm, cmap=V.RATIO_CMAP)
            if col_i == 0:
                ax.set_ylabel(f"PCBT {V.WPS[rank]}\n|η|", fontsize=7.4, labelpad=6)
            else:
                ax.tick_params(labelleft=False)
            if row_i != 5:
                ax.tick_params(labelbottom=False)
    fig.supxlabel("Probe pT [GeV]", y=0.024, fontsize=8.5)
    cax = fig.add_axes([0.93, 0.17, 0.018, 0.66])
    cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=V.RATIO_CMAP), cax=cax)
    cb.set_label("100 × (SFZ MG+Pythia8 / Sherpa − 1) [%]", fontsize=7.6)
    cb.ax.tick_params(labelsize=7, length=0)
    cb.outline.set_visible(False)
    fig.suptitle(f"{flabel} — Z→ll MG+Pythia8/Sherpa", x=0.08, y=0.985,
                 ha="left", fontsize=12, fontweight="semibold", color=V.TEXT)
    V.save(fig, output / "transfer_atlas", stem)
    return stem


def collect_generator_decomposition(index: dict) -> list[dict]:
    output = []
    for flavour, rank in GENERATOR_DECOMP_CASES:
        for pop in DRIVER_POPS:
            for pt in V.PT:
                for eta in ETA:
                    tt = index[raw_index_key(pop, flavour, "quark-associated", rank, pt, eta)]
                    z = index[raw_index_key("zll_leading", flavour, "quark-associated", rank, pt, eta)]
                    eps_tt_pp8, err_tt_pp8 = V.number(tt, "efficiency"), V.number(tt, "efficiency_error")
                    eps_tt_sh, err_tt_sh = V.number(tt, "reference_efficiency"), V.number(tt, "reference_efficiency_error")
                    eps_z_pp8, err_z_pp8 = V.number(z, "efficiency"), V.number(z, "efficiency_error")
                    eps_z_sh, err_z_sh = V.number(z, "reference_efficiency"), V.number(z, "reference_efficiency_error")
                    vals = (eps_tt_pp8, err_tt_pp8, eps_tt_sh, err_tt_sh, eps_z_pp8, err_z_pp8, eps_z_sh, err_z_sh)
                    if not all(math.isfinite(x) for x in vals) or eps_z_pp8 == 0 or eps_z_sh == 0:
                        rpp = erspp = rsh = ersh = q = eq = math.nan
                    else:
                        rpp = eps_tt_pp8 / eps_z_pp8
                        erspp = abs(rpp) * math.sqrt((err_tt_pp8 / eps_tt_pp8) ** 2 + (err_z_pp8 / eps_z_pp8) ** 2) if eps_tt_pp8 else math.nan
                        rsh = eps_tt_sh / eps_z_sh
                        ersh = abs(rsh) * math.sqrt((err_tt_sh / eps_tt_sh) ** 2 + (err_z_sh / eps_z_sh) ** 2) if eps_tt_sh else math.nan
                        q = rpp / rsh if rsh else math.nan
                        eq = abs(q) * math.sqrt((erspp / rpp) ** 2 + (ersh / rsh) ** 2) if rpp and rsh else math.nan
                    expected_q = fnum(tt, "transfer_sf") / fnum(z, "transfer_sf") if fnum(z, "transfer_sf") else math.nan
                    if math.isfinite(q) and not V.close(q, expected_q, tolerance=2e-10):
                        raise ValueError(f"R_PP8/R_Sherpa does not reproduce topology Q: {flavour}/{rank}/{pop}/{pt}/{eta}: {q} != {expected_q}")
                    status = P4.ratio_cell(tt, z)[2]
                    output.append({
                        "truth_flavour": flavour, "rank": rank, "wp": V.WPS[rank], "origin": "quark-associated",
                        "probe_population": pop, "pt_low": pt[0], "pt_high": pt[1], "eta_low": eta[0], "eta_high": eta[1],
                        "epsilon_PP8_tt": eps_tt_pp8, "epsilon_PP8_tt_error": err_tt_pp8,
                        "epsilon_PP8_Zll_PowhegPythia8": eps_z_pp8, "epsilon_PP8_Zll_error": err_z_pp8,
                        "epsilon_Sherpa_tt": eps_tt_sh, "epsilon_Sherpa_tt_error": err_tt_sh,
                        "epsilon_Sherpa_Zll": eps_z_sh, "epsilon_Sherpa_Zll_error": err_z_sh,
                        "R_PP8": rpp, "R_PP8_error": erspp, "R_Sherpa": rsh, "R_Sherpa_error": ersh,
                        "Q": q, "Q_error_independent_four_samples": eq, "Q_from_transfer_SFs": expected_q,
                        "support_status": status,
                    })
    return output


def decomposition_figures(rows: list[dict], output: Path) -> list[str]:
    made = []
    for flavour, rank in GENERATOR_DECOMP_CASES:
        subset = [row for row in rows if row["truth_flavour"] == flavour]
        vals = []
        for row in subset:
            if row["support_status"] == V.SUPPORTED:
                vals.extend(100.0 * (row[name] - 1.0) for name in ("R_PP8", "R_Sherpa", "Q") if math.isfinite(row[name]))
        limit = diverging_limit(vals, minimum=5.0)
        norm = TwoSlopeNorm(vmin=-limit, vcenter=0, vmax=limit)
        fig, axes = plt.subplots(3, 3, figsize=(11.8, 10.5), squeeze=False, sharex=True, sharey=True)
        fig.subplots_adjust(left=0.11, right=0.9, top=0.91, bottom=0.09, hspace=0.32, wspace=0.16)
        metrics = (("R_PP8", "RPP8"), ("R_Sherpa", "RSherpa"), ("Q", "Q"))
        for col, (_, label) in enumerate(metrics):
            axes[0, col].set_title(label, fontsize=9.3, pad=7)
        for row_i, pop in enumerate(DRIVER_POPS):
            for col_i, (field, _) in enumerate(metrics):
                ax = axes[row_i, col_i]
                mat = np.full((len(ETA), len(V.PT)), np.nan)
                states = np.full(mat.shape, "", dtype=object)
                for yi, eta in enumerate(ETA):
                    for xi, pt in enumerate(V.PT):
                        cell = next(r for r in subset if r["probe_population"] == pop and
                                    (r["pt_low"], r["pt_high"]) == pt and (r["eta_low"], r["eta_high"]) == eta)
                        value = 100.0 * (cell[field] - 1.0) if math.isfinite(cell[field]) else math.nan
                        if cell["support_status"] in ({V.SUPPORTED} | WEAK) and math.isfinite(value):
                            mat[yi, xi] = value
                        states[yi, xi] = cell["support_status"]
                heatmap_panel(ax, mat, states, norm=norm, cmap=V.RATIO_CMAP, tick_size=6.0)
                if col_i == 0:
                    ax.set_ylabel(f"{V.POP_LABEL[pop]}\n|η|", fontsize=7.8, labelpad=5)
                else:
                    ax.tick_params(labelleft=False)
                if row_i != 2:
                    ax.tick_params(labelbottom=False)
        fig.supxlabel("Probe pT [GeV]", y=0.035, fontsize=8.3)
        cax = fig.add_axes([0.925, 0.18, 0.018, 0.62])
        cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=V.RATIO_CMAP), cax=cax)
        cb.set_label("100 × (ratio − 1) [%]", fontsize=7.8)
        cb.ax.tick_params(labelsize=7, length=0)
        cb.outline.set_visible(False)
        fig.suptitle(f"{flavor_label(flavour)} — PCBT {V.WPS[rank]} — q-associated", x=0.11,
                     y=0.985, ha="left", fontsize=11.4, fontweight="semibold", color=V.TEXT)
        stem = f"{V.flavour_file(flavour)}_{V.wp_stem(rank)}_generator_decomposition"
        V.save(fig, output, stem)
        made.append(stem)
    return made


def primitive_side(row: dict, side: str) -> dict:
    prefix = "" if side == "alternative" else "reference_"
    return {
        "entries": fnum(row, prefix + "den_entries"), "sumw": fnum(row, prefix + "den_sumw"),
        "sumw2": fnum(row, prefix + "den_sumw2"), "cluster_sumw2_den": fnum(row, prefix + "cluster_sumw2_den"),
        "num_entries": fnum(row, prefix + "num_entries"), "num_sumw": fnum(row, prefix + "num_sumw"),
        "num_sumw2": fnum(row, prefix + "num_sumw2"),
        "cluster_sumw2_num": fnum(row, prefix + "cluster_sumw2_num"),
        "cluster_cov_num_den": fnum(row, prefix + "cluster_cov_num_den"),
        "efficiency": fnum(row, "efficiency" if side == "alternative" else "reference_efficiency"),
        "efficiency_error": fnum(row, "efficiency_error" if side == "alternative" else "reference_efficiency_error"),
        "status": row.get("alternative_support_status" if side == "alternative" else "reference_support_status", row["support_status"]),
    }


def migration_rows(index: dict, generator_specs=MIGRATION_GENERATORS) -> tuple[list[dict], list[dict]]:
    output = []
    closure = []
    thresholds = ((1, "≥90"), (2, "≥85"), (3, "≥77"), (4, "≥70"), (5, "≥65"))
    for flavour, rank, pt_low, pt_high in MIGRATION_CASES:
        pt = (pt_low, pt_high)
        for eta in ETA:
            for generator_label, pop, pair, side in generator_specs:
                rows = [index[raw_index_key(pop, flavour, "quark-associated", r, pt, eta)]
                        for r in V.RANKS]
                row0 = rows[0]
                side_prims = [primitive_side(row, side) for row in rows]
                denominator = side_prims[0]["sumw"]
                if not math.isfinite(denominator) or denominator == 0:
                    raise ValueError(f"invalid migration denominator for {flavour}/{pop}/{generator_label}/{pt}/{eta}")
                for other in side_prims[1:]:
                    if not V.close(other["sumw"], denominator, tolerance=1e-10):
                        raise ValueError(f"PCBT rank denominator changed for {flavour}/{pop}/{generator_label}/{pt}/{eta}")
                sum_exclusive = sum(item["num_sumw"] / denominator for item in side_prims)
                closure.append({"truth_flavour": flavour, "rank": rank, "pt_low": pt_low, "pt_high": pt_high,
                                "eta_low": eta[0], "eta_high": eta[1], "probe_population": pop,
                                "generator": generator_label, "exclusive_efficiency_sum": sum_exclusive,
                                "closure_residual": sum_exclusive - 1.0,
                                "source_closure_status": "PASS" if abs(sum_exclusive - 1.0) < 1e-8 else "FAIL"})
                for rank_i, (row, prim) in enumerate(zip(rows, side_prims), start=1):
                    output.append({
                        "kind": "exclusive", "threshold": V.WPS[rank_i], "threshold_rank": rank_i,
                        "truth_flavour": flavour, "association": "q-associated", "probe_population": pop,
                        "generator_pair": pair, "generator": generator_label,
                        "pt_low": pt_low, "pt_high": pt_high, "eta_low": eta[0], "eta_high": eta[1],
                        "num_entries": prim["num_entries"], "den_entries": prim["entries"],
                        "num_sumw": prim["num_sumw"], "den_sumw": prim["sumw"],
                        "num_sumw2": prim["num_sumw2"], "den_sumw2": prim["sumw2"],
                        "cluster_sumw2_num": prim["cluster_sumw2_num"],
                        "cluster_sumw2_den": prim["cluster_sumw2_den"],
                        "cluster_cov_num_den": prim["cluster_cov_num_den"],
                        "efficiency": prim["num_sumw"] / denominator,
                        "efficiency_error": prim["efficiency_error"], "uncertainty_status": "canonical event-cluster error",
                        "support_status": prim["status"],
                    })
                cumulative_num = 0.0
                cumulative_cluster_n = 0.0
                cumulative_cov_nd = 0.0
                cumulative_statuses = []
                for max_rank, threshold in thresholds:
                    selected = side_prims[:max_rank]
                    cumulative_num = sum(item["num_sumw"] for item in selected)
                    cumulative_cluster_n = sum(math.sqrt(max(0.0, item["cluster_sumw2_num"])) for item in selected) ** 2
                    cumulative_cov_nd = sum(item["cluster_cov_num_den"] for item in selected)
                    cumulative_statuses = [item["status"] for item in selected]
                    efficiency = cumulative_num / denominator
                    den_cluster2 = side_prims[0]["cluster_sumw2_den"]
                    variance_upper = (cumulative_cluster_n + efficiency * efficiency * den_cluster2 -
                                      2.0 * efficiency * cumulative_cov_nd) / (denominator * denominator)
                    if variance_upper < 0 and variance_upper > -1e-12:
                        variance_upper = 0.0
                    if variance_upper < 0:
                        raise ValueError(f"negative cumulative variance bound {variance_upper}")
                    if any(state in INVALID for state in cumulative_statuses):
                        support = next(state for state in cumulative_statuses if state in INVALID)
                    elif any(state in WEAK for state in cumulative_statuses):
                        support = "LOW_SUPPORT"
                    else:
                        support = V.SUPPORTED
                    output.append({
                        "kind": "cumulative", "threshold": threshold, "threshold_rank": max_rank,
                        "truth_flavour": flavour, "association": "q-associated", "probe_population": pop,
                        "generator_pair": pair, "generator": generator_label,
                        "pt_low": pt_low, "pt_high": pt_high, "eta_low": eta[0], "eta_high": eta[1],
                        "num_entries": sum(item["num_entries"] for item in selected), "den_entries": side_prims[0]["entries"],
                        "num_sumw": cumulative_num, "den_sumw": denominator,
                        "num_sumw2": sum(item["num_sumw2"] for item in selected), "den_sumw2": side_prims[0]["sumw2"],
                        "cluster_sumw2_num": cumulative_cluster_n, "cluster_sumw2_den": den_cluster2,
                        "cluster_cov_num_den": cumulative_cov_nd, "efficiency": efficiency,
                        "efficiency_error": math.sqrt(variance_upper),
                        "uncertainty_status": "conservative Cauchy upper bound; cross-rank cluster moments absent",
                        "support_status": support,
                    })
    return output, closure


def migration_figures(rows: list[dict], output: Path, plotted_generators=None) -> list[str]:
    made = []
    if plotted_generators is None:
        plotted_generators = ["ttbar PP8", "ttbar Sherpa", "Zll Powheg+Pythia8", "Zll Sherpa"]
    colors = {"ttbar PP8": "#4F788F", "ttbar Sherpa": "#9BB8C5", "Zll Powheg+Pythia8": "#B17A9B",
              "Zll Sherpa": "#D7A16E", "Zll MG+Pythia8": "#6F9D75", "Zll Sherpa (MG pair)": "#B7A879"}
    markers = {name: marker for name, marker in zip(plotted_generators, ("o", "s", "D", "^", "P", "X"))}
    for flavour, rank, pt_low, pt_high in MIGRATION_CASES:
        for kind, title in (("exclusive", "exclusive PCBT efficiencies"), ("cumulative", "cumulative WP efficiencies")):
            fig, axes = plt.subplots(1, 4, figsize=(14.4, 4.4), sharey=True)
            fig.subplots_adjust(left=0.07, right=0.99, top=0.78, bottom=0.24, wspace=0.08)
            fig.suptitle(f"{flavor_label(flavour)} — q-associated — {int(pt_low)}–{int(pt_high)} GeV — {title}",
                         x=0.07, y=0.96, ha="left", fontsize=11.2, fontweight="semibold", color=V.TEXT)
            for eta_i, (ax, eta) in enumerate(zip(axes, ETA)):
                ax.set_title(ETA_LABELS[eta_i], fontsize=8.4, pad=6)
                ax.grid(axis="y", color=V.GRID, linewidth=0.6)
                ax.set_axisbelow(True)
                for name in plotted_generators:
                    subset = sorted([r for r in rows if r["truth_flavour"] == flavour and r["pt_low"] == pt_low and
                                     r["pt_high"] == pt_high and (r["eta_low"], r["eta_high"]) == eta and
                                     r["kind"] == kind and r["generator"] == name], key=lambda r: r["threshold_rank"])
                    if not subset:
                        continue
                    x = np.arange(len(subset))
                    ys = np.array([r["efficiency"] if r["support_status"] not in INVALID else math.nan for r in subset])
                    es = np.array([r["efficiency_error"] for r in subset])
                    ax.errorbar(x, ys, yerr=es, marker=markers[name], linestyle="-", linewidth=0.75,
                                markersize=3.5, capsize=1.2, color=colors[name], label=name)
                label_generator = "ttbar PP8" if "ttbar PP8" in plotted_generators else plotted_generators[0]
                label_rows = sorted([r for r in rows if r["truth_flavour"] == flavour and
                                     r["pt_low"] == pt_low and r["pt_high"] == pt_high and
                                     (r["eta_low"], r["eta_high"]) == eta and r["kind"] == kind and
                                     r["generator"] == label_generator], key=lambda r: r["threshold_rank"])
                ax.set_xticks(np.arange(len(label_rows)), [r["threshold"] for r in label_rows])
                ax.tick_params(axis="x", labelrotation=35, labelsize=7.0, length=0)
                if kind == "exclusive":
                    ax.set_yscale("log")
                    ax.set_ylim(bottom=1e-5)
                if eta_i == 0:
                    ax.set_ylabel("Efficiency", fontsize=8.5)
                else:
                    ax.tick_params(labelleft=False)
                for spine in ("top", "right"):
                    ax.spines[spine].set_visible(False)
            handles, labels = axes[0].get_legend_handles_labels()
            fig.legend(handles, labels, loc="lower center", bbox_to_anchor=(0.53, 0.015), ncol=3,
                       frameon=False, fontsize=7.4, handletextpad=0.4, columnspacing=1.1)
            stem = f"{V.flavour_file(flavour)}_q_{int(pt_low)}_{int(pt_high)}_{kind}"
            V.save(fig, output, stem)
            made.append(stem)
    return made


def charm_g_qa_rows(index: dict, mg_index: dict | None = None) -> list[dict]:
    output = []
    for pop in POP_ORDER:
        pairs = (PAIR_PP8, PAIR_MG) if pop == "zll_leading" else (PAIR_PP8,)
        for pair in pairs:
            pair_index = mg_index if pair == PAIR_MG and mg_index is not None else index
            for eta in ETA:
                row = pair_index[raw_index_key(pop, "c", "gluon-associated", 6, (140.0, 400.0), eta)]
                sides = (("alternative", "pp8" if pair == PAIR_PP8 else "madgraph"), ("reference", "sherpa"))
                for side, generator in sides:
                    prim = primitive_side(row, side)
                    neff_den = prim["sumw"] ** 2 / prim["sumw2"] if prim["sumw2"] > 0 else math.nan
                    neff_num = prim["num_sumw"] ** 2 / prim["num_sumw2"] if prim["num_sumw2"] > 0 else math.nan
                    output.append({
                        "probe_population": pop, "generator_pair": pair, "generator": generator,
                        "truth_flavour": "c", "origin": "gluon-associated", "rank": 6,
                        "pt_low": 140.0, "pt_high": 400.0, "eta_low": eta[0], "eta_high": eta[1],
                        "den_entries": prim["entries"], "num_entries": prim["num_entries"],
                        "den_sumw": prim["sumw"], "den_sumw2": prim["sumw2"],
                        "num_sumw": prim["num_sumw"], "num_sumw2": prim["num_sumw2"],
                        "neff_den": neff_den, "neff_num": neff_num,
                        "den_sumw_over_sqrt_sumw2": prim["sumw"] / math.sqrt(prim["sumw2"]) if prim["sumw2"] > 0 else math.nan,
                        "num_sumw_over_sqrt_sumw2": prim["num_sumw"] / math.sqrt(prim["num_sumw2"]) if prim["num_sumw2"] > 0 else math.nan,
                        "efficiency": prim["efficiency"], "efficiency_error": prim["efficiency_error"],
                        "transfer_sf": fnum(row, "transfer_sf"), "transfer_sf_error": fnum(row, "transfer_sf_error"),
                        "support_status": row["support_status"],
                        "absolute_weight_sum_available": "no; not stored in canonical primitive table",
                        "signed_cancellation_note": "Neff and sumw/sqrt(sumw2) are available; sum|w| / negative-weight sum is not",
                    })
    return output


def plot_composition_mg(tables: dict, output: Path, records: list[dict]) -> list[str]:
    rows = [r for r in tables["partition"] if r["period"] == "Run3" and r["probe_population"] == "zll_leading"
            and r["generator"] in ("madgraph", "sherpa") and float(r["pt_low"]) >= 20 and float(r["pt_high"]) <= 400]
    made = []
    colors = {"quark-associated": V.STACK_COLOR["quark-associated"],
              "gluon-associated": V.STACK_COLOR["gluon-associated"],
              "other-or-unclassified": V.STACK_COLOR["other-or-unclassified"]}
    generators = (("madgraph", "MG+Pythia8"), ("sherpa", "Sherpa"))
    for flavour, flabel, filename in V.FLAVOURS:
        for mode in ("integrated", "by_pt"):
            fig, axes = plt.subplots(1, 1 if mode == "integrated" else 4,
                                     figsize=(7.2, 3.0) if mode == "integrated" else (13.5, 3.7),
                                     squeeze=False, sharex=True, sharey=True)
            axes = axes.ravel()
            panel_pts = [None] if mode == "integrated" else list(V.PT)
            for panel_i, pt in enumerate(panel_pts):
                ax = axes[panel_i]
                for g_i, (generator, label) in enumerate(generators):
                    chosen = [r for r in rows if r["truth_flavour"] == flavour and r["generator"] == generator and
                              (pt is None or (float(r["pt_low"]), float(r["pt_high"])) == pt)]
                    inclusive = sum(fnum(r, "inclusive_sumw") for r in chosen)
                    components = {origin: sum(fnum(r, f"{origin}_sumw") for r in chosen) for origin in V.ORIGINS}
                    if inclusive == 0 or not math.isfinite(inclusive):
                        raise ValueError(f"invalid MG composition denominator {flavour}/{generator}/{pt}")
                    fractions = {origin: components[origin] / inclusive for origin in V.ORIGINS}
                    if any(value < -1e-9 or not math.isfinite(value) for value in fractions.values()) or not math.isclose(sum(fractions.values()), 1.0, abs_tol=1e-8):
                        raise ValueError(f"MG/Sherpa q/g/other composition does not close: {flavour}/{generator}/{pt}: {fractions}")
                    y = g_i
                    left = 0.0
                    for origin in V.ORIGINS:
                        width = fractions[origin]
                        ax.barh(y, width, left=left, height=0.54, color=colors[origin], edgecolor="white", linewidth=0.8)
                        if width >= 0.12:
                            ax.text(left + width / 2, y, f"{width*100:.0f}%", ha="center", va="center", fontsize=7.2, color=V.TEXT)
                        left += width
                        records.append({"family": "zll_mg_sherpa_composition", "figure": f"zll_{filename}_{mode}",
                                        "population": "zll_leading", "truth_flavour": flavour, "origin": origin,
                                        "rank": "", "pt_low": 20 if pt is None else pt[0],
                                        "pt_high": 400 if pt is None else pt[1], "eta_low": 0, "eta_high": 2.5,
                                        "value": fractions[origin], "error": "", "status": "VALID", "generator": generator,
                                        "source_table": "PARTITION_CLOSURE.csv", "drawn": 1, "marker_alpha": ""})
                ax.set_yticks([0, 1], ["MG+Pythia8", "Sherpa"], fontsize=8)
                ax.invert_yaxis()
                ax.set_xlim(0, 1)
                ax.set_xticks([0, 0.5, 1], ["0", "50", "100"])
                ax.grid(axis="x", color=V.GRID, linewidth=0.6)
                ax.set_axisbelow(True)
                ax.tick_params(length=0)
                if mode == "by_pt":
                    ax.set_title(f"{int(pt[0])}–{int(pt[1])} GeV", fontsize=8.5, pad=5)
                for spine in ("top", "right", "left"):
                    ax.spines[spine].set_visible(False)
            axes[0].set_xlabel("Selected-probe fraction [%]", fontsize=8.2)
            if mode == "by_pt":
                fig.supxlabel("Selected-probe fraction [%]", y=0.04, fontsize=8.2)
            handles = [Patch(facecolor=colors[o], label={"quark-associated": "q-associated", "gluon-associated": "g-associated",
                                                        "other-or-unclassified": "other / unclassified"}[o]) for o in V.ORIGINS]
            fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.55, -0.03 if mode == "integrated" else -0.02),
                       ncol=3, frameon=False, fontsize=7.5)
            fig.suptitle(f"{flabel} — Z→ll composition", x=0.12 if mode == "integrated" else 0.07,
                         y=0.98, ha="left", fontsize=10.5, fontweight="semibold", color=V.TEXT)
            stem = f"zll_{filename}_{mode}"
            V.save(fig, output, stem)
            made.append(stem)
    return made


def copy_supporting_outputs(tables: dict, checks: dict, output: Path, records: list[dict]) -> dict:
    made = {}
    made["composition"] = len(V.composition_figures(checks, output, records))
    made["ratio_summary"] = len(V.ratio_summary(tables["ratios"], output, records))
    made["hard_origin"] = len(V.hard_origin_figures(tables, output, records))
    return made


def verify_primitive_rows(rows: list[dict]) -> tuple[int, int]:
    checked = 0
    primitive_pairs = 0
    for row in rows:
        for prefix, value_name, error_name in (("", "efficiency", "efficiency_error"),
                                                ("reference_", "reference_efficiency", "reference_efficiency_error")):
            primitives = {name: fnum(row, prefix + name) for name in V.PRIMITIVES}
            value, error = V.efficiency(primitives)
            expected_value, expected_error = fnum(row, value_name), fnum(row, error_name)
            if math.isfinite(expected_value) and not V.close(value, expected_value, tolerance=2e-10):
                raise ValueError(f"primitive efficiency mismatch for {P4.cell_key(row)} / {prefix}")
            if math.isfinite(expected_error) and not V.close(error, expected_error, tolerance=2e-10):
                raise ValueError(f"primitive efficiency error mismatch for {P4.cell_key(row)} / {prefix}")
            checked += 1
        primitive_pairs += 1
    return checked, primitive_pairs


def validate_raw_records(records: list[dict], source_index: dict, *, expected_headline: int,
                         expected_regions: int, mg_index: dict) -> dict:
    raw = [r for r in records if r["family"] in ("headline_sf", "region_split", "zll_mg_sherpa_headline")]
    groups = defaultdict(list)
    exact = 0
    for row in raw:
        groups[(row["family"], row["figure"])].append(row)
        index = mg_index if row["family"] == "zll_mg_sherpa_headline" else source_index
        src = index[(row["population"], row["truth_flavour"], row["origin"], int(row["rank"]),
                     float(row["pt_low"]), float(row["pt_high"]), float(row["eta_low"]), float(row["eta_high"]))]
        if not V.close(float(row["value"]), fnum(src, "transfer_sf"), tolerance=0.0) or not V.close(float(row["error"]), fnum(src, "transfer_sf_error"), tolerance=0.0):
            raise ValueError(f"plotted raw SF differs from canonical value: {row}")
        if row["status"] != src["support_status"]:
            raise ValueError(f"plotted support differs from source: {row}")
        if row["status"] in INVALID and row["drawn"]:
            raise ValueError(f"invalid cell plotted: {row}")
        if row["status"] == V.SUPPORTED and not row["drawn"]:
            raise ValueError(f"supported cell omitted: {row}")
        if row["drawn"]:
            if float(row["marker_alpha"]) != 1.0:
                raise ValueError(f"non-unit point opacity in primary plot: {row}")
            if float(row["axis_low"]) > float(row["value"]) - float(row["error"]) or float(row["axis_high"]) < float(row["value"]) + float(row["error"]):
                raise ValueError(f"drawn uncertainty clipped: {row}")
        exact += 1
    counts = defaultdict(int)
    for family, figure in groups:
        counts[family] += 1
    if counts["headline_sf"] != expected_headline or counts["region_split"] != expected_regions or counts["zll_mg_sherpa_headline"] != 18:
        raise ValueError(f"raw figure count mismatch {dict(counts)}")
    for key, group in groups.items():
        expected = 96 if key[0] == "headline_sf" else 64 if key[0] == "region_split" else 48
        if len(group) != expected or {int(item.get("panel_count", 4)) for item in group} != {4}:
            raise ValueError(f"incomplete raw figure record grid {key}: {len(group)} cells")
        identities = {(item["population"], item["origin"], float(item["pt_low"]), float(item["pt_high"]),
                       float(item["eta_low"]), float(item["eta_high"])) for item in group}
        if len(identities) != expected:
            raise ValueError(f"duplicate or missing cell identity in {key}")
        limits = {(float(item["axis_low"]), float(item["axis_high"])) for item in group}
        if len(limits) != 1 or not next(iter(limits))[0] <= 1.0 <= next(iter(limits))[1]:
            raise ValueError(f"axis mismatch or SF=1 absent in {key}")
    return {
        "canonical_raw_value_validation": f"passed exact source value, uncertainty and support reproduction for {exact} raw-SF cells",
        "primary_figure_completeness": f"passed {expected_headline} PP8/Sherpa headline, {expected_regions} regional and 18 Zll MG/Sherpa figures with four eta panels",
        "asymmetric_axes_and_clipping": "passed: data-driven independent lower/upper limits contain every VALID SF±error and SF=1; no symmetry constraint imposed",
        "marker_opacity": "passed: every finite drawable principal SF point has marker_alpha=1.0",
        "invalid_support_masking": "passed: invalid cells blank; all VALID cells drawn; weak cells never set the range",
    }


def validate_atlas_records(records: list[dict], pp_index: dict, mg_index: dict) -> dict:
    atlas = [row for row in records if row["family"] in
             ("topology_atlas", "regional_driver_atlas", "zll_mg_sherpa_transfer_atlas")]
    groups = defaultdict(list)
    for row in atlas:
        groups[(row["family"], row["figure"])].append(row)
        key = (row["population"], row["truth_flavour"], row["origin"], int(row["rank"]),
               float(row["pt_low"]), float(row["pt_high"]), float(row["eta_low"]), float(row["eta_high"]))
        if row["family"] == "zll_mg_sherpa_transfer_atlas":
            source = mg_index[key]
            expected, error, status = 100.0 * (fnum(source, "transfer_sf") - 1.0), 100.0 * fnum(source, "transfer_sf_error"), source["support_status"]
        else:
            source_index = pp_index
            numerator = source_index[key]
            denominator = source_index[("zll_leading", row["truth_flavour"], row["origin"], int(row["rank"]),
                                        float(row["pt_low"]), float(row["pt_high"]), float(row["eta_low"]), float(row["eta_high"]))]
            expected, error, status = P4.ratio_cell(numerator, denominator)
        if not V.close(float(row["value"]), expected, tolerance=0.0) or not V.close(float(row["error"]), error, tolerance=0.0):
            raise ValueError(f"atlas value/error differs from canonical source: {row}")
        if row["status"] != status:
            raise ValueError(f"atlas support state differs from canonical source: {row}")
        if status in INVALID and row["drawn"]:
            raise ValueError(f"invalid atlas cell rendered: {row}")
        if status not in INVALID and not row["drawn"]:
            raise ValueError(f"drawable atlas cell omitted: {row}")
    expected_files = {"topology_atlas": 3, "regional_driver_atlas": 9, "zll_mg_sherpa_transfer_atlas": 3}
    counts = defaultdict(int)
    for family, _figure in groups:
        counts[family] += 1
    for family, expected in expected_files.items():
        if counts[family] != expected:
            raise ValueError(f"atlas count mismatch for {family}: expected {expected}, found {counts[family]}")
    if len(atlas) != 4320:
        raise ValueError(f"expected 4320 topology/regional/MG atlas cells, found {len(atlas)}")
    if any(len(group) != 288 for group in groups.values()):
        raise ValueError("an atlas does not contain a complete WP × association/population × pT × eta grid")
    clipped = sum(int(row.get("color_clipped", 0)) for row in atlas)
    return {
        "atlas_source_reproduction": f"passed exact ratio/source and status checks for {len(atlas)} atlas cells",
        "atlas_completeness": "passed 3 topology, 9 regional-driver and 3 Zll MG/Sherpa atlas figures",
        "atlas_color_saturation": f"{clipped} high-magnitude cells flagged beyond the compact diverging scale; exact values retained in PLOTTED_VALUES.csv",
    }


def validate_mg_grid(mg_rows: list[dict]) -> dict:
    expected = 1 * 3 * 3 * 6 * 4 * 4
    if len(mg_rows) != expected:
        raise ValueError(f"MadGraph/Sherpa grid has {len(mg_rows)} rows; expected {expected}")
    pts = sorted({(float(r["pt_low"]), float(r["pt_high"])) for r in mg_rows})
    etas = sorted({(float(r["eta_low"]), float(r["eta_high"])) for r in mg_rows})
    if pts != list(V.PT) or etas != list(ETA):
        raise ValueError(f"MG common grid mismatch: pT={pts}, eta={etas}")
    invalid = sum(r["support_status"] in INVALID for r in mg_rows)
    weak = sum(r["support_status"] in WEAK for r in mg_rows)
    valid = sum(r["support_status"] == V.SUPPORTED for r in mg_rows)
    return {"mg_common_grid": "passed all 864 Zll MadGraph/Sherpa pT×eta cells on the common grid",
            "mg_support_accounting": f"864 cells accounted: VALID={valid}, weak={weak}, invalid={invalid}"}


def write_csv(path: Path, rows: list[dict]) -> None:
    V.write_csv(path, rows)


def write_provenance(output: Path) -> None:
    text = """Run-3 generator provenance used by final_v5

Current topology-transfer comparison (labelled PP8/Sherpa in the canonical table):
- ttbar PP8 is the Powheg+Pythia8 production, DSID 601229; Sherpa uses DSIDs 700809 and 700810.
- Z→ll PP8 is also Powheg+Pythia8, DSIDs 601189 and 601190; Sherpa uses DSIDs 700786–700791.
- Both use the maintained selected-probe definitions in SOURCE_MANIFEST.csv. For Z→ll this is the leading baseline-JVT probe selected by Zll_pass_calibration_NOSYS.

Separate Z→ll MadGraph+Pythia8/Sherpa comparison:
- MadGraph+Pythia8 DSIDs 558480–558509, e8575/p7017; Sherpa DSIDs 700786–700791, e8514/p7017.
- The weighted/count parents are Zll_QG_MadGraphPythia8.root and Zll_QG_Sherpa.root; the selected probe definition is matched to the same leading baseline-JVT Zll probe.
- Their 864 Run-3 inclusive/q-associated/g-associated common-grid cells are already in FULL_FLAVOUR_ORIGIN_SF_TABLE.csv as generator_pair=MadGraph/Sherpa. No new table build or upstream production was required.

The input-level paths and dataset provenance are recorded in results/SOURCE_MANIFEST.csv. In this analysis, the generic label pp8 therefore maps to different hard-process generators by topology: Powheg+Pythia8 for both current ttbar and Z→ll inputs; MadGraph+Pythia8 is a distinct Z→ll source.
"""
    (output / "GENERATOR_PROVENANCE.txt").write_text(text)


def prepare_output(output: Path) -> None:
    output.mkdir(parents=True, exist_ok=True)
    for name in ("pp8_sherpa", "zll_mgpy8_sherpa", "prototype"):
        path = output / name
        if path.exists():
            shutil.rmtree(path)
    for name in ("VALIDATION.txt", "VALIDATION.csv", "PLOTTED_VALUES.csv", "GENERATOR_PROVENANCE.txt"):
        path = output / name
        if path.exists():
            path.unlink()


def build_prototype(index_pp8: dict, index_mg: dict, output: Path) -> None:
    records, omissions = [], []
    pp_out = output / "pp8_sherpa"
    mg_out = output / "zll_mgpy8_sherpa"
    for flavour, rank in (("light", 2), ("c", 4), ("b", 6)):
        headline_figure(index_pp8, pp_out, records, omissions, flavour, rank, dumbbell=False, prototype=True)
        headline_figure(index_pp8, pp_out, records, omissions, flavour, rank, dumbbell=True, prototype=True)
        for origin in ORIGIN_ORDER:
            region_figure(index_pp8, pp_out, records, omissions, flavour, rank, origin, prototype=True)
    for flavour, rank in (("light", 2), ("c", 4)):
        mg_headline_figure(index_mg, mg_out, records, omissions, flavour, rank, prototype=True)
    ratio_atlas(index_pp8, pp_out, records, flavour="light")
    ratio_atlas(index_pp8, pp_out, records, flavour="light", regional=True, origin_fixed="quark-associated")
    write_csv(output / "PLOTTED_VALUES.csv", records)
    print(f"prototype saved under {output}; includes plain/dumbbell headline comparisons, regional panels, and two atlas prototypes")


def build_all(tables: dict, checks: dict, output: Path) -> dict:
    prepare_output(output)
    write_provenance(output)
    canonical_all = [row for row in tables["canonical"] if row["period"] == "Run3"]
    pp_rows = rows_for_pair(canonical_all, PAIR_PP8)
    mg_rows = rows_for_pair(canonical_all, PAIR_MG)
    v4_grid_checks = P4.validate_cell_grid(pp_rows)
    mg_grid_checks = validate_mg_grid([r for r in mg_rows if r["probe_population"] == "zll_leading" and
                                       r["truth_flavour"] in {f[0] for f in V.FLAVOURS} and r["origin"] in ORIGIN_ORDER])
    primitive_checked, primitive_rows = verify_primitive_rows(pp_rows + mg_rows)
    pp_index, mg_index = canonical_index(pp_rows), canonical_index(mg_rows)

    pp_out = output / "pp8_sherpa"
    mg_out = output / "zll_mgpy8_sherpa"
    pp_records: list[dict] = []
    mg_records: list[dict] = []
    omissions: list[dict] = []
    comp_counts = copy_supporting_outputs(tables, checks, pp_out, pp_records)

    headline_count = region_count = 0
    for flavour, _label, _file in V.FLAVOURS:
        for rank in V.RANKS:
            headline_figure(pp_index, pp_out, pp_records, omissions, flavour, rank)
            headline_count += 1
            for origin in ORIGIN_ORDER:
                region_figure(pp_index, pp_out, pp_records, omissions, flavour, rank, origin)
                region_count += 1

    topology_atlases = [ratio_atlas(pp_index, pp_out, pp_records, flavour=flavour)
                        for flavour, _, _ in V.FLAVOURS]
    driver_atlases = [ratio_atlas(pp_index, pp_out, pp_records, flavour=flavour,
                                  regional=True, origin_fixed=origin)
                      for flavour, _, _ in V.FLAVOURS for origin in ORIGIN_ORDER]

    decomp_rows = collect_generator_decomposition(pp_index)
    decomposition_figures(decomp_rows, pp_out / "generator_decomposition")
    write_csv(pp_out / "generator_decomposition" / "R_PP8_R_Sherpa_Q.csv", decomp_rows)
    migration, migration_closure = migration_rows(pp_index)
    migration_figures(migration, pp_out / "pcbt_migration")
    write_csv(pp_out / "pcbt_migration" / "EXCLUSIVE_CUMULATIVE_EFFICIENCIES.csv", migration)
    write_csv(pp_out / "pcbt_migration" / "EXCLUSIVE_CLOSURE.csv", migration_closure)
    qa_rows = charm_g_qa_rows(pp_index, mg_index)
    write_csv(pp_out / "diagnostics" / "CHARM_G_HIGH_PT_QA.csv", qa_rows)

    mg_headline_count = 0
    for flavour, _label, _file in V.FLAVOURS:
        for rank in V.RANKS:
            mg_headline_figure(mg_index, mg_out, mg_records, omissions, flavour, rank)
            mg_headline_count += 1
    mg_atlases = [mg_transfer_atlas(mg_index, mg_out, mg_records, flavour) for flavour, _, _ in V.FLAVOURS]
    mg_comp = plot_composition_mg(tables, mg_out / "composition", mg_records)
    mg_migration, mg_closure = migration_rows(mg_index, generator_specs=MIGRATION_MG_GENERATORS)
    migration_figures(mg_migration, mg_out / "pcbt_migration",
                      plotted_generators=["Zll MG+Pythia8", "Zll Sherpa (MG pair)"])
    write_csv(mg_out / "pcbt_migration" / "ZLL_MG_EXCLUSIVE_CUMULATIVE.csv", mg_migration)
    write_csv(mg_out / "pcbt_migration" / "ZLL_MG_EXCLUSIVE_CLOSURE.csv", mg_closure)
    if any(row["source_closure_status"] != "PASS" for row in mg_closure):
        raise ValueError("one or more Zll MG/Sherpa exclusive PCBT vectors fail unity closure")

    all_records = pp_records + mg_records
    write_csv(output / "PLOTTED_VALUES.csv", all_records)
    write_csv(pp_out / "diagnostics" / "OMITTED_PRIMARY_CELLS.csv", omissions)

    # The generator-side decomposition central values must reproduce the canonical topology ratios.
    for row in decomp_rows:
        if math.isfinite(row["Q"]) and not V.close(row["Q"], row["Q_from_transfer_SFs"], tolerance=2e-10):
            raise ValueError(f"generator decomposition closure failed for {row}")
    if any(row["source_closure_status"] != "PASS" for row in migration_closure):
        raise ValueError("one or more exclusive PCBT vectors fail unity closure")

    counts = {
        "pp8_sherpa_headline": len(list((pp_out / "headline_sf").glob("*.png"))),
        "pp8_sherpa_region": len(list((pp_out / "region_split").rglob("*.png"))),
        "topology_atlas": len(list((pp_out / "topology_atlas").glob("*.png"))),
        "regional_driver_atlas": len(list((pp_out / "regional_driver_atlas").glob("*.png"))),
        "generator_decomposition": len(list((pp_out / "generator_decomposition").glob("*.png"))),
        "pcbt_migration": len(list((pp_out / "pcbt_migration").glob("*.png"))),
        "pp8_sherpa_composition": len(list((pp_out / "composition").glob("*.png"))),
        "pp8_sherpa_ratio_summary": len(list((pp_out / "ratio_summary").glob("*.png"))),
        "pp8_sherpa_hard_origin": len(list((pp_out / "hard_origin").glob("*.png"))),
        "zll_mg_sherpa_headline": len(list((mg_out / "headline_sf").glob("*.png"))),
        "zll_mg_sherpa_atlas": len(list((mg_out / "transfer_atlas").glob("*.png"))),
        "zll_mg_sherpa_composition": len(list((mg_out / "composition").glob("*.png"))),
        "zll_mg_sherpa_migration": len(list((mg_out / "pcbt_migration").glob("*.png"))),
    }
    expected_counts = {"pp8_sherpa_headline": 18, "pp8_sherpa_region": 54, "topology_atlas": 3,
                       "regional_driver_atlas": 9, "generator_decomposition": 2, "pcbt_migration": 6,
                       "pp8_sherpa_composition": 6, "pp8_sherpa_ratio_summary": 9, "pp8_sherpa_hard_origin": 2,
                       "zll_mg_sherpa_headline": 18, "zll_mg_sherpa_atlas": 3, "zll_mg_sherpa_composition": 6,
                       "zll_mg_sherpa_migration": 6}
    if counts != expected_counts:
        raise ValueError(f"figure count validation failed: {counts}")
    for folder, count in ((pp_out / "headline_sf", 18), (pp_out / "region_split", 54),
                          (pp_out / "topology_atlas", 3), (pp_out / "regional_driver_atlas", 9),
                          (pp_out / "generator_decomposition", 2), (pp_out / "pcbt_migration", 6),
                          (mg_out / "headline_sf", 18), (mg_out / "transfer_atlas", 3),
                          (mg_out / "composition", 6), (mg_out / "pcbt_migration", 6)):
        pdf_count = len(list(folder.rglob("*.pdf")))
        if pdf_count != count:
            raise ValueError(f"expected {count} PDF figures under {folder}, found {pdf_count}")

    raw_metrics = validate_raw_records(all_records, pp_index, expected_headline=18, expected_regions=54, mg_index=mg_index)
    atlas_metrics = validate_atlas_records(all_records, pp_index, mg_index)
    metrics = dict(checks["metrics"])
    metrics.update(v4_grid_checks)
    metrics.update(mg_grid_checks)
    metrics["primitive_efficiency_reproduction"] = f"passed re-derivation of efficiency/error from stored primitive moments for {primitive_rows} rows / {primitive_checked} generator sides"
    metrics.update(raw_metrics)
    metrics.update(atlas_metrics)
    metrics["generator_decomposition_closure"] = f"passed R_PP8/R_Sherpa=Q=SFtt/SFZ for {len(decomp_rows)} matched pT×eta cells"
    metrics["exclusive_rank_closure"] = f"passed {len(migration_closure)} q-associated primitive efficiency vectors; max residual {max(abs(r['closure_residual']) for r in migration_closure):.3g}"
    metrics["cumulative_wp_method"] = "cumulative central values sum exclusive numerator yields over one shared denominator; error is a conservative Cauchy upper bound because cross-rank event-cluster moments are not stored"
    metrics["composition_closure_mg_sherpa"] = f"passed MG+Pythia8/Sherpa q/g/other closure in {len(mg_comp)} Zll figures"
    metrics["charm_g_high_pt_qa"] = f"wrote {len(qa_rows)} population×generator×eta primitive QA cells; no abs-weight sums are stored"
    metrics["no_heavy_production"] = "CSV-only; no FastFrames, truth extraction, ntuple creation, or fit production run"
    metrics["figure_counts"] = "; ".join(f"{k}={v} PNG+PDF pairs" for k, v in counts.items())
    validation = [{"check": key, "result": "PASS", "details": value} for key, value in metrics.items()]
    write_csv(output / "VALIDATION.csv", validation)
    lines = [
        "Run-3 flavour-origin final_v5 validation",
        "pT bins: 20–40, 40–60, 60–140, 140–400 GeV",
        "|eta| bins: 0.0–0.6, 0.6–1.2, 1.2–1.8, 1.8–2.5",
        "Primary markers use alpha=1; invalid cells are blank. Weak cells do not set raw-SF axes.",
        "Cumulative PCBT error bars are conservative Cauchy bounds because the canonical table has no cross-rank event-cluster moments.",
        "All generator transfer cells are read directly from FULL_FLAVOUR_ORIGIN_SF_TABLE.csv; no interpolation or SF averaging.",
        "Figure counts (PNG+PDF): " + "; ".join(f"{key}={value}" for key, value in counts.items()),
        "",
        "Checks:",
    ]
    lines.extend(f"- {row['check']}: {row['details']}" for row in validation)
    (output / "VALIDATION.txt").write_text("\n".join(lines) + "\n")
    return {"counts": counts, "metrics": metrics, "decomposition": decomp_rows,
            "migration": migration, "high_pt_qa": qa_rows}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, default=RESULTS)
    parser.add_argument("--hard-results", type=Path, default=HARD_RESULTS)
    parser.add_argument("--output", type=Path, default=OUTPUT)
    parser.add_argument("--prototype", action="store_true", help="render representative figures only")
    args = parser.parse_args()

    V.clean_style()
    tables = V.load_tables(args.results, args.hard_results)
    checks = V.validate_inputs(tables)
    canonical_all = [row for row in tables["canonical"] if row["period"] == "Run3"]
    pp_rows = rows_for_pair(canonical_all, PAIR_PP8)
    mg_rows = rows_for_pair(canonical_all, PAIR_MG)
    if args.prototype:
        prototype_dir = args.output / "prototype"
        if prototype_dir.exists():
            shutil.rmtree(prototype_dir)
        build_prototype(canonical_index(pp_rows), canonical_index(mg_rows), prototype_dir)
        return
    result = build_all(tables, checks, args.output)
    print("saved final_v5: " + "; ".join(f"{k}={v}" for k, v in result["counts"].items()))
    print(f"validated output: {args.output}")


if __name__ == "__main__":
    main()
