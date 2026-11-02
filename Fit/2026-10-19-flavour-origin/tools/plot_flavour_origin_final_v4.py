#!/usr/bin/env python3
"""Build the eta-resolved Run-3 flavour-origin presentation from validated CSVs.

This is a presentation-only pass. It reads the canonical common-pT,
pT×|eta| table and reuses the validated v3 table checks and secondary figures.
No ROOT input or upstream analysis production is involved.
"""

from __future__ import annotations

import argparse
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

import plot_flavour_origin_final_v3 as V


RESULTS = V.RESULTS
HARD_RESULTS = V.HARD_RESULTS
OUTPUT = Path("/data/leet/FF/campaign_outputs/flavour_origin_19_10/plots/final_v4")
ETA = ((0.0, 0.6), (0.6, 1.2), (1.2, 1.8), (1.8, 2.5))
ETA_LABELS = tuple(f"|η| {lo:.1f}–{hi:.1f}" for lo, hi in ETA)
ORIGIN_ORDER = tuple(item[0] for item in V.ASSOCIATIONS)
ORIGIN_LABEL = {item[0]: item[1] for item in V.ASSOCIATIONS}
ORIGIN_FILE = {item[0]: item[2] for item in V.ASSOCIATIONS}
POP_ORDER = V.POPS
PRIMARY_POPS = ("tt_combined", "zll_leading")
RATIO_POPS = ("tt_combined", "tt_e_blep", "tt_mu_wprobe")
INVALID = V.INVALID_STATUSES
WEAK = V.WEAK_STATUSES

HEADLINE_ASSOC_OFFSET = {"inclusive": -0.30, "quark-associated": 0.0, "gluon-associated": 0.30}
HEADLINE_PAIR_OFFSET = 0.052


def cell_key(row: dict) -> tuple:
    return (
        row["probe_population"], row["truth_flavour"], row["origin"], int(row["rank"]),
        float(row["pt_low"]), float(row["pt_high"]), float(row["eta_low"]), float(row["eta_high"]),
    )


def canonical_index(rows: list[dict]) -> dict:
    index = {}
    for row in rows:
        key = cell_key(row)
        if key in index:
            raise ValueError(f"duplicate canonical cell {key}")
        index[key] = row
    return index


def validate_cell_grid(canonical: list[dict]) -> dict:
    pt_bins = sorted({(float(r["pt_low"]), float(r["pt_high"])) for r in canonical})
    eta_bins = sorted({(float(r["eta_low"]), float(r["eta_high"])) for r in canonical})
    if tuple(pt_bins) != tuple(V.PT):
        raise ValueError(f"canonical pT grid mismatch: {pt_bins}")
    if tuple(eta_bins) != ETA:
        raise ValueError(f"canonical |eta| grid mismatch: {eta_bins}")
    primary = [r for r in canonical
               if r["truth_flavour"] in {f[0] for f in V.FLAVOURS}
               and r["origin"] in set(ORIGIN_ORDER)]
    expected = len(V.POPS) * len(V.FLAVOURS) * len(V.ASSOCIATIONS) * len(V.RANKS) * len(V.PT) * len(ETA)
    if len(primary) != expected:
        raise ValueError(f"expected {expected} requested flavour/association cells on the common pT×eta grid, found {len(primary)}")
    return {
        "canonical_cell_count": f"passed all {len(primary)} requested Run-3 PP8/Sherpa flavour/association pT×eta cells",
        "common_pt_grid": "20–40, 40–60, 60–140, 140–400 GeV",
        "common_eta_grid": "0.0–0.6, 0.6–1.2, 1.2–1.8, 1.8–2.5",
    }


def headline_rows(index: dict, flavour: str, rank: int) -> list[dict]:
    return [index[(pop, flavour, origin, rank, pt_low, pt_high, eta_low, eta_high)]
            for pop in PRIMARY_POPS for origin in ORIGIN_ORDER
            for pt_low, pt_high in V.PT for eta_low, eta_high in ETA]


def region_rows(index: dict, flavour: str, rank: int, origin: str) -> list[dict]:
    return [index[(pop, flavour, origin, rank, pt_low, pt_high, eta_low, eta_high)]
            for pop in POP_ORDER for pt_low, pt_high in V.PT for eta_low, eta_high in ETA]


def shared_limits(rows: list[dict]) -> tuple[float, float]:
    """Set a common four-panel axis from VALID central values and errors only."""
    deviations = []
    for row in rows:
        if row["support_status"] != V.SUPPORTED:
            continue
        y, error = V.number(row, "transfer_sf"), V.number(row, "transfer_sf_error")
        if not math.isfinite(y) or not math.isfinite(error) or error < 0:
            raise ValueError(f"invalid supported SF/error in canonical cell {cell_key(row)}")
        deviations.extend((abs(y - error - 1.0), abs(y + error - 1.0)))
    span = max(0.06, max(deviations, default=0.0) * 1.13)
    return 1.0 - span, 1.0 + span


def point_draw_state(row: dict, limits: tuple[float, float]) -> tuple[bool, str, float]:
    status = row["support_status"]
    if status in INVALID:
        return False, "invalid source cell", 0.0
    if status not in ({V.SUPPORTED} | WEAK):
        raise ValueError(f"unknown support status {status!r} in canonical cell {cell_key(row)}")
    y, error = V.number(row, "transfer_sf"), V.number(row, "transfer_sf_error")
    if not math.isfinite(y) or not math.isfinite(error) or error < 0:
        raise ValueError(f"non-finite SF/error in drawable-status cell {cell_key(row)}")
    lo, hi = limits
    within = lo <= y - error and y + error <= hi
    if status == V.SUPPORTED:
        if not within:
            raise ValueError(f"supported SF uncertainty is outside shared axis at {cell_key(row)}")
        return True, "", 0.98
    if not within:
        return False, "low-support uncertainty outside VALID-point axis", 0.0
    return True, "", 0.38


def ratio_cell(tt: dict, zll: dict) -> tuple[float, float, str]:
    """Cell-level ratio using the validated independent-SF error convention."""
    tt_value, tt_error = V.number(tt, "transfer_sf"), V.number(tt, "transfer_sf_error")
    z_value, z_error = V.number(zll, "transfer_sf"), V.number(zll, "transfer_sf_error")
    statuses = (tt["support_status"], zll["support_status"])
    if any(status in INVALID for status in statuses):
        status = next(status for status in statuses if status in INVALID)
    elif any(status not in ({V.SUPPORTED} | WEAK) for status in statuses):
        raise ValueError(f"unknown support state in eta ratio: {statuses}")
    elif any(not math.isfinite(value) for value in (tt_value, tt_error, z_value, z_error)) or z_value == 0:
        status = "ZERO_DENOMINATOR"
    elif any(state in WEAK for state in statuses):
        status = "LOW_SUPPORT"
    else:
        status = V.SUPPORTED
    if not all(math.isfinite(value) for value in (tt_value, tt_error, z_value, z_error)) or z_value == 0:
        return math.nan, math.nan, status
    ratio = tt_value / z_value
    variance = tt_error ** 2 / z_value ** 2 + tt_value ** 2 * z_error ** 2 / z_value ** 4
    error = 100.0 * math.sqrt(variance) if variance >= 0 and math.isfinite(variance) else math.nan
    return 100.0 * (ratio - 1.0), error, status


def eta_ratio_diagnostics(index: dict, output: Path, record: list[dict]) -> list[str]:
    """Target eta ratio maps for the light and charm q-associated residuals."""
    cases = (
        ("light", 2, "inclusive"),
        ("light", 2, "quark-associated"),
        ("c", 4, "inclusive"),
        ("c", 4, "quark-associated"),
        ("c", 6, "gluon-associated"),
    )
    made = []
    for flavour, rank, origin in cases:
        flabel = next(entry[1] for entry in V.FLAVOURS if entry[0] == flavour)
        stem = f"{V.flavour_file(flavour)}_{V.wp_stem(rank)}_{ORIGIN_FILE[origin]}_ratio"
        rows_by_pop = {pop: [] for pop in RATIO_POPS}
        for pop in RATIO_POPS:
            tt_pop = "tt_combined" if pop == "tt_combined" else pop
            for pt_low, pt_high in V.PT:
                for eta_low, eta_high in ETA:
                    tt = index[(tt_pop, flavour, origin, rank, pt_low, pt_high, eta_low, eta_high)]
                    zll = index[("zll_leading", flavour, origin, rank, pt_low, pt_high, eta_low, eta_high)]
                    value, error, status = ratio_cell(tt, zll)
                    rows_by_pop[pop].append({
                        "pt_low": pt_low, "pt_high": pt_high, "eta_low": eta_low, "eta_high": eta_high,
                        "tt": tt, "zll": zll, "value": value, "error": error, "status": status,
                    })

        valid_values = [abs(cell["value"]) for cells in rows_by_pop.values() for cell in cells
                        if cell["status"] == V.SUPPORTED and math.isfinite(cell["value"])]
        if not valid_values:
            raise ValueError(f"no supported eta-ratio cells for {stem}")
        limit = max(5.0, math.ceil(max(valid_values) / 5.0) * 5.0)
        norm = V.TwoSlopeNorm(vmin=-limit, vcenter=0.0, vmax=limit)
        fig, axes = plt.subplots(1, 3, figsize=(12.4, 4.35), sharey=True)
        fig.subplots_adjust(left=0.085, right=0.88, top=0.79, bottom=0.19, wspace=0.14)
        mesh = None
        for ax, pop in zip(axes, RATIO_POPS):
            cells = rows_by_pop[pop]
            values = np.full((len(ETA), len(V.PT)), np.nan)
            states = np.full(values.shape, "", dtype=object)
            cell_lookup = {}
            for cell in cells:
                yi = ETA.index((cell["eta_low"], cell["eta_high"]))
                xi = V.PT.index((cell["pt_low"], cell["pt_high"]))
                values[yi, xi], states[yi, xi] = cell["value"], cell["status"]
                cell_lookup[(yi, xi)] = cell
            strong = (states == V.SUPPORTED) & np.isfinite(values)
            mesh = ax.imshow(np.ma.masked_where(~strong, values), origin="upper", cmap=V.RATIO_CMAP,
                             norm=norm, aspect="auto")
            for yi in range(len(ETA)):
                for xi in range(len(V.PT)):
                    cell = cell_lookup[(yi, xi)]
                    value, status = cell["value"], cell["status"]
                    if status in WEAK and math.isfinite(value):
                        ax.add_patch(Rectangle((xi - 0.5, yi - 0.5), 1, 1, facecolor=V.WEAK_FACE,
                                               edgecolor="white", linewidth=1.0))
                        label = f"{value:+.0f}" if abs(value) >= 10 else f"{value:+.1f}"
                        ax.text(xi, yi, label, ha="center", va="center", fontsize=7.4, color="#78848A")
                        drawn = True
                    elif status == V.SUPPORTED and math.isfinite(value):
                        label = f"{value:+.0f}" if abs(value) >= 10 else f"{value:+.1f}"
                        ax.text(xi, yi, label, ha="center", va="center", fontsize=7.4, color=V.TEXT)
                        drawn = True
                    else:
                        drawn = False
                    record.append({
                        "family": "diagnostics_eta_ratio", "figure": stem, "panel_count": 3,
                        "population": pop, "truth_flavour": flavour, "origin": origin, "rank": rank,
                        "pt_low": cell["pt_low"], "pt_high": cell["pt_high"],
                        "eta_low": cell["eta_low"], "eta_high": cell["eta_high"],
                        "value": value, "error": cell["error"], "status": status,
                        "numerator_sf": V.number(cell["tt"], "transfer_sf"),
                        "denominator_sf": V.number(cell["zll"], "transfer_sf"),
                        "numerator_status": cell["tt"]["support_status"],
                        "denominator_status": cell["zll"]["support_status"],
                        "source_table": "FULL_FLAVOUR_ORIGIN_SF_TABLE.csv", "drawn": int(drawn),
                        "omission_reason": "invalid source cell" if not drawn else "",
                    })
            ax.set_title(V.RATIO_LABEL[pop], fontsize=8.6, pad=6)
            ax.set_xticks(range(len(V.PT)), V.PT_LABELS)
            ax.set_yticks(range(len(ETA)), [f"{lo:.1f}–{hi:.1f}" for lo, hi in ETA])
            ax.set_xticks(np.arange(-0.5, len(V.PT), 1), minor=True)
            ax.set_yticks(np.arange(-0.5, len(ETA), 1), minor=True)
            ax.grid(which="minor", color="white", linewidth=1.0)
            ax.tick_params(which="both", length=0, pad=3)
            for spine in ax.spines.values():
                spine.set_visible(False)
        fig.supxlabel("Probe pT [GeV]", y=0.055, fontsize=8.6)
        fig.supylabel("|η| interval", x=0.02, fontsize=8.6)
        cax = fig.add_axes([0.91, 0.24, 0.018, 0.46])
        colorbar = fig.colorbar(mesh, cax=cax)
        colorbar.set_label("100 × (SFtt / SFZ − 1) [%]", fontsize=8.0)
        colorbar.ax.tick_params(length=0, labelsize=7.5)
        colorbar.outline.set_visible(False)
        fig.suptitle(f"{flabel} — PCBT {V.WPS[rank]} — {ORIGIN_LABEL[origin]}", x=0.085, y=0.95,
                     ha="left", fontsize=11.4, fontweight="semibold", color=V.TEXT)
        V.save(fig, output / "diagnostics_eta" / "ratio", stem)
        made.append(stem)
    return made


def add_panel_guides(ax) -> None:
    ax.axhline(1.0, color=V.REFERENCE, linewidth=0.8, linestyle=(0, (4, 3)), zorder=0)
    ax.grid(axis="y", color=V.GRID, linewidth=0.6, zorder=0)
    for edge in (-0.5, 0.5, 1.5, 2.5, 3.5):
        ax.axvline(edge, color="#EEF1F2", linewidth=0.55, zorder=0)
    ax.set_axisbelow(True)
    ax.set_xlim(-0.5, 3.5)
    ax.set_xticks(range(4), V.PT_LABELS)
    ax.tick_params(axis="x", length=0, pad=4)
    ax.tick_params(axis="y", length=0, pad=3)
    for side in ("left", "bottom"):
        ax.spines[side].set_color("#AAB4B9")


def add_raw_record(record: list[dict], row: dict, *, family: str, figure: str,
                   drawn: bool, reason: str, axis: tuple[float, float]) -> None:
    record.append({
        "family": family,
        "figure": figure,
        "panel_count": 4,
        "population": row["probe_population"],
        "truth_flavour": row["truth_flavour"],
        "origin": row["origin"],
        "rank": int(row["rank"]),
        "pt_low": float(row["pt_low"]),
        "pt_high": float(row["pt_high"]),
        "eta_low": float(row["eta_low"]),
        "eta_high": float(row["eta_high"]),
        "value": V.number(row, "transfer_sf"),
        "error": V.number(row, "transfer_sf_error"),
        "status": row["support_status"],
        "source_table": "FULL_FLAVOUR_ORIGIN_SF_TABLE.csv",
        "drawn": int(drawn),
        "axis_low": axis[0],
        "axis_high": axis[1],
        "omission_reason": reason,
    })


def draw_sf(ax, x: float, row: dict, *, color: str, filled: bool, alpha: float) -> None:
    y, error = V.number(row, "transfer_sf"), V.number(row, "transfer_sf_error")
    ax.errorbar(
        [x], [y], yerr=[error], fmt="o", linestyle="none", color=color,
        markerfacecolor=color if filled else "white", markeredgecolor=color,
        markeredgewidth=0.95, ecolor=color, elinewidth=0.78, capsize=1.3,
        markersize=4.2, alpha=alpha, zorder=3,
    )


def headline_figure(index: dict, output: Path, record: list[dict], omissions: list[dict],
                    flavour: str, flavour_label: str, rank: int, *, dumbbell: bool = True,
                    prototype: bool = False) -> str:
    rows = headline_rows(index, flavour, rank)
    limits = shared_limits(rows)
    stem = f"{V.flavour_file(flavour)}_{V.wp_stem(rank)}"
    fig, axes = plt.subplots(1, 4, figsize=(15.6, 4.75), sharey=True)
    fig.subplots_adjust(left=0.065, right=0.995, top=0.82, bottom=0.26, wspace=0.08)
    fig.suptitle(f"{flavour_label} — PCBT {V.WPS[rank]}", x=0.065, y=0.965, ha="left",
                 fontsize=12.2, fontweight="semibold", color=V.TEXT)
    lookup = {cell_key(row): row for row in rows}
    for eta_idx, (ax, (eta_low, eta_high)) in enumerate(zip(axes, ETA)):
        add_panel_guides(ax)
        ax.set_title(ETA_LABELS[eta_idx], fontsize=8.8, pad=7, color=V.TEXT)
        ax.set_ylim(*limits)
        if eta_idx == 0:
            ax.set_ylabel("Transfer SF", labelpad=7)
        else:
            ax.tick_params(labelleft=False)
        for pt_idx, (pt_low, pt_high) in enumerate(V.PT):
            for origin in ORIGIN_ORDER:
                center = pt_idx + HEADLINE_ASSOC_OFFSET[origin]
                color = V.ASSOC_COLOR[origin]
                candidates = {}
                states = {}
                for pop, is_tt in (("tt_combined", True), ("zll_leading", False)):
                    key = (pop, flavour, origin, rank, pt_low, pt_high, eta_low, eta_high)
                    row = lookup[key]
                    drawn, reason, alpha = point_draw_state(row, limits)
                    candidates[pop] = (row, center + (-HEADLINE_PAIR_OFFSET if is_tt else HEADLINE_PAIR_OFFSET), drawn, alpha)
                    states[pop] = (drawn, reason, alpha)
                if dumbbell and all(states[p][0] for p in PRIMARY_POPS):
                    ax.plot(
                        [candidates["tt_combined"][1], candidates["zll_leading"][1]],
                        [V.number(candidates["tt_combined"][0], "transfer_sf"),
                         V.number(candidates["zll_leading"][0], "transfer_sf")],
                        color=color, alpha=0.22, linewidth=0.75, zorder=1,
                    )
                for pop in PRIMARY_POPS:
                    row, x, drawn, alpha = candidates[pop]
                    if drawn:
                        draw_sf(ax, x, row, color=color, filled=(pop == "tt_combined"), alpha=alpha)
                    else:
                        reason = states[pop][1]
                        omissions.append({
                            "family": "headline_sf", "figure": stem, "population": pop,
                            "truth_flavour": flavour, "origin": origin, "rank": rank,
                            "pt_low": pt_low, "pt_high": pt_high, "eta_low": eta_low, "eta_high": eta_high,
                            "value": V.number(row, "transfer_sf"), "error": V.number(row, "transfer_sf_error"),
                            "status": row["support_status"], "axis_low": limits[0], "axis_high": limits[1],
                            "reason": reason,
                        })
                    add_raw_record(record, row, family="headline_sf", figure=stem, drawn=drawn,
                                   reason=states[pop][1], axis=limits)
    fig.supxlabel("Probe pT [GeV]", y=0.13, fontsize=8.8, color=V.TEXT)
    handles = [
        Line2D([0], [0], marker="o", linestyle="none", color=V.ASSOC_COLOR[o],
               markerfacecolor=V.ASSOC_COLOR[o], markersize=5, label=ORIGIN_LABEL[o])
        for o in ORIGIN_ORDER
    ]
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


def region_figure(index: dict, output: Path, record: list[dict], omissions: list[dict],
                  flavour: str, flavour_label: str, rank: int, origin: str,
                  *, prototype: bool = False) -> str:
    rows = region_rows(index, flavour, rank, origin)
    limits = shared_limits(rows)
    stem = f"{V.flavour_file(flavour)}_{V.wp_stem(rank)}_{ORIGIN_FILE[origin]}"
    fig, axes = plt.subplots(1, 4, figsize=(15.6, 4.75), sharey=True)
    fig.subplots_adjust(left=0.065, right=0.995, top=0.82, bottom=0.26, wspace=0.08)
    fig.suptitle(f"{flavour_label} — PCBT {V.WPS[rank]} — {ORIGIN_LABEL[origin]}", x=0.065, y=0.965,
                 ha="left", fontsize=12.2, fontweight="semibold", color=V.TEXT)
    lookup = {cell_key(row): row for row in rows}
    for eta_idx, (ax, (eta_low, eta_high)) in enumerate(zip(axes, ETA)):
        add_panel_guides(ax)
        ax.set_title(ETA_LABELS[eta_idx], fontsize=8.8, pad=7, color=V.TEXT)
        ax.set_ylim(*limits)
        if eta_idx == 0:
            ax.set_ylabel("Transfer SF", labelpad=7)
        else:
            ax.tick_params(labelleft=False)
        for pt_idx, (pt_low, pt_high) in enumerate(V.PT):
            for pop in POP_ORDER:
                row = lookup[(pop, flavour, origin, rank, pt_low, pt_high, eta_low, eta_high)]
                drawn, reason, alpha = point_draw_state(row, limits)
                x = pt_idx + V.POP_OFFSET[pop] * 0.92
                if drawn:
                    y, error = V.number(row, "transfer_sf"), V.number(row, "transfer_sf_error")
                    ax.errorbar(
                        [x], [y], yerr=[error], fmt=V.POP_MARKER[pop], linestyle="none",
                        color=V.POP_COLOR[pop], markerfacecolor=V.POP_COLOR[pop],
                        markeredgecolor=V.POP_COLOR[pop], markeredgewidth=0.9,
                        ecolor=V.POP_COLOR[pop], elinewidth=0.78, capsize=1.3,
                        markersize=4.2, alpha=alpha, zorder=3,
                    )
                else:
                    omissions.append({
                        "family": "region_split", "figure": stem, "population": pop,
                        "truth_flavour": flavour, "origin": origin, "rank": rank,
                        "pt_low": pt_low, "pt_high": pt_high, "eta_low": eta_low, "eta_high": eta_high,
                        "value": V.number(row, "transfer_sf"), "error": V.number(row, "transfer_sf_error"),
                        "status": row["support_status"], "axis_low": limits[0], "axis_high": limits[1],
                        "reason": reason,
                    })
                add_raw_record(record, row, family="region_split", figure=stem, drawn=drawn,
                               reason=reason, axis=limits)
    fig.supxlabel("Probe pT [GeV]", y=0.13, fontsize=8.8, color=V.TEXT)
    handles = [Line2D([0], [0], marker=V.POP_MARKER[p], linestyle="none", color=V.POP_COLOR[p],
                      markerfacecolor=V.POP_COLOR[p], markersize=5, label=V.POP_LABEL[p]) for p in POP_ORDER]
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, 0.025), ncol=4,
               frameon=False, handletextpad=0.45, columnspacing=1.6, fontsize=8)
    directory = (output / "prototype_region" if prototype else
                 output / "region_split" / V.flavour_file(flavour) / V.wp_stem(rank))
    V.save(fig, directory, stem)
    return stem


def write_csv(path: Path, rows: list[dict]) -> None:
    V.write_csv(path, rows)


def make_prototype(index: dict, output: Path) -> None:
    output.mkdir(parents=True, exist_ok=True)
    record, omissions = [], []
    cases = (("light", 2), ("c", 4), ("b", 6))
    for flavour, rank in cases:
        flabel = next(entry[1] for entry in V.FLAVOURS if entry[0] == flavour)
        headline_figure(index, output, record, omissions, flavour, flabel, rank, dumbbell=False, prototype=True)
        headline_figure(index, output, record, omissions, flavour, flabel, rank, dumbbell=True, prototype=True)
        for origin in ORIGIN_ORDER:
            region_figure(index, output, record, omissions, flavour, flabel, rank, origin, prototype=True)
    write_csv(output / "PLOTTED_VALUES.csv", record)
    write_csv(output / "diagnostics_fullrange" / "OMITTED_PRIMARY_CELLS.csv", omissions)
    print(f"prototype saved to {output}: 3 cases, 6 headline variants, 9 regional figures")


def validate_primary(records: list[dict], source_index: dict, expected_headline: int,
                     expected_region: int) -> dict:
    raw = [r for r in records if r["family"] in ("headline_sf", "region_split")]
    expected_counts = {"headline_sf": expected_headline, "region_split": expected_region}
    metrics = {}
    figure_groups = {}
    for row in raw:
        figure_groups.setdefault((row["family"], row["figure"]), []).append(row)
        source = source_index[(row["population"], row["truth_flavour"], row["origin"], int(row["rank"]),
                               float(row["pt_low"]), float(row["pt_high"]), float(row["eta_low"]), float(row["eta_high"]))]
        for field, source_field in (("value", "transfer_sf"), ("error", "transfer_sf_error")):
            if not V.close(float(row[field]), V.number(source, source_field), tolerance=0.0):
                raise ValueError(f"plotted {field} differs from canonical source for {row}")
        if row["status"] != source["support_status"]:
            raise ValueError(f"plotted support state differs from source for {row}")
        if row["status"] in INVALID and row["drawn"]:
            raise ValueError(f"invalid cell rendered: {row}")
        if row["status"] == V.SUPPORTED and not row["drawn"]:
            raise ValueError(f"supported cell omitted: {row}")
        if row["drawn"]:
            error = float(row["error"])
            if not float(row["axis_low"]) <= float(row["value"]) - error:
                raise ValueError(f"drawn uncertainty clipped below axis: {row}")
            if not float(row["value"]) + error <= float(row["axis_high"]):
                raise ValueError(f"drawn uncertainty clipped above axis: {row}")
    for family, expected in expected_counts.items():
        count = len({figure for f, figure in figure_groups if f == family})
        if count != expected:
            raise ValueError(f"expected {expected} {family} logical figures, found {count}")
    for key, rows in figure_groups.items():
        panels = {int(r["panel_count"]) for r in rows}
        etas = {(float(r["eta_low"]), float(r["eta_high"])) for r in rows}
        if panels != {4} or etas != set(ETA):
            raise ValueError(f"figure is not a complete four-eta-panel layout: {key}, {panels}, {etas}")
        expected_cells = 96 if key[0] == "headline_sf" else 64
        if len(rows) != expected_cells:
            raise ValueError(f"incomplete raw-SF grid in {key}: expected {expected_cells} records, found {len(rows)}")
        identities = {(r["population"], r["origin"], float(r["pt_low"]), float(r["pt_high"]),
                       float(r["eta_low"]), float(r["eta_high"])) for r in rows}
        if len(identities) != expected_cells:
            raise ValueError(f"duplicate or missing population/pT/eta cell in {key}")
        axes = {(float(r["axis_low"]), float(r["axis_high"])) for r in rows}
        if len(axes) != 1:
            raise ValueError(f"four eta panels do not share one y-range in {key}: {axes}")
        axis_low, axis_high = next(iter(axes))
        deviations = []
        for row in rows:
            if row["status"] != V.SUPPORTED:
                continue
            y, error = float(row["value"]), float(row["error"])
            deviations.extend((abs(y - error - 1.0), abs(y + error - 1.0)))
        expected_span = max(0.06, max(deviations, default=0.0) * 1.13)
        if not V.close(axis_low, 1.0 - expected_span, tolerance=1e-12) or not V.close(axis_high, 1.0 + expected_span, tolerance=1e-12):
            raise ValueError(f"primary axis was not determined only by supported error extents in {key}")
    metrics["plotted_source_equality"] = f"passed exact value/error/status comparison for {len(raw)} primary raw-SF cells"
    metrics["primary_figure_counts"] = f"passed {expected_headline} headline and {expected_region} region logical figures; each has four eta panels"
    metrics["invalid_and_support_masking"] = (
        f"passed: no invalid cell drawn; all VALID cells drawn; low-support omitted cells={sum(not r['drawn'] and r['status'] in WEAK for r in raw)}"
    )
    metrics["low_support_axis_exclusion"] = "passed: shared y-ranges independently reproduce from VALID cell error extents; weak cells do not set the range"
    metrics["supported_errorbar_clipping"] = "passed: every drawn supported/low-support uncertainty lies within its shared four-panel axis"
    return metrics


def validate_eta_ratio_records(records: list[dict], source_index: dict) -> dict:
    ratios = [row for row in records if row["family"] == "diagnostics_eta_ratio"]
    figures = {}
    for row in ratios:
        figures.setdefault(row["figure"], []).append(row)
        flavor, origin, rank = row["truth_flavour"], row["origin"], int(row["rank"])
        bins = (float(row["pt_low"]), float(row["pt_high"]), float(row["eta_low"]), float(row["eta_high"]))
        numerator_pop = row["population"]
        tt = source_index[(numerator_pop, flavor, origin, rank, *bins)]
        zll = source_index[("zll_leading", flavor, origin, rank, *bins)]
        value, error, status = ratio_cell(tt, zll)
        if not V.close(float(row["numerator_sf"]), V.number(tt, "transfer_sf"), tolerance=0.0):
            raise ValueError(f"eta-ratio numerator differs from canonical SF source: {row}")
        if not V.close(float(row["denominator_sf"]), V.number(zll, "transfer_sf"), tolerance=0.0):
            raise ValueError(f"eta-ratio denominator differs from canonical SF source: {row}")
        if not V.close(float(row["value"]), value, tolerance=0.0) or not V.close(float(row["error"]), error, tolerance=0.0):
            raise ValueError(f"eta-ratio value/error does not reproduce from canonical SF cells: {row}")
        if row["status"] != status:
            raise ValueError(f"eta-ratio support state does not reproduce from its SF cells: {row}")
        if status in INVALID and row["drawn"]:
            raise ValueError(f"invalid eta-ratio cell rendered: {row}")
        if status in ({V.SUPPORTED} | WEAK) and not row["drawn"]:
            raise ValueError(f"supported/low-support eta-ratio cell omitted: {row}")
    if len(figures) != 5 or len(ratios) != 5 * 3 * len(V.PT) * len(ETA):
        raise ValueError(f"expected five 3-population eta-ratio maps (240 cells), found {len(figures)} maps and {len(ratios)} cells")
    for figure, rows in figures.items():
        if len(rows) != 3 * len(V.PT) * len(ETA) or {int(row["panel_count"]) for row in rows} != {3}:
            raise ValueError(f"incomplete eta-ratio figure {figure}")
        cells = {(row["population"], float(row["pt_low"]), float(row["pt_high"]),
                  float(row["eta_low"]), float(row["eta_high"])) for row in rows}
        if len(cells) != len(rows):
            raise ValueError(f"duplicate pT×eta cell in eta-ratio figure {figure}")
    omitted = sum(not row["drawn"] for row in ratios)
    return {
        "eta_ratio_source_reproduction": f"passed exact SF-source and derived ratio/error/status checks for {len(ratios)} pT×eta cells",
        "eta_ratio_diagnostic_counts": "passed five targeted eta-ratio figures, each with combined/e/μ panels",
        "eta_ratio_invalid_masking": f"passed: invalid ratio cells blank; {omitted} invalid cells blanked, all valid/low-support cells shown (low-support grey)",
    }


def full_validation(output: Path, metrics: dict, records: list[dict], source_index: dict,
                    omissions: list[dict], generated: dict) -> None:
    counts = {
        "headline_sf": len(list((output / "headline_sf").glob("*.png"))),
        "region_split": len(list((output / "region_split").rglob("*.png"))),
        "composition": len(list((output / "composition").glob("*.png"))),
        "ratio_summary": len(list((output / "ratio_summary").glob("*.png"))),
        "hard_origin": len(list((output / "hard_origin").glob("*.png"))),
        "diagnostics_eta": len(list((output / "diagnostics_eta").glob("*.png"))),
        "diagnostics_eta_ratio": len(list((output / "diagnostics_eta" / "ratio").glob("*.png"))),
    }
    expected = {"headline_sf": 18, "region_split": 54, "composition": 6,
                "ratio_summary": 9, "hard_origin": 2, "diagnostics_eta": 2, "diagnostics_eta_ratio": 5}
    for family, count in expected.items():
        if counts[family] != count:
            raise ValueError(f"expected {count} {family} PNG figures, found {counts[family]}")
        directory = output / "diagnostics_eta" / "ratio" if family == "diagnostics_eta_ratio" else output / family
        if family == "diagnostics_eta":
            pdfs = list(directory.glob("*.pdf")) if directory.exists() else []
        else:
            pdfs = list(directory.rglob("*.pdf")) if directory.exists() else []
        if len(pdfs) != count:
            raise ValueError(f"expected {count} {family} PDF figures, found {len(pdfs)}")
    if generated != {"headline_sf": 18, "region_split": 54, "composition": 6, "ratio_summary": 9,
                     "hard_origin": 2, "diagnostics_eta": 2, "diagnostics_eta_ratio": 5}:
        raise ValueError(f"figure generator counts disagree with required totals: {generated}")
    metrics["figure_file_counts"] = "; ".join(f"{key}={value} PNG+PDF pairs" for key, value in counts.items())
    metrics["no_analysis_production"] = "CSV-only plotting and validation; no FastFrames, truth extraction, or fit production run"
    check_metrics = validate_primary(records, source_index, 18, 54)
    metrics.update(check_metrics)
    metrics.update(validate_eta_ratio_records(records, source_index))

    validation_rows = [{"check": name, "result": "PASS", "details": value} for name, value in metrics.items()]
    V.write_csv(output / "VALIDATION.csv", validation_rows)
    lines = [
        "Run-3 flavour-origin final_v4 validation",
        f"pT bins: {', '.join(V.PT_LABELS)} GeV",
        f"|eta| bins: {', '.join(f'{lo:.1f}–{hi:.1f}' for lo, hi in ETA)}",
        "Figure counts (PNG and PDF): " + "; ".join(f"{key} {value}" for key, value in counts.items()),
        f"Low-support points omitted for axis range: {sum(r['status'] in WEAK for r in omissions)}; invalid cells left blank: {sum(r['status'] in INVALID for r in omissions)} (see diagnostics_fullrange/OMITTED_PRIMARY_CELLS.csv).",
        "All primary axes are shared across four eta panels and include every VALID SF ± uncertainty.",
        "Invalid cells are blank; plotted raw SFs are read directly from the canonical pT×eta table.",
        "",
        "Checks:",
    ]
    lines.extend(f"- {key}: {value}" for key, value in metrics.items())
    (output / "VALIDATION.txt").write_text("\n".join(lines) + "\n")


def build_all(tables: dict, checks: dict, output: Path) -> None:
    output.mkdir(parents=True, exist_ok=True)
    records: list[dict] = []
    omissions: list[dict] = []
    canonical = checks["canonical"]
    source_index = canonical_index(canonical)
    grid_metrics = validate_cell_grid(canonical)
    composition_names = V.composition_figures(checks, output, records)
    headline_count = 0
    region_count = 0
    for flavour, flavour_label, _ in V.FLAVOURS:
        for rank in V.RANKS:
            headline_figure(source_index, output, records, omissions, flavour, flavour_label, rank)
            headline_count += 1
            for origin in ORIGIN_ORDER:
                region_figure(source_index, output, records, omissions, flavour, flavour_label, rank, origin)
                region_count += 1
    ratio_names = V.ratio_summary(tables["ratios"], output, records)
    hard_names = V.hard_origin_figures(tables, output, records)
    eta_names = V.eta_diagnostics(canonical, output, records)
    eta_ratio_names = eta_ratio_diagnostics(source_index, output, records)

    V.write_csv(output / "PLOTTED_VALUES.csv", records)
    V.write_csv(output / "diagnostics_fullrange" / "OMITTED_PRIMARY_CELLS.csv", omissions)
    metrics = dict(checks["metrics"])
    metrics.update(grid_metrics)
    generated = {
        "headline_sf": headline_count,
        "region_split": region_count,
        "composition": len(composition_names),
        "ratio_summary": len(ratio_names),
        "hard_origin": len(hard_names),
        "diagnostics_eta": len(eta_names),
        "diagnostics_eta_ratio": len(eta_ratio_names),
    }
    full_validation(output, metrics, records, source_index, omissions, generated)
    print("saved " + ", ".join(f"{k}={v}" for k, v in generated.items()) + f" under {output}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, default=RESULTS)
    parser.add_argument("--hard-results", type=Path, default=HARD_RESULTS)
    parser.add_argument("--output", type=Path, default=OUTPUT)
    parser.add_argument("--prototype", action="store_true", help="render only the three requested stress cases")
    args = parser.parse_args()

    V.clean_style()
    tables = V.load_tables(args.results, args.hard_results)
    checks = V.validate_inputs(tables)
    canonical = checks["canonical"]
    grid_metrics = validate_cell_grid(canonical)
    if args.prototype:
        make_prototype(canonical_index(canonical), args.output)
        print("grid: " + "; ".join(f"{k}={v}" for k, v in grid_metrics.items()))
        return
    build_all(tables, checks, args.output)


if __name__ == "__main__":
    main()
