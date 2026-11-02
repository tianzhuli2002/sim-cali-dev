#!/usr/bin/env python3
"""Plot supported q/g transfer and QA tables; this script never opens ROOT."""

from __future__ import annotations

import argparse
import csv
import math
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

from qg_truth_labels import ORIGINS as PARTON_ORIGINS
from qg_binning import ETA_EDGES, PT_EDGES


CAMPAIGN = Path(__file__).resolve().parents[1]
RANK_LABELS = {1: "100–90", 2: "90–85", 3: "85–77", 4: "77–70", 5: "70–65", 6: "65–0"}
ORIGINS = ("inclusive", "uds", "gluon")
SUPPORT_ORIGINS = ("inclusive", *PARTON_ORIGINS)
ORIGIN_MARKERS = {"inclusive": "o", "uds": "s", "gluon": "^"}
ORIGIN_LABELS = {
    "inclusive": "Inclusive truth-light",
    "uds": "UDS candidate",
    "gluon": "Gluon candidate",
    "other": "Other raw IDs",
    "unavailable": "Raw ID −1",
}
TOPOLOGY_COLORS = {"ttbar": "#3D718C", "zll": "#C16B55"}
GENERATOR_LABELS = {"pp8/sherpa": "Powheg+Pythia8 / Sherpa", "mg/sherpa": "MadGraph+Pythia8 / Sherpa", "herwig/sherpa": "Herwig7 / Sherpa"}
ORIGIN_COLORS = {
    "uds": "#6F9A8A",
    "gluon": "#D18B67",
    "other": "#9BA8B1",
    "unavailable": "#9F8BB8",
}


def read_csv(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        raise FileNotFoundError(f"missing aggregate table: {path}")
    with path.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    if not rows:
        raise ValueError(f"empty aggregate table: {path}")
    return rows


def number(row: dict[str, str], key: str) -> float:
    try:
        value = float(row.get(key, ""))
    except (TypeError, ValueError):
        return math.nan
    return value if math.isfinite(value) else math.nan


def style() -> None:
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 10,
        "axes.titlesize": 11,
        "axes.labelsize": 10,
        "xtick.labelsize": 8.5,
        "ytick.labelsize": 9,
        "legend.fontsize": 9,
        "figure.dpi": 140,
        "savefig.dpi": 240,
        "text.color": "#25313A",
        "axes.labelcolor": "#25313A",
        "axes.edgecolor": "#8C969D",
        "xtick.color": "#34414A",
        "ytick.color": "#34414A",
        "axes.spines.top": False,
        "axes.spines.right": False,
    })


def save(fig, output_dir: Path, stem: str) -> None:
    output_dir.mkdir(parents=True, exist_ok=True)
    fig.savefig(output_dir / f"{stem}.png", bbox_inches="tight")
    fig.savefig(output_dir / f"{stem}.pdf", bbox_inches="tight")
    plt.close(fig)


def plot_transfer_figures(rows: list[dict[str, str]], output_dir: Path) -> int:
    transfers = sorted({row["generator_pair"].lower() for row in rows})
    topologies = sorted({row["topology"].lower() for row in rows})
    x = np.arange(len(PT_EDGES) - 2, dtype=float) + 0.5
    pt_labels = [f"{lo}–{hi}" for lo, hi in zip(PT_EDGES[:-2], PT_EDGES[1:-1])]
    n_figures = 0

    for transfer in transfers:
        transfer_rows = [row for row in rows if row["generator_pair"].lower() == transfer]
        for rank in range(1, 7):
            selected = [
                row for row in transfer_rows
                if int(row["rank"]) == rank
                and row["origin"] in ORIGINS
                and float(row["pt_high_GeV"]) <= 400.0
            ]
            if not selected:
                continue
            n_eta = len(ETA_EDGES) - 1
            ncols = 2
            nrows = math.ceil(n_eta / ncols)
            fig, axes = plt.subplots(
                nrows, ncols, figsize=(10.5, 3.1 * nrows), sharex=True,
                constrained_layout=True, squeeze=False,
            )
            axes_flat = axes.ravel()
            active_axes = axes_flat[:n_eta]
            valid_values = []
            for row in selected:
                if row.get("plot_status", row.get("status")) not in (
                    "VALID",
                    "LOW_SUPPORT",
                ):
                    continue
                value, error = number(row, "transfer"), number(row, "transfer_error")
                if math.isfinite(value) and math.isfinite(error):
                    valid_values.extend((value - error, value + error))
            for eta_bin, ax in enumerate(active_axes):
                eta_low, eta_high = ETA_EDGES[eta_bin], ETA_EDGES[eta_bin + 1]
                eta_rows = [
                    row for row in selected
                    if float(row["abs_eta_low"]) == eta_low and float(row["abs_eta_high"]) == eta_high
                ]
                for itop, topology in enumerate(topologies):
                    color = TOPOLOGY_COLORS.get(topology, "#788A96")
                    for iorigin, origin in enumerate(ORIGINS):
                        for support_status in ("VALID", "LOW_SUPPORT"):
                            points = [
                                row for row in eta_rows
                                if row["topology"].lower() == topology
                                and row["origin"] == origin
                                and row.get("plot_status", row.get("status")) == support_status
                                and math.isfinite(number(row, "transfer"))
                                and math.isfinite(number(row, "transfer_error"))
                            ]
                            if not points:
                                continue
                            points.sort(key=lambda row: float(row["pt_low_GeV"]))
                            xs, ys, es = [], [], []
                            for row in points:
                                pt_index = PT_EDGES.index(int(float(row["pt_low_GeV"])))
                                offset = (itop - (len(topologies) - 1) / 2.0) * 0.075 + (iorigin - 1) * 0.025
                                xs.append(x[pt_index] + offset)
                                ys.append(number(row, "transfer"))
                                es.append(number(row, "transfer_error"))
                            ax.errorbar(
                                xs, ys, yerr=es, fmt=ORIGIN_MARKERS[origin], color=color,
                                markerfacecolor=color if support_status == "VALID" else "none",
                                markeredgecolor="#34414A", markeredgewidth=0.55,
                                ecolor=color, elinewidth=1.0, capsize=2.2, markersize=5.6,
                                linestyle="none", zorder=3,
                            )
                ax.axhline(1.0, color="#59656D", linewidth=1.0, linestyle="--", zorder=1)
                ax.set_title(f"|η| {eta_low:.1f}–{eta_high:.1f}", loc="left", pad=7)
                ax.set_xlim(-0.1, 4.1)
                ax.set_xticks(x, pt_labels)
                ax.tick_params(length=0, pad=4)
                ax.grid(axis="y", color="#DCE1E3", linewidth=0.6, zorder=0)
                if eta_bin % ncols == 0:
                    ax.set_ylabel(r"$SF_l$ transfer")
                if eta_bin // ncols == nrows - 1:
                    ax.set_xlabel(r"reconstructed probe $p_T$ [GeV]")
            for ax in axes_flat[n_eta:]:
                ax.set_axis_off()
            if valid_values:
                low, high = min(valid_values), max(valid_values)
                padding = max(0.04, 0.12 * (high - low))
                active_axes[0].set_ylim(low - padding, high + padding)
                for ax in active_axes[1:]:
                    ax.set_ylim(low - padding, high + padding)
            else:
                active_axes[0].text(0.5, 0.5, "No supported cells", transform=active_axes[0].transAxes, ha="center", va="center", color="#59656D")
            topology_handles = [
                Patch(facecolor=TOPOLOGY_COLORS.get(top, "#788A96"), edgecolor="none", label=top)
                for top in topologies
            ]
            origin_handles = [
                Line2D([0], [0], marker=ORIGIN_MARKERS[origin], color="#34414A", markerfacecolor="#F1F3F2", linestyle="none", label=ORIGIN_LABELS[origin])
                for origin in ORIGINS
            ]
            support_handles = [
                Line2D([0], [0], marker="o", color="#34414A", markerfacecolor="#34414A", linestyle="none", label="Valid support"),
                Line2D([0], [0], marker="o", color="#34414A", markerfacecolor="none", linestyle="none", label="Low support"),
            ]
            fig.legend(
                handles=topology_handles + origin_handles + support_handles,
                loc="lower center",
                ncol=4,
                frameon=False,
                bbox_to_anchor=(0.5, -0.15),
            )
            figure_title = GENERATOR_LABELS.get(transfer, transfer)
            fig.suptitle(f"{figure_title} · GN2v01 {RANK_LABELS[rank]}", x=0.04, ha="left", fontsize=12, fontweight="semibold")
            stem = f"{transfer.replace('/', '_')}_P{rank:02d}_transfer"
            save(fig, output_dir, stem)
            n_figures += 1
    return n_figures


def composition_sources(rows: list[dict[str, str]]) -> dict[tuple[str, str], dict]:
    sources: dict[tuple[str, str], dict] = defaultdict(dict)
    for row in rows:
        if int(row["rank"]) != 1 or row["origin"] == "inclusive":
            continue
        coordinate = (
            float(row["pt_low_GeV"]),
            float(row["pt_high_GeV"]),
            float(row["abs_eta_low"]),
            float(row["abs_eta_high"]),
            row["origin"],
        )
        for side, generator_field, fraction_field in (
            ("numerator", "numerator_generator", "numerator_parent_fraction"),
            ("reference", "reference_generator", "reference_parent_fraction"),
        ):
            value = number(row, fraction_field)
            if not math.isfinite(value):
                continue
            key = (row["topology"].lower(), row[generator_field].lower())
            previous = sources[key].get(coordinate)
            if previous is not None and not math.isclose(previous, value, rel_tol=1e-9, abs_tol=1e-10):
                raise ValueError(
                    f"inconsistent parent composition in canonical table for {key}, "
                    f"{coordinate}: {previous} versus {value}"
                )
            sources[key][coordinate] = value
    return sources


def plot_composition(rows: list[dict[str, str]], output_dir: Path) -> None:
    sources = composition_sources(rows)
    categories = PARTON_ORIGINS
    pt_bins = tuple(zip(PT_EDGES[:-2], PT_EDGES[1:-1]))
    pt_centres = np.arange(len(pt_bins), dtype=float) + 0.5
    for topology, generator in sorted(sources):
        source_rows = sources[(topology, generator)]
        if not source_rows:
            continue
        n_eta = len(ETA_EDGES) - 1
        ncols = 2
        nrows = math.ceil(n_eta / ncols)
        fig, axes = plt.subplots(
            nrows, ncols, figsize=(10.3, 3.0 * nrows), sharex=True, sharey=True,
            constrained_layout=True, squeeze=False,
        )
        axes_flat = axes.ravel()
        for eta_bin, ax in enumerate(axes_flat[:n_eta]):
            eta_low, eta_high = ETA_EDGES[eta_bin], ETA_EDGES[eta_bin + 1]
            bottoms = np.zeros(len(pt_bins))
            for ibin, (pt_low, pt_high) in enumerate(pt_bins):
                values = [
                    source_rows.get(
                        (pt_low, pt_high, eta_low, eta_high, category), math.nan
                    )
                    for category in categories
                ]
                if (
                    any(not math.isfinite(value) for value in values)
                    or any(value < 0.0 for value in values)
                    or not math.isclose(sum(values), 1.0, rel_tol=1e-8, abs_tol=1e-8)
                ):
                    ax.text(
                        pt_centres[ibin], 0.5, "signed/unsupported",
                        ha="center", va="center", rotation=90, fontsize=6.7,
                        color="#59656D",
                    )
                    continue
                for category, value in zip(categories, values):
                    ax.bar(
                        pt_centres[ibin], value, width=0.66, bottom=bottoms[ibin],
                        color=ORIGIN_COLORS[category], edgecolor="white",
                        linewidth=0.5, label=category if ibin == 0 else None,
                    )
                    bottoms[ibin] += value
            ax.set_title(f"|η| {eta_low:.1f}–{eta_high:.1f}", loc="left", pad=7)
            ax.set_ylim(0, 1.02)
            ax.set_yticks((0, 0.5, 1.0))
            ax.grid(axis="y", color="#DCE1E3", linewidth=0.6, zorder=0)
            if eta_bin % ncols == 0:
                ax.set_ylabel("selected-probe parent fraction")
            if eta_bin // ncols == nrows - 1:
                ax.set_xticks(
                    pt_centres,
                    [f"{lo}–{hi}" for lo, hi in pt_bins],
                )
                ax.set_xlabel(r"reconstructed probe $p_T$ [GeV]")
        for ax in axes_flat[n_eta:]:
            ax.set_axis_off()
        handles = [
            Patch(facecolor=ORIGIN_COLORS[category], label=ORIGIN_LABELS[category])
            for category in categories
        ]
        fig.legend(
            handles=handles, loc="lower center", ncol=4, frameon=False,
            bbox_to_anchor=(0.5, -0.12),
        )
        fig.suptitle(
            f"{topology} {generator} · selected truth-light parent composition "
            "(candidate mapping)",
            x=0.04, ha="left", fontsize=11.5, fontweight="semibold",
        )
        save(fig, output_dir, f"qg_composition_{topology}_{generator}")


def support_sources(rows: list[dict[str, str]]) -> dict[tuple[str, str], dict]:
    sources: dict[tuple[str, str], dict] = defaultdict(dict)
    for row in rows:
        coordinate = (
            row["origin"],
            int(row["rank"]),
            float(row["pt_low_GeV"]),
            float(row["pt_high_GeV"]),
            float(row["abs_eta_low"]),
            float(row["abs_eta_high"]),
        )
        for side, generator_field, status_field in (
            ("numerator", "numerator_generator", "numerator_support"),
            ("reference", "reference_generator", "denominator_support"),
        ):
            key = (row["topology"].lower(), row[generator_field].lower())
            value = row[status_field]
            previous = sources[key].get(coordinate)
            if previous is not None and previous != value:
                raise ValueError(
                    f"inconsistent support in canonical table for {key}, "
                    f"{coordinate}: {previous} versus {value}"
                )
            sources[key][coordinate] = value
    return sources


def plot_support(rows: list[dict[str, str]], output_dir: Path) -> None:
    sources = support_sources(rows)
    if not sources:
        return
    groups = defaultdict(dict)
    for (topology, generator), cells in sources.items():
        for origin in SUPPORT_ORIGINS:
            for rank in range(1, 7):
                statuses = [
                    status
                    for coordinate, status in cells.items()
                    if coordinate[0] == origin and coordinate[1] == rank
                ]
                if not statuses:
                    continue
                groups[(topology, generator)][(origin, rank)] = (
                    len(statuses),
                    sum(status == "VALID" for status in statuses),
                    statuses,
                )
    labels = sorted(groups)
    fig, axes = plt.subplots(
        1, len(labels), figsize=(max(5.5, 3.2 * len(labels)), 5.0),
        squeeze=False, constrained_layout=True,
    )
    status_colors = {
        "VALID": "#A9D1BF",
        "LOW_SUPPORT": "#F0D58A",
        "ZERO_DENOMINATOR": "#E5A69A",
        "SIGNED_WEIGHT_UNSTABLE": "#C4B2D8",
        "WEIGHT_STABILITY_UNVERIFIED": "#C4B2D8",
    }
    failure_priority = (
        "SIGNED_WEIGHT_UNSTABLE",
        "ZERO_DENOMINATOR",
        "WEIGHT_STABILITY_UNVERIFIED",
        "LOW_SUPPORT",
    )
    origins = SUPPORT_ORIGINS
    for i, label in enumerate(labels):
        topology, generator = label
        ax = axes[0, i]
        for iy, origin in enumerate(origins):
            for rank in range(1, 7):
                cell = groups[label].get((origin, rank))
                if cell is None:
                    continue
                total, valid, statuses = cell
                status = (
                    "VALID"
                    if valid == total
                    else next(
                        candidate
                        for candidate in failure_priority
                        if candidate in statuses
                    )
                )
                ax.add_patch(
                    plt.Rectangle(
                        (rank - 1, iy), 1, 1,
                        facecolor=status_colors[status],
                        edgecolor="white", linewidth=1,
                    )
                )
                ax.text(
                    rank - 0.5, iy + 0.5, f"{valid}/{total}",
                    ha="center", va="center", fontsize=7.6, color="#263238",
                )
        ax.set_xlim(0, 6)
        ax.set_ylim(len(origins), 0)
        ax.set_xticks(
            np.arange(6) + 0.5,
            [RANK_LABELS[r] for r in range(1, 7)],
            rotation=30, ha="right",
        )
        ax.set_yticks(
            np.arange(len(origins)) + 0.5,
            [ORIGIN_LABELS.get(origin, origin) for origin in origins],
        )
        ax.set_title(f"{topology} · {generator}", loc="left")
        ax.set_xlabel("exclusive PCBT interval")
    status_labels = {
        "VALID": "valid",
        "LOW_SUPPORT": "low support",
        "ZERO_DENOMINATOR": "zero denominator",
        "SIGNED_WEIGHT_UNSTABLE": "signed unstable",
        "WEIGHT_STABILITY_UNVERIFIED": "weight stability unverified",
    }
    handles = [
        Patch(facecolor=color, label=status_labels[status])
        for status, color in status_colors.items()
    ]
    fig.legend(
        handles=handles, loc="lower center", ncol=5, frameon=False,
        bbox_to_anchor=(0.5, -0.13),
    )
    fig.suptitle(
        "Supported pT×|η| cells / requested cells",
        x=0.04, ha="left", fontsize=12, fontweight="semibold",
    )
    save(fig, output_dir, "qg_support_overview")


def plot_recomposition(rows: list[dict[str, str]], output_dir: Path) -> None:
    efficiency_groups = defaultdict(list)
    transfer_groups = defaultdict(list)
    for row in rows:
        topology = row["topology"].lower()
        for side, generator_field, diff_field in (
            ("numerator", "numerator_generator", "numerator_recomposition_abs_diff"),
            ("reference", "reference_generator", "reference_recomposition_abs_diff"),
        ):
            value = number(row, diff_field)
            if math.isfinite(value):
                efficiency_groups[(topology, row[generator_field].lower())].append(value)
        transfer_diff = number(row, "inclusive_transfer_recomposition_abs_diff")
        if math.isfinite(transfer_diff):
            transfer_groups[(topology, row["generator_pair"])].append(transfer_diff)
    if not efficiency_groups and not transfer_groups:
        return
    fig, axes = plt.subplots(1, 2, figsize=(10.0, 3.8), constrained_layout=True)
    for ax, groups, title, ylabel in (
        (
            axes[0],
            efficiency_groups,
            "Inclusive efficiency closure",
            "max |direct − recomposed efficiency|",
        ),
        (
            axes[1],
            transfer_groups,
            "Inclusive generator-transfer closure",
            "max |direct − recomposed transfer|",
        ),
    ):
        labels = sorted(groups)
        values = [
            max(groups[label], default=0.0)
            for label in labels
        ]
        ax.bar(
            np.arange(len(labels)), values,
            color="#8FB5A6", edgecolor="white", width=0.62,
        )
        ax.axhline(1e-10, color="#59656D", linewidth=0.8, linestyle="--")
        ax.set_xticks(
            np.arange(len(labels)),
            [f"{topology} {generator}" for topology, generator in labels],
            rotation=30, ha="right",
        )
        largest = max(values, default=0.0)
        ax.set_ylim(0.0, max(1e-15, largest * 1.2))
        ax.set_ylabel(ylabel)
        ax.set_title(title, loc="left", fontweight="semibold")
        ax.grid(axis="y", color="#DCE1E3", linewidth=0.6)
    save(fig, output_dir, "recomposition_closure")


def plot_counterfactuals(rows: list[dict[str, str]], output_dir: Path) -> int:
    n_figures = 0
    pt_bins = tuple(zip(PT_EDGES[:-2], PT_EDGES[1:-1]))
    x = np.arange(len(pt_bins), dtype=float) + 0.5
    labels = [f"{low}–{high}" for low, high in pt_bins]
    series = (
        ("transfer", "transfer_error", "plot_status", "Observed", "o", "#3D718C"),
        ("composition_only_transfer_sf", None, "composition_only_status", "Composition only", "s", "#6F9A8A"),
        ("fixed_composition_response_transfer_sf", None, "fixed_composition_response_status", "Fixed-mixture response", "^", "#D18B67"),
    )
    for pair in sorted({row["generator_pair"].lower() for row in rows}):
        for rank in (1, 6):
            selected = [
                row for row in rows
                if row["origin"] == "inclusive"
                and row["generator_pair"].lower() == pair
                and int(row["rank"]) == rank
                and float(row["pt_high_GeV"]) <= 400.0
            ]
            if not selected:
                continue
            fig, axes = plt.subplots(
                2, 2, figsize=(10.2, 6.0), sharex=True,
                constrained_layout=True, squeeze=False,
            )
            values_for_range = []
            for row in selected:
                for value_key, error_key, status_key, _, _, _ in series:
                    value = number(row, value_key)
                    error = number(row, error_key) if error_key else math.nan
                    if math.isfinite(value) and row.get(status_key) in ("VALID", "LOW_SUPPORT"):
                        values_for_range.extend(
                            (value - error, value + error)
                            if math.isfinite(error)
                            else (value,)
                        )
            for eta_bin, ax in enumerate(axes.ravel()):
                eta_low, eta_high = ETA_EDGES[eta_bin], ETA_EDGES[eta_bin + 1]
                eta_rows = [
                    row for row in selected
                    if float(row["abs_eta_low"]) == eta_low
                    and float(row["abs_eta_high"]) == eta_high
                ]
                for iseries, (value_key, error_key, status_key, label, marker, color) in enumerate(series):
                    for row in eta_rows:
                        status = row.get(status_key, "INVALID")
                        value = number(row, value_key)
                        error = number(row, error_key) if error_key else math.nan
                        if status not in ("VALID", "LOW_SUPPORT") or not math.isfinite(value):
                            continue
                        pt_index = PT_EDGES.index(int(float(row["pt_low_GeV"])))
                        xpos = x[pt_index] + (iseries - 1) * 0.12
                        ax.errorbar(
                            [xpos], [value],
                            yerr=[error] if math.isfinite(error) else None,
                            fmt=marker, color=color,
                            markerfacecolor=color if status == "VALID" else "none",
                            markeredgecolor="#34414A", markeredgewidth=0.55,
                            ecolor=color, elinewidth=1.0, capsize=2.0, markersize=5.5,
                            linestyle="none", label=label if eta_bin == 0 else None,
                            zorder=3,
                        )
                ax.axhline(1.0, color="#59656D", linewidth=1.0, linestyle="--", zorder=1)
                ax.set_title(f"|η| {eta_low:.1f}–{eta_high:.1f}", loc="left", pad=7)
                ax.set_xlim(-0.1, 4.1)
                ax.set_xticks(x, labels)
                ax.tick_params(length=0, pad=4)
                ax.grid(axis="y", color="#DCE1E3", linewidth=0.6, zorder=0)
                if eta_bin % 2 == 0:
                    ax.set_ylabel("inclusive transfer")
                if eta_bin >= 2:
                    ax.set_xlabel(r"reconstructed probe $p_T$ [GeV]")
            if values_for_range:
                low, high = min(values_for_range), max(values_for_range)
                padding = max(0.04, 0.12 * (high - low))
                for ax in axes.ravel():
                    ax.set_ylim(low - padding, high + padding)
            fig.legend(
                handles=[
                    Line2D([0], [0], marker=marker, color=color, markerfacecolor=color,
                           markeredgecolor="#34414A", linestyle="none", label=label)
                    for _, _, _, label, marker, color in series
                ] + [
                    Line2D([0], [0], marker="o", color="#34414A", markerfacecolor="#34414A",
                           linestyle="none", label="Valid support"),
                    Line2D([0], [0], marker="o", color="#34414A", markerfacecolor="none",
                           linestyle="none", label="Low support"),
                ],
                loc="lower center", ncol=3, frameon=False,
                bbox_to_anchor=(0.5, -0.12),
            )
            pair_title = GENERATOR_LABELS.get(pair, pair)
            fig.suptitle(
                f"{pair_title} · GN2v01 P{rank:02d} {RANK_LABELS[rank]} counterfactuals",
                x=0.04, ha="left", fontsize=11.5, fontweight="semibold",
            )
            stem = f"{pair.replace('/', '_')}_P{rank:02d}_counterfactuals"
            save(fig, output_dir, stem)
            n_figures += 1
    return n_figures


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", type=Path, default=CAMPAIGN / "results")
    parser.add_argument("--plot-dir", type=Path, default=CAMPAIGN / "results" / "plots")
    args = parser.parse_args()
    style()
    canonical_rows = read_csv(args.data_dir / "SF_TABLE.csv")
    n = plot_transfer_figures(canonical_rows, args.plot_dir / "transfers")
    plot_composition(canonical_rows, args.plot_dir / "composition")
    plot_support(canonical_rows, args.plot_dir / "support")
    plot_recomposition(canonical_rows, args.plot_dir / "closure")
    n_counterfactual = plot_counterfactuals(
        canonical_rows, args.plot_dir / "counterfactuals"
    )
    print(
        f"Wrote {n} per-WP transfer figures, {n_counterfactual} headline "
        f"counterfactual figures, and composition/support/closure QA to {args.plot_dir}"
    )


if __name__ == "__main__":
    main()
