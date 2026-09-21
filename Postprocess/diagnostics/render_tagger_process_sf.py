#!/usr/bin/env python3
"""Render the compact tagger/process truth-SF diagnostic tables."""

from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


INTERVAL_ORDER = ("100-90", "90-85", "85-77", "77-70", "70-65", "65-0")
PT_ORDER = ((20, 40), (40, 60), (60, 140), (140, 400))
FLAVOUR_COLOURS = {"light": "#1f77b4", "charm": "#d62728", "bottom": "#2ca02c"}
TAGGER_COLOURS = {"GN2v01": "#1f77b4", "GN2Flip": "#ff7f0e"}
PROBE_COLOURS = {
    "Zll direct": "#1f77b4",
    "ttbar bLep": "#d62728",
    "ttbar W": "#2ca02c",
}


def _read(path):
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle))


def _float(row, key):
    value = row.get(key, "")
    if value in ("", "nan", "NaN"):
        return math.nan
    return float(value)


def _save(fig, path):
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.tight_layout()
    fig.savefig(path, dpi=170)
    fig.savefig(path.with_suffix(".pdf"))
    plt.close(fig)


def _error(row, key):
    value = _float(row, key)
    return value if math.isfinite(value) and value >= 0.0 else None


def _pt_index(row):
    point = (int(float(row["pt_low"])), int(float(row["pt_high"])))
    return PT_ORDER.index(point)


def _absolute_tagger_panels(rows, out):
    """Plot absolute Zll truth SFs for each flavour and physical tagger.

    The panels keep the physical PCBT interval explicit.  The input rows are
    the canonical truth-reference points, not fitted data/MC scale factors.
    """
    rows = [
        row for row in rows
        if row["process"] == "zll"
        and row["probe"] == "zll"
        and row["physical_tagger"] in TAGGER_COLOURS
    ]
    for flavour in ("light", "charm", "bottom"):
        fig, axes = plt.subplots(2, 3, figsize=(13.0, 7.0), sharex=True)
        axes = np.asarray(axes).reshape(2, 3)
        selected = [row for row in rows if row["flavour"] == flavour]
        for index, interval in enumerate(INTERVAL_ORDER):
            axis = axes.flat[index]
            for tagger in ("GN2v01", "GN2Flip"):
                subset = sorted(
                    [
                        row for row in selected
                        if row["pcbt_interval"] == interval
                        and row["physical_tagger"] == tagger
                    ],
                    key=lambda row: int(float(row["pt_low"])),
                )
                if not subset:
                    continue
                x = [_pt_index(row) for row in subset]
                y = [_float(row, "truth_sf") for row in subset]
                errors = [_error(row, "truth_sf_error") for row in subset]
                if all(error is not None for error in errors):
                    axis.errorbar(
                        x, y, yerr=errors, fmt="o-", capsize=2,
                        color=TAGGER_COLOURS[tagger], label=tagger,
                    )
                else:
                    axis.plot(x, y, "o-", color=TAGGER_COLOURS[tagger], label=tagger)
            axis.axhline(1.0, color="black", linewidth=0.8, alpha=0.55)
            axis.set_title(f"PCBT {interval}")
            axis.set_xticks(range(len(PT_ORDER)), [f"{lo}-{hi}" for lo, hi in PT_ORDER])
            axis.grid(alpha=0.2)
        for axis in axes[-1]:
            axis.set_xlabel("jet pT [GeV]")
        for axis in axes[:, 0]:
            axis.set_ylabel("truth-reference SF")
        axes.flat[-1].legend(frameon=False, fontsize=8, loc="best")
        fig.suptitle(
            f"Zll {flavour}: physical GN2v01 versus GN2Flip truth-reference SF\n"
            "MadGraph/Sherpa generator variation; same selected Zll probe population"
        )
        _save(fig, out / f"zll_truth_sf_direct_vs_flip_{flavour}")


def _tagger_transfer_by_flavour(rows, out):
    """Plot direct/Flip transfer central values for every flavour.

    The shared-jet covariance is not stored in the aggregate truth table, so
    these panels deliberately do not draw fabricated transfer error bars.
    """
    for flavour in ("light", "charm", "bottom"):
        selected = [row for row in rows if row["flavour"] == flavour]
        fig, axes = plt.subplots(2, 3, figsize=(13.0, 7.0), sharex=True)
        axes = np.asarray(axes).reshape(2, 3)
        for index, interval in enumerate(INTERVAL_ORDER):
            axis = axes.flat[index]
            subset = sorted(
                [row for row in selected if row["pcbt_interval"] == interval],
                key=lambda row: int(float(row["pt_low"])),
            )
            if subset:
                axis.plot(
                    [_pt_index(row) for row in subset],
                    [_float(row, "transfer") for row in subset],
                    "o-", color=FLAVOUR_COLOURS[flavour],
                )
            axis.axhline(1.0, color="black", linewidth=0.8, alpha=0.55)
            axis.set_title(f"PCBT {interval}")
            axis.set_xticks(range(len(PT_ORDER)), [f"{lo}-{hi}" for lo, hi in PT_ORDER])
            axis.grid(alpha=0.2)
        for axis in axes[-1]:
            axis.set_xlabel("jet pT [GeV]")
        for axis in axes[:, 0]:
            axis.set_ylabel("GN2Flip / GN2v01 truth SF")
        fig.suptitle(
            f"Zll {flavour}: GN2Flip / GN2v01 truth-SF transfer\n"
            "central values only; shared-jet covariance unavailable"
        )
        _save(fig, out / f"flip_over_direct_{flavour}")

    light = [row for row in rows if row["flavour"] == "light" and row["pcbt_interval"] == "65-0"]
    light.sort(key=lambda row: int(float(row["pt_low"])))
    fig, axis = plt.subplots(figsize=(7.0, 4.4))
    axis.plot(range(len(light)), [_float(row, "transfer") for row in light], "o-", color=FLAVOUR_COLOURS["light"])
    axis.axhline(1.0, color="black", linewidth=0.9, alpha=0.6)
    axis.set_xticks(range(len(light)), [f"{row['pt_low']}-{row['pt_high']}" for row in light])
    axis.set_xlabel("jet pT [GeV]")
    axis.set_ylabel("GN2Flip / GN2v01 truth SF")
    axis.set_title("Zll light transfer: physical PCBT65\ncentral values only; no shared-jet covariance")
    axis.grid(alpha=0.2)
    _save(fig, out / "flip_over_direct_light_pcbt65")


def _absolute_process_panels(rows, out):
    """Plot direct-GN2v01 truth SFs for Zll, bLep and W probes."""
    selected = [row for row in rows if row["physical_tagger"] == "GN2v01"]
    for flavour in ("light", "charm", "bottom"):
        fig, axes = plt.subplots(2, 3, figsize=(13.0, 7.0), sharex=True)
        axes = np.asarray(axes).reshape(2, 3)
        for index, interval in enumerate(INTERVAL_ORDER):
            axis = axes.flat[index]
            for label, process, probe in (
                ("Zll direct", "zll", "zll"),
                ("ttbar bLep", "ttbar", "bLep"),
                ("ttbar W", "ttbar", "W"),
            ):
                subset = sorted(
                    [
                        row for row in selected
                        if row["flavour"] == flavour
                        and row["pcbt_interval"] == interval
                        and row["process"] == process
                        and row["probe"] == probe
                    ],
                    key=lambda row: int(float(row["pt_low"])),
                )
                if not subset:
                    continue
                x = [_pt_index(row) for row in subset]
                y = [_float(row, "truth_sf") for row in subset]
                errors = [_error(row, "truth_sf_error") for row in subset]
                if all(error is not None for error in errors):
                    axis.errorbar(
                        x, y, yerr=errors, fmt="o-", capsize=2,
                        color=PROBE_COLOURS[label], label=label,
                    )
                else:
                    axis.plot(x, y, "o-", color=PROBE_COLOURS[label], label=label)
            axis.axhline(1.0, color="black", linewidth=0.8, alpha=0.55)
            axis.set_title(f"PCBT {interval}")
            axis.set_xticks(range(len(PT_ORDER)), [f"{lo}-{hi}" for lo, hi in PT_ORDER])
            axis.grid(alpha=0.2)
        for axis in axes[-1]:
            axis.set_xlabel("jet pT [GeV]")
        for axis in axes[:, 0]:
            axis.set_ylabel("truth-reference SF")
        axes.flat[-1].legend(frameon=False, fontsize=8, loc="best")
        fig.suptitle(
            f"GN2v01 truth-reference SF by calibration probe: {flavour}\n"
            "ttbar Herwig/nominal versus Zll MadGraph/Sherpa; populations remain distinct"
        )
        _save(fig, out / f"gn2v01_truth_sf_across_probes_{flavour}")


def _direct_flip_scatter(rows, out):
    rows = [r for r in rows if r["process"] == "zll" and r["physical_tagger"] in {"GN2v01", "GN2Flip"}]
    grouped = {}
    for row in rows:
        key = (row["flavour"], row["pcbt_interval"], row["pt_low"], row["pt_high"])
        grouped.setdefault(key, {})[row["physical_tagger"]] = row
    fig, axes = plt.subplots(1, 3, figsize=(12, 4.0), sharex=False, sharey=False)
    for axis, flavour in zip(axes, ("light", "charm", "bottom")):
        points = [v for k, v in grouped.items() if k[0] == flavour and {"GN2v01", "GN2Flip"}.issubset(v)]
        x = [_float(v["GN2v01"], "truth_sf") for v in points]
        y = [_float(v["GN2Flip"], "truth_sf") for v in points]
        axis.scatter(x, y, c=FLAVOUR_COLOURS[flavour], s=24)
        if x and y:
            lo, hi = min(x + y) * 0.98, max(x + y) * 1.02
            axis.plot([lo, hi], [lo, hi], "k--", linewidth=0.9)
            axis.set_xlim(lo, hi); axis.set_ylim(lo, hi)
        axis.set_title(flavour)
        axis.set_xlabel("GN2v01 truth SF")
        axis.grid(alpha=0.2)
    axes[0].set_ylabel("GN2Flip truth SF")
    fig.suptitle("Zll truth-reference SF: physical GN2v01 versus GN2Flip")
    _save(fig, out / "gn2flip_vs_gn2v01_truth_sf")


def _tagger_transfer(rows, out):
    rows = [r for r in rows if r["flavour"] == "light"]
    fig, axis = plt.subplots(figsize=(9.2, 5.0))
    x = np.arange(len(PT_ORDER))
    for interval in INTERVAL_ORDER:
        subset = [r for r in rows if r["pcbt_interval"] == interval]
        subset.sort(key=lambda r: int(r["pt_low"]))
        if not subset:
            continue
        values = [_float(r, "transfer") for r in subset]
        axis.plot(x[:len(values)], values, "o-", label=interval)
    axis.axhline(1.0, color="black", linewidth=0.9)
    axis.set_xticks(x, [f"{lo}-{hi}" for lo, hi in PT_ORDER])
    axis.set_xlabel("common pT bin [GeV]")
    axis.set_ylabel("SF light: GN2Flip / GN2v01")
    axis.set_title("Zll physical-tagger transfer; central values only (shared jets)")
    axis.grid(alpha=0.2); axis.legend(ncol=3, fontsize=8, frameon=False)
    _save(fig, out / "flip_over_direct_light")

    subset = [r for r in rows if r["pcbt_interval"] == "65-0"]
    subset.sort(key=lambda r: int(r["pt_low"]))
    fig, axis = plt.subplots(figsize=(7.0, 4.4))
    axis.plot(np.arange(len(subset)), [_float(r, "transfer") for r in subset], "o-")
    axis.axhline(1.0, color="black", linewidth=0.9)
    axis.set_xticks(np.arange(len(subset)), [f"{r['pt_low']}-{r['pt_high']}" for r in subset])
    axis.set_xlabel("common pT bin [GeV]"); axis.set_ylabel("GN2Flip / GN2v01")
    axis.set_title("Zll light transfer: PCBT65")
    axis.grid(alpha=0.2)
    _save(fig, out / "flip_over_direct_light_pcbt65")


def _process_transfer(rows, out):
    flavours = ("light", "charm", "bottom")
    for flavour in flavours:
        fig, axes = plt.subplots(1, 2, figsize=(11, 4.2), sharey=True)
        for axis, probe in zip(axes, ("bLep", "W")):
            subset = [r for r in rows if r["flavour"] == flavour and r["probe_numerator"] == probe]
            for interval in INTERVAL_ORDER:
                values = [r for r in subset if r["pcbt_interval"] == interval]
                values.sort(key=lambda r: int(r["pt_low"]))
                if not values:
                    continue
                x = np.arange(len(values))
                y = [_float(r, "transfer") for r in values]
                yerr = [_float(r, "transfer_error") for r in values]
                axis.errorbar(x, y, yerr=yerr, fmt="o-", label=interval)
            axis.axhline(1.0, color="black", linewidth=0.8)
            axis.set_title(probe)
            axis.set_xticks(np.arange(len(PT_ORDER)), [f"{lo}-{hi}" for lo, hi in PT_ORDER])
            axis.set_xlabel("common pT [GeV]"); axis.grid(alpha=0.2)
            axis.legend(ncol=2, fontsize=7, frameon=False)
        axes[0].set_ylabel("ttbar / Zll truth-reference SF")
        fig.suptitle(f"Process transfer for {flavour}: Herwig/nominal vs MadGraph/Sherpa")
        _save(fig, out / f"ttbar_over_zll_{flavour}")


def _heatmap(rows, out):
    for title, selected, name in (
        ("GN2Flip / GN2v01 light transfer", [r for r in rows if r["flavour"] == "light"], "flip_over_direct_heatmap_light"),
    ):
        matrix = np.full((len(INTERVAL_ORDER), len(PT_ORDER)), np.nan)
        for row in selected:
            i = INTERVAL_ORDER.index(row["pcbt_interval"])
            j = next(index for index, pt in enumerate(PT_ORDER) if pt == (int(row["pt_low"]), int(row["pt_high"])))
            matrix[i, j] = _float(row, "transfer")
        fig, axis = plt.subplots(figsize=(7.0, 5.2))
        image = axis.imshow(matrix, vmin=0.8, vmax=1.2, cmap="coolwarm", aspect="auto")
        axis.set(xticks=np.arange(len(PT_ORDER)), xticklabels=[f"{lo}-{hi}" for lo, hi in PT_ORDER],
                 yticks=np.arange(len(INTERVAL_ORDER)), yticklabels=INTERVAL_ORDER,
                 xlabel="common pT [GeV]", ylabel="physical PCBT interval", title=title)
        for i in range(matrix.shape[0]):
            for j in range(matrix.shape[1]):
                if math.isfinite(matrix[i, j]):
                    axis.text(j, i, f"{matrix[i,j]:.3f}", ha="center", va="center", fontsize=8)
        fig.colorbar(image, ax=axis, label="transfer")
        _save(fig, out / name)


def _combined_fit_vs_process_truth(points, combined_path, out):
    """Show one corrected combined fit against topology-specific references.

    The ttbar bLep and W references remain separate series.  They are not
    averaged into an artificial single ttbar truth point, because they probe
    different selected jet populations.
    """
    combined = _read(combined_path)
    fit_rows = {
        (row["flavour"], row["WP"], int(float(row["pT_low"])), int(float(row["pT_high"]))): row
        for row in combined
        if row.get("closure_class") == "fitted"
    }
    truth = {}
    for row in points:
        key = (
            row["flavour"], row["pcbt_wp"],
            int(row["pt_low"]), int(row["pt_high"]),
        )
        truth.setdefault(key, {})[(row["process"], row["probe"])] = row

    labels = ("light", "charm", "bottom")
    fit_to_label = {"l": "light", "c": "charm", "b": "bottom"}
    fig, axes = plt.subplots(1, 3, figsize=(15.0, 5.0), sharey=False)
    for axis, flavour in zip(axes, labels):
        keys = [key for key in fit_rows if key[0] == {"light": "l", "charm": "c", "bottom": "b"}[flavour]]
        keys.sort(key=lambda key: (int(key[1]), key[2]))
        x = np.arange(len(keys))
        fit_values = [_float(fit_rows[key], "SF_fit") for key in keys]
        fit_errors = [_float(fit_rows[key], "SF_fit_error") for key in keys]
        axis.errorbar(x, fit_values, yerr=fit_errors, fmt="o", color="black", label="combined fit")
        for label, probe, colour, marker in (
            ("Zll direct", "zll", "#1f77b4", "s"),
            ("ttbar bLep", "bLep", "#d62728", "^"),
            ("ttbar W", "W", "#2ca02c", "v"),
        ):
            values = []
            errors = []
            positions = []
            for position, key in enumerate(keys):
                row = truth.get((fit_to_label[key[0]], key[1], key[2], key[3]), {}).get(("zll" if probe == "zll" else "ttbar", probe))
                if row is None:
                    continue
                positions.append(position)
                values.append(_float(row, "truth_sf"))
                errors.append(_float(row, "truth_sf_error"))
            if values:
                axis.errorbar(positions, values, yerr=errors, fmt=marker, linestyle="none", color=colour, label=label)
        axis.axhline(1.0, color="black", linewidth=0.8, alpha=0.55)
        axis.set_title(flavour)
        axis.set_xticks(x, [f"{key[1]}\n{key[2]}-{key[3]}" for key in keys], rotation=55, ha="right", fontsize=7)
        axis.set_xlabel("physical PCBT / common pT")
        axis.grid(alpha=0.2)
    axes[0].set_ylabel("truth-reference SF / fitted SF")
    axes[-1].legend(fontsize=8, frameon=False, loc="best")
    fig.suptitle("Corrected combined C0 versus topology-specific truth references\nHerwig/nominal ttbar and MadGraph/Sherpa Zll stress tests")
    _save(fig, out / "combined_fit_vs_process_truth")


def render(args):
    root = args.input
    plots = args.output / "plots"
    rows = _read(root / "tagger_process_sf_points.csv")
    tagger = _read(root / "tagger_sf_transfer.csv")
    process = _read(root / "process_sf_transfer.csv")
    _direct_flip_scatter(rows, plots)
    _tagger_transfer(tagger, plots)
    _absolute_tagger_panels(rows, plots)
    _tagger_transfer_by_flavour(tagger, plots)
    _absolute_process_panels(rows, plots)
    _process_transfer(process, plots)
    _heatmap(tagger, plots)
    if args.combined_sf_points is not None:
        _combined_fit_vs_process_truth(rows, args.combined_sf_points, plots)
    print(f"wrote plots to {plots}")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--combined-sf-points", type=Path)
    args = parser.parse_args(argv)
    render(args)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
