#!/usr/bin/env python3
"""Batch plotting for all flavour-fraction histograms in a ROOT file."""
from __future__ import annotations

import argparse
from pathlib import Path
import re

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


COLOURS = {"light": "#1f77b4", "uds": "#1f77b4", "charm": "#ff7f0e", "c": "#ff7f0e", "bottom": "#d62728", "b": "#d62728"}


def _root():
    try:
        import ROOT  # type: ignore
    except ImportError as exc:
        raise RuntimeError("PyROOT is required to plot flavour fractions") from exc
    ROOT.gROOT.SetBatch(True)
    return ROOT


def list_histograms(root_path: Path) -> list[str]:
    ROOT = _root()
    root_file = ROOT.TFile.Open(str(root_path))
    if not root_file or root_file.IsZombie():
        raise RuntimeError(f"Cannot open ROOT file: {root_path}")
    names = []
    try:
        for key in root_file.GetListOfKeys() or []:
            obj = key.ReadObj()
            if obj.InheritsFrom("TH1"):
                names.append(key.GetName())
    finally:
        root_file.Close()
    return sorted(names)


def extract_histogram(root_path: Path, hist_name: str) -> tuple[list[str], np.ndarray, np.ndarray, str]:
    ROOT = _root()
    root_file = ROOT.TFile.Open(str(root_path))
    if not root_file or root_file.IsZombie():
        raise RuntimeError(f"Cannot open ROOT file: {root_path}")
    try:
        hist = root_file.Get(hist_name)
        if not hist or not hist.InheritsFrom("TH1"):
            raise RuntimeError(f"Histogram {hist_name!r} not found in {root_path}")
        labels = [hist.GetXaxis().GetBinLabel(index) or f"bin {index}" for index in range(1, hist.GetNbinsX() + 1)]
        values = np.asarray([hist.GetBinContent(index) for index in range(1, hist.GetNbinsX() + 1)], dtype=float)
        errors = np.asarray([hist.GetBinError(index) for index in range(1, hist.GetNbinsX() + 1)], dtype=float)
        title = hist.GetTitle() or hist_name
    finally:
        root_file.Close()
    if not np.all(np.isfinite(values)) or not np.all(np.isfinite(errors)):
        raise RuntimeError(f"Histogram {hist_name!r} has non-finite values")
    return labels, values, errors, title


def _label(label: str) -> str:
    return label.replace("_", " ").replace("jet1 ", "").strip()


def _colour(label: str) -> str:
    return COLOURS.get(label.split("_")[-1].lower(), "#7f7f7f")


def _title(hist_title: str, labels: list[str], values: np.ndarray) -> str:
    cleaned = hist_title.strip()
    if cleaned and cleaned.lower() not in {"flavour fractions", "flavor fractions"}:
        return cleaned
    return f"Flavour fractions (sum = {float(values.sum()):.3g})"


def _save(fig, stem: Path, formats: tuple[str, ...]) -> None:
    fig.tight_layout()
    for fmt in formats:
        fig.savefig(stem.with_suffix("." + fmt), dpi=200)
    plt.close(fig)


def plot_histogram(labels: list[str], values: np.ndarray, errors: np.ndarray, title: str, stem: Path, formats: tuple[str, ...]) -> None:
    clean = [_label(label) for label in labels]
    colours = [_colour(label) for label in labels]
    positions = np.arange(len(labels))
    ymax = max(float(np.max(values + errors)) if len(values) else 0.0, 1.0)
    fig, axis = plt.subplots(figsize=(max(7.0, 1.3 * len(labels)), 5.0))
    bars = axis.bar(positions, values, yerr=errors, capsize=3, color=colours, edgecolor="black")
    axis.set_xticks(positions, clean, rotation=20 if len(clean) > 4 else 0, ha="right" if len(clean) > 4 else "center")
    axis.set_ylabel("Fraction [%]")
    axis.set_ylim(0.0, 1.2 * ymax)
    axis.set_title(title)
    for bar, value, error in zip(bars, values, errors):
        axis.text(bar.get_x() + bar.get_width() / 2, max(value, 0) + 0.02 * ymax, f"{value:.2g} +/- {error:.2g}", ha="center", va="bottom", fontsize=8)
    _save(fig, stem.with_name(stem.name + "_bar"), formats)
    groups: dict[str, list[int]] = {}
    for index, label in enumerate(labels):
        group = label.rsplit("_", 1)[0] if "_" in label else "fractions"
        groups.setdefault(group, []).append(index)
    nonempty = [
        (group, indices) for group, indices in groups.items()
        if float(np.clip(values[indices], 0.0, None).sum()) > 0.0
    ]
    if not nonempty:
        return
    fig, axes = plt.subplots(1, len(nonempty), figsize=(7 * len(nonempty), 6), squeeze=False)
    for axis, (group, indices) in zip(axes[0], nonempty):
        positive = np.clip(values[indices], 0.0, None)
        axis.pie(
            positive,
            labels=[clean[index].split()[-1] for index in indices],
            autopct="%.1f%%",
            startangle=90,
            colors=[colours[index] for index in indices],
            wedgeprops={"edgecolor": "black"},
        )
        axis.set_title(_label(group))
    fig.suptitle(title)
    _save(fig, stem.with_name(stem.name + "_pie"), formats)


def _safe_stem(name: str) -> str:
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", name).strip("_")


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description="Plot flavour fractions from a ROOT output file.")
    parser.add_argument("--input", required=True, help="Flavour-fraction ROOT file")
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--hist-name", action="append", default=[])
    parser.add_argument("--all", action="store_true", help="Plot every TH1 in the ROOT file.")
    parser.add_argument("--formats", nargs="+", choices=("png", "pdf"), default=("png", "pdf"))
    args = parser.parse_args(argv)
    source = Path(args.input)
    if not source.is_file():
        raise FileNotFoundError(f"Configured flavour-fraction ROOT file does not exist: {source}")
    names = args.hist_name or (list_histograms(source) if args.all else [])
    if not names:
        raise RuntimeError("No histograms selected; use --all or --hist-name")
    destination = Path(args.output_dir)
    destination.mkdir(parents=True, exist_ok=True)
    for name in names:
        labels, values, errors, title = extract_histogram(source, name)
        if len(labels) == 0:
            print(f"WARNING: skipping empty histogram {name}")
            continue
        plot_histogram(labels, values, errors, _title(title, labels, values), destination / _safe_stem(name), tuple(args.formats))
    print(f"Wrote flavour-fraction plots to {destination}")


if __name__ == "__main__":
    main()
