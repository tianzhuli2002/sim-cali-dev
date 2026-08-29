"""Small ROOT-histogram helpers shared by the physics diagnostics."""

from __future__ import annotations

import csv
import json
import math
from pathlib import Path
from typing import Any


def open_root(path: Path):
    try:
        import ROOT  # type: ignore
    except ImportError as exc:  # pragma: no cover - depends on ATLAS runtime
        raise RuntimeError("PyROOT is required for physics diagnostics") from exc
    handle = ROOT.TFile.Open(str(path), "READ")
    if not handle or handle.IsZombie() or handle.TestBit(ROOT.TFile.kRecovered):
        raise RuntimeError(f"Cannot open ROOT diagnostic input: {path}")
    return handle


def require_object(handle, path: str, *, required: bool = True):
    obj = handle.Get(path)
    if required and not obj:
        raise RuntimeError(f"Missing exact diagnostic object {path} in {handle.GetName()}")
    return obj


def effective_entries(sumw: float, sumw2: float) -> float:
    return sumw * sumw / sumw2 if sumw2 > 0.0 else 0.0


def safe_ratio(numerator: float, denominator: float) -> float | None:
    return numerator / denominator if denominator != 0.0 else None


def histogram_stats(hist) -> dict[str, Any]:
    if not hist or not hist.InheritsFrom("TH1"):
        raise RuntimeError(f"Expected TH1 diagnostic object, got {hist}")
    variances = []
    finite = True
    negative = 0
    empty = 0
    for cell in range(int(hist.GetNcells())):
        value = float(hist.GetBinContent(cell))
        variance = float(hist.GetBinError(cell)) ** 2
        variances.append(variance)
        finite &= math.isfinite(value) and math.isfinite(variance) and variance >= 0.0
        negative += int(value < 0.0)
        empty += int(value == 0.0)
    sumw = sum(float(hist.GetBinContent(cell)) for cell in range(int(hist.GetNcells())))
    sumw2 = sum(variances)
    return {
        "name": str(hist.GetName()),
        "title": str(hist.GetTitle()),
        "class": str(hist.ClassName()),
        "dimension": int(hist.GetDimension()),
        "normal_bins": int(hist.GetNbinsX()),
        "entries": float(hist.GetEntries()),
        "sumw": sumw,
        "sumw2": sumw2,
        "effective_entries": effective_entries(sumw, sumw2),
        "underflow": float(hist.GetBinContent(0)),
        "overflow": float(hist.GetBinContent(int(hist.GetNbinsX()) + 1)),
        "empty_cells": empty,
        "negative_cells": negative,
        "finite": finite,
    }


def histogram_arrays(hist):
    import numpy as np

    edges = np.asarray(
        [hist.GetXaxis().GetBinLowEdge(i) for i in range(1, int(hist.GetNbinsX()) + 2)],
        dtype=float,
    )
    values = np.asarray(
        [hist.GetBinContent(i) for i in range(1, int(hist.GetNbinsX()) + 1)],
        dtype=float,
    )
    errors = np.asarray(
        [hist.GetBinError(i) for i in range(1, int(hist.GetNbinsX()) + 1)],
        dtype=float,
    )
    return edges, values, errors


def write_csv(path: Path, rows) -> None:
    rows = list(rows)
    if not rows:
        raise RuntimeError(f"Refusing to write an empty diagnostic table: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def write_json(path: Path, value: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, indent=2, sort_keys=True) + "\n")
