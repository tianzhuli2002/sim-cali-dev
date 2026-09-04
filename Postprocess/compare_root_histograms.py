#!/usr/bin/env python3
"""Compare one-dimensional ROOT histogram files, including Sumw2."""

from __future__ import annotations

import argparse
import math
from pathlib import Path


def _root_file(path: Path):
    import ROOT

    root_file = ROOT.TFile.Open(str(path), "READ")
    if not root_file or root_file.IsZombie():
        raise RuntimeError(f"Cannot open ROOT file {path}")
    return root_file


def _histogram_paths(root_file) -> list[str]:
    import ROOT

    paths: list[str] = []

    def visit(directory, prefix: str) -> None:
        for key in directory.GetListOfKeys() or []:
            name = str(key.GetName())
            path = f"{prefix}/{name}" if prefix else name
            cls = ROOT.gROOT.GetClass(str(key.GetClassName()))
            if cls and cls.InheritsFrom("TDirectory"):
                child = directory.GetDirectory(name)
                if child:
                    visit(child, path)
            elif cls and cls.InheritsFrom("TH1"):
                paths.append(path)

    visit(root_file, "")
    return sorted(paths)


def _axis_edges(axis) -> tuple[float, ...]:
    return tuple(
        float(axis.GetBinLowEdge(index))
        for index in range(1, axis.GetNbins() + 1)
    ) + (float(axis.GetBinUpEdge(axis.GetNbins())),)


def _check_close(actual: float, expected: float, *, rtol: float, atol: float,
                context: str) -> float:
    delta = abs(actual - expected)
    if not math.isclose(actual, expected, rel_tol=rtol, abs_tol=atol):
        raise RuntimeError(
            f"{context}: {actual} != {expected} (abs delta {delta:g})"
        )
    return delta


def compare_histograms(reference: Path, optimized: Path, *, rtol: float = 1.0e-9,
                       atol: float = 1.0e-12) -> dict[str, float | int]:
    """Compare all TH1 key paths and all bins in two ROOT files."""
    left = _root_file(reference)
    right = _root_file(optimized)
    try:
        left_paths = _histogram_paths(left)
        right_paths = _histogram_paths(right)
        if left_paths != right_paths:
            missing = sorted(set(left_paths) - set(right_paths))
            extra = sorted(set(right_paths) - set(left_paths))
            raise RuntimeError(f"Histogram key inventory differs: missing={missing}, extra={extra}")

        max_content = 0.0
        max_error = 0.0
        max_sumw2 = 0.0
        for path in left_paths:
            lhs = left.Get(path)
            rhs = right.Get(path)
            if not lhs or not rhs or not lhs.InheritsFrom("TH1") or not rhs.InheritsFrom("TH1"):
                raise RuntimeError(f"Missing/non-TH1 histogram at {path}")
            if lhs.GetDimension() != 1 or rhs.GetDimension() != 1:
                raise RuntimeError(f"Expected 1D histogram at {path}")
            if lhs.GetNbinsX() != rhs.GetNbinsX():
                raise RuntimeError(f"X bin count differs at {path}")
            if _axis_edges(lhs.GetXaxis()) != _axis_edges(rhs.GetXaxis()):
                raise RuntimeError(f"X axis edges differ at {path}")
            if (lhs.GetSumw2N() > 0) != (rhs.GetSumw2N() > 0):
                raise RuntimeError(f"Sumw2 presence differs at {path}")
            if lhs.GetSumw2N() <= 0:
                raise RuntimeError(f"Missing Sumw2 storage at {path}")
            lhs_sumw2 = lhs.GetSumw2()
            rhs_sumw2 = rhs.GetSumw2()
            for cell in range(lhs.GetNcells()):
                max_content = max(
                    max_content,
                    _check_close(
                        float(lhs.GetBinContent(cell)), float(rhs.GetBinContent(cell)),
                        rtol=rtol, atol=atol, context=f"content {path} bin {cell}",
                    ),
                )
                max_error = max(
                    max_error,
                    _check_close(
                        float(lhs.GetBinError(cell)), float(rhs.GetBinError(cell)),
                        rtol=rtol, atol=atol, context=f"error {path} bin {cell}",
                    ),
                )
                max_sumw2 = max(
                    max_sumw2,
                    _check_close(
                        float(lhs_sumw2.At(cell)), float(rhs_sumw2.At(cell)),
                        rtol=rtol, atol=atol, context=f"Sumw2 {path} bin {cell}",
                    ),
                )
        return {
            "histograms": len(left_paths),
            "max_content_delta": max_content,
            "max_error_delta": max_error,
            "max_sumw2_delta": max_sumw2,
        }
    finally:
        right.Close()
        left.Close()


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("reference", type=Path)
    parser.add_argument("optimized", type=Path)
    parser.add_argument("--rtol", type=float, default=1.0e-9)
    parser.add_argument("--atol", type=float, default=1.0e-12)
    args = parser.parse_args(argv)
    report = compare_histograms(
        args.reference, args.optimized, rtol=args.rtol, atol=args.atol,
    )
    print(
        "ROOT comparison PASS: "
        f"histograms={report['histograms']} "
        f"max_content_delta={report['max_content_delta']:.17g} "
        f"max_error_delta={report['max_error_delta']:.17g} "
        f"max_sumw2_delta={report['max_sumw2_delta']:.17g}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
