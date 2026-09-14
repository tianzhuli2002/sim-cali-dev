"""Exact, test-side comparison of ROOT object trees.

This module deliberately stays under ``tests/``.  It is a validation aid for
projection refactors, not part of the production Postprocess API.
"""

from __future__ import annotations

from pathlib import Path


_THN_HELPER_READY = False


def _open(path: Path):
    import ROOT

    root_file = ROOT.TFile.Open(str(path), "READ")
    if not root_file or root_file.IsZombie():
        raise RuntimeError(f"Cannot open ROOT file {path}")
    return root_file


def _axis_edges(axis) -> tuple[float, ...]:
    return tuple(
        float(axis.GetBinLowEdge(index))
        for index in range(1, int(axis.GetNbins()) + 1)
    ) + (float(axis.GetBinUpEdge(axis.GetNbins())),)


def _walk(directory, prefix: str = ""):
    """Yield ``(full_path, key, object)`` for every non-directory key."""
    import ROOT

    for key in directory.GetListOfKeys() or []:
        name = str(key.GetName())
        path = f"{prefix}/{name}" if prefix else name
        klass = ROOT.gROOT.GetClass(str(key.GetClassName()))
        if klass and klass.InheritsFrom("TDirectory"):
            child = directory.GetDirectory(name)
            if child:
                yield from _walk(child, path)
            continue
        obj = key.ReadObj()
        yield path, key, obj


def _directory_paths(directory, prefix: str = "") -> set[str]:
    import ROOT

    paths: set[str] = set()
    for key in directory.GetListOfKeys() or []:
        name = str(key.GetName())
        path = f"{prefix}/{name}" if prefix else name
        klass = ROOT.gROOT.GetClass(str(key.GetClassName()))
        if klass and klass.InheritsFrom("TDirectory"):
            paths.add(path)
            child = directory.GetDirectory(name)
            if child:
                paths.update(_directory_paths(child, path))
    return paths


def _histogram_signature(obj, path: str):
    """Return exact structural and numeric information for a ROOT histogram."""
    if obj.InheritsFrom("TH1"):
        axes = [obj.GetXaxis()]
        if int(obj.GetDimension()) >= 2:
            axes.append(obj.GetYaxis())
        if int(obj.GetDimension()) >= 3:
            axes.append(obj.GetZaxis())
        axis_signature = tuple(
            (int(axis.GetNbins()), _axis_edges(axis)) for axis in axes
        )
        sumw2 = obj.GetSumw2()
        cells = tuple(
            (
                float(obj.GetBinContent(cell)),
                float(obj.GetBinError(cell)),
                None if obj.GetSumw2N() <= 0 else float(sumw2.At(cell)),
            )
            for cell in range(int(obj.GetNcells()))
        )
        return {
            "class": str(obj.ClassName()),
            "dimension": int(obj.GetDimension()),
            "axes": axis_signature,
            "sumw2_present": int(obj.GetSumw2N()) > 0,
            "cells": cells,
        }

    if obj.InheritsFrom("THnBase"):
        global _THN_HELPER_READY
        import ROOT

        if not _THN_HELPER_READY:
            ROOT.gInterpreter.Declare(
                r'''#include "THnBase.h"
namespace p2_projection_compare {
double content(THnBase *histogram, long long bin) {
    return histogram->GetBinContent(bin);
}
double error(THnBase *histogram, long long bin) {
    return histogram->GetBinError(bin);
}
double error2(THnBase *histogram, long long bin) {
    return histogram->GetBinError2(bin);
}
}'''
            )
            _THN_HELPER_READY = True
        axes = tuple(
            (
                int(obj.GetAxis(index).GetNbins()),
                _axis_edges(obj.GetAxis(index)),
            )
            for index in range(int(obj.GetNdimensions()))
        )
        # THnSparse has no TH1-style Ncells.  GetNbins() is the number of
        # stored bins; GetBinError2 is the per-bin Sumw2 payload and includes
        # stored flow bins when ROOT allocated them.
        cells = tuple(
            (
                float(ROOT.p2_projection_compare.content(obj, cell)),
                float(ROOT.p2_projection_compare.error(obj, cell)),
                float(ROOT.p2_projection_compare.error2(obj, cell)),
            )
            for cell in range(int(obj.GetNbins()))
        )
        return {
            "class": str(obj.ClassName()),
            "dimension": int(obj.GetNdimensions()),
            "axes": axes,
            "stored_bins": int(obj.GetNbins()),
            "cells": cells,
        }

    return {"class": str(obj.ClassName())}


def _compare_value(left, right, context: str) -> None:
    if left != right:
        raise AssertionError(f"ROOT comparison differs at {context}: {left!r} != {right!r}")


def compare_root_trees(reference: Path, candidate: Path) -> dict[str, int | float]:
    """Compare two ROOT files exactly, including histogram flow cells.

    No numerical tolerance is applied.  A projection move should serialize
    the same ROOT values; a future tolerance must be justified at its call
    site rather than hidden here.
    """
    left = _open(reference)
    right = _open(candidate)
    try:
        left_dirs = _directory_paths(left)
        right_dirs = _directory_paths(right)
        _compare_value(left_dirs, right_dirs, "directory inventory")

        left_objects = {path: obj for path, _, obj in _walk(left)}
        right_objects = {path: obj for path, _, obj in _walk(right)}
        _compare_value(
            set(left_objects), set(right_objects), "object inventory"
        )

        numeric_cells = 0
        for path in sorted(left_objects):
            left_signature = _histogram_signature(left_objects[path], path)
            right_signature = _histogram_signature(right_objects[path], path)
            _compare_value(left_signature, right_signature, path)
            numeric_cells += len(left_signature.get("cells", ()))

        return {
            "directories": len(left_dirs),
            "objects": len(left_objects),
            "numeric_cells": numeric_cells,
        }
    finally:
        right.Close()
        left.Close()
