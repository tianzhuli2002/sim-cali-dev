#!/usr/bin/env python3
"""Compare common old and 1_10 split histograms, including flow bins."""
from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path

import ROOT


def histograms(directory, prefix=""):
    for key in directory.GetListOfKeys():
        obj = key.ReadObj()
        name = prefix + key.GetName()
        if obj.InheritsFrom("TDirectory"):
            yield from histograms(obj, name + "/")
        elif obj.InheritsFrom("TH1") or obj.InheritsFrom("THnBase"):
            yield name, obj


def axis_edges(axis):
    return tuple(float(axis.GetBinLowEdge(i)) for i in range(1, axis.GetNbins() + 1)) + (
        float(axis.GetBinUpEdge(axis.GetNbins())),
    )


def axes(hist):
    if hist.InheritsFrom("THnBase"):
        return tuple(axis_edges(hist.GetAxis(i)) for i in range(hist.GetNdimensions()))
    dimension = hist.GetDimension()
    all_axes = (hist.GetXaxis(), hist.GetYaxis(), hist.GetZaxis())
    return tuple(axis_edges(all_axes[i]) for i in range(dimension))


def values(hist):
    if hist.InheritsFrom("THnBase"):
        from array import array
        coordinates = array("i", [0] * hist.GetNdimensions())
        result = {}
        for cell in range(hist.GetNbins()):
            content = float(hist.GetBinContent(cell, coordinates))
            variance = float(hist.GetBinError2(cell))
            result[tuple(int(coordinates[i]) for i in range(len(coordinates)))] = (content, variance)
        return result
    return {
        (cell,): (float(hist.GetBinContent(cell)), float(hist.GetBinError(cell)) ** 2)
        for cell in range(hist.GetNcells())
    }


def compare(old, new):
    old_values, new_values = values(old), values(new)
    keys = set(old_values) | set(new_values)
    delta_sumw = max((abs(old_values.get(k, (0.0, 0.0))[0] - new_values.get(k, (0.0, 0.0))[0]) for k in keys), default=0.0)
    delta_sumw2 = max((abs(old_values.get(k, (0.0, 0.0))[1] - new_values.get(k, (0.0, 0.0))[1]) for k in keys), default=0.0)
    return delta_sumw, delta_sumw2


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--old", type=Path, required=True)
    parser.add_argument("--new", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    files = sorted(path.name for path in args.old.glob("*_run3.root"))
    rows = []
    unmatched = []
    for filename in files:
        old_path, new_path = args.old / filename, args.new / filename
        if not new_path.is_file():
            unmatched.append((filename, "new_file_missing"))
            continue
        old_file, new_file = ROOT.TFile.Open(str(old_path)), ROOT.TFile.Open(str(new_path))
        if not old_file or old_file.IsZombie() or not new_file or new_file.IsZombie():
            raise OSError(f"Could not open comparison pair: {old_path}, {new_path}")
        old_objects = dict(histograms(old_file))
        new_objects = dict(histograms(new_file))
        for key in sorted(set(old_objects) & set(new_objects)):
            old_hist, new_hist = old_objects[key], new_objects[key]
            old_axes, new_axes = axes(old_hist), axes(new_hist)
            ds, dv = compare(old_hist, new_hist)
            old_values, new_values = values(old_hist), values(new_hist)
            old_sumw = sum(pair[0] for pair in old_values.values())
            new_sumw = sum(pair[0] for pair in new_values.values())
            old_sumw2 = sum(pair[1] for pair in old_values.values())
            new_sumw2 = sum(pair[1] for pair in new_values.values())
            same = old_axes == new_axes and math.isclose(ds, 0.0, abs_tol=1e-12) and math.isclose(dv, 0.0, abs_tol=1e-12)
            rows.append({
                "sample": filename.removesuffix(".root"), "histogram": key,
                "old_class": old_hist.ClassName(), "new_class": new_hist.ClassName(),
                "dimensions_match": len(old_axes) == len(new_axes), "axis_edges_match": old_axes == new_axes,
                "max_abs_sumw_difference": ds, "max_abs_sumw2_difference": dv,
                "old_sumw_including_flow": old_sumw, "new_sumw_including_flow": new_sumw,
                "old_sumw2_including_flow": old_sumw2, "new_sumw2_including_flow": new_sumw2,
                "result": "EXACT" if same else "DIFFERENT",
            })
        unmatched.extend((filename, f"old_only:{key}") for key in sorted(set(old_objects) - set(new_objects)))
        unmatched.extend((filename, f"new_only:{key}") for key in sorted(set(new_objects) - set(old_objects)))
        old_file.Close(); new_file.Close()
    fields = list(rows[0]) if rows else ["sample"]
    with args.output.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader(); writer.writerows(rows)
    differences = sum(row["result"] != "EXACT" for row in rows)
    summary = args.output.with_name("BASELINE_REPRODUCTION.md")
    summary.write_text(
        "# Baseline input reproduction\n\n"
        f"Compared common ROOT objects from `{args.old}` with `{args.new}`. "
        "Bin contents and SumW2 include underflow and overflow.\n\n"
        f"Matched objects: {len(rows)}. Exact matches: {len(rows) - differences}. "
        f"Different objects: {differences}. Unmatched file/object entries: {len(unmatched)}.\n\n"
        "Object-level values are in `baseline_reproduction.csv`; absent or additional objects are not silently treated as equal.\n"
    )
    if unmatched:
        with args.output.with_name("baseline_unmatched_objects.csv").open("w", newline="") as stream:
            writer = csv.writer(stream); writer.writerow(("sample", "object")); writer.writerows(unmatched)
    print(f"matched={len(rows)} exact={len(rows)-differences} different={differences} unmatched={len(unmatched)}")


if __name__ == "__main__":
    main()
