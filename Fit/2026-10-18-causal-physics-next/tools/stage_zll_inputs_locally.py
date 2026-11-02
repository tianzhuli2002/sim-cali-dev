#!/usr/bin/env python3
"""Copy the exact Zll fit ROOT inputs to local storage and verify their contents."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
from typing import Any

import ROOT


EXPECTED_FILES = (
    "Zll_VBS_run3.root",
    "Zll_WZ_run3.root",
    "Zll_W_jets_Sherpa_run3.root",
    "Zll_ZZ_run3.root",
    "Zll_Z_jets_MadGraph_run3.root",
    "Zll_Z_jets_Powheg_Pythia_run3.root",
    "Zll_Z_jets_Sherpa_run3.root",
    "Zll_single_top_run3.root",
    "Zll_ttbar_run3.root",
)


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        while chunk := stream.read(8 * 1024 * 1024):
            digest.update(chunk)
    return digest.hexdigest()


def axis_edges(axis: Any) -> list[float]:
    return [float(axis.GetBinLowEdge(i)) for i in range(1, axis.GetNbins() + 1)] + [
        float(axis.GetBinUpEdge(axis.GetNbins()))
    ]


def root_inventory(path: Path) -> tuple[list[dict[str, str]], list[dict[str, str]]]:
    root_file = ROOT.TFile.Open(str(path), "READ")
    if not root_file or root_file.IsZombie():
        raise RuntimeError(f"Could not open staged ROOT file: {path}")

    objects: list[dict[str, str]] = []
    histograms: list[dict[str, str]] = []

    def visit(directory: Any, prefix: str = "") -> None:
        for key in directory.GetListOfKeys():
            obj = key.ReadObj()
            name = f"{prefix}{key.GetName()};{key.GetCycle()}"
            class_name = str(obj.ClassName())
            objects.append({"object_path": name, "class_name": class_name})
            if obj.InheritsFrom("TDirectory"):
                visit(obj, f"{prefix}{key.GetName()}/")
            elif obj.InheritsFrom("TH1"):
                dimension = int(obj.GetDimension())
                axes = [obj.GetXaxis(), obj.GetYaxis(), obj.GetZaxis()][:dimension]
                bins = [int(axis.GetNbins()) for axis in axes]
                edges = [axis_edges(axis) for axis in axes]
                ncells = int(obj.GetNcells())
                sumw = sum(float(obj.GetBinContent(index)) for index in range(ncells))
                sumw2 = sum(float(obj.GetBinError(index)) ** 2 for index in range(ncells))
                histograms.append({
                    "object_path": name,
                    "class_name": class_name,
                    "dimension": str(dimension),
                    "bins": json.dumps(bins, separators=(",", ":")),
                    "axis_edges": json.dumps(edges, separators=(",", ":")),
                    "entries": f"{float(obj.GetEntries()):.17g}",
                    "sumw_including_flow": f"{sumw:.17g}",
                    "sumw2_from_bin_errors_including_flow": f"{sumw2:.17g}",
                    "stored_sumw2_bins": str(int(obj.GetSumw2N())),
                })

    try:
        visit(root_file)
    finally:
        root_file.Close()
    objects.sort(key=lambda row: row["object_path"])
    histograms.sort(key=lambda row: row["object_path"])
    return objects, histograms


def write_csv(path: Path, fields: list[str], rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".tmp")
    with temporary.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, extrasaction="raise")
        writer.writeheader()
        writer.writerows(rows)
    temporary.replace(path)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source_root", type=Path)
    parser.add_argument("destination_root", type=Path)
    parser.add_argument("results_root", type=Path)
    args = parser.parse_args()

    source_root = args.source_root.resolve(strict=True)
    destination_root = args.destination_root
    if destination_root.exists():
        raise FileExistsError(f"Refusing to overwrite local staged inputs: {destination_root}")
    observed = {path.name for path in source_root.glob("*.root")}
    if observed != set(EXPECTED_FILES):
        raise RuntimeError(
            f"Unexpected Zll fit-input inventory: missing={sorted(set(EXPECTED_FILES) - observed)}, "
            f"extra={sorted(observed - set(EXPECTED_FILES))}"
        )

    ROOT.gROOT.SetBatch(True)
    destination_root.mkdir(parents=True, exist_ok=False)
    file_rows: list[dict[str, str]] = []
    histogram_rows: list[dict[str, str]] = []
    for name in EXPECTED_FILES:
        source = source_root / name
        resolved_source = source.resolve(strict=True)
        if not resolved_source.is_file():
            raise FileNotFoundError(resolved_source)
        destination = destination_root / name
        temporary = destination.with_suffix(destination.suffix + ".tmp")
        source_digest = hashlib.sha256()
        copied = 0
        try:
            with resolved_source.open("rb") as source_stream, temporary.open("xb") as output_stream:
                while chunk := source_stream.read(8 * 1024 * 1024):
                    source_digest.update(chunk)
                    output_stream.write(chunk)
                    copied += len(chunk)
                output_stream.flush()
                os.fsync(output_stream.fileno())
            temporary.replace(destination)
        except Exception:
            temporary.unlink(missing_ok=True)
            raise

        source_hash = source_digest.hexdigest()
        destination_hash = sha256_file(destination)
        if copied != resolved_source.stat().st_size or destination.stat().st_size != copied:
            raise RuntimeError(f"Staged file size mismatch for {name}")
        if source_hash != destination_hash:
            raise RuntimeError(f"Staged file SHA256 mismatch for {name}")

        objects, histograms = root_inventory(destination)
        inventory_payload = json.dumps(objects, sort_keys=True, separators=(",", ":")).encode()
        histogram_payload = json.dumps(histograms, sort_keys=True, separators=(",", ":")).encode()
        file_rows.append({
            "sample_file": name,
            "source_link": str(source),
            "source_resolved_path": str(resolved_source),
            "staged_path": str(destination.resolve()),
            "source_bytes": str(resolved_source.stat().st_size),
            "staged_bytes": str(destination.stat().st_size),
            "source_sha256": source_hash,
            "staged_sha256": destination_hash,
            "source_vs_staged_byte_identity": "PASS",
            "root_object_count": str(len(objects)),
            "histogram_count": str(len(histograms)),
            "object_inventory_sha256": hashlib.sha256(inventory_payload).hexdigest(),
            "histogram_inventory_sha256": hashlib.sha256(histogram_payload).hexdigest(),
            "histogram_sumw_including_flow": f"{sum(float(row['sumw_including_flow']) for row in histograms):.17g}",
            "histogram_sumw2_including_flow": f"{sum(float(row['sumw2_from_bin_errors_including_flow']) for row in histograms):.17g}",
        })
        for row in histograms:
            histogram_rows.append({"sample_file": name, **row})

    write_csv(
        args.results_root / "ZLL_LOCAL_STAGE_FILES.csv",
        list(file_rows[0]),
        file_rows,
    )
    write_csv(
        args.results_root / "ZLL_LOCAL_STAGE_HISTOGRAMS.csv",
        list(histogram_rows[0]),
        histogram_rows,
    )
    print(
        f"Staged {len(file_rows)} ROOT inputs ({sum(int(row['staged_bytes']) for row in file_rows)} bytes); "
        f"{sum(int(row['histogram_count']) for row in file_rows)} histograms. "
        f"All source/staged hashes match."
    )


if __name__ == "__main__":
    main()
