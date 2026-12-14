#!/usr/bin/env python3
"""Compare the structural ABI of the two Zll compact parents in ROOT files."""

from __future__ import annotations

import argparse
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from tools.generate_synthetic_zll_parents import PARENT_REGIONS, parent_schema


def _axis_edges(axis) -> tuple[float, ...]:
    return tuple(
        float(axis.GetBinLowEdge(index))
        for index in range(1, axis.GetNbins() + 1)
    ) + (float(axis.GetBinUpEdge(axis.GetNbins())),)


def _axis_labels(axis) -> tuple[str, ...]:
    labels = tuple(str(axis.GetBinLabel(index)) for index in range(1, axis.GetNbins() + 1))
    return labels if any(labels) else ()


def _schema_from_root(path: Path) -> dict[str, dict]:
    import ROOT

    root_file = ROOT.TFile.Open(str(path), "READ")
    if not root_file or root_file.IsZombie():
        raise RuntimeError(f"Cannot open ROOT file {path}")
    result = {}
    try:
        for region in PARENT_REGIONS:
            directory = root_file.GetDirectory(f"NOSYS/{region}")
            if not directory:
                continue
            keys = [key for key in directory.GetListOfKeys() or [] if str(key.GetName()).startswith("hist_nd_")]
            if len(keys) != 1:
                raise RuntimeError(f"Expected one THn parent under NOSYS/{region} in {path}")
            key = keys[0]
            parent = key.ReadObj()
            try:
                if not parent.InheritsFrom("THnBase"):
                    raise RuntimeError(f"{path}: {region}/{key.GetName()} is not THnBase")
                result[region] = {
                    "histogram": str(key.GetName()),
                    "class": str(key.GetClassName()),
                    "variables": tuple(str(parent.GetAxis(index).GetTitle()) for index in range(parent.GetNdimensions())),
                    "edges": tuple(_axis_edges(parent.GetAxis(index)) for index in range(parent.GetNdimensions())),
                    "labels": tuple(_axis_labels(parent.GetAxis(index)) for index in range(parent.GetNdimensions())),
                }
            finally:
                parent.Delete()
    finally:
        root_file.Close()
    return result


def compare(real: Path, synthetic: Path, *, config_path: Path) -> None:
    expected = parent_schema(config_path)
    real_schema = _schema_from_root(real)
    synthetic_schema = _schema_from_root(synthetic)
    if set(real_schema) != set(synthetic_schema):
        raise RuntimeError(
            "REAL-vs-SYNTHETIC parent inventory differs: "
            f"real={sorted(real_schema)}, synthetic={sorted(synthetic_schema)}"
        )
    if not real_schema:
        raise RuntimeError(f"No Zll compact parents found in {real} or {synthetic}")
    for region in real_schema:
        if region not in expected:
            raise RuntimeError(f"Missing expected YAML region {region}")
        for label, observed in (("real", real_schema), ("synthetic", synthetic_schema)):
            if region not in observed:
                raise RuntimeError(f"{label} file {real if label == 'real' else synthetic} lacks {region}")
            actual = observed[region]
            want = expected[region]
            if actual["class"] != "THnSparseT<TArrayD>":
                raise RuntimeError(f"{label} {region}: expected THnSparseD, got {actual['class']}")
            if actual["histogram"] != want["histogram"]:
                raise RuntimeError(f"{label} {region}: histogram key differs: {actual['histogram']} != {want['histogram']}")
            if len(actual["edges"]) != len(want["edges"]):
                raise RuntimeError(f"{label} {region}: dimension differs")
            for index, (actual_edges, want_edges) in enumerate(zip(actual["edges"], want["edges"])):
                if actual_edges != want_edges:
                    raise RuntimeError(f"{label} {region} axis {index}: bin edges differ")
            for index, (actual_labels, synthetic_labels) in enumerate(
                zip(actual["labels"], synthetic_schema[region]["labels"])
            ):
                if actual_labels != synthetic_labels:
                    raise RuntimeError(
                        f"REAL-vs-SYNTHETIC {region} axis {index}: "
                        "categorical labels differ"
                    )
        if real_schema[region]["histogram"] != synthetic_schema[region]["histogram"]:
            raise RuntimeError(f"REAL-vs-SYNTHETIC {region}: histogram key differs")
        if real_schema[region]["edges"] != synthetic_schema[region]["edges"]:
            raise RuntimeError(f"REAL-vs-SYNTHETIC {region}: axis ABI differs")
    print("REAL-vs-SYNTHETIC ZLL ABI: PASS")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--real", type=Path, required=True)
    parser.add_argument("--synthetic", type=Path, required=True)
    parser.add_argument("--config", type=Path, default=Path(__file__).resolve().parents[1] / "FastFramesConfig/ZllCalibration.yml")
    args = parser.parse_args(argv)
    compare(args.real, args.synthetic, config_path=args.config)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
