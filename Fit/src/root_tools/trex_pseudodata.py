#!/usr/bin/env python3
"""Deterministic pseudo-data creation for TRExFitter histogram files."""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import shutil
import struct
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
import uuid
import xml.etree.ElementTree as ET

ROOT = None


def _load_root():
    global ROOT
    if ROOT is not None:
        return ROOT
    import ROOT as root

    ROOT = root
    ROOT.gROOT.SetBatch(True)
    ROOT.TH1.AddDirectory(False)
    ROOT.gInterpreter.Declare(
    r"""
#include <cmath>
#include "TH1.h"

int deterministic_pseudodata_th1_fast(TH1* h, int mode, int includeFlow, int clampNegative) {
    if (!h) return -1;

    const int ncells = h->GetNcells();
    int changed = 0;

    for (int i = 0; i < ncells; ++i) {
        int x = 0, y = 0, z = 0;
        h->GetBinXYZ(i, x, y, z);
        const bool flow = x == 0 || x == h->GetNbinsX() + 1
            || (h->GetDimension() >= 2 && (y == 0 || y == h->GetNbinsY() + 1))
            || (h->GetDimension() >= 3 && (z == 0 || z == h->GetNbinsZ() + 1));
        if (flow && !includeFlow) continue;
        double mu = h->GetBinContent(i);
        if (!std::isfinite(mu)) return -2;
        if (mu < 0.0 && !clampNegative) return -3;
        if (mu < 0.0) mu = 0.0;
        double n = mu;

        if (mode == 0) {
            n = static_cast<double>(std::lround(mu));
        }

        double err_source = mode == 0 ? n : mu;
        h->SetBinContent(i, n);
        h->SetBinError(i, std::sqrt(std::max(err_source, 0.0)));
        ++changed;
    }

    return changed;
}
"""
    )
    return ROOT


@dataclass
class Summary:
    files_touched: int = 0
    histograms_modified: int = 0
    cells_modified: int = 0


METADATA_KEY = "simcali_pseudodata_metadata"


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def inherits(obj, cls: str) -> bool:
    return bool(obj) and obj.InheritsFrom(cls)


def is_data_like(name: str) -> bool:
    low = name.lower()
    return (
        low == "data"
        or low.startswith("data_")
        or low.startswith("data")
        or "_data_" in low
        or "data_jets" in low
    )


def unique_key_names(directory) -> list[str]:
    seen = set()
    names = []
    keys = directory.GetListOfKeys()
    if not keys:
        return names
    for key in keys:
        name = key.GetName()
        if name not in seen:
            seen.add(name)
            names.append(name)
    return names


def histogram_fingerprint(histogram) -> str:
    """Hash class, axes, contents, and errors for one ROOT histogram."""
    digest = hashlib.sha256()
    digest.update(str(histogram.ClassName()).encode())
    digest.update(struct.pack("<ii", int(histogram.GetDimension()), int(histogram.GetNcells())))
    for axis in (histogram.GetXaxis(), histogram.GetYaxis(), histogram.GetZaxis())[
        : int(histogram.GetDimension())
    ]:
        digest.update(struct.pack("<i", int(axis.GetNbins())))
        for index in range(1, int(axis.GetNbins()) + 2):
            edge = axis.GetBinLowEdge(index) if index <= axis.GetNbins() else axis.GetBinUpEdge(axis.GetNbins())
            digest.update(struct.pack("<d", float(edge)))
    for cell in range(int(histogram.GetNcells())):
        digest.update(struct.pack("<dd", float(histogram.GetBinContent(cell)), float(histogram.GetBinError(cell))))
    return digest.hexdigest()


def extract_xml_data_histograms(xml_path: Path) -> list[dict[str, str]]:
    """Return the exact ROOT references consumed by HistFactory ``<Data>`` nodes."""
    root = ET.parse(xml_path).getroot()
    references = []
    for node in root.iter("Data"):
        name = node.attrib.get("HistoName", "").strip()
        input_file = node.attrib.get("InputFile", "").strip()
        histo_path = node.attrib.get("HistoPath", "").strip().strip("/")
        if not name or not input_file:
            raise RuntimeError(
                f"{xml_path}: <Data> must define non-empty HistoName and InputFile"
            )
        object_path = f"{histo_path}/{name}" if histo_path else name
        references.append(
            {"xml": str(xml_path), "input_file": input_file, "object_path": object_path}
        )
    return references


def _resolve_xml_input(xml_path: Path, input_file: str, base_dir: Path | None) -> Path:
    path = Path(input_file)
    if path.is_absolute():
        return path
    candidates = []
    if base_dir is not None:
        candidates.append(base_dir / path)
    candidates.extend((Path.cwd() / path, xml_path.parent / path))
    for candidate in candidates:
        if candidate.is_file():
            return candidate.resolve()
    return candidates[0].resolve() if candidates else path.resolve()


def validate_histfactory_xml(
    xml_paths: list[Path], *, base_dir: Path | None = None
) -> dict[str, int]:
    """Verify every HistFactory data object is the recorded pseudo-data object."""
    references = [
        reference
        for xml_path in xml_paths
        for reference in extract_xml_data_histograms(xml_path)
    ]
    if not references:
        raise RuntimeError("Selected HistFactory XML files contain no <Data> references")

    checked_files = set()
    for reference in references:
        xml_path = Path(reference["xml"])
        root_path = _resolve_xml_input(xml_path, reference["input_file"], base_dir)
        if not root_path.is_file():
            raise FileNotFoundError(
                f"{xml_path}: HistFactory data ROOT file does not exist: {root_path}"
            )
        root_file = ROOT.TFile.Open(str(root_path), "READ")
        if not root_file or root_file.IsZombie():
            raise RuntimeError(f"Cannot open HistFactory data ROOT file: {root_path}")
        try:
            metadata_object = root_file.Get(METADATA_KEY)
            if not metadata_object:
                raise RuntimeError(f"{root_path}: missing {METADATA_KEY}")
            metadata = json.loads(metadata_object.GetTitle())
            object_path = reference["object_path"]
            histogram = root_file.Get(object_path)
            if not inherits(histogram, "TH1"):
                raise RuntimeError(f"{root_path}:{object_path}: missing HistFactory data TH1")
            if object_path not in metadata.get("changed_objects", []):
                raise RuntimeError(
                    f"{root_path}:{object_path}: HistFactory data object is not listed as transformed"
                )
            expected = metadata.get("after_fingerprints", {}).get(object_path)
            observed = histogram_fingerprint(histogram)
            if not expected or observed != expected:
                raise RuntimeError(
                    f"{root_path}:{object_path}: content/error fingerprint does not match pseudo-data metadata"
                )
            for preserved_path, preserved_hash in metadata.get(
                "preserved_fingerprints", {}
            ).items():
                preserved = root_file.Get(preserved_path)
                if not inherits(preserved, "TH1") or histogram_fingerprint(preserved) != preserved_hash:
                    raise RuntimeError(
                        f"{root_path}:{preserved_path}: preserved _orig histogram changed after transformation"
                    )
        finally:
            root_file.Close()
        checked_files.add(root_path)
    return {"xml_data_references": len(references), "root_files": len(checked_files)}


def histfactory_data_total(
    xml_paths: list[Path], *, base_dir: Path | None = None
) -> float:
    """Sum regular-bin contents of the exact data histograms named by XML."""
    references = [
        reference
        for xml_path in xml_paths
        for reference in extract_xml_data_histograms(xml_path)
    ]
    if not references:
        raise RuntimeError("Selected HistFactory XML files contain no <Data> references")

    total = 0.0
    for reference in references:
        xml_path = Path(reference["xml"])
        root_path = _resolve_xml_input(xml_path, reference["input_file"], base_dir)
        root_file = ROOT.TFile.Open(str(root_path), "READ")
        if not root_file or root_file.IsZombie():
            raise RuntimeError(f"Cannot open HistFactory data ROOT file: {root_path}")
        try:
            histogram = root_file.Get(reference["object_path"])
            if not inherits(histogram, "TH1") or int(histogram.GetDimension()) != 1:
                raise RuntimeError(
                    f"{root_path}:{reference['object_path']}: expected HistFactory data TH1"
                )
            total += float(histogram.Integral(1, histogram.GetNbinsX()))
        finally:
            root_file.Close()
    return total


def validate_workspace_data_total(
    workspace_path: Path,
    xml_paths: list[Path],
    *,
    base_dir: Path | None = None,
    workspace_name: str = "combined",
    data_name: str = "obsData",
    tolerance: float = 1e-6,
) -> dict[str, float]:
    """Prove the workspace data total matches the transformed XML inputs."""
    root_total = histfactory_data_total(xml_paths, base_dir=base_dir)
    workspace_file = ROOT.TFile.Open(str(workspace_path), "READ")
    if not workspace_file or workspace_file.IsZombie():
        raise RuntimeError(f"Cannot open workspace ROOT file: {workspace_path}")
    try:
        workspace = workspace_file.Get(workspace_name)
        if not workspace or not workspace.InheritsFrom("RooWorkspace"):
            raise RuntimeError(
                f"{workspace_path}: missing RooWorkspace {workspace_name!r}"
            )
        data = workspace.data(data_name)
        if not data:
            raise RuntimeError(
                f"{workspace_path}:{workspace_name}: missing dataset {data_name!r}"
            )
        workspace_total = float(data.sumEntries())
    finally:
        workspace_file.Close()

    difference = workspace_total - root_total
    if not math.isfinite(workspace_total) or abs(difference) > tolerance:
        raise RuntimeError(
            "Workspace data total does not match transformed HistFactory inputs: "
            f"workspace={workspace_total:.12g}, XML ROOT={root_total:.12g}, "
            f"difference={difference:.12g}, tolerance={tolerance:.12g}. "
            "Run pseudo-data after a clean TREx h step and rebuild the workspace with w."
        )
    return {
        "xml_root_total": root_total,
        "workspace_total": workspace_total,
        "difference": difference,
    }


def find_data_dirs(top_dir) -> list[tuple[str, object]]:
    out = []
    for name in unique_key_names(top_dir):
        obj = top_dir.Get(name)
        if inherits(obj, "TDirectory") and is_data_like(name):
            out.append((name, obj))
    return out


def find_root_files(histograms_dir: Path) -> list[Path]:
    if not histograms_dir.exists():
        raise FileNotFoundError(f"Histograms directory does not exist: {histograms_dir}")
    if not histograms_dir.is_dir():
        raise NotADirectoryError(f"Not a directory: {histograms_dir}")
    return sorted(
        path
        for path in histograms_dir.glob("*.root")
        if path.is_file() and not path.name.endswith(".bak.root")
    )


def selected_files(args) -> list[Path]:
    files = []
    if args.input_file:
        files.append(Path(args.input_file))
    if args.root_file:
        files.append(Path(args.root_file))
    if args.histograms_dir:
        files.extend(find_root_files(Path(args.histograms_dir)))

    unique = []
    seen = set()
    for path in files:
        resolved = path.resolve()
        if resolved in seen:
            continue
        seen.add(resolved)
        unique.append(path)
    return unique






def pseudodata_nominal(
    data_name,
    data_dir,
    *,
    mode: str,
    dry_run: bool,
    verbose: bool,
    negative_bins: str,
    flow_bins: str,
):
    nominal = data_dir.Get("nominal")
    if not inherits(nominal, "TDirectory"):
        print(f"  SKIP: {data_name} has no nominal directory")
        return [], 0

    hist_names = [
        name for name in unique_key_names(nominal) if inherits(nominal.Get(name), "TH1")
    ]

    if verbose or dry_run:
        print(f"  Data dir : {data_name}/nominal")
        print(f"  Histos   : {len(hist_names)}")

    if dry_run:
        for name in hist_names[:10]:
            print(f"    would update deterministic pseudo-data: {name}")
        if len(hist_names) > 10:
            print(f"    ... plus {len(hist_names) - 10} more")
        return hist_names, 0, {}, {}

    mode_code = 0 if mode == "round" else 1
    changed_histograms = []
    ncells_total = 0
    before_fingerprints = {}
    after_fingerprints = {}
    for name in hist_names:
        obj = nominal.Get(name)
        if not inherits(obj, "TH1"):
            continue
        if verbose:
            print(f"    updating: {name}")
        object_path = f"{data_name}/nominal/{name}"
        before_fingerprints[object_path] = histogram_fingerprint(obj)
        result = int(ROOT.deterministic_pseudodata_th1_fast(
            obj,
            mode_code,
            int(flow_bins == "include"),
            int(negative_bins == "clamp-zero"),
        ))
        if result == -2:
            raise RuntimeError(f"{data_name}/nominal/{name}: non-finite bin content")
        if result == -3:
            raise RuntimeError(
                f"{data_name}/nominal/{name}: negative bin content; "
                "choose --negative-bins clamp-zero only if reviewed"
            )
        if result < 0:
            raise RuntimeError(f"{data_name}/nominal/{name}: deterministic transform failed ({result})")
        ncells_total += result
        nominal.cd()
        obj.Write(name, ROOT.TObject.kOverwrite)
        changed_histograms.append(name)
        after_fingerprints[object_path] = histogram_fingerprint(obj)

    return changed_histograms, ncells_total, before_fingerprints, after_fingerprints


def pseudodata_flat_file(
    root_file,
    *,
    mode: str,
    dry_run: bool,
    verbose: bool,
    negative_bins: str,
    flow_bins: str,
):
    """Update data histograms stored directly at ROOT-file level."""

    data_hist_names = [
        name
        for name in unique_key_names(root_file)
        if (
            inherits(root_file.Get(name), "TH1")
            and is_data_like(name)
        )
    ]

    # TREx flat region files contain three versions:
    #
    #   <name>_orig    raw pre-processing copy
    #   <name>         processed nominal histogram
    #   <name>_regBin  regular-bin histogram referenced by HistFactory XML
    #
    # The generated HistFactory XML reads <name>_regBin as the observed
    # dataset. Update both the processed nominal histogram and its matching
    # _regBin representation so plots and the fitted workspace use the same
    # deterministic pseudo-data. Keep _orig unchanged as the unmodified
    # reference copy.
    nominal_names = [
        name
        for name in data_hist_names
        if not name.endswith(("_orig", "_regBin"))
    ]

    if len(nominal_names) != 1:
        raise RuntimeError(
            "Expected exactly one processed nominal data histogram in "
            "a flat TREx region file.\n"
            f"All data-like histograms: {data_hist_names}\n"
            f"Nominal candidates: {nominal_names}"
        )

    nominal_name = nominal_names[0]
    regbin_name = f"{nominal_name}_regBin"

    if regbin_name not in data_hist_names:
        raise RuntimeError(
            "Missing fit-level _regBin data histogram in flat TREx "
            "region file.\n"
            f"Expected: {regbin_name}\n"
            f"Available data-like histograms: {data_hist_names}"
        )

    hist_names = [
        nominal_name,
        regbin_name,
    ]

    if verbose or dry_run:
        print("  Data layout: flat top-level histograms")
        print(f"  Histos     : {len(hist_names)}")

    if dry_run:
        for name in hist_names[:10]:
            print(
                "    would update deterministic "
                f"pseudo-data: {name}"
            )
        if len(hist_names) > 10:
            print(
                f"    ... plus {len(hist_names) - 10} more"
            )
        return hist_names, 0, {}, {}

    mode_code = 0 if mode == "round" else 1
    changed_histograms = []
    ncells_total = 0
    before_fingerprints = {}
    after_fingerprints = {}

    for name in hist_names:
        obj = root_file.Get(name)

        if not inherits(obj, "TH1"):
            continue

        if verbose:
            print(f"    updating: {name}")
        before_fingerprints[name] = histogram_fingerprint(obj)

        result = int(
            ROOT.deterministic_pseudodata_th1_fast(
                obj,
                mode_code,
                int(flow_bins == "include"),
                int(negative_bins == "clamp-zero"),
            )
        )

        if result == -2:
            raise RuntimeError(
                f"{name}: non-finite bin content"
            )

        if result == -3:
            raise RuntimeError(
                f"{name}: negative bin content; choose "
                "--negative-bins clamp-zero only if reviewed"
            )

        if result < 0:
            raise RuntimeError(
                f"{name}: deterministic transform "
                f"failed ({result})"
            )

        ncells_total += result
        root_file.cd()
        obj.Write(
            name,
            ROOT.TObject.kOverwrite,
        )
        changed_histograms.append(name)
        after_fingerprints[name] = histogram_fingerprint(obj)

    return changed_histograms, ncells_total, before_fingerprints, after_fingerprints


def process_file(path: Path, args, summary: Summary) -> None:
    if not path.exists():
        raise FileNotFoundError(
            f"ROOT file does not exist: {path}"
        )

    original_hash = _sha256(path)

    probe = ROOT.TFile.Open(str(path), "READ")
    if not probe or probe.IsZombie():
        raise RuntimeError(f"Cannot open {path}")

    previous_metadata = probe.Get(METADATA_KEY)

    if previous_metadata and not args.force:
        payload = (
            previous_metadata.GetTitle()
            if hasattr(previous_metadata, "GetTitle")
            else ""
        )
        probe.Close()
        raise RuntimeError(
            f"Pseudo-data metadata already exists in {path}; "
            "refusing double application. Use --force only "
            "after review. "
            f"Existing metadata: {payload}"
        )

    probe.Close()

    work_path = path

    if not args.dry_run:

        work_path = (
            path.parent
            / (
                f".{path.name}.pseudodata-tmp-"
                f"{os.getpid()}-{uuid.uuid4().hex}"
            )
        )
        shutil.copy2(path, work_path)

    root_mode = (
        "READ"
        if args.dry_run
        else "UPDATE"
    )

    root_file = ROOT.TFile.Open(
        str(work_path),
        root_mode,
    )

    if not root_file or root_file.IsZombie():
        if work_path != path:
            work_path.unlink(missing_ok=True)
        raise RuntimeError(f"Cannot open {path}")

    changed_objects = []
    file_cells = 0
    before_fingerprints = {}
    after_fingerprints = {}
    preserved_fingerprints = {}

    try:
        top_dirs = []

        for name in unique_key_names(root_file):
            obj = root_file.Get(name)

            if inherits(obj, "TDirectory"):
                top_dirs.append((name, obj))

        if len(top_dirs) == 1:
            layout = "nested"
            top_name, top_dir = top_dirs[0]
            data_dirs = find_data_dirs(top_dir)

            if not data_dirs:
                available = [
                    name
                    for name in unique_key_names(top_dir)
                    if inherits(
                        top_dir.Get(name),
                        "TDirectory",
                    )
                ]

                raise RuntimeError(
                    "No data-like directory found in nested "
                    "TREx layout.\n"
                    "Expected something like "
                    "Zll_data_jets_... or *_data_*.\n"
                    "Available directories:\n"
                    + "\n".join(
                        f"  {name}"
                        for name in available
                    )
                )

            if args.verbose or args.dry_run:
                print(
                    "--------------------------------"
                    "-------------------"
                )
                print(f"ROOT file : {path}")
                print("Layout    : nested")
                print(f"Top dir   : {top_name}")
                print(f"Mode      : {args.mode}")
                print(f"Dry run   : {args.dry_run}")
                print(
                    "--------------------------------"
                    "-------------------"
                )

            for data_name, data_dir in data_dirs:
                names, ncells, before, after = pseudodata_nominal(
                    data_name,
                    data_dir,
                    mode=args.mode,
                    dry_run=args.dry_run,
                    verbose=args.verbose,
                    negative_bins=args.negative_bins,
                    flow_bins=args.flow_bins,
                )

                changed_objects.extend(
                    (
                        f"{top_name}/{data_name}/"
                        f"nominal/{name}"
                    )
                    for name in names
                )
                before_fingerprints.update(
                    {f"{top_name}/{path}": value for path, value in before.items()}
                )
                after_fingerprints.update(
                    {f"{top_name}/{path}": value for path, value in after.items()}
                )
                file_cells += ncells

        elif len(top_dirs) == 0:
            layout = "flat"

            if args.verbose or args.dry_run:
                print(
                    "--------------------------------"
                    "-------------------"
                )
                print(f"ROOT file : {path}")
                print("Layout    : flat")
                print(f"Mode      : {args.mode}")
                print(f"Dry run   : {args.dry_run}")
                print(
                    "--------------------------------"
                    "-------------------"
                )

            for name in unique_key_names(root_file):
                obj = root_file.Get(name)
                if name.endswith("_orig") and inherits(obj, "TH1") and is_data_like(name):
                    preserved_fingerprints[name] = histogram_fingerprint(obj)

            names, file_cells, before_fingerprints, after_fingerprints = pseudodata_flat_file(
                root_file,
                mode=args.mode,
                dry_run=args.dry_run,
                verbose=args.verbose,
                negative_bins=args.negative_bins,
                flow_bins=args.flow_bins,
            )

            changed_objects.extend(names)

        else:
            raise RuntimeError(
                "Unsupported TREx histogram layout. "
                "Expected either no top-level directories "
                "(flat files) or exactly one wrapper "
                "directory (nested files).\n"
                "Top-level directories: "
                f"{[name for name, _ in top_dirs]}"
            )

        if not changed_objects:
            top_keys = unique_key_names(root_file)

            raise RuntimeError(
                f"No data-like TH1 histograms found in {path}.\n"
                "Expected histogram or directory names "
                "containing 'data_jets', '_data_', or "
                "starting with 'data'.\n"
                f"Top-level keys: {top_keys}"
            )

        if not args.dry_run:
            metadata = {
                "input_sha256": original_hash,
                "layout": layout,
                "mode": args.mode,
                "rounding": (
                    "C++ std::lround "
                    "(nearest integer, half away from zero)"
                ),
                "negative_bins": args.negative_bins,
                "flow_bins": args.flow_bins,
                "changed_objects": changed_objects,
                "changed_object_count": len(
                    changed_objects
                ),
                "changed_cells": file_cells,
                "before_fingerprints": before_fingerprints,
                "after_fingerprints": after_fingerprints,
                "preserved_fingerprints": preserved_fingerprints,
                "timestamp_utc": datetime.now(
                    timezone.utc
                ).isoformat(),
            }

            root_file.cd()

            ROOT.TNamed(
                METADATA_KEY,
                json.dumps(
                    metadata,
                    sort_keys=True,
                ),
            ).Write(
                METADATA_KEY,
                ROOT.TObject.kOverwrite,
            )

    except Exception:
        root_file.Close()

        if work_path != path:
            work_path.unlink(missing_ok=True)

        raise

    root_file.Close()

    if not args.dry_run:
        check = ROOT.TFile.Open(
            str(work_path),
            "READ",
        )

        if (
            not check
            or check.IsZombie()
            or not check.Get(METADATA_KEY)
        ):
            if check:
                check.Close()

            work_path.unlink(missing_ok=True)

            raise RuntimeError(
                "Temporary pseudo-data output failed "
                f"validation: {work_path}"
            )

        check.Close()
        os.replace(work_path, path)

    summary.files_touched += (
        0
        if args.dry_run
        else 1
    )
    summary.histograms_modified += len(
        changed_objects
    )
    summary.cells_modified += file_cells

    print(
        f"Done: {path} | layout={layout} "
        f"histograms={len(changed_objects)} "
        f"cells={file_cells}"
    )


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Create deterministic TRExFitter pseudo-data in-place. "
            "No random Poisson toys are implemented."
        )
    )
    parser.add_argument("root_file", nargs="?", help="Compatibility positional ROOT file")
    parser.add_argument("--input-file", help="Single TRExFitter histogram ROOT file")
    parser.add_argument("--histograms-dir", help="Directory containing TRExFitter histogram ROOT files")
    parser.add_argument("--mode", choices=["round", "asimov"], default="round")
    parser.add_argument("--negative-bins", choices=["error", "clamp-zero"], default="error")
    parser.add_argument("--flow-bins", choices=["exclude", "include"], default="exclude")
    parser.add_argument(
        "--force", action="store_true",
        help="Reapply after review to a file already carrying pseudo-data metadata",
    )
    parser.add_argument("--dry-run", action="store_true", help="Only print what would be modified")
    parser.add_argument("--verbose", "--debug", dest="verbose", action="store_true")
    parser.add_argument(
        "--validate-xml",
        action="append",
        default=[],
        metavar="PATH",
        help="After transformation, validate one HistFactory XML file or directory of XML files.",
    )
    parser.add_argument(
        "--xml-base-dir",
        type=Path,
        help="Base directory for relative HistFactory InputFile paths (normally Fit/).",
    )
    parser.add_argument(
        "--validate-only",
        action="store_true",
        help="Validate existing metadata/XML without transforming histograms again.",
    )
    parser.add_argument(
        "--workspace",
        type=Path,
        help="Also require the workspace obsData total to match all XML data histograms.",
    )
    parser.add_argument("--workspace-name", default="combined")
    parser.add_argument("--workspace-data", default="obsData")
    parser.add_argument("--workspace-tolerance", type=float, default=1e-6)
    return parser


def main() -> int:
    parser = build_parser()
    args = parser.parse_args()
    _load_root()
    files = selected_files(args)
    if not files and not args.validate_only:
        parser.error("provide --input-file, --histograms-dir, or a positional ROOT file")
    if args.validate_only and not args.validate_xml:
        parser.error("--validate-only requires --validate-xml")
    if args.workspace and not args.validate_xml:
        parser.error("--workspace requires --validate-xml")

    summary = Summary()
    if not args.validate_only:
        for path in files:
            process_file(path, args, summary)

    if args.validate_xml:
        xml_paths = []
        for raw_path in args.validate_xml:
            path = Path(raw_path)
            if path.is_dir():
                xml_paths.extend(sorted(path.glob("*.xml")))
            elif path.is_file():
                xml_paths.append(path)
            else:
                raise FileNotFoundError(f"HistFactory XML path does not exist: {path}")
        validation = validate_histfactory_xml(
            xml_paths,
            base_dir=args.xml_base_dir,
        )
        print(
            "HistFactory XML validation: "
            f"data_references={validation['xml_data_references']} "
            f"root_files={validation['root_files']}"
        )
        if args.workspace:
            workspace_validation = validate_workspace_data_total(
                args.workspace,
                xml_paths,
                base_dir=args.xml_base_dir,
                workspace_name=args.workspace_name,
                data_name=args.workspace_data,
                tolerance=args.workspace_tolerance,
            )
            print(
                "Workspace data validation: "
                f"xml_root_total={workspace_validation['xml_root_total']:.12g} "
                f"workspace_total={workspace_validation['workspace_total']:.12g} "
                f"difference={workspace_validation['difference']:.12g}"
            )

    print("\n=== Deterministic pseudo-data summary ===")
    print(f"mode={args.mode}")
    print(f"files_touched={summary.files_touched}")
    print(f"histograms_modified={summary.histograms_modified}")
    print(f"cells_modified={summary.cells_modified}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
