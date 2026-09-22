#!/usr/bin/env python3
"""
Fast generator-yield mapping for ROOT histogram files.

Default:
  - only process top-level NOSYS and pTSplits directories;
  - preserve Sherpa template shapes;
  - map total yield to MG;
  - map total quadrature uncertainty to MG;
  - support TH1/TH2/TH3 through ROOT global-bin indexing;
  - support THnBase/THnSparse by fast total-yield scaling.

Default formula:
  N_out(cell)     = N_Sherpa(cell) * [sum(MG) / sum(Sherpa)]
  sigma_out(cell) = sigma_Sherpa(cell) * [quaderr(MG) / quaderr(Sherpa)]

Old exact MG-shape behaviour is available with:
  --mode binwise --error-mode mg_hist
"""

from __future__ import annotations

import argparse
import math
import os
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, List, Optional, Tuple
import uuid

ROOT = None
STRICT_MODE = True
EMPTY_SOURCE_POLICY = "error"
MAX_EMPTY_SOURCE_TARGET_YIELD = 0.0


def _load_root():
    global ROOT
    if ROOT is not None:
        return ROOT
    import ROOT as root

    ROOT = root
    ROOT.gROOT.SetBatch(True)
    ROOT.gInterpreter.Declare(r"""
#include <algorithm>
#include <cmath>
#include "TH1.h"
int map_histo_cells_fast(TH1* src, TH1* mg, TH1* out, int binwise, int errorMode, double contentScale, double errorScale) {
    if (!src || !mg || !out || src->GetNcells() != mg->GetNcells()) return -1;
    for (int bin = 0; bin < src->GetNcells(); ++bin) {
        const double ns = src->GetBinContent(bin);
        const double es = src->GetBinError(bin);
        const double nm = mg->GetBinContent(bin);
        const double em = mg->GetBinError(bin);
        out->SetBinContent(bin, binwise ? nm : contentScale * ns);
        double error = errorScale * es;
        if (errorMode == 1) error = std::abs(contentScale) * es;
        else if (errorMode == 2) error = em;
        else if (errorMode == 3) error = std::sqrt(std::max(nm, 0.0));
        else if (binwise) error = em;
        out->SetBinError(bin, error);
    }
    return out->GetNcells();
}

#include <vector>

std::vector<double> map_histo_total_fast(
    const TH1* hist, int includeFlow
) {
    if (!hist) return {};

    const int dim = hist->GetDimension();
    if (dim < 1 || dim > 3) return {};

    const int nx = hist->GetNbinsX();
    const int ny = dim >= 2 ? hist->GetNbinsY() : 0;
    const int nz = dim >= 3 ? hist->GetNbinsZ() : 0;

    const int x0 = includeFlow ? 0 : 1;
    const int x1 = includeFlow ? nx + 1 : nx;

    const int y0 = dim >= 2 ? (includeFlow ? 0 : 1) : 0;
    const int y1 = dim >= 2 ? (includeFlow ? ny + 1 : ny) : 0;

    const int z0 = dim >= 3 ? (includeFlow ? 0 : 1) : 0;
    const int z1 = dim >= 3 ? (includeFlow ? nz + 1 : nz) : 0;

    double sumw = 0.0;
    double sumw2 = 0.0;

    for (int ix = x0; ix <= x1; ++ix) {
        for (int iy = y0; iy <= y1; ++iy) {
            for (int iz = z0; iz <= z1; ++iz) {
                const int bin = hist->GetBin(ix, iy, iz);
                const double value = hist->GetBinContent(bin);
                const double error = hist->GetBinError(bin);
                sumw += value;
                sumw2 += error * error;
            }
        }
    }

    return {sumw, std::sqrt(sumw2)};
}
""")
    return ROOT


@dataclass
class Summary:
    mapped: int = 0
    empty_source_fallbacks: int = 0
    empty_source_fallback_yield: float = 0.0
    copied: int = 0
    skipped: int = 0
    warnings: int = 0
    max_rel_yield_diff: float = 0.0
    max_rel_error_diff: float = 0.0
    global_out_yield: float = 0.0
    global_mg_yield: float = 0.0


def _valid(obj) -> bool:
    if obj is None:
        return False
    try:
        if hasattr(obj, "IsZombie") and obj.IsZombie():
            return False
    except Exception:
        return False
    return True


def _inherits(obj, cls: str) -> bool:
    if not _valid(obj):
        return False
    try:
        return bool(obj.InheritsFrom(cls))
    except Exception:
        return False


def _unique_keys(directory: ROOT.TDirectory) -> List[str]:
    out = []
    seen = set()
    keys = directory.GetListOfKeys()
    if not keys:
        return out
    for key in keys:
        name = key.GetName()
        if name in seen:
            continue
        seen.add(name)
        out.append(name)
    return out


def _dim(hist) -> int:
    try:
        return int(hist.GetDimension())
    except Exception:
        return -1


def _axis(hist, i: int):
    if i == 0:
        return hist.GetXaxis()
    if i == 1:
        return hist.GetYaxis()
    if i == 2:
        return hist.GetZaxis()
    raise ValueError(i)


def _axis_edges_match(a, b, tol: float = 1e-9) -> bool:
    if int(a.GetNbins()) != int(b.GetNbins()):
        return False
    if abs(float(a.GetXmin()) - float(b.GetXmin())) > tol:
        return False
    if abs(float(a.GetXmax()) - float(b.GetXmax())) > tol:
        return False
    for ib in range(1, int(a.GetNbins()) + 1):
        if abs(float(a.GetBinLowEdge(ib)) - float(b.GetBinLowEdge(ib))) > tol:
            return False
        if abs(float(a.GetBinUpEdge(ib)) - float(b.GetBinUpEdge(ib))) > tol:
            return False
    return True


def _compatible_th1_family(src, mg) -> Tuple[bool, str]:
    ds = _dim(src)
    dm = _dim(mg)

    if ds != dm:
        return False, f"dimension mismatch source={ds}, mg={dm}"
    if ds not in (1, 2, 3):
        return False, f"unsupported TH1-family dimension={ds}"

    for i in range(ds):
        if not _axis_edges_match(_axis(src, i), _axis(mg, i)):
            return False, f"axis {i} mismatch"

    return True, ""


def _global_bin(hist, ix: int, iy: int = 0, iz: int = 0) -> int:
    d = _dim(hist)
    if d == 1:
        return int(hist.GetBin(ix))
    if d == 2:
        return int(hist.GetBin(ix, iy))
    if d == 3:
        return int(hist.GetBin(ix, iy, iz))
    raise ValueError(f"unsupported TH1-family dimension {d}")


def _th1_family_bins(hist, include_flow: bool) -> List[int]:
    d = _dim(hist)

    nx = int(hist.GetXaxis().GetNbins())
    xs = range(0, nx + 2) if include_flow else range(1, nx + 1)

    if d == 1:
        return [_global_bin(hist, ix) for ix in xs]

    ny = int(hist.GetYaxis().GetNbins())
    ys = range(0, ny + 2) if include_flow else range(1, ny + 1)

    if d == 2:
        return [_global_bin(hist, ix, iy) for ix in xs for iy in ys]

    nz = int(hist.GetZaxis().GetNbins())
    zs = range(0, nz + 2) if include_flow else range(1, nz + 1)

    if d == 3:
        return [_global_bin(hist, ix, iy, iz) for ix in xs for iy in ys for iz in zs]

    raise ValueError(f"unsupported TH1-family dimension {d}")


def _sum_bins(hist, bins: Iterable[int]) -> float:
    return float(sum(float(hist.GetBinContent(ib)) for ib in bins))


def _quaderr_bins(hist, bins: Iterable[int]) -> float:
    return math.sqrt(sum(float(hist.GetBinError(ib)) ** 2 for ib in bins))


def _rel(a: float, b: float) -> float:
    return abs(a - b) / max(abs(a), abs(b), 1e-30)


def _copy_obj(obj, out_dir: ROOT.TDirectory, name: str) -> None:
    out_dir.cd()
    try:
        clone = obj.Clone(name)
        if hasattr(clone, "SetDirectory"):
            clone.SetDirectory(0)
        clone.Write(name, ROOT.TObject.kOverwrite)
    except Exception:
        obj.Write(name, ROOT.TObject.kOverwrite)


def _write_hist(hist, out_dir: ROOT.TDirectory, name: str) -> None:
    out_dir.cd()
    hist.Write(name, ROOT.TObject.kOverwrite)


def _total_and_error_fast(hist, include_flow: bool):
    result = ROOT.map_histo_total_fast(hist, int(include_flow))
    if len(result) != 2:
        raise RuntimeError(
            f"Compiled total calculation failed for {hist.GetName()}"
        )
    return float(result[0]), float(result[1])



def _maybe_fallback_empty_source(
    src_obj,
    target_obj,
    out_dir,
    name,
    path,
    target_yield,
    source_total_error,
    summary,
    warnings,
):
    """Use the target histogram only when the source is genuinely empty.

    This is an explicit exception for a yield/shape hybrid: where the
    source has no available shape, preserve the complete target histogram.
    Signed target yields are supported; no arbitrary positive-yield
    requirement is imposed.
    """
    if EMPTY_SOURCE_POLICY != "target":
        return False

    if not math.isfinite(target_yield):
        raise RuntimeError(f"{path}: non-finite target yield")

    cap = MAX_EMPTY_SOURCE_TARGET_YIELD
    if cap > 0.0 and abs(target_yield) > cap:
        return False

    # A zero signed integral is not sufficient evidence of an empty
    # histogram: positive and negative event weights can cancel.
    if int(src_obj.GetEntries()) != 0 or source_total_error != 0.0:
        return False

    # For TH1/TH2/TH3, also inspect the actual stored bin contents and
    # uncertainties, including flow bins.
    if src_obj.InheritsFrom("TH1"):
        for ibin in range(int(src_obj.GetNcells())):
            if (
                src_obj.GetBinContent(ibin) != 0.0
                or src_obj.GetBinError(ibin) != 0.0
            ):
                return False

    # THn parents are checked using their entry count and projected
    # total statistical error, calculated by the existing mapper.
    out = target_obj.Clone(name)
    if hasattr(out, "SetDirectory"):
        out.SetDirectory(0)

    _write_hist(out, out_dir, name)

    summary.mapped += 1
    summary.empty_source_fallbacks += 1
    summary.empty_source_fallback_yield += target_yield

    # The output is an exact clone of the target for this category.
    summary.global_out_yield += target_yield
    summary.global_mg_yield += target_yield

    warning = (
        f"EMPTY_SOURCE_FALLBACK: {path}: "
        f"source entries=0, target signed yield={target_yield:.12g}; "
        "copied complete target histogram including bin errors"
    )
    warnings.append(warning)
    summary.warnings += 1
    return True


def _map_th1_family(
    src_obj,
    mg_obj,
    out_dir: ROOT.TDirectory,
    name: str,
    path: str,
    mode: str,
    error_mode: str,
    include_flow_totals: bool,
    summary: Summary,
    warnings: List[str],
) -> None:
    ok, reason = _compatible_th1_family(src_obj, mg_obj)
    if not ok:
        if STRICT_MODE:
            raise RuntimeError(f"{path}: incompatible histograms ({reason})")
        warnings.append(f"{path}: incompatible histograms ({reason}); copying Sherpa")
        summary.warnings += 1
        summary.copied += 1
        _copy_obj(src_obj, out_dir, name)
        return

    src_sum, src_err = _total_and_error_fast(src_obj, include_flow_totals)
    mg_sum, mg_err = _total_and_error_fast(mg_obj, include_flow_totals)

    effective_mode = "yield" if mode == "regionwise" else mode

    if effective_mode == "yield":
        if src_sum == 0.0 and mg_sum != 0.0:
            if _maybe_fallback_empty_source(
                src_obj, mg_obj, out_dir, name, path, mg_sum, src_err, summary, warnings
            ):
                return
            if STRICT_MODE:
                raise ZeroDivisionError(
                    f"{path}: source normalization denominator is zero while target is {mg_sum}"
                )
            warnings.append(f"{path}: Sherpa total is zero but MG is nonzero; using binwise fallback")
            summary.warnings += 1
            effective_mode = "binwise"
            content_scale = 1.0
            error_scale = 1.0
        else:
            content_scale = mg_sum / src_sum if src_sum != 0.0 else 0.0
            error_scale = mg_err / src_err if src_err != 0.0 else abs(content_scale)
    else:
        content_scale = 1.0
        error_scale = 1.0

    out = src_obj.Clone(name)
    out.SetDirectory(0)
    out.Reset("ICES")

    error_codes = {"yield": 0, "source_scaled": 1, "mg_hist": 2, "mg_sqrt": 3}
    transformed = int(ROOT.map_histo_cells_fast(
        src_obj, mg_obj, out, int(effective_mode == "binwise"),
        error_codes[error_mode], content_scale, error_scale,
    ))
    if transformed < 0:
        raise RuntimeError(f"{path}: compiled TH1/TH2/TH3 transformation failed")

    _write_hist(out, out_dir, name)

    out_sum, out_err = _total_and_error_fast(out, include_flow_totals)

    summary.mapped += 1
    summary.global_out_yield += out_sum
    summary.global_mg_yield += mg_sum
    summary.max_rel_yield_diff = max(summary.max_rel_yield_diff, _rel(out_sum, mg_sum))
    summary.max_rel_error_diff = max(summary.max_rel_error_diff, _rel(out_err, mg_err))


def _thn_total_and_error(hist) -> Tuple[float, float]:
    """Project one axis to obtain the THn total and quadrature error."""
    try:
        proj = hist.Projection(0)
        if not proj:
            raise RuntimeError("Projection(0) returned no histogram")
        proj.SetDirectory(0)
        bins = _th1_family_bins(proj, False)
        return _sum_bins(proj, bins), _quaderr_bins(proj, bins)
    except Exception as exc:
        raise RuntimeError(
            f"Failed to compute THn total/error for {hist.GetName()}: {exc}"
        ) from exc


def _compatible_thn(src, mg) -> Tuple[bool, str]:
    try:
        ds = int(src.GetNdimensions())
        dm = int(mg.GetNdimensions())
    except Exception:
        return False, "could not read dimensionality"

    if ds != dm:
        return False, f"dimension mismatch source={ds}, mg={dm}"

    for ia in range(ds):
        try:
            if not _axis_edges_match(src.GetAxis(ia), mg.GetAxis(ia)):
                return False, f"axis {ia} mismatch"
        except Exception:
            return False, f"could not compare axis {ia}"

    return True, ""


def _map_thn(
    src_obj,
    mg_obj,
    out_dir: ROOT.TDirectory,
    name: str,
    path: str,
    mode: str,
    error_mode: str,
    summary: Summary,
    warnings: List[str],
) -> None:
    ok, reason = _compatible_thn(src_obj, mg_obj)
    if not ok:
        if STRICT_MODE:
            raise RuntimeError(f"{path}: incompatible THn ({reason})")
        warnings.append(f"{path}: incompatible THn ({reason}); copying Sherpa")
        summary.warnings += 1
        summary.copied += 1
        _copy_obj(src_obj, out_dir, name)
        return

    effective_mode = "yield" if mode == "regionwise" else mode

    if effective_mode == "binwise":
        out = mg_obj.Clone(name)
        _write_hist(out, out_dir, name)
        summary.mapped += 1
        warnings.append(f"{path}: THn binwise mode implemented by cloning MG")
        summary.warnings += 1
        return

    src_sum, src_err = _thn_total_and_error(src_obj)
    mg_sum, mg_err = _thn_total_and_error(mg_obj)

    if src_sum == 0.0 and mg_sum != 0.0:
        if _maybe_fallback_empty_source(
            src_obj, mg_obj, out_dir, name, path, mg_sum, src_err, summary, warnings
        ):
            return
        if STRICT_MODE:
            raise ZeroDivisionError(
                f"{path}: THn source normalization denominator is zero while target is {mg_sum}"
            )
        warnings.append(f"{path}: THn Sherpa total zero but MG nonzero; copying Sherpa")
        summary.warnings += 1
        summary.copied += 1
        _copy_obj(src_obj, out_dir, name)
        return

    scale = mg_sum / src_sum if src_sum != 0.0 else 0.0

    out = src_obj.Clone(name)
    out.Scale(scale)
    _write_hist(out, out_dir, name)

    out_sum, out_err = _thn_total_and_error(out)

    summary.mapped += 1
    summary.global_out_yield += out_sum
    summary.global_mg_yield += mg_sum
    summary.max_rel_yield_diff = max(summary.max_rel_yield_diff, _rel(out_sum, mg_sum))
    summary.max_rel_error_diff = max(summary.max_rel_error_diff, _rel(out_err, mg_err))

    if error_mode == "yield":
        warnings.append(
            f"{path}: THn content scaled to MG yield; independent total-error remap "
            f"is not applied for THn, since ROOT Scale() scales stored errors by the same factor"
        )
        summary.warnings += 1


def _process_tree(
    src_dir: ROOT.TDirectory,
    mg_dir: Optional[ROOT.TDirectory],
    out_dir: ROOT.TDirectory,
    path_prefix: str,
    mode: str,
    error_mode: str,
    include_flow_totals: bool,
    summary: Summary,
    warnings: List[str],
) -> None:
    for name in _unique_keys(src_dir):
        src_obj = src_dir.Get(name)
        if not _valid(src_obj):
            summary.skipped += 1
            warnings.append(f"{path_prefix}{name}: unreadable source object")
            summary.warnings += 1
            continue

        path = f"{path_prefix}{name}"

        if _inherits(src_obj, "TDirectory"):
            out_sub = out_dir.GetDirectory(name)
            if not out_sub:
                out_sub = out_dir.mkdir(name)

            mg_sub = mg_dir.Get(name) if _valid(mg_dir) else None
            if not _valid(mg_sub) or not _inherits(mg_sub, "TDirectory"):
                if STRICT_MODE:
                    raise RuntimeError(f"{path}/: target directory is missing")
                warnings.append(f"{path}/: MG directory missing; copying/mapping unavailable subtree as Sherpa")
                summary.warnings += 1
                _process_tree(
                    src_obj,
                    None,
                    out_sub,
                    path + "/",
                    mode,
                    error_mode,
                    include_flow_totals,
                    summary,
                    warnings,
                )
            else:
                _process_tree(
                    src_obj,
                    mg_sub,
                    out_sub,
                    path + "/",
                    mode,
                    error_mode,
                    include_flow_totals,
                    summary,
                    warnings,
                )
            continue

        if not _valid(mg_dir):
            if STRICT_MODE:
                raise RuntimeError(f"{path}: target directory is missing")
            _copy_obj(src_obj, out_dir, name)
            summary.copied += 1
            continue

        mg_obj = mg_dir.Get(name)
        if not _valid(mg_obj):
            if STRICT_MODE:
                raise RuntimeError(f"{path}: target object is missing")
            warnings.append(f"{path}: MG object missing; copying Sherpa")
            summary.warnings += 1
            summary.copied += 1
            _copy_obj(src_obj, out_dir, name)
            continue

        if _inherits(src_obj, "TH1"):
            if not _inherits(mg_obj, "TH1"):
                if STRICT_MODE:
                    raise RuntimeError(f"{path}: target object is not TH1-family")
                warnings.append(f"{path}: MG object is not TH1-family; copying Sherpa")
                summary.warnings += 1
                summary.copied += 1
                _copy_obj(src_obj, out_dir, name)
                continue

            _map_th1_family(
                src_obj,
                mg_obj,
                out_dir,
                name,
                path,
                mode,
                error_mode,
                include_flow_totals,
                summary,
                warnings,
            )
            continue

        if _inherits(src_obj, "THnBase") or _inherits(src_obj, "THnSparse"):
            if not (_inherits(mg_obj, "THnBase") or _inherits(mg_obj, "THnSparse")):
                if STRICT_MODE:
                    raise RuntimeError(f"{path}: target object is not THn")
                warnings.append(f"{path}: MG object is not THn; copying Sherpa")
                summary.warnings += 1
                summary.copied += 1
                _copy_obj(src_obj, out_dir, name)
                continue

            _map_thn(
                src_obj,
                mg_obj,
                out_dir,
                name,
                path,
                mode,
                error_mode,
                summary,
                warnings,
            )
            continue

        _copy_obj(src_obj, out_dir, name)
        summary.copied += 1


def _split_csv(value: str) -> List[str]:
    return [x.strip() for x in str(value).split(",") if x.strip()]


def _batch_target_topdirs(subdir: str) -> str:
    if subdir == "all":
        return "NOSYS"
    if subdir == "splitByPt":
        return "pTSplits"
    return "NOSYS,pTSplits"


def _run_batch(args) -> int:
    results_dir = Path(args.results_dir)
    periods = _split_csv(args.periods)
    subdirs = _split_csv(args.subdirs)

    if not periods:
        print("ERROR: --periods did not select any periods")
        return 2
    if not subdirs:
        print("ERROR: --subdirs did not select any subdirectories")
        return 2

    failures = 0
    for subdir in subdirs:
        subdir_path = results_dir / subdir
        for period in periods:
            sherpa_file = subdir_path / f"Zll_Z_jets_Sherpa_{period}.root"
            mg_file = subdir_path / f"Zll_Z_jets_MadGraph_{period}.root"
            output_file = subdir_path / f"Zll_Z_jets_MAPPED_to_MG_{period}.root"

            if not sherpa_file.exists():
                print(f"ERROR: missing Sherpa file: {sherpa_file}")
                failures += 1
                continue
            if not mg_file.exists():
                print(f"ERROR: missing MG file: {mg_file}")
                failures += 1
                continue

            single_args = argparse.Namespace(**vars(args))
            single_args.sherpa_file = str(sherpa_file)
            single_args.mg_file = str(mg_file)
            single_args.output_file = str(output_file)
            if not getattr(args, "_target_topdirs_explicit", False):
                single_args.target_topdirs = _batch_target_topdirs(subdir)

            print(
                "INFO: mapping "
                f"subdir={subdir} period={period} target_topdirs={single_args.target_topdirs}"
            )
            code = _run_single(single_args)
            if code != 0:
                failures += 1

    if failures:
        print(f"ERROR: batch mapping completed with failures={failures}")
        return 1
    return 0



# The public names describe the generator providing the shapes or yields.
# Additional physical input generators can be registered here later.
_NAMED_PRIMARY_INPUTS = {
    "ttbar": {
        "ttbar_nonallhad": "Pythia",
        "ttbar_nonallhad_Herwig": "Herwig",
        "ttbar_nonallhad_Sherpa": "Sherpa",
    },
    "zll": {
        "Zll_Z_jets_Sherpa": "Sherpa",
        "Zll_Z_jets_MadGraph": "MadGraph",
    },
}

_MAPPED_PREFIXES = {
    "ttbar": "ttbar_nonallhad",
    "zll": "Zll_Z_jets",
}


def _named_output_stem(shape: str, yields: str) -> str:
    """Return a topology-specific canonical stem for a yield/shape hybrid."""
    matches = [
        topology
        for topology, inputs in _NAMED_PRIMARY_INPUTS.items()
        if shape in inputs and yields in inputs
    ]

    if len(matches) != 1:
        raise ValueError(
            "Shape and yield sources must be distinct supported primary "
            "samples belonging to the same topology. "
            f"Got shape={shape!r}, yields={yields!r}"
        )

    if shape == yields:
        raise ValueError("Shape and yield inputs must be different samples")

    topology = matches[0]
    inputs = _NAMED_PRIMARY_INPUTS[topology]

    return (
        f"{_MAPPED_PREFIXES[topology]}_"
        f"{inputs[shape]}Shape_{inputs[yields]}Yield"
    )


def _run_named_batch(args) -> int:
    """Map both Fit input directories with one consistent sample stem.

    All source/target files are checked before mapping starts. Both mapped
    files are staged and validated before either final output is published.
    """
    root_setting = args.results_dir or os.environ.get(
        "SIM_CALI_POSTPROCESS_ROOT"
    )
    if not root_setting:
        raise ValueError(
            "Provide --results-dir or set SIM_CALI_POSTPROCESS_ROOT"
        )

    root = Path(root_setting).expanduser().resolve()
    stem = _named_output_stem(args.shape, args.yields)

    if args.mode not in {"yield", "regionwise"}:
        raise ValueError(
            "Named Shape/Yield outputs require yield mapping; "
            "use explicit single-file mode for binwise replacement"
        )

    jobs = []
    for subdir, topdir in (
        ("all", "NOSYS"),
        ("splitByPt", "pTSplits"),
    ):
        folder = root / subdir

        shape_file = folder / f"{args.shape}_{args.period}.root"
        yield_file = folder / f"{args.yields}_{args.period}.root"
        final_file = folder / f"{stem}_{args.period}.root"

        for input_file in (shape_file, yield_file):
            if not input_file.is_file():
                raise FileNotFoundError(
                    f"Missing {subdir} input: {input_file}"
                )

        if final_file.exists() and not args.overwrite:
            raise FileExistsError(
                f"Mapped output already exists: {final_file}. "
                "Use --overwrite only if you intend to replace it."
            )

        jobs.append((shape_file, yield_file, final_file, topdir))

    staged = []
    try:
        for shape_file, yield_file, final_file, topdir in jobs:
            stage = final_file.parent / (
                f".{final_file.name}.maphisto-stage-{uuid.uuid4().hex}"
            )
            staged.append((stage, final_file))

            one = argparse.Namespace(**vars(args))
            one.sherpa_file = str(shape_file)
            one.mg_file = str(yield_file)
            one.output_file = str(stage)
            one.target_topdirs = topdir

            print(
                f"Mapping {topdir}: "
                f"shape={shape_file.name}, yields={yield_file.name}"
            )

            result = _run_single(one)
            if result != 0:
                raise RuntimeError(
                    f"Mapping failed for {topdir}, exit code {result}"
                )

        # Both ROOT files have now passed the existing mapping checks.
        # Recheck before publication in case a second process wrote an
        # output during this run.
        if not args.overwrite:
            for _, final_file in staged:
                if final_file.exists():
                    raise FileExistsError(
                        f"Output appeared during mapping: {final_file}"
                    )

        for stage, final_file in staged:
            os.replace(stage, final_file)
            print(f"OUTPUT: {final_file}")

        print(f"FIT SAMPLE STEM: {stem}")
        return 0

    finally:
        for stage, _ in staged:
            stage.unlink(missing_ok=True)


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Fast targeted generator-yield mapping")
    parser.add_argument("--shape", help="Canonical primary sample supplying histogram shapes")
    parser.add_argument("--yields", help="Canonical primary sample supplying category yields")
    parser.add_argument("--period", choices=("run2", "run3"), default="run3")
    parser.add_argument(
        "--overwrite", action="store_true",
        help="Permit replacement of existing named Shape/Yield outputs",
    )
    parser.add_argument("--sherpa-file")
    parser.add_argument("--mg-file")
    parser.add_argument("--output-file")
    parser.add_argument(
        "--results-dir",
        help="Batch mode base directory containing all/ and/or splitByPt/.",
    )
    parser.add_argument(
        "--periods",
        default="run2",
        help="Comma-separated periods for batch mode, e.g. run2,run3.",
    )
    parser.add_argument(
        "--subdirs",
        default="all,splitByPt",
        help="Comma-separated batch subdirectories. Default: all,splitByPt.",
    )

    parser.add_argument(
        "--mode",
        choices=["yield", "regionwise", "binwise"],
        default="yield",
        help="Default yield preserves Sherpa shape and maps total yield. regionwise is alias.",
    )
    parser.add_argument(
        "--error-mode",
        choices=["yield", "source_scaled", "mg_hist", "mg_sqrt"],
        default="yield",
        help="Default yield maps total quadrature uncertainty to MG.",
    )
    parser.add_argument(
        "--target-topdirs",
        default=None,
        help=(
            "Comma-separated top-level directories to process. "
            "Single-file default: NOSYS,pTSplits. Batch defaults: all -> NOSYS, "
            "splitByPt -> pTSplits."
        ),
    )
    parser.add_argument(
        "--include-flow-bins",
        action="store_true",
        help="Use underflow/overflow cells in yield and uncertainty scale factors.",
    )
    parser.add_argument(
        "--copy-non-target-topdirs",
        action="store_true",
        help="Copy non-target top-level objects/directories. Slower; default skips them.",
    )
    parser.add_argument("--warn-limit", type=int, default=50)
    parser.add_argument(
        "--development-copy-source",
        action="store_true",
        help="Allow missing/incompatible target objects to copy the source and record warnings.",
    )
    parser.add_argument(
        "--empty-source-policy",
        choices=("error", "target"),
        default="error",
        help=(
            "Default: fail if source yield is zero and target yield is nonzero. "
            "target: explicitly use the target shape for qualifying empty "
            "source categories."
        ),
    )
    parser.add_argument(
        "--max-empty-source-yield",
        type=float,
        default=0.0,
        help=(
            "Optional maximum absolute target yield for an empty-source "
            "fallback; 0 (default) means no yield cap."
        ),
    )
    return parser


def main() -> int:
    parser = _build_parser()
    args = parser.parse_args()
    if args.empty_source_policy == "target":
        if args.error_mode != "source_scaled":
            parser.error(
                "--empty-source-policy target requires "
                "--error-mode source_scaled"
            )
        if (
            not math.isfinite(args.max_empty_source_yield)
            or args.max_empty_source_yield < 0
        ):
            parser.error(
                "--max-empty-source-yield must be finite and non-negative"
            )

    _load_root()
    global STRICT_MODE, EMPTY_SOURCE_POLICY, MAX_EMPTY_SOURCE_TARGET_YIELD
    STRICT_MODE = not args.development_copy_source
    EMPTY_SOURCE_POLICY = args.empty_source_policy
    MAX_EMPTY_SOURCE_TARGET_YIELD = args.max_empty_source_yield
    args._target_topdirs_explicit = args.target_topdirs is not None
    if args.target_topdirs is None:
        args.target_topdirs = "NOSYS,pTSplits"

    if bool(args.shape) != bool(args.yields):
        parser.error("--shape and --yields must be supplied together")

    if args.shape:
        return _run_named_batch(args)

    if args.results_dir:
        return _run_batch(args)

    missing = [
        option
        for option, value in (
            ("--sherpa-file", args.sherpa_file),
            ("--mg-file", args.mg_file),
            ("--output-file", args.output_file),
        )
        if not value
    ]
    if missing:
        parser.error(
            "single-file mode requires "
            + ", ".join(missing)
            + " or use --results-dir for batch mode"
        )

    return _run_single(args)


def _run_single_impl(args) -> int:

    target_topdirs = {x.strip().strip("/") for x in args.target_topdirs.split(",") if x.strip()}
    if not target_topdirs:
        raise SystemExit("ERROR: no target top-level directories selected")

    src_f = ROOT.TFile.Open(args.sherpa_file, "READ")
    mg_f = ROOT.TFile.Open(args.mg_file, "READ")

    if not src_f or src_f.IsZombie():
        print(f"ERROR: cannot open Sherpa file: {args.sherpa_file}")
        return 2
    if not mg_f or mg_f.IsZombie():
        print(f"ERROR: cannot open MG file: {args.mg_file}")
        return 2

    out_f = ROOT.TFile.Open(args.output_file, "RECREATE")
    if not out_f or out_f.IsZombie():
        print(f"ERROR: cannot create output file: {args.output_file}")
        return 2

    summary = Summary()
    warnings: List[str] = []

    for top in _unique_keys(src_f):
        src_obj = src_f.Get(top)
        if not _valid(src_obj):
            continue

        if top not in target_topdirs:
            if args.copy_non_target_topdirs:
                _copy_obj(src_obj, out_f, top)
                summary.copied += 1
            else:
                summary.skipped += 1
            continue

        mg_obj = mg_f.Get(top)

        if _inherits(src_obj, "TDirectory"):
            out_sub = out_f.GetDirectory(top)
            if not out_sub:
                out_sub = out_f.mkdir(top)

            if not _valid(mg_obj) or not _inherits(mg_obj, "TDirectory"):
                if STRICT_MODE:
                    raise RuntimeError(f"{top}/: target top-level directory is missing or incompatible")
                warnings.append(f"{top}/: MG top directory missing; copying/mapping unavailable subtree as Sherpa")
                summary.warnings += 1
                _process_tree(
                    src_obj,
                    None,
                    out_sub,
                    top + "/",
                    args.mode,
                    args.error_mode,
                    args.include_flow_bins,
                    summary,
                    warnings,
                )
            else:
                _process_tree(
                    src_obj,
                    mg_obj,
                    out_sub,
                    top + "/",
                    args.mode,
                    args.error_mode,
                    args.include_flow_bins,
                    summary,
                    warnings,
                )
        else:
            # Rare case: selected top-level object is itself a histogram.
            if not _valid(mg_obj):
                if STRICT_MODE:
                    raise RuntimeError(f"{top}: target top-level object is missing")
                _copy_obj(src_obj, out_f, top)
                summary.copied += 1
            elif _inherits(src_obj, "TH1") and _inherits(mg_obj, "TH1"):
                _map_th1_family(
                    src_obj,
                    mg_obj,
                    out_f,
                    top,
                    top,
                    args.mode,
                    args.error_mode,
                    args.include_flow_bins,
                    summary,
                    warnings,
                )
            elif (_inherits(src_obj, "THnBase") or _inherits(src_obj, "THnSparse")) and (
                _inherits(mg_obj, "THnBase") or _inherits(mg_obj, "THnSparse")
            ):
                _map_thn(
                    src_obj,
                    mg_obj,
                    out_f,
                    top,
                    top,
                    args.mode,
                    args.error_mode,
                    summary,
                    warnings,
                )
            else:
                if STRICT_MODE:
                    raise RuntimeError(f"{top}: target top-level object has an incompatible ROOT class")
                _copy_obj(src_obj, out_f, top)
                summary.copied += 1

    out_f.cd()
    ROOT.TObjString(
        "\n".join(
            warning for warning in warnings
            if warning.startswith("EMPTY_SOURCE_FALLBACK:")
        )
    ).Write("maphisto_empty_source_fallbacks", ROOT.TObject.kOverwrite)
    ROOT.TNamed(
        "maphisto_provenance",
        f"shape_file={args.sherpa_file};"
        f"yield_file={args.mg_file};"
        f"mode={args.mode};error_mode={args.error_mode};"
        f"include_flow_bins={args.include_flow_bins}",
    ).Write("maphisto_provenance", ROOT.TObject.kOverwrite)
    out_f.Write()
    out_f.Close()
    src_f.Close()
    mg_f.Close()

    global_rel_yield = _rel(summary.global_out_yield, summary.global_mg_yield)

    print("\n=== Fast Mapping Summary ===")
    print(f"mode={'yield' if args.mode == 'regionwise' else args.mode}")
    print(f"error_mode={args.error_mode}")
    print(f"target_topdirs={','.join(sorted(target_topdirs))}")
    print(f"include_flow_bins={args.include_flow_bins}")
    print(f"mapped_histograms={summary.mapped}")
    print(f"empty_source_fallbacks={summary.empty_source_fallbacks}")
    print(
        "empty_source_fallback_target_yield="
        f"{summary.empty_source_fallback_yield:.12g}"
    )
    print(f"copied_objects={summary.copied}")
    print(f"skipped_top_level_objects={summary.skipped}")
    print(f"global_out_yield={summary.global_out_yield:.6f}")
    print(f"global_mg_yield ={summary.global_mg_yield:.6f}")
    print(f"global_rel_yield_diff={global_rel_yield:.6e}")
    print(f"max_hist_rel_yield_diff={summary.max_rel_yield_diff:.6e}")
    print(f"max_hist_rel_error_diff={summary.max_rel_error_diff:.6e}")
    print(f"warnings={summary.warnings}")

    if warnings:
        print("\n=== Warnings (truncated) ===")
        for w in warnings[: args.warn_limit]:
            print(f"WARN: {w}")
        if len(warnings) > args.warn_limit:
            print(f"... {len(warnings) - args.warn_limit} more warnings")

    if summary.mapped == 0:
        print("ERROR: no histograms mapped")
        return 3

    if args.mode in ("yield", "regionwise") and summary.max_rel_yield_diff > 1e-8:
        print("ERROR: yield mode expected per-histogram yield closure to MG")
        return 4

    if args.mode in ("yield", "regionwise") and args.error_mode == "yield" and summary.max_rel_error_diff > 1e-8:
        print("ERROR: yield error-mode expected per-histogram total-error closure to MG")
        return 5

    print("\nDONE: mapped ROOT file written successfully")
    return 0


def _run_single(args) -> int:
    output = Path(args.output_file)
    output.parent.mkdir(parents=True, exist_ok=True)
    temporary = output.parent / f".{output.name}.maphisto-tmp-{os.getpid()}-{uuid.uuid4().hex}"
    temporary_args = argparse.Namespace(**vars(args))
    temporary_args.output_file = str(temporary)
    try:
        code = _run_single_impl(temporary_args)
        if code != 0:
            return code
        check = ROOT.TFile.Open(str(temporary), "READ")
        if not check or check.IsZombie():
            raise RuntimeError(f"Temporary MapHisto output is unreadable: {temporary}")
        check.Close()
        os.replace(temporary, output)
        return 0
    finally:
        temporary.unlink(missing_ok=True)


if __name__ == "__main__":
    raise SystemExit(main())
