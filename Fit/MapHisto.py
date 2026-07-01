#!/usr/bin/env python3
"""
Build generator-mapped ROOT histograms outside TRExFitter.

Default behavior (binwise mapping):
  N_out(i) = (N_MG(i)/N_Sherpa(i)) * N_Sherpa(i) = N_MG(i)
  sigma_out(i) = sqrt(max(N_MG(i), 0))

This guarantees per-bin closure to MG and assigns MG statistical precision.

Optional behavior (regionwise mapping) keeps Sherpa per-bin shape and matches
only total yield per histogram:
  k = sum_i N_MG(i) / sum_i N_Sherpa(i)
  N_out(i) = k * N_Sherpa(i)

Validation summary is printed at the end.
"""

from __future__ import annotations

import argparse
import math
import sys
from dataclasses import dataclass
from typing import Dict, List, Tuple

import ROOT

ROOT.gROOT.SetBatch(True)


@dataclass
class HistCheck:
    path: str
    sum_out: float
    sum_mg: float
    rel_global_diff: float
    max_bin_abs_diff: float
    max_bin_rel_diff: float
    eff_max_abs_diff: float
    eff_max_rel_diff: float
    

def _unique_keys(directory: ROOT.TDirectory) -> List[str]:
    """Return unique key names (latest cycle only)."""
    names = []
    seen = set()
    for key in directory.GetListOfKeys():
        name = key.GetName()
        if name in seen:
            continue
        seen.add(name)
        names.append(name)
    return names


def _is_valid_root_object(obj) -> bool:
    """Check if object is a valid non-null ROOT object."""
    if obj is None:
        return False
    try:
        # Check if it's a null pointer (PyROOT specific)
        if hasattr(obj, 'IsZombie') and obj.IsZombie():
            return False
        return True
    except:
        return False


def _is_hist(obj) -> bool:
    """Check if object is a valid ROOT histogram object."""
    if not _is_valid_root_object(obj):
        return False
    try:
        return bool(obj.InheritsFrom("TH1"))
    except Exception:
        return False


def _hist_dimension(obj) -> int:
    """Return ROOT histogram dimension, or -1 if unavailable."""
    try:
        return int(obj.GetDimension())
    except Exception:
        return -1


def _copy_or_map_tree(
    src_dir: ROOT.TDirectory,
    mg_dir: ROOT.TDirectory,
    out_dir: ROOT.TDirectory,
    mode: str,
    err_mode: str,
    checks: List[HistCheck],
    warnings: List[str],
    parent_path: str = "",
) -> None:
    for name in _unique_keys(src_dir):
        src_obj = src_dir.Get(name)
        if not _is_valid_root_object(src_obj):
            warnings.append(f"Skipping unreadable source object: {parent_path}{name}")
            continue

        cur_path = f"{parent_path}{name}"

        if src_obj.InheritsFrom("TDirectory"):
            out_sub = out_dir.mkdir(name)
            mg_sub = mg_dir.Get(name) if mg_dir else None
            
            # ✅ FIX: Check if mg_sub is valid before using
            if not _is_valid_root_object(mg_sub) or not mg_sub.InheritsFrom("TDirectory"):
                warnings.append(
                    f"MG directory missing for {cur_path}/; copying source subtree unchanged"
                )
                _copy_or_map_tree(src_obj, ROOT.TDirectory(), out_sub, mode, err_mode, checks, warnings, cur_path + "/")
            else:
                _copy_or_map_tree(src_obj, mg_sub, out_sub, mode, err_mode, checks, warnings, cur_path + "/")
            continue

        # Non-hist objects: copy as-is
        if not _is_hist(src_obj):
            out_dir.cd()
            src_obj.Write(name)
            continue

        # ✅ FIX: Get MG histogram with proper null checking
        mg_obj = mg_dir.Get(name) if mg_dir else None
        if not _is_valid_root_object(mg_obj):
            warnings.append(f"MG histogram missing for {cur_path}; copying source histogram")
            out_dir.cd()
            src_obj.Write(name)
            continue
            
        if not _is_hist(mg_obj):
            warnings.append(f"MG object is not a histogram for {cur_path}; copying source histogram")
            out_dir.cd()
            src_obj.Write(name)
            continue

        src_h = src_obj.Clone()
        mg_h = mg_obj.Clone()
        src_h.SetDirectory(0)
        mg_h.SetDirectory(0)

        # This mapper is intentionally 1D-only.
        # TH2/TH3 inherit from TH1 in ROOT, so they pass InheritsFrom("TH1"),
        # but the mapping/integral/bin-loop logic below is written for 1D TH1s.
        src_dim = _hist_dimension(src_h)
        mg_dim = _hist_dimension(mg_h)
        if src_dim != 1 or mg_dim != 1:
            warnings.append(
                f"Skipping non-1D histogram {cur_path}: "
                f"source dimension={src_dim}, MG dimension={mg_dim}; copying source unchanged"
            )
            out_dir.cd()
            src_h.Write(name)
            continue

        # Validate compatibility
        if src_h.GetNbinsX() != mg_h.GetNbinsX():
            warnings.append(
                f"Binning mismatch for {cur_path}: source nbins={src_h.GetNbinsX()} vs mg nbins={mg_h.GetNbinsX()}; copying source"
            )
            out_dir.cd()
            src_h.Write(name)
            continue

        for b in range(1, src_h.GetNbinsX() + 1):
            x1_src = src_h.GetXaxis().GetBinLowEdge(b)
            x1_mg = mg_h.GetXaxis().GetBinLowEdge(b)
            x2_src = src_h.GetXaxis().GetBinUpEdge(b)
            x2_mg = mg_h.GetXaxis().GetBinUpEdge(b)
            if abs(x1_src - x1_mg) > 1e-9 or abs(x2_src - x2_mg) > 1e-9:
                warnings.append(
                    f"Axis edge mismatch for {cur_path} bin {b}; copying source"
                )
                out_dir.cd()
                src_h.Write(name)
                break
        else:
            out_h = src_h.Clone(name)
            out_h.Reset("ICE")

            # Histogram-wide factor for regionwise mapping
            k_region = 1.0
            if mode == "regionwise":
                s_sum = src_h.Integral(0, src_h.GetNbinsX()+1)
                m_sum = mg_h.Integral(0, mg_h.GetNbinsX()+1)
                if s_sum > 0:
                    k_region = m_sum / s_sum
                elif m_sum > 0:
                    warnings.append(
                        f"Zero Sherpa integral but nonzero MG integral in {cur_path}; using binwise fallback for this histogram"
                    )
                    k_region = None

            max_abs = 0.0
            max_rel = 0.0

            # Fill visible bins
            for b in range(1, src_h.GetNbinsX() + 1):
                ns = float(src_h.GetBinContent(b))
                nm = float(mg_h.GetBinContent(b))

                if mode == "binwise" or k_region is None:
                    if ns != 0.0:
                        k = nm / ns
                        n_out = k * ns
                    else:
                        n_out = nm
                        if nm != 0.0:
                            warnings.append(
                                f"Sherpa bin is zero while MG is nonzero for {cur_path} bin {b}; setting out=MG"
                            )
                else:
                    n_out = k_region * ns

                if err_mode == "mg_sqrt":
                    sigma = math.sqrt(max(nm, 0.0))
                else:
                    sigma = float(mg_h.GetBinError(b))

                out_h.SetBinContent(b, n_out)
                out_h.SetBinError(b, sigma)

                diff = abs(n_out - nm)
                if abs(nm) > 1e-6:
                    rel = diff / abs(nm)
                else:
                    rel = 0.0
                if diff > max_abs:
                    max_abs = diff
                if rel > max_rel:
                    max_rel = rel

            # Preserve under/overflow
            for b in (0, src_h.GetNbinsX() + 1):
                ns = float(src_h.GetBinContent(b))
                nm = float(mg_h.GetBinContent(b))
                if mode == "regionwise" and k_region is not None:
                    n_out = k_region * ns
                else:
                    n_out = nm
                sigma = math.sqrt(max(nm, 0.0)) if err_mode == "mg_sqrt" else float(mg_h.GetBinError(b))
                out_h.SetBinContent(b, n_out)
                out_h.SetBinError(b, sigma)

            out_dir.cd()
            out_h.Write(name)

            sum_out = float(out_h.Integral(0, out_h.GetNbinsX()+1))
            sum_mg = float(mg_h.Integral(0, mg_h.GetNbinsX()+1))
            rel_g = abs(sum_out - sum_mg) / max(abs(sum_mg), 1e-12)
            
            sum_out_vis = float(out_h.Integral(1, out_h.GetNbinsX()))
            sum_src_vis = float(src_h.Integral(1, src_h.GetNbinsX()))
            sum_mg_vis  = float(mg_h.Integral(1, mg_h.GetNbinsX()))

            eff_max_abs = 0.0
            eff_max_rel = 0.0

            for b in range(1, src_h.GetNbinsX() + 1):
                e_out = out_h.GetBinContent(b) / sum_out_vis if sum_out_vis > 0 else 0.0

                if mode == "regionwise":
                    e_target = src_h.GetBinContent(b) / sum_src_vis if sum_src_vis > 0 else 0.0
                else:
                    e_target = mg_h.GetBinContent(b) / sum_mg_vis if sum_mg_vis > 0 else 0.0

                diff = abs(e_out - e_target)
                if abs(e_target) > 1e-9:
                    rel = diff / abs(e_target)
                else:
                    rel = 0.0

                if diff > eff_max_abs:
                    eff_max_abs = diff
                if rel > eff_max_rel:
                    eff_max_rel = rel
                    
            checks.append(
                HistCheck(
                    path=cur_path,
                    sum_out=sum_out,
                    sum_mg=sum_mg,
                    rel_global_diff=rel_g,
                    max_bin_abs_diff=max_abs,
                    max_bin_rel_diff=max_rel,
                    eff_max_abs_diff=eff_max_abs,
                    eff_max_rel_diff=eff_max_rel,
                )
            )

def main() -> int:
    parser = argparse.ArgumentParser(description="Build generator-mapped ROOT histograms")
    parser.add_argument("--sherpa-file", required=True, help="Input Sherpa ROOT file")
    parser.add_argument("--mg-file", required=True, help="Input MG ROOT file")
    parser.add_argument("--output-file", required=True, help="Output mapped ROOT file")
    parser.add_argument(
        "--mode",
        choices=["binwise", "regionwise"],
        default="binwise",
        help="Mapping mode: binwise (default, exact MG per bin) or regionwise (preserve Sherpa shape)",
    )
    parser.add_argument(
        "--error-mode",
        choices=["mg_sqrt", "mg_hist"],
        default="mg_sqrt",
        help="Output bin error mode: mg_sqrt (default) or mg_hist (copy MG bin errors)",
    )
    parser.add_argument(
        "--warn-limit",
        type=int,
        default=30,
        help="Maximum warnings to print",
    )
    args = parser.parse_args()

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

    checks: List[HistCheck] = []
    warnings: List[str] = []

    _copy_or_map_tree(src_f, mg_f, out_f, args.mode, args.error_mode, checks, warnings, "")

    out_f.Write()
    out_f.Close()
    src_f.Close()
    mg_f.Close()

    if not checks:
        print("ERROR: no comparable TH1 histograms were processed")
        return 3

    # Validation summary
    n = len(checks)
    max_hist_rel_global = max(c.rel_global_diff for c in checks)
    max_hist_bin_rel = max(c.max_bin_rel_diff for c in checks)
    sum_out_total = sum(c.sum_out for c in checks)
    sum_mg_total = sum(c.sum_mg for c in checks)
    rel_total = abs(sum_out_total - sum_mg_total) / max(abs(sum_mg_total), 1e-12)
    max_eff_abs = max(c.eff_max_abs_diff for c in checks)
    max_eff_rel = max(c.eff_max_rel_diff for c in checks)
    print("\n=== Mapping Validation Summary ===")
    print(f"mode={args.mode}, error_mode={args.error_mode}")
    print(f"histograms_processed={n}")
    print(f"max_hist_rel_global_diff={max_hist_rel_global:.6e}")
    print(f"max_hist_bin_rel_diff={max_hist_bin_rel:.6e}")
    print(f"global_sum_out={sum_out_total:.6f}")
    print(f"global_sum_mg ={sum_mg_total:.6f}")
    print(f"global_rel_diff={rel_total:.6e}")
    print(f"max_eff_abs_diff={max_eff_abs:.6e}")
    print(f"max_eff_rel_diff={max_eff_rel:.6e}")

    if warnings:
        print("\n=== Warnings (truncated) ===")
        for w in warnings[: args.warn_limit]:
            print(f"WARN: {w}")
        if len(warnings) > args.warn_limit:
            print(f"... {len(warnings) - args.warn_limit} more warnings")

    if args.mode == "binwise" and rel_total > 1e-9:
        print("ERROR: binwise mode expected near-exact global closure but failed tolerance")
        return 4

    print("\nDONE: mapped histogram file written successfully")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())