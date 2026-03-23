#!/usr/bin/env python3

import argparse
import configparser
import os
import re
from dataclasses import dataclass
from typing import Dict, List, Optional, Tuple

import ROOT


ROOT.gROOT.SetBatch(True)


PT_RE = re.compile(r"(?P<prefix>.*)_pt(?P<lo>\d+)to(?P<hi>\d+)_(?P<suffix>.*)")


@dataclass(frozen=True)
class PtBin:
    lo: int
    hi: int

    def contains(self, sub_lo: int, sub_hi: int) -> bool:
        return self.lo <= sub_lo and sub_hi <= self.hi

    def label(self) -> str:
        return f"{self.lo}to{self.hi}"


def _parse_edges(edges_csv: str) -> List[int]:
    edges: List[int] = []
    for tok in re.split(r"[,:;\s]+", edges_csv.strip()):
        if not tok:
            continue
        edges.append(int(float(tok)))
    if len(edges) < 2:
        raise ValueError("Need at least 2 edges")
    edges = sorted(set(edges))
    return edges


def _pt_bins_from_edges(edges: List[int]) -> List[PtBin]:
    return [PtBin(edges[i], edges[i + 1]) for i in range(len(edges) - 1)]


def _pt_bins_from_ini(ini_path: str) -> List[PtBin]:
    cfg = configparser.ConfigParser()
    cfg.read(ini_path)
    if "jet_pt" not in cfg:
        raise ValueError(f"Missing [jet_pt] in {ini_path}")

    # expects pt1 = [20, 50]
    edges: List[int] = []
    for key, val in cfg["jet_pt"].items():
        m = re.match(r"\s*\[\s*(\d+)\s*,\s*(\d+)\s*\]\s*$", val)
        if not m:
            raise ValueError(f"Could not parse {key}={val} as [lo, hi]")
        lo = int(m.group(1))
        hi = int(m.group(2))
        edges.extend([lo, hi])
    edges = sorted(set(edges))
    return _pt_bins_from_edges(edges)


def _find_target_bin(target_bins: List[PtBin], lo: int, hi: int) -> Optional[PtBin]:
    for tb in target_bins:
        if tb.contains(lo, hi):
            return tb
    return None


def _ensure_dir(path: str) -> None:
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)


def _walk(src_dir: ROOT.TDirectory, dst_dir: ROOT.TDirectory, target_bins: List[PtBin], stats: Dict[str, int], prefix: str = ""):
    # Merge buffers per destination directory: (new_name) -> TH1
    merged: Dict[str, ROOT.TH1] = {}

    for key in src_dir.GetListOfKeys():
        name = key.GetName()
        obj = key.ReadObj()
        full = f"{prefix}/{name}" if prefix else name

        if obj.InheritsFrom("TDirectory"):
            new_sub = dst_dir.mkdir(name)
            _walk(obj, new_sub, target_bins, stats, full)
            continue

        if not obj.InheritsFrom("TH1"):
            dst_dir.cd()
            obj.Write(name)
            stats["copied_other"] += 1
            continue

        m = PT_RE.match(name)
        if not m:
            dst_dir.cd()
            obj.Write(name)
            stats["copied_nopt"] += 1
            continue

        lo = int(m.group("lo"))
        hi = int(m.group("hi"))
        tb = _find_target_bin(target_bins, lo, hi)
        if tb is None:
            # Outside requested LCali range; keep as-is (lets you keep e.g. pt20to400 if present)
            dst_dir.cd()
            obj.Write(name)
            stats["copied_unmapped"] += 1
            continue

        new_name = f"{m.group('prefix')}_pt{tb.label()}_{m.group('suffix')}"
        if new_name not in merged:
            h = obj.Clone(new_name)
            h.SetDirectory(0)
            merged[new_name] = h
        else:
            merged[new_name].Add(obj)
        stats["merged_in"] += 1

    # write merged outputs
    dst_dir.cd()
    for new_name, h in merged.items():
        h.Write(new_name)
        stats["merged_out"] += 1


def merge_file(input_path: str, output_path: str, target_bins: List[PtBin]) -> Dict[str, int]:
    stats = {
        "copied_other": 0,
        "copied_nopt": 0,
        "copied_unmapped": 0,
        "merged_in": 0,
        "merged_out": 0,
    }

    fin = ROOT.TFile.Open(input_path, "READ")
    if not fin or fin.IsZombie():
        raise RuntimeError(f"Could not open input ROOT file: {input_path}")

    _ensure_dir(output_path)
    fout = ROOT.TFile.Open(output_path, "RECREATE")
    if not fout or fout.IsZombie():
        raise RuntimeError(f"Could not open output ROOT file: {output_path}")

    _walk(fin, fout, target_bins, stats)
    fout.Close()
    fin.Close()
    return stats


def main() -> None:
    ap = argparse.ArgumentParser(description="Merge fine pT-binned templates into coarser target pT bins.")
    ap.add_argument("--input", required=True, help="Input ROOT file (fine pT bins)")
    ap.add_argument("--output", required=True, help="Output ROOT file (merged pT bins)")
    group = ap.add_mutually_exclusive_group(required=True)
    group.add_argument("--edges", help="Target pT edges like '20,50,100,150,300'")
    group.add_argument("--ini", help="Ini file containing [jet_pt] bins like pt1=[20, 50]")
    args = ap.parse_args()

    if args.edges:
        edges = _parse_edges(args.edges)
        target_bins = _pt_bins_from_edges(edges)
    else:
        target_bins = _pt_bins_from_ini(args.ini)

    stats = merge_file(args.input, args.output, target_bins)
    print("Merged pT bins:")
    print("  target:", ", ".join([f"[{b.lo},{b.hi}]" for b in target_bins]))
    print("Stats:")
    for k in ["merged_in", "merged_out", "copied_nopt", "copied_unmapped", "copied_other"]:
        print(f"  {k}: {stats[k]}")


if __name__ == "__main__":
    main()
