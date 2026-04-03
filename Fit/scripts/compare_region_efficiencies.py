#!/usr/bin/env python3
import argparse
import csv
import os
import re
from collections import defaultdict

import ROOT

ROOT.gROOT.SetBatch(True)

DIR_RE = re.compile(r"^Zll_basic_final_(passPCBTWP(?:90|85|77|70|65)|failPCBTWP90)(?:_([bcl]))?$")
PT_RE = re.compile(r"jet1_SV_mass_pt(\d+)to(\d+)_")


def _region_order(region_name: str) -> int:
    order = {
        "passPCBTWP90": 0,
        "passPCBTWP85": 1,
        "passPCBTWP77": 2,
        "passPCBTWP70": 3,
        "passPCBTWP65": 4,
        "failPCBTWP90": 5,
    }
    return order.get(region_name, 999)


def _iter_region_dirs(tf, top_dir):
    top = tf.Get(top_dir)
    if not top:
        return
    for key in top.GetListOfKeys():
        if key.GetClassName() != "TDirectoryFile":
            continue
        dname = key.GetName()
        m = DIR_RE.match(dname)
        if not m:
            continue
        region = m.group(1)
        flavour = m.group(2) if m.group(2) else "all"
        yield dname, region, flavour


def _collect_yields(path, top_dir):
    tf = ROOT.TFile.Open(path)
    if not tf or tf.IsZombie():
        raise RuntimeError(f"Cannot open ROOT file: {path}")

    yields = {}

    for dname, region, flavour in _iter_region_dirs(tf, top_dir):
        full_dir = tf.Get(f"{top_dir}/{dname}")
        if not full_dir:
            continue
        for hkey in full_dir.GetListOfKeys():
            hname = hkey.GetName()
            pm = PT_RE.search(hname)
            if not pm:
                continue
            lo = int(pm.group(1))
            hi = int(pm.group(2))
            hist = full_dir.Get(hname)
            if not hist:
                continue
            val = float(hist.Integral(0, hist.GetNbinsX() + 1))
            key = (flavour, lo, hi, region)
            yields[key] = yields.get(key, 0.0) + val

    tf.Close()
    return yields


def _compute_efficiencies(yields):
    denoms = defaultdict(float)
    for (flavour, lo, hi, _region), value in yields.items():
        denoms[(flavour, lo, hi)] += value

    effs = {}
    for key, value in yields.items():
        flavour, lo, hi, _region = key
        denom = denoms[(flavour, lo, hi)]
        effs[key] = value / denom if denom > 0 else 0.0

    return effs, denoms


def _safe_ratio(num, den):
    if den == 0.0:
        if num == 0.0:
            return 1.0
        return float("inf")
    return num / den


def compare_files(mapped_file, mg_file, top_dir, out_csv):
    mapped_yields = _collect_yields(mapped_file, top_dir)
    mg_yields = _collect_yields(mg_file, top_dir)

    mapped_effs, mapped_denoms = _compute_efficiencies(mapped_yields)
    mg_effs, mg_denoms = _compute_efficiencies(mg_yields)

    all_keys = sorted(
        set(mapped_yields.keys()) | set(mg_yields.keys()),
        key=lambda k: (k[0], k[1], k[2], _region_order(k[3])),
    )

    out_dir = os.path.dirname(out_csv)
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)

    rows = []
    for key in all_keys:
        flavour, lo, hi, region = key
        y_map = mapped_yields.get(key, 0.0)
        y_mg = mg_yields.get(key, 0.0)
        e_map = mapped_effs.get(key, 0.0)
        e_mg = mg_effs.get(key, 0.0)

        abs_diff = e_map - e_mg
        rel_diff = _safe_ratio(abs_diff, e_mg) if e_mg != 0 else (0.0 if abs_diff == 0 else float("inf"))
        y_ratio = _safe_ratio(y_map, y_mg)

        rows.append(
            {
                "flavour": flavour,
                "pt_lo": lo,
                "pt_hi": hi,
                "region": region,
                "mapped_yield": y_map,
                "madgraph_yield": y_mg,
                "mapped_eff": e_map,
                "madgraph_eff": e_mg,
                "eff_abs_diff": abs_diff,
                "eff_rel_diff": rel_diff,
                "yield_ratio_map_over_mg": y_ratio,
                "mapped_total": mapped_denoms.get((flavour, lo, hi), 0.0),
                "madgraph_total": mg_denoms.get((flavour, lo, hi), 0.0),
            }
        )

    with open(out_csv, "w", newline="") as fout:
        writer = csv.DictWriter(
            fout,
            fieldnames=[
                "flavour",
                "pt_lo",
                "pt_hi",
                "region",
                "mapped_yield",
                "madgraph_yield",
                "mapped_eff",
                "madgraph_eff",
                "eff_abs_diff",
                "eff_rel_diff",
                "yield_ratio_map_over_mg",
                "mapped_total",
                "madgraph_total",
            ],
        )
        writer.writeheader()
        writer.writerows(rows)

    return rows


def print_summary(rows, top_n=12):
    print(f"Total region entries compared: {len(rows)}")

    by_abs = sorted(rows, key=lambda r: abs(r["eff_abs_diff"]), reverse=True)
    print(f"Top {min(top_n, len(by_abs))} by |eff_abs_diff|:")
    for r in by_abs[:top_n]:
        print(
            f"  flav={r['flavour']} pt=[{r['pt_lo']},{r['pt_hi']}] {r['region']}: "
            f"eff_map={r['mapped_eff']:.6f} eff_mg={r['madgraph_eff']:.6f} "
            f"diff={r['eff_abs_diff']:+.6e}"
        )


def main():
    parser = argparse.ArgumentParser(
        description="Compare per-region efficiencies between mapped and MadGraph ROOT files"
    )
    parser.add_argument("--mapped", required=True, help="Mapped ROOT file")
    parser.add_argument("--madgraph", required=True, help="MadGraph ROOT file")
    parser.add_argument(
        "--top-dir",
        default="pTSplits",
        help="Top directory containing region subdirectories (default: pTSplits)",
    )
    parser.add_argument(
        "--out-csv",
        default="outputs/region_efficiency_comparison.csv",
        help="Output CSV path",
    )
    parser.add_argument("--top-n", type=int, default=12, help="Top N summary rows to print")

    args = parser.parse_args()

    rows = compare_files(args.mapped, args.madgraph, args.top_dir, args.out_csv)
    print_summary(rows, args.top_n)
    print(f"Wrote detailed CSV: {args.out_csv}")


if __name__ == "__main__":
    main()
