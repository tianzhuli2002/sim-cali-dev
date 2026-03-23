#!/usr/bin/env python3
import argparse
import configparser
import os
import re
from dataclasses import dataclass
from typing import Dict, Iterable, List, Optional, Tuple

import ROOT

ROOT.gROOT.SetBatch(True)


# Keep these in sync with apply_fixed_sfs_to_mc.py
PASS_RE = re.compile(r".*_passPCBTWP(?P<wp>\d+)_(?P<flav>[bc])/.+pt(?P<lo>\d+)to(?P<hi>\d+).*")
FAIL_RE = re.compile(r".*_failPCBTWP(?P<wp>\d+)_(?P<flav>[bc])/.+pt(?P<lo>\d+)to(?P<hi>\d+).*")


@dataclass(frozen=True)
class ExpectedScale:
    kind: str  # pass|fail
    flav: str
    wp: str
    lo: str
    hi: str
    sf: float
    eff: Optional[float]
    expected: float


def _load_cdi_sf(base_dir: str, cdi_rel: str, flavour: str):
    # Import the proven parser from the scaler to avoid divergence.
    from apply_fixed_sfs_to_mc import _load_cdi_sf as _impl

    return _impl(base_dir, cdi_rel, flavour)


def _compute_eff_map(input_file: ROOT.TFile) -> Dict[Tuple[str, str, str, str], float]:
    from apply_fixed_sfs_to_mc import _compute_eff_map as _impl

    eff_map, _, _ = _impl(input_file)
    return eff_map


def _iter_hist_paths(tfile: ROOT.TFile) -> Iterable[str]:
    def walk(dir_obj: ROOT.TDirectory, prefix: str = ""):
        for key in dir_obj.GetListOfKeys():
            name = key.GetName()
            obj = key.ReadObj()
            full = f"{prefix}/{name}" if prefix else name
            if obj.InheritsFrom("TDirectory"):
                yield from walk(obj, full)
            elif obj.InheritsFrom("TH1"):
                yield full

    yield from walk(tfile)


def _build_sf_bins(sf_pass: Dict[Tuple[str, str, str, str], float]):
    bins: Dict[Tuple[str, str], List[Tuple[float, float, float]]] = {}
    for (flav, wp, lo, hi), sf in sf_pass.items():
        bins.setdefault((flav, wp), []).append((float(lo), float(hi), float(sf)))
    for key in bins:
        bins[key].sort(key=lambda x: x[0])
    return bins


def _find_pass_sf(sf_pass: Dict[Tuple[str, str, str, str], float], sf_bins, flav: str, wp: str, lo: str, hi: str) -> Optional[float]:
    key_pass = (flav, wp, lo, hi)
    if key_pass in sf_pass:
        return float(sf_pass[key_pass])

    key_bins = (flav, wp)
    if key_bins not in sf_bins:
        return None
    bins = sf_bins[key_bins]

    lo_f = float(lo)
    hi_f = float(hi)
    containing = [(plo, phi, sf) for (plo, phi, sf) in bins if plo <= lo_f and hi_f <= phi]
    if containing:
        containing.sort(key=lambda x: (x[1] - x[0], x[0]))
        return float(containing[0][2])

    center = 0.5 * (lo_f + hi_f)
    for plo, phi, sf in bins:
        if plo <= center < phi:
            return float(sf)
    if center < bins[0][0]:
        return float(bins[0][2])
    return float(bins[-1][2])


def _expected_for_path(
    path: str,
    sf_pass: Dict[Tuple[str, str, str, str], float],
    sf_bins,
    eff_map: Dict[Tuple[str, str, str, str], float],
) -> Optional[ExpectedScale]:
    pm = PASS_RE.match(path)
    if pm:
        wp = pm.group("wp")
        flav = pm.group("flav")
        lo = pm.group("lo")
        hi = pm.group("hi")
        sf = _find_pass_sf(sf_pass, sf_bins, flav, wp, lo, hi)
        if sf is None:
            return None
        return ExpectedScale(kind="pass", flav=flav, wp=wp, lo=lo, hi=hi, sf=sf, eff=None, expected=sf)

    fm = FAIL_RE.match(path)
    if fm:
        wp = fm.group("wp")
        flav = fm.group("flav")
        lo = fm.group("lo")
        hi = fm.group("hi")
        sf = _find_pass_sf(sf_pass, sf_bins, flav, wp, lo, hi)
        if sf is None:
            return None
        eff = float(eff_map.get((flav, wp, lo, hi), 0.0))
        if eff >= 1.0:
            expected = 1.0
        else:
            denom = (1.0 - eff)
            expected = (1.0 - sf * eff) / denom if denom > 0 else 1.0
        return ExpectedScale(kind="fail", flav=flav, wp=wp, lo=lo, hi=hi, sf=sf, eff=eff, expected=float(expected))

    return None


def _get_hist_integral(tfile: ROOT.TFile, path: str) -> Optional[float]:
    obj = tfile.Get(path)
    if not obj or not obj.InheritsFrom("TH1"):
        return None
    return float(obj.Integral())


def main():
    ap = argparse.ArgumentParser(description="Verify CDI scaling by comparing integral ratios to expected SF/AntiSF.")
    ap.add_argument("--config", required=True, help="Ini file with [cdi_tools] pointing to CDI txts")
    ap.add_argument("--original", required=True, help="Original ROOT file")
    ap.add_argument("--scaled", required=True, help="Scaled ROOT file")
    ap.add_argument("--max", type=int, default=20, help="Max histograms to print per kind (pass/fail)")
    ap.add_argument("--wp", default=None, help="Restrict to a WP (e.g. 90). Default: all")
    ap.add_argument("--flav", default=None, choices=["b", "c"], help="Restrict to a flavour (b or c)")
    ap.add_argument("--pt", default=None, help="Restrict to a pt bin like '20to30' or '175to250'")
    args = ap.parse_args()

    cfg = configparser.ConfigParser()
    cfg.read(args.config)
    if not cfg.has_section("cdi_tools"):
        raise SystemExit("ERROR: config must contain a [cdi_tools] section")

    base_dir = cfg.get("cdi_tools", "cdi_txt", fallback="").strip()
    b_rel = cfg.get("cdi_tools", "b_jets_cdi", fallback="").strip()
    c_rel = cfg.get("cdi_tools", "c_jets_cdi", fallback="").strip()
    if not base_dir:
        raise SystemExit("ERROR: [cdi_tools] cdi_txt is required")

    sf_pass: Dict[Tuple[str, str, str, str], float] = {}
    if b_rel:
        sf_b_pass, _sf_b_fail = _load_cdi_sf(base_dir, b_rel, "b")
        for (wp, lo, hi), sf in sf_b_pass.items():
            sf_pass[("b", wp, lo, hi)] = float(sf)
    if c_rel:
        sf_c_pass, _sf_c_fail = _load_cdi_sf(base_dir, c_rel, "c")
        for (wp, lo, hi), sf in sf_c_pass.items():
            sf_pass[("c", wp, lo, hi)] = float(sf)
    if not sf_pass:
        raise SystemExit("ERROR: No CDI SFs loaded from config")

    sf_bins = _build_sf_bins(sf_pass)

    src = ROOT.TFile.Open(args.original, "READ")
    dst = ROOT.TFile.Open(args.scaled, "READ")
    if not src or src.IsZombie():
        raise SystemExit(f"ERROR: could not open original: {args.original}")
    if not dst or dst.IsZombie():
        raise SystemExit(f"ERROR: could not open scaled: {args.scaled}")

    eff_map = _compute_eff_map(src)

    pass_rows: List[Tuple[str, float, float, ExpectedScale]] = []
    fail_rows: List[Tuple[str, float, float, ExpectedScale]] = []

    for path in _iter_hist_paths(src):
        exp = _expected_for_path(path, sf_pass, sf_bins, eff_map)
        if exp is None:
            continue
        if args.wp and exp.wp != str(args.wp):
            continue
        if args.flav and exp.flav != str(args.flav):
            continue
        if args.pt and (f"pt{args.pt}" not in path and args.pt not in path):
            continue

        src_int = _get_hist_integral(src, path)
        dst_int = _get_hist_integral(dst, path)
        if src_int is None or dst_int is None:
            continue
        if abs(src_int) <= 0:
            continue
        ratio = dst_int / src_int

        row = (path, ratio, src_int, exp)
        if exp.kind == "pass":
            if len(pass_rows) < args.max:
                pass_rows.append(row)
        else:
            if len(fail_rows) < args.max:
                fail_rows.append(row)
        if len(pass_rows) >= args.max and len(fail_rows) >= args.max:
            break

    def _print_block(title: str, rows: List[Tuple[str, float, float, ExpectedScale]]):
        print("\n" + title)
        print("path | ratio(observed) | expected | sf | eff")
        for path, ratio, src_int, exp in rows:
            eff_s = "-" if exp.eff is None else f"{exp.eff:.4f}"
            print(
                f"{path} | {ratio:.4f} | {exp.expected:.4f} | {exp.sf:.4f} | {eff_s}"
            )

    _print_block("PASS templates", pass_rows)
    _print_block("FAIL templates", fail_rows)

    src.Close()
    dst.Close()


if __name__ == "__main__":
    main()
