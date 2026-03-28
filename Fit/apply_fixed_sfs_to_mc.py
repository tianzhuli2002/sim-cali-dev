#!/usr/bin/env python3
import argparse
import configparser
import os
import re
import shutil
from typing import Dict, Tuple, List

import ROOT

ROOT.gROOT.SetBatch(True)
DEBUG = True

# pass templates: ..._passPCBTWP{wp}_{b|c}/...pt{lo}to{hi}...
PASS_RE = re.compile(r".*_passPCBTWP(?P<wp>\d+)_(?P<flav>[bc])/.+pt(?P<lo>\d+)to(?P<hi>\d+).*")
PASS_NOPTS_RE = re.compile(r".*_passPCBTWP(?P<wp>\d+)_(?P<flav>[bc])/.+")
# fail templates used in fit: ..._failPCBTWP90_{b|c}/...pt{lo}to{hi}...
FAIL_RE = re.compile(r".*_failPCBTWP(?P<wp>\d+)_(?P<flav>[bc])/.+pt(?P<lo>\d+)to(?P<hi>\d+).*")
FAIL_NOPTS_RE = re.compile(r".*_failPCBTWP(?P<wp>\d+)_(?P<flav>[bc])/.+")


def _is_data_input(path: str) -> bool:
    """Heuristic guard: do not apply MC SF scaling to data files."""
    name = os.path.basename(path).lower()
    return bool(re.search(r"(^|_)data(_|\.|$)", name))


def _bin_matches_wp(bin_descriptor: str, wp: str) -> bool:
    # Delegated to centralized implementation in plot_tools.readCDI
    from plot_tools.readCDI import _bin_matches_wp as _readcdi_bin_matches_wp
    return _readcdi_bin_matches_wp(bin_descriptor, wp)


def _load_cdi_sf(base_dir: str, cdi_rel: str, flavour: str) -> Tuple[Dict, Dict]:
    """Load CDI SFs for a flavour directly from a CDI txt file.

    Returns:
        sf_pass: map keyed by (wp, pt_lo, pt_hi) -> SF
        sf_fail: map keyed by (pt_lo, pt_hi) -> SF (for wp=100 fail region)
    """
    if os.path.isabs(cdi_rel):
        cdi_path = cdi_rel
    else:
        cdi_path = os.path.join(base_dir, cdi_rel)

    if not os.path.exists(cdi_path):
        raise FileNotFoundError(f"CDI file not found: {cdi_path}")

    bin_pattern = re.compile(r"bin\((\d+)<pt<(\d+),([^)]+)\)\s*{([^}]*)}")
    central_value_pattern = re.compile(r"central_value\(\s*([\d.]+|-?nan)\s*,\s*([\d.]+|-?nan)%?\s*\)")

    sf_pass: Dict[Tuple[str, str, str], float] = {}
    sf_fail: Dict[Tuple[str, str], float] = {}

    with open(cdi_path, "r") as handle:
        content = handle.read()
        bins = bin_pattern.findall(content)
        for pt_min, pt_max, bin_desc, bin_body in bins:
            pt_lo = str(int(pt_min))
            pt_hi = str(int(pt_max))

            # Check all WPs including 100
            for wp in ["90", "85", "77", "70", "65", "100"]:
                if not _bin_matches_wp(bin_desc, wp):
                    continue
                m_c = central_value_pattern.search(bin_body)
                if not m_c:
                    continue

                # Handle NaN values gracefully
                val_str = m_c.group(1)
                if val_str.lower() in ['nan', '-nan']:
                    central_value = 1.0  # Fallback for invalid CDI data
                else:
                    central_value = float(val_str)

                if wp == "100":
                    # Store in fail dict (no WP key needed, only one fail region)
                    sf_fail[(pt_lo, pt_hi)] = central_value
                    if DEBUG:
                        print(f"[CDI] flavour={flavour} FAIL pt={pt_lo}-{pt_hi} SF={central_value}")
                else:
                    # Store in pass dict as before
                    sf_pass[(wp, pt_lo, pt_hi)] = central_value
                    if DEBUG:
                        print(f"[CDI] flavour={flavour} wp={wp} pt={pt_lo}-{pt_hi} SF={central_value}")
                break

    return sf_pass, sf_fail


def _compute_eff_map(input_file: ROOT.TFile):
    """Compute MC efficiencies per (flav, wp, pt) from pass/fail histograms.

    Returns (eff_map, pass_yield, fail_yield) where:
      - pass_yield keyed by (flav, wp, lo, hi)
      - fail_yield keyed by (flav, wp, lo, hi)
      - eff_map keyed by (flav, wp, lo, hi)

    This supports analyses where both pass and fail templates exist for each WP.
    """

    pass_yield: Dict[Tuple[str, str, str, str], float] = {}
    fail_yield: Dict[Tuple[str, str, str, str], float] = {}

    def _accumulate(dir_obj: ROOT.TDirectory, prefix: str = ""):
        for key in dir_obj.GetListOfKeys():
            name = key.GetName()
            obj = key.ReadObj()
            full = f"{prefix}/{name}" if prefix else name

            if obj.InheritsFrom("TDirectory"):
                _accumulate(obj, full)
                continue
            if not obj.InheritsFrom("TH1"):
                continue

            pm = PASS_RE.match(full)
            if pm:
                wp = pm.group("wp")
                flav = pm.group("flav")
                lo = pm.group("lo")
                hi = pm.group("hi")
                key_pass = (flav, wp, lo, hi)
                pass_yield[key_pass] = pass_yield.get(key_pass, 0.0) + float(obj.Integral())

            fm = FAIL_RE.match(full)
            if fm:
                wp = fm.group("wp")
                flav = fm.group("flav")
                lo = fm.group("lo")
                hi = fm.group("hi")
                key_fail = (flav, wp, lo, hi)
                fail_yield[key_fail] = fail_yield.get(key_fail, 0.0) + float(obj.Integral())

    _accumulate(input_file)

    eff_map: Dict[Tuple[str, str, str, str], float] = {}
    for (flav, wp, lo, hi), y_pass in pass_yield.items():
        y_fail = fail_yield.get((flav, wp, lo, hi), 0.0)
        tot = y_pass + y_fail
        eff = y_pass / tot if tot > 0 else 0.0
        eff_map[(flav, wp, lo, hi)] = eff

        if DEBUG:
            print(
                f"[EFF] flav={flav} wp={wp} pt={lo}-{hi} "
                f"pass={y_pass:.3f} fail={y_fail:.3f} eff={eff:.6f}"
            )

    return eff_map, pass_yield, fail_yield


def parse_fixed_sfs_from_config(config_path: str):
    sf_pass: Dict[Tuple[str, str, str, str], float] = {}
    sf_fail: Dict[Tuple[str, str, str], float] = {}

    with open(config_path, "r", encoding="utf-8") as handle:
        lines = handle.readlines()

    i = 0
    while i < len(lines):
        line = lines[i].strip()

        m_pass = re.match(r"NormFactor:\s*SF([bc])_pcbt(\d+)_(\d+)_(\d+)", line)
        if m_pass:
            flav, wp, lo, hi = m_pass.groups()
            nominal = None
            j = i + 1
            while j < len(lines) and lines[j].strip() and not lines[j].startswith("NormFactor:"):
                nom_match = re.match(r"\s*Nominal:\s*([-+0-9.eE]+)", lines[j])
                if nom_match:
                    nominal = float(nom_match.group(1))
                    break
                j += 1
            if nominal is not None:
                sf_pass[(flav, wp, lo, hi)] = nominal
            i = j
            continue

        m_fail = re.match(r"NormFactor:\s*AntiSF([bc])_(\d+)_(\d+)", line)
        if m_fail:
            flav, lo, hi = m_fail.groups()
            nominal = None
            j = i + 1
            while j < len(lines) and lines[j].strip() and not lines[j].startswith("NormFactor:"):
                nom_match = re.match(r"\s*Nominal:\s*([-+0-9.eE]+)", lines[j])
                if nom_match:
                    nominal = float(nom_match.group(1))
                    break
                j += 1
            if nominal is not None:
                sf_fail[(flav, lo, hi)] = nominal
            i = j
            continue

        i += 1

    return sf_pass, sf_fail


def clone_and_scale(input_file: ROOT.TFile, output_file: ROOT.TFile, sf_pass, sf_fail, fail_wp: str, dry_run: bool, eff_map=None, eff_pass_no_pt=None, eff_fail_no_pt=None, cdi_sf_lookup=None):
    stats = {
        "scaled_pass": 0,
        "scaled_fail": 0,
        "copied": 0,
        "missing_pass_map": 0,
        "missing_fail_map": 0,
    }

    # Build a lookup to allow fuzzy matching of pt bins (use bin center to pick closest CDI bin)
    sf_bins: Dict[Tuple[str, str], List[Tuple[float, float, float]]] = {}
    for (flav, wp, lo, hi), sf in sf_pass.items():
        key = (flav, wp)
        sf_bins.setdefault(key, []).append((float(lo), float(hi), sf))
    for key in sf_bins:
        sf_bins[key].sort(key=lambda x: x[0])

    sf_fail_bins: Dict[str, List[Tuple[float, float, float]]] = {}
    for (flav, lo, hi), sf in sf_fail.items():
        sf_fail_bins.setdefault(flav, []).append((float(lo), float(hi), sf))
    for flav in sf_fail_bins:
        sf_fail_bins[flav].sort(key=lambda x: x[0])

    def _find_pass_sf(flav: str, wp: str, lo: str, hi: str):
        # If a CDI mapping lookup is provided, prefer its deterministic mapping
        if cdi_sf_lookup is not None:
            try:
                sf_lookup_val = cdi_sf_lookup(flav, wp, lo, hi)
                if sf_lookup_val is not None:
                    if DEBUG:
                        print(f"[SF MATCH cdi_lookup] flav={flav} wp={wp} pt={lo}-{hi} -> SF={sf_lookup_val}")
                    return float(sf_lookup_val)
            except Exception as e:
                if DEBUG:
                    print(f"[SF MATCH cdi_lookup] lookup failed: {e}")

        key_pass = (flav, wp, lo, hi)
        if key_pass in sf_pass:
            sf = sf_pass[key_pass]
            if DEBUG:
                print(
                    f"[SF MATCH exact] flav={flav} wp={wp} pt={lo}-{hi} -> SF={sf}"
                )
            return sf
        # Fallback (preferred): choose CDI bin that fully contains the template pt range.
        key_bins = (flav, wp)
        if key_bins not in sf_bins:
            return None
        bins = sf_bins[key_bins]
        lo_f = float(lo)
        hi_f = float(hi)
        containing = [(plo, phi, sf) for (plo, phi, sf) in bins if plo <= lo_f and hi_f <= phi]
        if containing:
            containing.sort(key=lambda x: (x[1] - x[0], x[0]))
            sf = containing[0][2]
            if DEBUG:
                print(
                    f"[SF MATCH contain] flav={flav} wp={wp} pt={lo}-{hi} "
                    f"matched_bin={containing[0][0]}-{containing[0][1]} SF={sf}"
                )
            return sf

        # Last-resort: choose CDI bin whose pt range contains the center; otherwise nearest edge bin
        center = 0.5 * (lo_f + hi_f)
        for plo, phi, sf in bins:
            if plo <= center < phi:
                if DEBUG:
                    print(
                        f"[SF MATCH center] flav={flav} wp={wp} pt={lo}-{hi} "
                        f"center={center} matched_bin={plo}-{phi} SF={sf}"
                    )
                return sf
        if bins:
            if center < bins[0][0]:
                sf = bins[0][2]
                if DEBUG:
                    print(
                        f"[SF MATCH edge_low] flav={flav} wp={wp} pt={lo}-{hi} SF={sf}"
                    )
                return sf

            sf = bins[-1][2]
            if DEBUG:
                print(
                    f"[SF MATCH edge_high] flav={flav} wp={wp} pt={lo}-{hi} SF={sf}"
                )
            return sf
        return None

    def _find_fail_sf(flav: str, lo: str, hi: str):
        # If a CDI mapping lookup is provided, prefer its deterministic mapping for fail region (wp=100)
        if cdi_sf_lookup is not None:
            try:
                sf_lookup_val = cdi_sf_lookup(flav, "100", lo, hi)
                if sf_lookup_val is not None:
                    if DEBUG:
                        print(f"[FAIL SF MATCH cdi_lookup] flav={flav} pt={lo}-{hi} -> SF={sf_lookup_val}")
                    return float(sf_lookup_val)
            except Exception as e:
                if DEBUG:
                    print(f"[FAIL SF MATCH cdi_lookup] lookup failed: {e}")

        key_fail = (flav, lo, hi)
        if key_fail in sf_fail:
            sf = sf_fail[key_fail]
            if DEBUG:
                print(
                    f"[FAIL SF MATCH exact] flav={flav} pt={lo}-{hi} -> SF={sf}"
                )
            return sf

        bins = sf_fail_bins.get(flav, [])
        if not bins:
            return None

        lo_f = float(lo)
        hi_f = float(hi)
        containing = [(plo, phi, sf) for (plo, phi, sf) in bins if plo <= lo_f and hi_f <= phi]
        if containing:
            containing.sort(key=lambda x: (x[1] - x[0], x[0]))
            sf = containing[0][2]
            if DEBUG:
                print(
                    f"[FAIL SF MATCH contain] flav={flav} pt={lo}-{hi} "
                    f"matched_bin={containing[0][0]}-{containing[0][1]} SF={sf}"
                )
            return sf

        center = 0.5 * (lo_f + hi_f)
        for plo, phi, sf in bins:
            if plo <= center < phi:
                if DEBUG:
                    print(
                        f"[FAIL SF MATCH center] flav={flav} pt={lo}-{hi} "
                        f"center={center} matched_bin={plo}-{phi} SF={sf}"
                    )
                return sf

        sf = bins[0][2] if center < bins[0][0] else bins[-1][2]
        if DEBUG:
            edge = "edge_low" if center < bins[0][0] else "edge_high"
            print(f"[FAIL SF MATCH {edge}] flav={flav} pt={lo}-{hi} SF={sf}")
        return sf

    def walk_and_copy(src_dir: ROOT.TDirectory, dst_dir: ROOT.TDirectory, prefix: str = ""):
        for key in src_dir.GetListOfKeys():
            name = key.GetName()
            obj = key.ReadObj()
            full = f"{prefix}/{name}" if prefix else name

            if obj.InheritsFrom("TDirectory"):
                new_dir = dst_dir.mkdir(name)
                walk_and_copy(obj, new_dir, full)
                continue

            if not obj.InheritsFrom("TH1"):
                dst_dir.cd()
                obj.Write(name)
                stats["copied"] += 1
                continue

            scale = 1.0
            matched = False

            pm = PASS_RE.match(full)
            if pm:
                matched = True
                wp = pm.group("wp")
                flav = pm.group("flav")
                lo = pm.group("lo")
                hi = pm.group("hi")
                # Do not scale pass WP100 templates.
                if wp != "100":
                    sf_val = _find_pass_sf(flav, wp, lo, hi)
                    if sf_val is not None:
                        scale = sf_val
                        stats["scaled_pass"] += 1

                        if DEBUG:
                            print(
                                f"[PASS SCALE] {full} "
                                f"flav={flav} wp={wp} pt={lo}-{hi} "
                                f"SF={sf_val}"
                            )
                else:
                    matched = False

            if not matched:
                pm_np = PASS_NOPTS_RE.match(full)
                if pm_np:
                    wp = pm_np.group("wp")
                    flav = pm_np.group("flav")
                    key_np = (flav, wp)
                    # Do not scale pass WP100 templates.
                    if wp != "100" and eff_pass_no_pt and key_np in eff_pass_no_pt:
                        scale = eff_pass_no_pt[key_np]
                        matched = True
                        stats["scaled_pass"] += 1

            fm = FAIL_RE.match(full)
            if fm:
                wp = fm.group("wp")
                flav = fm.group("flav")
                lo = fm.group("lo")
                hi = fm.group("hi")

                # Only scale fail templates for the designated fail WP.
                if wp != fail_wp:
                    matched = False
                else:
                    # Priority 1: Use direct CDI fail SF if available (with the same fuzzy matching as pass SFs)
                    sf_fail_val = _find_fail_sf(flav, lo, hi)
                    if sf_fail_val is not None:
                        matched = True
                        scale = sf_fail_val
                        stats["scaled_fail"] += 1
                        if DEBUG:
                            print(f"[FAIL SCALE DIRECT] {full} flav={flav} pt={lo}-{hi} SF={scale}")

                    # Priority 2: Derive AntiSF from pass SF (fallback)
                    elif eff_map is not None:
                        sf_val = _find_pass_sf(flav, wp, lo, hi)
                        if sf_val is None:
                            stats["missing_fail_map"] += 1
                        else:
                            matched = True
                            eff = eff_map.get((flav, wp, lo, hi), 0.0)
                            if eff >= 1.0:
                                scale = 1.0
                            else:
                                scale = (1.0 - sf_val * eff) / (1.0 - eff) if (1.0 - eff) > 0 else 1.0

                                if DEBUG:
                                    print(
                                        f"[FAIL SCALE DERIVED] {full} "
                                        f"flav={flav} wp={wp} pt={lo}-{hi} "
                                        f"SF={sf_val} eff={eff:.6f} AntiSF={scale:.6f}"
                                    )
                            stats["scaled_fail"] += 1
                    else:
                        stats["missing_fail_map"] += 1

            if not matched:
                fm_np = FAIL_NOPTS_RE.match(full)
                if fm_np:
                    wp = fm_np.group("wp")
                    flav = fm_np.group("flav")
                    # Only scale fail templates for the designated fail WP.
                    if wp == fail_wp:
                        key_np = (flav, wp)
                        if eff_fail_no_pt and key_np in eff_fail_no_pt:
                            scale = eff_fail_no_pt[key_np]
                            matched = True
                            stats["scaled_fail"] += 1

            h = obj.Clone(name)
            h.SetDirectory(0)
            if DEBUG and matched:
                print(f"[APPLY SCALE] {full} scale={scale}")
            if not dry_run and matched:
                h.Scale(scale)
            dst_dir.cd()
            h.Write(name)

    walk_and_copy(input_file, output_file)
    return stats


def main():
    parser = argparse.ArgumentParser(description="Preweight b/c templates either from TREx config NFs or directly from CDI files.")
    parser.add_argument("--config", required=True, help="Settings ini (with cdi_tools) or generated TREx config")
    parser.add_argument("--input", required=True, nargs="+", help="Input MC ROOT file(s)")
    parser.add_argument("--output-dir", required=True, help="Directory for scaled ROOT files")
    parser.add_argument("--fail-wp", default="90", help="Fail region WP in histogram path (default: 90)")
    parser.add_argument("--dry-run", action="store_true", help="Do not scale, only report what would be scaled")
    args = parser.parse_args()

    os.makedirs(args.output_dir, exist_ok=True)

    cfg = configparser.ConfigParser()
    cfg.read(args.config)

    use_cdi = cfg.getboolean("special", "fix_SFbc_to_cdi", fallback=False) or cfg.getboolean("general", "fix_SFbc_to_cdi", fallback=False)

    sf_pass: Dict[Tuple[str, str, str, str], float] = {}
    sf_fail: Dict[Tuple[str, str, str], float] = {}

    if use_cdi:
        if not cfg.has_section("cdi_tools"):
            raise RuntimeError("fix_SFbc_to_cdi is true but no [cdi_tools] section present")

        base_dir = cfg.get("cdi_tools", "cdi_txt", fallback="").strip()
        b_rel = cfg.get("cdi_tools", "b_jets_cdi", fallback="").strip()
        c_rel = cfg.get("cdi_tools", "c_jets_cdi", fallback="").strip()

        if not base_dir:
            raise RuntimeError("cdi_txt base directory is required when fix_SFbc_to_cdi is true")
        if not b_rel and not c_rel:
            raise RuntimeError("No b_jets_cdi or c_jets_cdi provided in cdi_tools section")

        if b_rel:
            sf_b_pass, sf_b_fail = _load_cdi_sf(base_dir, b_rel, "b")
            for (wp, pt_lo, pt_hi), sf in sf_b_pass.items():
                sf_pass[("b", wp, pt_lo, pt_hi)] = sf
            for (pt_lo, pt_hi), sf in sf_b_fail.items():
                sf_fail[("b", pt_lo, pt_hi)] = sf
        if c_rel:
            sf_c_pass, sf_c_fail = _load_cdi_sf(base_dir, c_rel, "c")
            for (wp, pt_lo, pt_hi), sf in sf_c_pass.items():
                sf_pass[("c", wp, pt_lo, pt_hi)] = sf
            for (pt_lo, pt_hi), sf in sf_c_fail.items():
                sf_fail[("c", pt_lo, pt_hi)] = sf

        print(f"INFO: Loaded {len(sf_pass)} CDI SF pass entries and {len(sf_fail)} fail entries")
        # Create a deterministic lookup that maps analysis light pT bins to CDI bins
        try:
            from plot_tools.readCDI import get_cdi_sf_for_light_bin_from_path

            def cdi_sf_lookup(flav, wp, lo, hi):
                rel = b_rel if flav == "b" else (c_rel if flav == "c" else None)
                if not rel:
                    return None
                try:
                    return get_cdi_sf_for_light_bin_from_path(base_dir, rel, flav, wp, float(lo), float(hi))
                except Exception as e:
                    if DEBUG:
                        print(f"[CDI LOOKUP] failed for flav={flav} wp={wp} pt={lo}-{hi}: {e}")
                    return None
        except Exception:
            cdi_sf_lookup = None
    else:
        sf_pass, sf_fail = parse_fixed_sfs_from_config(args.config)
        if not sf_pass:
            raise RuntimeError("No SFb/SFc pass constants found in config.")
        print(f"INFO: Loaded {len(sf_pass)} pass SF constants and {len(sf_fail)} fail AntiSF constants from config")

    for in_path in args.input:
        if not os.path.exists(in_path):
            print(f"WARNING: Missing input file, skipping: {in_path}")
            continue

        out_path = os.path.join(args.output_dir, os.path.basename(in_path))

        if _is_data_input(in_path):
            if args.dry_run:
                shutil.copy2(in_path, out_path)
                print(f"INFO: Data input detected, skipping SF scaling (dry-run copy): {out_path}")
            else:
                shutil.copy2(in_path, out_path)
                print(f"INFO: Data input detected, skipping SF scaling: {out_path}")
            continue

        src = ROOT.TFile.Open(in_path, "READ")
        if not src or src.IsZombie():
            print(f"WARNING: Could not open input: {in_path}")
            continue

        eff_map = None
        eff_pass_no_pt = None
        eff_fail_no_pt = None
        if use_cdi:
            eff_map, pass_yield_map, fail_yield_map = _compute_eff_map(src)

            # Build effective per-WP factors for no-pt histograms (weighted by pt spectrum)
            eff_pass_no_pt = {}
            eff_fail_no_pt = {}
            for (flav, wp, lo, hi), y_pass in pass_yield_map.items():
                sf_val = sf_pass.get((flav, wp, lo, hi))
                if sf_val is None:
                    # Use the same fallback as for histogram scaling (containment, then center-based)
                    center = 0.5 * (float(lo) + float(hi))
                    bins_here = [(float(lo2), float(hi2), sf2) for (f2, wp2, lo2, hi2), sf2 in sf_pass.items() if f2 == flav and wp2 == wp]
                    if bins_here:
                        bins_here.sort(key=lambda x: x[0])
                        # containment
                        containing = [(plo, phi, sf2) for (plo, phi, sf2) in bins_here if plo <= float(lo) and float(hi) <= phi]
                        if containing:
                            containing.sort(key=lambda x: (x[1] - x[0], x[0]))
                            sf_val = containing[0][2]
                        else:
                            for plo, phi, sf2 in bins_here:
                                if plo <= center < phi:
                                    sf_val = sf2
                                    break
                            if sf_val is None:
                                sf_val = bins_here[0][2] if center < bins_here[0][0] else bins_here[-1][2]
                if sf_val is None:
                    continue

                eff_pass_no_pt[(flav, wp)] = eff_pass_no_pt.get((flav, wp), [0.0, 0.0])
                eff_pass_no_pt[(flav, wp)][0] += y_pass * sf_val
                eff_pass_no_pt[(flav, wp)][1] += y_pass

                y_fail = fail_yield_map.get((flav, wp, lo, hi), 0.0)
                tot = y_pass + y_fail
                eff_bin = y_pass / tot if tot > 0 else 0.0
                scale_fail_bin = (1.0 - sf_val * eff_bin) / (1.0 - eff_bin) if (1.0 - eff_bin) > 0 else 1.0
                eff_fail_no_pt[(flav, wp)] = eff_fail_no_pt.get((flav, wp), [0.0, 0.0])
                eff_fail_no_pt[(flav, wp)][0] += y_fail * scale_fail_bin
                eff_fail_no_pt[(flav, wp)][1] += y_fail

            # Convert sums to effective factors
            eff_pass_no_pt = {k: (v[0] / v[1] if v[1] > 0 else 1.0) for k, v in eff_pass_no_pt.items()}
            eff_fail_no_pt = {k: (v[0] / v[1] if v[1] > 0 else 1.0) for k, v in eff_fail_no_pt.items()}

        dst = ROOT.TFile.Open(out_path, "RECREATE")
        stats = clone_and_scale(src, dst, sf_pass, sf_fail, str(args.fail_wp), args.dry_run, eff_map=eff_map, eff_pass_no_pt=eff_pass_no_pt, eff_fail_no_pt=eff_fail_no_pt, cdi_sf_lookup=(cdi_sf_lookup if use_cdi else None))
        dst.Close()
        src.Close()

        mode = "DRY-RUN copy" if args.dry_run else "scaled copy"
        print(
            f"INFO: Wrote {mode}: {out_path}\n"
            f"      scaled_pass={stats['scaled_pass']}, scaled_fail={stats['scaled_fail']}, "
            f"missing_pass_map={stats['missing_pass_map']}, missing_fail_map={stats['missing_fail_map']}, copied={stats['copied']}"
        )


if __name__ == "__main__":
    main()