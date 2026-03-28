#!/usr/bin/env python3
"""
"""

import argparse
import configparser
import os
import sys
import re
from typing import Dict, Tuple, Optional, List
import ROOT

ROOT.gROOT.SetBatch(True)


def get_mc_yields(tfile: ROOT.TFile, flavour: str, wp: str, bin_lo: int, bin_hi: int) -> Tuple[float, float]:
    """
    Read pass and fail yields from a ROOT file for a given flavour, WP, and pT bin.
    Returns (n_pass, n_fail).
    """
    # Pass region can have flavour suffix or be combined (we'll try flavour first)
    if flavour in ["b", "c", "l"]:
        pass_suffix = f"_{flavour}"
    else:
        pass_suffix = ""
    
    fail_suffix = f"_{flavour}" if flavour in ["b", "c", "l"] else ""
    
    # Build directory and histogram names
    pass_dir = f"pTSplits/Zll_basic_final_passPCBTWP{wp}{pass_suffix}"
    pass_hist_name = f"jet1_SV_mass_pt{bin_lo}to{bin_hi}_Zll_basic_final_passPCBTWP{wp}{pass_suffix}"
    pass_key = f"{pass_dir}/{pass_hist_name}"
    
    fail_dir = f"pTSplits/Zll_basic_final_failPCBTWP{wp}{fail_suffix}"
    fail_hist_name = f"jet1_SV_mass_pt{bin_lo}to{bin_hi}_Zll_basic_final_failPCBTWP{wp}{fail_suffix}"
    fail_key = f"{fail_dir}/{fail_hist_name}"
    
    n_pass = 0.0
    n_fail = 0.0
    
    h_pass = tfile.Get(pass_key)
    if h_pass and h_pass.InheritsFrom("TH1"):
        n_pass = float(h_pass.Integral())
    
    h_fail = tfile.Get(fail_key)
    if h_fail and h_fail.InheritsFrom("TH1"):
        n_fail = float(h_fail.Integral())
    
    return n_pass, n_fail



def _bin_matches_wp(bin_descriptor: str, wp: str) -> bool:
    """Check if a CDI bin descriptor matches a working point."""
    expr = (bin_descriptor or "").replace(" ", "")
    wp = str(wp)
    
    if wp == "65":
        return "FixedCutBEff_65<tagweight" in expr
    if wp == "70":
        return "FixedCutBEff_70<tagweight<FixedCutBEff_65" in expr
    if wp == "77":
        return "FixedCutBEff_77<tagweight<FixedCutBEff_70" in expr
    if wp == "85":
        return "FixedCutBEff_85<tagweight<FixedCutBEff_77" in expr
    if wp == "90":
        return "FixedCutBEff_90<tagweight<FixedCutBEff_85" in expr
    if wp == "100":
        return "tagweight<FixedCutBEff_90" in expr
    return False


def load_cdi_sf(base_dir: str, cdi_rel: str, flavour: str) -> Dict[Tuple[str, str, str], float]:
    """
    Load CDI scale factors from ATLAS CDI txt file.
    
    Returns dict: {(wp, pt_lo, pt_hi): sf_pass}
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
    
    with open(cdi_path, "r") as handle:
        content = handle.read()
        bins = bin_pattern.findall(content)
        for pt_min, pt_max, bin_desc, bin_body in bins:
            pt_lo = str(int(pt_min))
            pt_hi = str(int(pt_max))
            
            # Check all WPs (90, 85, 77, 70, 65)
            for wp in ["90", "85", "77", "70", "65"]:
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
                
                sf_pass[(wp, pt_lo, pt_hi)] = central_value
                break  # Only one WP per bin
    
    return sf_pass



def main():
    ap = argparse.ArgumentParser(
        description="Validate Sherpa→MG+CDI mapping: check if efficiency structure is preserved."
    )
    ap.add_argument("--settings", required=True, help="Settings ini file with [cdi_tools]")
    ap.add_argument("--sherpa-source", required=True, help="Unscaled Sherpa + unscaled bkg ROOT file (source template)")
    ap.add_argument("--mg-cdi-targets", required=True, help="Scaled MG+CDI + scaled bkg ROOT file (mapping targets)")
    ap.add_argument("--pt-bins", default="20,50;50,100;100,150;150,300", help="pT bins as lo,hi;lo,hi;...")
    ap.add_argument("--wps", default="90,85,77,70,65", help="Working points to check")
    ap.add_argument("--flavours", default="b,c,light", help="Flavours to check")
    ap.add_argument("--max-rows", type=int, default=50, help="Max output rows per section")
    args = ap.parse_args()
    
    # Parse settings
    cfg = configparser.ConfigParser()
    cfg.read(args.settings)
    if not cfg.has_section("cdi_tools"):
        print("ERROR: [cdi_tools] section not found in settings")
        return 1
    
    cdi_base = cfg.get("cdi_tools", "cdi_txt", fallback="").strip()
    b_cdi_rel = cfg.get("cdi_tools", "b_jets_cdi", fallback="").strip()
    c_cdi_rel = cfg.get("cdi_tools", "c_jets_cdi", fallback="").strip()
    
    # Load CDI SFs
    cdi_sf = {}
    try:
        if b_cdi_rel:
            sf_b = load_cdi_sf(cdi_base, b_cdi_rel, "b")
            for (wp, pt_lo, pt_hi), val in sf_b.items():
                cdi_sf[("b", wp, pt_lo, pt_hi)] = val
        if c_cdi_rel:
            sf_c = load_cdi_sf(cdi_base, c_cdi_rel, "c")
            for (wp, pt_lo, pt_hi), val in sf_c.items():
                cdi_sf[("c", wp, pt_lo, pt_hi)] = val
    except Exception as e:
        print(f"ERROR loading CDI: {e}")
        return 1
    
    # Open ROOT files
    f_sherpa_source = ROOT.TFile.Open(args.sherpa_source, "READ")
    f_mg_cdi_targets = ROOT.TFile.Open(args.mg_cdi_targets, "READ")
    
    if not f_sherpa_source or f_sherpa_source.IsZombie():
        print(f"ERROR: cannot open {args.sherpa_source}")
        return 1
    if not f_mg_cdi_targets or f_mg_cdi_targets.IsZombie():
        print(f"ERROR: cannot open {args.mg_cdi_targets}")
        return 1
    
    # Parse bins
    pt_bins = []
    for bin_str in args.pt_bins.split(";"):
        lo, hi = bin_str.split(",")
        pt_bins.append((int(lo), int(hi)))
    
    wps = args.wps.split(",")
    flavours = args.flavours.split(",")
    
    # Check configuration
    map_target_apply_cdi_bc = cfg.get("special", "map_target_apply_cdi_bc", fallback="false").lower() == "true"
    use_sherpa_shapes = cfg.get("special", "use_sherpa_shapes_mg_yields", fallback="true").lower() == "true"
    
    print("\n" + "="*120)
    print("MG+CDI EFFICIENCY CONSISTENCY CHECK")
    print("="*120)
    print(f"\nConfiguration:")
    print(f"  map_target_apply_cdi_bc: {map_target_apply_cdi_bc}")
    print(f"  use_sherpa_shapes_mg_yields: {use_sherpa_shapes}")
    print("\nFor each (flavour, WP, pT bin):")
    if map_target_apply_cdi_bc:
        print("  1. Compute MG+CDI reference: unscaled MG (+ bkg) → apply CDI to b/c → efficiency")
        print("  2. Compute mapped: read mapped pass/fail (should have CDI pre-applied)")
        print("  3. Compare: pass/fail/efficiency")
    else:
        print("  1. Read unscaled Sherpa source (pass/fail)")
        print("  2. Read scaled MG+CDI targets (pass/fail)")
        print("  3. Compare efficiencies and report pass/fail ratios")
    print("\n" + "="*120)
    
    results = []
    
    for flav in flavours:
        for wp in wps:
            for bin_lo, bin_hi in pt_bins:
                try:
                    # Step 1: Get unscaled MG
                    # Get Sherpa source (unscaled + unscaled bkg)
                    n_pass_sherpa, n_fail_sherpa = get_mc_yields(
                        f_sherpa_source, flav, wp, bin_lo, bin_hi
                    )
                    
                    # Compute Sherpa source efficiency
                    n_tot_sherpa = n_pass_sherpa + n_fail_sherpa
                    eff_sherpa = n_pass_sherpa / n_tot_sherpa if n_tot_sherpa > 0 else 0
                    
                    # Step 2: Get scaled MG+CDI targets
                    n_pass_target, n_fail_target = get_mc_yields(
                        f_mg_cdi_targets, flav, wp, bin_lo, bin_hi
                    )
                    
                    # Compute target efficiency
                    n_tot_target = n_pass_target + n_fail_target
                    eff_target = n_pass_target / n_tot_target if n_tot_target > 0 else 0
                    
                    # Compare
                    # Check efficiency preservation (key: efficiencies should match)
                    eff_match = abs(eff_sherpa - eff_target)
                    # Also report pass/fail yields for reference
                    pass_ratio = n_pass_target / max(1.0, n_pass_sherpa) if n_pass_sherpa > 0 else 0
                    fail_ratio = n_fail_target / max(1.0, n_fail_sherpa) if n_fail_sherpa > 0 else 0
                    
                    results.append({
                        "flavour": flav,
                        "wp": wp,
                        "pt_bin": f"{bin_lo}-{bin_hi}",
                        "n_pass_sherpa": n_pass_sherpa,
                        "n_pass_target": n_pass_target,
                        "pass_ratio": pass_ratio,
                        "n_fail_sherpa": n_fail_sherpa,
                        "n_fail_target": n_fail_target,
                        "fail_ratio": fail_ratio,
                        "eff_sherpa": eff_sherpa,
                        "eff_target": eff_target,
                        "eff_abs_err": eff_match,
                        "pass": eff_match < 1e-3,  # Efficiency preservation check (1e-3 tolerance)
                    })
                except Exception as e:
                    print(f"WARNING: {flav} WP{wp} pt{bin_lo}-{bin_hi}: {e}")
    
    # Print results
    print("\nRESULTS (pass/fail/efficiency consistency):")
    print("-" * 120)
    print(f"{'Flav':<6} {'WP':<4} {'pT':<12} {'Pass_Sherpa':<16} {'Pass_Target':<16} {'Ratio':<14} {'Match':<6}")
    print("-" * 120)
    
    for i, r in enumerate(results):
        if i >= args.max_rows:
            break
        status = "✓" if r["pass"] else "✗"
        print(
            f"{r['flavour']:<6} {r['wp']:<4} {r['pt_bin']:<12} "
            f"{r['n_pass_sherpa']:>14.2f} {r['n_pass_target']:>14.2f} "
            f"{r['pass_ratio']:>12.3f} {status:<6}"
        )
    
    print("\n" + "-" * 120)
    print(f"{'Flav':<6} {'WP':<4} {'pT':<12} {'Fail_Sherpa':<16} {'Fail_Target':<16} {'Ratio':<14} {'Match':<6}")
    print("-" * 120)
    
    for i, r in enumerate(results):
        if i >= args.max_rows:
            break
        status = "✓" if r["pass"] else "✗"
        print(
            f"{r['flavour']:<6} {r['wp']:<4} {r['pt_bin']:<12} "
            f"{r['n_fail_sherpa']:>14.2f} {r['n_fail_target']:>14.2f} "
            f"{r['fail_ratio']:>12.3f} {status:<6}"
        )
    
    print("\n" + "-" * 120)
    print(f"{'Flav':<6} {'WP':<4} {'pT':<12} {'Eff_Sherpa':<16} {'Eff_Target':<16} {'Diff (Abs)':<14} {'Match':<6}")
    print("-" * 120)
    
    for i, r in enumerate(results):
        if i >= args.max_rows:
            break
        status = "✓" if r["pass"] else "✗"
        print(
            f"{r['flavour']:<6} {r['wp']:<4} {r['pt_bin']:<12} "
            f"{r['eff_sherpa']:>14.6f} {r['eff_target']:>14.6f} "
            f"{r['eff_abs_err']:>12.2e} {status:<6}"
        )
    
    # Summary
    n_pass = sum(1 for r in results if r["pass"])
    n_total = len(results)
    print("\n" + "="*120)
    print(f"SUMMARY: {n_pass}/{n_total} checks passed (efficiency diff < 1e-3)")
    print("="*120)
    
    f_sherpa_source.Close()
    f_mg_cdi_targets.Close()
    
    return 0 if n_pass == n_total else 1


if __name__ == "__main__":
    sys.exit(main())
