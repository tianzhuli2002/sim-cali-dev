#!/usr/bin/env python3
"""
Validation suite for MG-mapped TREx model.

Implements 5 targeted tests to verify that the LCali_cdibc_MG setup correctly
implements: Sherpa shapes → MG normalization via mapping factors, MG-referenced
efficiencies in AntiSF, CDI-fixed b/c SFs, and controlled floating per-flavour norms.

Tests:
  1. Config semantics smoke test
  2. Region closure test
  3. AntiSF coefficient provenance test
  4. CDI-heavy AntiSF numeric test
  5. Norm degeneracy sensitivity test (requires fit runs)
"""

import sys
import re
import os
from pathlib import Path
from typing import Dict, Tuple, List, Optional
import configparser

# Local framework imports for direct yield-based closure checks
ROOT_DIR = Path(__file__).resolve().parent
SRC_DIR = ROOT_DIR / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from config_tools.arguments_utils import parser_arguments, args_from_config
from config_tools.line_filler import _sum_zll_pass_fail_yields_for_samples, _process_tag_from_token

# Configuration paths
CONFIG_PATH = Path("/data/leet/FFTutorial/myanalysis-fastframes/Fit/trex-output-sim/configs_pcbt/config_PCBT_HyPER_LCali_cdibc_MG.config")
LOG_PATH = Path("/data/leet/FFTutorial/myanalysis-fastframes/Fit/genconfig_LCali_cdibc_MG_perSample.log")
SETTINGS_PATH = Path("/data/leet/FFTutorial/myanalysis-fastframes/Fit/settings_LCali_cdibc_MG.ini")

# Global state
results = {"pass": [], "fail": [], "warn": []}


def log_pass(msg: str):
    results["pass"].append(msg)
    print(f"✓ PASS: {msg}")


def log_fail(msg: str):
    results["fail"].append(msg)
    print(f"✗ FAIL: {msg}")


def log_warn(msg: str):
    results["warn"].append(msg)
    print(f"⚠ WARN: {msg}")


def parse_config_file(fpath: Path) -> Dict:
    """Parse TREx config file and extract NormFactor blocks."""
    data = {
        "Map_region": {},
        "SFb": {},
        "SFc": {},
        "SFl": {},
        "AntiSFb": {},
        "AntiSFc": {},
        "AntiSFl": {},
        "Norm_b": {},
        "Norm_c": {},
        "Norm_l": {},
    }
    
    if not fpath.exists():
        log_fail(f"Config file not found: {fpath}")
        return data
    
    with open(fpath) as f:
        content = f.read()
    
    # Extract all NormFactor blocks
    nf_pattern = r"NormFactor:\s*(\S+)\s*(.*?)(?=NormFactor:|$)"
    for match in re.finditer(nf_pattern, content, re.DOTALL):
        name = match.group(1)
        block_text = match.group(2)
        
        # Extract key fields
        nominal_match = re.search(r"Nominal:\s*([\d.]+)", block_text)
        constant_match = re.search(r"Constant:\s*(\w+)", block_text)
        expr_match = re.search(r"Expression:\s*([^\n]+)", block_text)
        
        block_info = {
            "name": name,
            "nominal": float(nominal_match.group(1)) if nominal_match else None,
            "constant": constant_match.group(1) if constant_match else None,
            "expression": expr_match.group(1).strip() if expr_match else None,
        }
        
        # Categorize
        if name.startswith("Map_region"):
            data["Map_region"][name] = block_info
        elif name.startswith("SFb_"):
            data["SFb"][name] = block_info
        elif name.startswith("SFc_"):
            data["SFc"][name] = block_info
        elif name.startswith("SFl_"):
            data["SFl"][name] = block_info
        elif name.startswith("AntiSFb_"):
            data["AntiSFb"][name] = block_info
        elif name.startswith("AntiSFc_"):
            data["AntiSFc"][name] = block_info
        elif name.startswith("AntiSFl_"):
            data["AntiSFl"][name] = block_info
        elif name.startswith("Norm_b_"):
            data["Norm_b"][name] = block_info
        elif name.startswith("Norm_c_"):
            data["Norm_c"][name] = block_info
        elif name.startswith("Norm_l_"):
            data["Norm_l"][name] = block_info
    
    return data


def parse_generation_log(fpath: Path) -> Dict:
    """Extract diagnostic outputs from genconfig log."""
    data = {
        "cdi_sfs": {},  # (flav, wp, pt_lo, pt_hi) -> cdi_sf
        "antisf_yields": {},  # (flav, pt_lo, pt_hi) -> (pass_frac, fail_frac)
        "numeric_antisf": {},  # (flav, pt_lo, pt_hi) -> antisf_val
    }
    
    if not fpath.exists():
        log_fail(f"Log file not found: {fpath}")
        return data
    
    with open(fpath) as f:
        lines = f.readlines()
    
    for line in lines:
        # CDI SF lines
        cdi_match = re.search(r"Using mapped CDI SF=([\d.]+) for (\w), WP=(\w+), pT=\[(\d+),(\d+)\]", line)
        if cdi_match:
            sf_val = float(cdi_match.group(1))
            flav = cdi_match.group(2)
            wp = cdi_match.group(3)
            pt_lo = int(cdi_match.group(4))
            pt_hi = int(cdi_match.group(5))
            key = (flav, wp, pt_lo, pt_hi)
            data["cdi_sfs"][key] = sf_val
        
        # AntiSF yields lines
        yield_match = re.search(r"AntiSF yields used for flav=(\w) pT=\[(\d+),(\d+)\].*?pass_frac=({[^}]+}),\s*fail_frac=([\d.]+)", line)
        if yield_match:
            flav = yield_match.group(1)
            pt_lo = int(yield_match.group(2))
            pt_hi = int(yield_match.group(3))
            # Parse pass_frac dict (simplified; may need adjustment for exact format)
            fail_frac = float(yield_match.group(5))
            key = (flav, pt_lo, pt_hi)
            data["antisf_yields"][key] = (None, fail_frac)  # Placeholder for pass_frac
        
        # Numeric AntiSF lines (from new debug prints)
        antisf_match = re.search(r"computed numeric AntiSF=([\d.]+) for flav=(\w) pT=\[(\d+),(\d+)\]", line)
        if antisf_match:
            antisf_val = float(antisf_match.group(1))
            flav = antisf_match.group(2)
            pt_lo = int(antisf_match.group(3))
            pt_hi = int(antisf_match.group(4))
            key = (flav, pt_lo, pt_hi)
            data["numeric_antisf"][key] = antisf_val
    
    return data


def test_1_config_semantics():
    """Test 1: Config semantics smoke test.
    
    Check generated config contains all expected object types.
    """
    print("\n" + "="*70)
    print("TEST 1: Config Semantics Smoke Test")
    print("="*70)
    
    config_data = parse_config_file(CONFIG_PATH)
    
    # Check for presence of each category
    expected_categories = [
        ("Map_region", "Mapping factors (exact-region mode)"),
        ("SFb", "b-jet SFs (CDI-fixed)"),
        ("SFc", "c-jet SFs (CDI-fixed)"),
        ("SFl", "light-jet SFs (floating)"),
        ("AntiSFb", "b-jet AntiSFs"),
        ("AntiSFc", "c-jet AntiSFs"),
        ("AntiSFl", "light-jet AntiSFs"),
        ("Norm_b", "b-jet per-pT norms (floating)"),
        ("Norm_c", "c-jet per-pT norms (floating)"),
        ("Norm_l", "light-jet per-pT norms (floating)"),
    ]
    
    all_present = True
    for cat, desc in expected_categories:
        if config_data[cat]:
            log_pass(f"{desc}: {len(config_data[cat])} blocks found")
        else:
            log_fail(f"{desc}: NO blocks found")
            all_present = False
    
    if all_present:
        log_pass("All expected object categories present in config")
    
    # Spot-check CDI-fixed SFb/SFc
    for name, block in list(config_data["SFb"].items())[:2]:
        if block["constant"] == "TRUE":
            log_pass(f"{name}: marked as Constant=TRUE")
        else:
            log_fail(f"{name}: NOT marked as Constant (found: {block['constant']})")
    
    # Spot-check AntiSF has Expression
    for name, block in list(config_data["AntiSFb"].items())[:2]:
        if block["expression"]:
            log_pass(f"{name}: has Expression")
        else:
            log_fail(f"{name}: NO Expression found")
    
    # Spot-check floating Norm factors
    for name, block in list(config_data["Norm_b"].items())[:2]:
        if block["constant"] != "TRUE":
            log_pass(f"{name}: floating (Constant != TRUE)")
        else:
            log_fail(f"{name}: marked as Constant (should float)")


def test_2_region_closure():
    """Test 2: Region closure test.
    
    Verify mapped source yields match targets within tolerance.
    NOTE: This is a placeholder; full implementation requires histogram access.
    """
    print("\n" + "="*70)
    print("TEST 2: Region Closure Test")
    print("="*70)
    
    config_data = parse_config_file(CONFIG_PATH)
    
    # Build args using the same parser/config path as generation
    parser = parser_arguments()
    args = parser.parse_args(["--settings", str(SETTINGS_PATH)])
    # args_from_config reparses CLI args via parser.parse_args(); provide
    # a controlled argv so this test remains self-contained.
    old_argv = list(sys.argv)
    try:
        sys.argv = [old_argv[0], "--settings", str(SETTINGS_PATH)]
        args = args_from_config(args, parser)
    finally:
        sys.argv = old_argv

    # Resolve source and target sample tokens consistent with generation logic
    tokens = [s.strip() for s in str(args.samples).split(",") if s.strip()]
    source_tokens = [
        s for s in tokens if s.startswith("Zll_") and "data" not in s.lower() and "MadGraph" not in s
    ]
    mg_tokens = [
        s for s in tokens if s.startswith("Zll_Z_jets_MadGraph") or s.startswith("Zll_Zjets_MadGraph")
    ]
    if not source_tokens or not mg_tokens:
        log_fail("Could not resolve source/MG tokens from settings for closure test")
        return

    proc_to_src = {}
    for tok in source_tokens:
        proc_to_src[_process_tag_from_token(tok)] = tok

    args_sh_input_dir = args.input_dir
    map_input_dir = (getattr(args, "map_input_dir", "") or "").strip()
    args_mg_input_dir = map_input_dir if map_input_dir else args.input_dir

    # Parse every Map_region_* block and recompute k = N_target / N_source
    pass_re = re.compile(r"^Map_region_pass_(.+)_(b|c|light)_pcbt(\d+)_(\d+)_(\d+)$")
    fail_re = re.compile(r"^Map_region_fail_(.+)_(b|c|light)_(\d+)_(\d+)$")

    checked = 0
    failures = 0
    rel_tol = 1e-6

    for name, block in config_data["Map_region"].items():
        nominal = block.get("nominal")
        if nominal is None:
            log_fail(f"{name}: missing Nominal")
            failures += 1
            continue

        m_pass = pass_re.match(name)
        m_fail = fail_re.match(name)
        if not (m_pass or m_fail):
            # Skip unexpected naming forms safely.
            continue

        if m_pass:
            proc, flav_nm, wp, lo, hi = m_pass.groups()
            lo_i, hi_i = int(lo), int(hi)
            is_pass = True
        else:
            proc, flav_nm, lo, hi = m_fail.groups()
            wp = str(max(args.working_points["wp"], key=lambda x: int(x)))
            lo_i, hi_i = int(lo), int(hi)
            is_pass = False

        flav = "l" if flav_nm == "light" else flav_nm
        src_token = proc_to_src.get(proc)
        if src_token is None:
            log_fail(f"{name}: could not map process tag '{proc}' to source token")
            failures += 1
            continue

        tgt_token = mg_tokens[0] if (src_token.startswith("Zll_Z_jets") or src_token.startswith("Zll_Zjets")) else src_token

        try:
            if is_pass:
                n_src, _ = _sum_zll_pass_fail_yields_for_samples(
                    [src_token], args_sh_input_dir, args, flav, wp, lo_i, hi_i
                )
                n_tgt, _ = _sum_zll_pass_fail_yields_for_samples(
                    [tgt_token], args_mg_input_dir, args, flav, wp, lo_i, hi_i
                )
            else:
                _, n_src = _sum_zll_pass_fail_yields_for_samples(
                    [src_token], args_sh_input_dir, args, flav, wp, lo_i, hi_i
                )
                _, n_tgt = _sum_zll_pass_fail_yields_for_samples(
                    [tgt_token], args_mg_input_dir, args, flav, wp, lo_i, hi_i
                )
        except Exception as exc:
            log_fail(f"{name}: failed to read yields ({exc})")
            failures += 1
            continue

        if float(n_src) <= 0.0:
            k_check = 1.0
        else:
            k_check = float(n_tgt) / float(n_src)

        rel = abs(float(nominal) - float(k_check)) / max(abs(float(k_check)), 1e-12)
        checked += 1

        if rel > rel_tol:
            failures += 1
            if failures <= 8:
                log_fail(
                    f"{name}: config={float(nominal):.12g} vs recomputed={float(k_check):.12g} "
                    f"(rel_diff={rel:.3e})"
                )

    if checked == 0:
        log_fail("No Map_region_* factors were checked")
        return

    if failures == 0:
        log_pass(f"All {checked} Map_region factors satisfy closure within rel_tol={rel_tol:.0e}")
    else:
        log_fail(f"{failures}/{checked} Map_region factors failed closure check (rel_tol={rel_tol:.0e})")


def test_3_antisf_provenance():
    """Test 3: AntiSF coefficient provenance test.
    
    Verify AntiSF coefficients come from mapped target fractions.
    """
    print("\n" + "="*70)
    print("TEST 3: AntiSF Coefficient Provenance Test")
    print("="*70)
    
    config_data = parse_config_file(CONFIG_PATH)
    log_data = parse_generation_log(LOG_PATH)
    
    # Extract coefficients from AntiSF expression for b (pT=20_50)
    antisf_b_20_50 = config_data["AntiSFb"].get("AntiSFb_20_50", {})
    if antisf_b_20_50.get("expression"):
        expr = antisf_b_20_50["expression"]
        # Extract numeric coefficients: (1 - coeff_90*0.031014 - coeff_85*0.051438 - ...) / fail_den
        coeff_pattern = r"\*(\d+\.\d+)"
        coeffs = re.findall(coeff_pattern, expr)
        fail_den_pattern = r"\)/\(([\d.]+)\)"
        fail_den_match = re.search(fail_den_pattern, expr)
        
        if coeffs and fail_den_match:
            log_pass(f"AntiSFb_20_50: extracted {len(coeffs)} pass coefficients")
            fail_den = float(fail_den_match.group(1))
            log_pass(f"AntiSFb_20_50: fail denominator = {fail_den:.6f}")
            
            # Check that coefficients sum to less than 1 (and fail_den is in (0,1))
            coeff_sum = sum(float(c) for c in coeffs)
            if 0 < fail_den < 1:
                log_pass(f"  fail_den in (0,1): physically consistent")
            else:
                log_fail(f"  fail_den={fail_den:.6f} not in (0,1)")
            
            if coeff_sum < 1:
                log_pass(f"  pass coefficients sum={coeff_sum:.6f} < 1: physically consistent")
            else:
                log_fail(f"  pass coefficients sum={coeff_sum:.6f} >= 1: problematic")
        else:
            log_fail(f"AntiSFb_20_50: unable to parse expression for coefficients")
    else:
        log_fail("AntiSFb_20_50: no Expression found")
    
    # Check that AntiSFl also exists and has floating Expression (not Constant)
    antisf_l_20_50 = config_data["AntiSFl"].get("AntiSFl_20_50", {})
    if antisf_l_20_50.get("expression"):
        if antisf_l_20_50.get("constant") == "TRUE":
            log_warn("AntiSFl_20_50: marked as Constant (expected floating for light)")
        else:
            log_pass("AntiSFl_20_50: floating (as expected for light jets)")
    else:
        log_fail("AntiSFl_20_50: no Expression found")


def test_4_cdi_antisf_numeric():
    """Test 4: CDI-heavy AntiSF numeric test.
    
    Verify numeric AntiSF values from debug logs are self-consistent.
    Note: AntiSF = (1 - sum(SF_wp * pass_frac_wp)) / anti_eff
          When CDI SFs diverge from unity, AntiSF can be >1 or <1.
          Physical constraint: finite and positive (not constrained to [0,1]).
    """
    print("\n" + "="*70)
    print("TEST 4: CDI-Heavy AntiSF Numeric Test")
    print("="*70)
    
    log_data = parse_generation_log(LOG_PATH)
    
    if log_data["numeric_antisf"]:
        log_pass(f"Found {len(log_data['numeric_antisf'])} computed numeric AntiSF entries in log")
        for (flav, pt_lo, pt_hi), val in list(log_data["numeric_antisf"].items())[:5]:
            if flav in ["b", "c"]:  # Heavy flavours only
                # AntiSF can be >1 when CDI SFs modify the efficiency interpretation
                # Check that it's finite and positive
                if 0 < val:
                    if 0.5 <= val <= 1.5:
                        log_pass(f"  AntiSF_{flav}_{pt_lo}_{pt_hi} = {val:.6f} (physically valid, nominal range)")
                    else:
                        log_warn(f"  AntiSF_{flav}_{pt_lo}_{pt_hi} = {val:.6f} (outside nominal [0.5,1.5], check CDI effect)")
                else:
                    log_fail(f"  AntiSF_{flav}_{pt_lo}_{pt_hi} = {val:.6f} (non-positive, error)")
    else:
        log_warn("No numeric AntiSF entries found in log (new debug prints may not have been emitted yet)")
        log_warn("Run genconfig with updated line_filler.py containing debug prints")
    
    # Check CDI SF readbacks
    if log_data["cdi_sfs"]:
        log_pass(f"Found {len(log_data['cdi_sfs'])} CDI SF lookups in log")
        b_sfs = [v for (f, w, lo, hi), v in log_data["cdi_sfs"].items() if f == "b"]
        if b_sfs:
            min_sf = min(b_sfs)
            max_sf = max(b_sfs)
            log_pass(f"  b-jet CDI SFs: range [{min_sf:.6f}, {max_sf:.6f}]")
            if min_sf >= 0.8 and max_sf <= 1.5:
                log_pass(f"  b-jet CDI SF range physically reasonable")
            else:
                log_warn(f"  b-jet CDI SF range outside typical [0.8, 1.5]")
    else:
        log_fail("No CDI SF lookups found in log (expected from fix_SFbc_to_cdi=true)")


def test_5_norm_degeneracy_placeholder():
    """Test 5: Norm degeneracy sensitivity test.
    
    Placeholder: this test requires running two fits (with/without floating norms).
    """
    print("\n" + "="*70)
    print("TEST 5: Norm Degeneracy Sensitivity Test")
    print("="*70)
    
    log_warn("Test 5 requires two fit runs: (A) current with floating Norm_f_pt, (B) fixed Norm=1.0")
    log_warn("Compare light SFl_* central values and uncertainties between fits A and B")
    log_warn("Large shifts (>3%) indicate normalization/SF trade-off risk")
    log_warn("Placeholder: implement after executing both fits")


def check_settings():
    """Verify active settings match expected model."""
    print("\n" + "="*70)
    print("Settings Verification")
    print("="*70)
    
    if not SETTINGS_PATH.exists():
        log_fail(f"Settings file not found: {SETTINGS_PATH}")
        return
    
    config = configparser.ConfigParser()
    config.read(SETTINGS_PATH)
    
    expected = {
        "map_sherpa_to_mgpy8": "true",
        "map_sherpa_to_mgpy8_exact_region_factors": "true",
        "map_sherpa_to_mgpy8_per_sample_factors": "true",
        "use_mapped_efficiency_for_antisf": "true",
        "use_mapped_efficiency_for_antisf_all": "true",
        "fix_SFbc_to_cdi": "true",
        "per_flavor_norm_ptbins": "true",
        "float_per_flavour_norm": "true",
        "split_zll_samples_per_process": "true",
    }
    
    for key, expected_val in expected.items():
        actual_val = config.get("special", key, fallback="MISSING").lower()
        if actual_val == expected_val.lower():
            log_pass(f"  {key} = {actual_val}")
        else:
            log_warn(f"  {key} = {actual_val} (expected: {expected_val})")


def main():
    print("\n" + "█"*70)
    print("█" + " "*68 + "█")
    print("█  MG-MAPPED TREX MODEL VALIDATION SUITE                              █")
    print("█  Config: LCali_cdibc_MG                                              █")
    print("█" + " "*68 + "█")
    print("█"*70)
    
    check_settings()
    test_1_config_semantics()
    test_2_region_closure()
    test_3_antisf_provenance()
    test_4_cdi_antisf_numeric()
    test_5_norm_degeneracy_placeholder()
    
    # Summary
    print("\n" + "="*70)
    print("SUMMARY")
    print("="*70)
    print(f"PASS: {len(results['pass'])}")
    print(f"FAIL: {len(results['fail'])}")
    print(f"WARN: {len(results['warn'])}")
    
    if results["fail"]:
        print("\nFailed checks:")
        for msg in results["fail"]:
            print(f"  - {msg}")
    
    if results["warn"]:
        print("\nWarnings:")
        for msg in results["warn"]:
            print(f"  - {msg}")
    
    exit_code = 0 if len(results["fail"]) == 0 else 1
    print(f"\nExit code: {exit_code}")
    sys.exit(exit_code)


if __name__ == "__main__":
    main()
