#!/usr/bin/env python3
"""
Verification script for mapping closure in use_sherpa_shapes_mg_yields mode.

This script performs automated numeric closure checks for each bin:
  rel_err = abs((Sherpa_unscaled + Bkg_unscaled)*k - (MG_CDI + Bkg_CDI)) / max(1e-9, MG_CDI + Bkg_CDI) < 1e-6

Reads mapping_debug CSV and reports:
  - Number of passing bins (rel_err < tolerance)
  - Number of failing bins (rel_err >= tolerance)
  - Summary statistics
"""

import sys
import csv
import argparse
from pathlib import Path
from typing import List, Dict, Tuple


def parse_csv(csv_path: str) -> List[Dict]:
    """Parse mapping_debug CSV file."""
    try:
        with open(csv_path, 'r') as f:
            reader = csv.DictReader(f)
            rows = list(reader)
        return rows
    except Exception as e:
        print(f"ERROR reading CSV {csv_path}: {e}")
        return []


def verify_closure(rows: List[Dict], tolerance: float = 1e-6) -> Tuple[int, int, List[str]]:
    """
    Verify closure for each row.
    
    Returns:
      (num_pass, num_fail, failure_list)
    """
    num_pass = 0
    num_fail = 0
    failures = []
    
    for i, row in enumerate(rows):
        try:
            sherpa_unscaled = float(row.get('Sherpa_unscaled', 0))
            bkg_unscaled = float(row.get('Bkg_unscaled', 0))
            mg_cdi = float(row.get('MG_CDI', 0))
            bkg_cdi = float(row.get('Bkg_CDI', 0))
            k = float(row.get('k', 1.0))
            
            combined_source = sherpa_unscaled + bkg_unscaled
            combined_target = mg_cdi + bkg_cdi
            
            # Compute relative error
            denom = max(1e-9, combined_target)
            computed_target = combined_source * k
            rel_err = abs(computed_target - combined_target) / denom
            
            if rel_err < tolerance:
                num_pass += 1
            else:
                num_fail += 1
                failures.append(
                    f"Row {i}: flav={row.get('flavour')}, WP={row.get('WP')}, "
                    f"pT=[{row.get('pT_low')},{row.get('pT_high')}]: "
                    f"rel_err={rel_err:.9e} > {tolerance:.1e}"
                )
        except Exception as e:
            print(f"WARNING: Failed to verify row {i}: {e}")
            num_fail += 1
    
    return num_pass, num_fail, failures


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('csv_file', help='Path to mapping_debug CSV file')
    parser.add_argument('--tolerance', type=float, default=1e-6,
                        help='Relative error tolerance (default: 1e-6)')
    parser.add_argument('--verbose', action='store_true',
                        help='Print all rows')
    
    args = parser.parse_args()
    
    if not Path(args.csv_file).exists():
        print(f"ERROR: File not found: {args.csv_file}")
        sys.exit(1)
    
    rows = parse_csv(args.csv_file)
    if not rows:
        print("ERROR: No data rows in CSV")
        sys.exit(1)
    
    print(f"Loaded {len(rows)} mapping bins from {args.csv_file}")
    
    if args.verbose:
        print("\nAll rows:")
        for i, row in enumerate(rows):
            print(f"  {i}: {row}")
    
    num_pass, num_fail, failures = verify_closure(rows, args.tolerance)
    
    print(f"\n=== Closure Verification Results ===")
    print(f"Passing bins (rel_err < {args.tolerance:.1e}):  {num_pass}")
    print(f"Failing bins (rel_err >= {args.tolerance:.1e}): {num_fail}")
    print(f"Total bins: {num_pass + num_fail}")
    
    if failures:
        print(f"\n=== Failing Bins ===")
        for failure in failures[:10]:  # Show first 10 failures
            print(f"  {failure}")
        if len(failures) > 10:
            print(f"  ... and {len(failures) - 10} more")
    
    # Exit code: 0 if all pass, 1 if failures
    sys.exit(0 if num_fail == 0 else 1)


if __name__ == '__main__':
    main()
