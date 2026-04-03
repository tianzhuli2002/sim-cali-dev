#!/usr/bin/env python3
"""
Compare efficiencies per PCBT WP / pT bin / flavour between two ROOT files.

Usage:
    python3 scripts/compare_efficiencies.py fileA.root fileB.root --out trex-output-sim/eff_comp.csv

Outputs CSV with columns: wp,flav,pt_lo,pt_hi,effA,passA,totalA,effB,passB,totalB,delta_abs,delta_rel_pct
"""
import ROOT
import argparse
import csv
import os

ROOT.gROOT.SetBatch(True)


def integral_half_open(hist, bin_lo, bin_hi):
    nbins = hist.GetNbinsX()
    lo_idx = hist.FindBin(bin_lo)
    hi_idx = hist.FindBin(bin_hi) - 1
    lo_idx = max(1, min(lo_idx, nbins))
    hi_idx = max(0, min(hi_idx, nbins))
    if hi_idx < lo_idx:
        return 0.0
    return float(hist.Integral(lo_idx, hi_idx))


def get_pass_fail_from_file(root_file, wp, flav, bin_lo, bin_hi):
    # Try pTSplits SV_mass layout
    pass_path = f"pTSplits/Zll_basic_final_passPCBTWP{wp}_{flav}/jet1_SV_mass_pt{bin_lo}to{bin_hi}_Zll_basic_final_passPCBTWP{wp}_{flav}"
    fail_path = f"pTSplits/Zll_basic_final_failPCBTWP{wp}_{flav}/jet1_SV_mass_pt{bin_lo}to{bin_hi}_Zll_basic_final_failPCBTWP{wp}_{flav}"
    ph = root_file.Get(pass_path)
    fh = root_file.Get(fail_path)
    if ph and fh:
        try:
            p = float(ph.Integral(0, ph.GetNbinsX()))
            f = float(fh.Integral(0, fh.GetNbinsX()))
            return p, f
        except Exception:
            pass

    # Fallback: NOSYS jet1_pt histograms and integrate in [bin_lo, bin_hi)
    pass_path_n = f"NOSYS/Zll_basic_final_passPCBTWP{wp}_{flav}/jet1_pt_Zll_basic_final_passPCBTWP{wp}_{flav}"
    fail_path_n = f"NOSYS/Zll_basic_final_failPCBTWP{wp}_{flav}/jet1_pt_Zll_basic_final_failPCBTWP{wp}_{flav}"
    ph = root_file.Get(pass_path_n)
    fh = root_file.Get(fail_path_n)
    if ph and fh:
        try:
            p = integral_half_open(ph, bin_lo, bin_hi)
            f = integral_half_open(fh, bin_lo, bin_hi)
            return p, f
        except Exception:
            pass

    # Last-resort: try shortened names (some inputs have slightly different folders)
    # Search a few likely alternatives by pattern
    alt_pass = root_file.GetListOfKeys()
    # Not exhaustive; return zeros if nothing found
    return 0.0, 0.0


def compute_eff(file_path, wps, pt_pairs, flavors):
    f = ROOT.TFile.Open(file_path, "READ")
    if not f or f.IsZombie():
        raise RuntimeError(f"Could not open {file_path}")
    results = []
    for (bin_lo, bin_hi) in pt_pairs:
        for wp in wps:
            for flav in flavors:
                p, fail = get_pass_fail_from_file(f, wp, flav, bin_lo, bin_hi)
                total = p + fail
                eff = p / total if total > 0 else 0.0
                results.append({
                    'file': os.path.basename(file_path),
                    'wp': wp,
                    'flav': flav,
                    'pt_lo': bin_lo,
                    'pt_hi': bin_hi,
                    'pass': p,
                    'fail': fail,
                    'total': total,
                    'eff': eff,
                })
    f.Close()
    return results


def main():
    parser = argparse.ArgumentParser(description='Compare per-region efficiencies between two ROOT files')
    parser.add_argument('fileA', help='First ROOT file')
    parser.add_argument('fileB', help='Second ROOT file')
    parser.add_argument('--wps', default='90,85,77,70,65', help='Comma-separated WPs (default: 90,85,77,70,65)')
    parser.add_argument('--pt', default='20-50,50-100,100-150,150-300', help='Comma-separated pT ranges lo-hi (default: canonical)')
    parser.add_argument('--flavors', default='l,b,c', help='Comma-separated flavors (default: l,b,c)')
    parser.add_argument('--out', default='trex-output-sim/efficiency_comparison.csv', help='Output CSV')

    args = parser.parse_args()
    wps = [w.strip() for w in args.wps.split(',') if w.strip()]
    pt_pairs = []
    for p in args.pt.split(','):
        lo, hi = p.split('-')
        pt_pairs.append((int(lo), int(hi)))
    flavors = [s.strip() for s in args.flavors.split(',') if s.strip()]

    resA = compute_eff(args.fileA, wps, pt_pairs, flavors)
    resB = compute_eff(args.fileB, wps, pt_pairs, flavors)

    key = lambda r: (r['wp'], r['flav'], r['pt_lo'], r['pt_hi'])
    dictA = {key(r): r for r in resA}
    dictB = {key(r): r for r in resB}

    out_dir = os.path.dirname(args.out)
    if out_dir and not os.path.exists(out_dir):
        os.makedirs(out_dir, exist_ok=True)

    with open(args.out, 'w', newline='') as csvfile:
        fieldnames = ['wp','flav','pt_lo','pt_hi','effA','passA','totalA','effB','passB','totalB','delta_abs','delta_rel_pct']
        writer = csv.DictWriter(csvfile, fieldnames=fieldnames)
        writer.writeheader()
        keys = sorted(set(list(dictA.keys()) + list(dictB.keys())), key=lambda x:(int(x[0]), x[1], x[2]))
        for k in keys:
            a = dictA.get(k, {'eff':0.0,'pass':0.0,'total':0.0})
            b = dictB.get(k, {'eff':0.0,'pass':0.0,'total':0.0})
            effA = a['eff']
            effB = b['eff']
            delta_abs = effB - effA
            rel = (delta_abs / effA * 100.0) if effA > 0 else (float('inf') if delta_abs != 0 else 0.0)
            writer.writerow({
                'wp':k[0],'flav':k[1],'pt_lo':k[2],'pt_hi':k[3],
                'effA':f"{effA:.8g}",'passA':f"{a['pass']:.4g}",'totalA':f"{a['total']:.4g}",
                'effB':f"{effB:.8g}",'passB':f"{b['pass']:.4g}",'totalB':f"{b['total']:.4g}",
                'delta_abs':f"{delta_abs:.8g}",'delta_rel_pct':f"{rel:.6g}"
            })
    print(f"Wrote comparison to {args.out}")


if __name__ == '__main__':
    main()
