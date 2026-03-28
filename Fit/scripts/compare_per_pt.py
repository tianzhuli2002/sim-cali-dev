#!/usr/bin/env python3
import ROOT
import re
import csv
import argparse
import os

ROOT.gROOT.SetBatch(True)

PT_RE = re.compile(r"jet1_SV_mass_pt(\d+)to(\d+)")


def list_hist_names(dir_obj):
    if not dir_obj:
        return []
    return [k.GetName() for k in dir_obj.GetListOfKeys()]


def find_pt_bins(dir_obj):
    names = list_hist_names(dir_obj)
    bins = {}
    for n in names:
        m = PT_RE.search(n)
        if m:
            lo = int(m.group(1))
            hi = int(m.group(2))
            if (lo, hi) not in bins:
                bins[(lo, hi)] = n
    # return sorted list of (lo,hi,name)
    return sorted([(lo, hi, bins[(lo, hi)]) for (lo, hi) in bins], key=lambda x: x[0])


def total_jet1_sv_mass(dir_obj):
    if not dir_obj:
        return 0.0
    names = list_hist_names(dir_obj)
    # prefer inclusive hist
    for cand in ['pt20to400','pt20to300','pt20to50','pt20to60']:
        for n in names:
            if 'jet1_SV_mass_' + cand in n:
                h = dir_obj.Get(n)
                if h and hasattr(h, 'Integral'):
                    return float(h.Integral())
    # sum pt bins
    ptbins = [n for n in names if PT_RE.search(n)]
    if ptbins:
        s = 0.0
        seen = set()
        for n in ptbins:
            if n in seen:
                continue
            seen.add(n)
            h = dir_obj.Get(n)
            if h and hasattr(h, 'Integral'):
                s += float(h.Integral())
        return s
    # fallback to any jet1_SV_mass
    others = [n for n in names if n.startswith('jet1_SV_mass')]
    if others:
        h = dir_obj.Get(others[0])
        return float(h.Integral())
    # fallback to jet1_pt
    pts = [n for n in names if n.startswith('jet1_pt')]
    if pts:
        h = dir_obj.Get(pts[0])
        return float(h.Integral())
    return 0.0


def get_dir(f, prefix, dirname):
    path = f"{prefix}/{dirname}" if prefix else dirname
    obj = f.Get(path)
    if obj:
        return obj
    # try without prefix
    obj2 = f.Get(dirname)
    return obj2


def process(sherpa_file, mg_file, prefix, out_csv, wps, flavours):
    f_s = ROOT.TFile.Open(sherpa_file)
    f_m = ROOT.TFile.Open(mg_file)
    if not f_s or f_s.IsZombie():
        raise RuntimeError(f"Cannot open sherpa file: {sherpa_file}")
    if not f_m or f_m.IsZombie():
        raise RuntimeError(f"Cannot open mg file: {mg_file}")

    os.makedirs(os.path.dirname(out_csv), exist_ok=True)
    with open(out_csv, 'w', newline='') as fh:
        writer = csv.writer(fh)
        header = ['dataset_prefix','flavour','wp','pt_lo','pt_hi','pass_sherpa','pass_mg','pass_ratio','fail_sherpa','fail_mg','fail_ratio','total_sherpa','total_mg','total_ratio','eff_sherpa','eff_mg','eff_abs_diff']
        writer.writerow(header)

        for flav in flavours:
            for wp in wps:
                pass_dirname = f"Zll_basic_final_passPCBTWP{wp}_{flav}"
                fail_dirname = f"Zll_basic_final_failPCBTWP{wp}_{flav}"
                dps = get_dir(f_s, prefix, pass_dirname)
                dpf = get_dir(f_s, prefix, fail_dirname)
                mps = get_dir(f_m, prefix, pass_dirname)
                mpf = get_dir(f_m, prefix, fail_dirname)

                # find pt bins from either pass or fail dirs
                bins = []
                if dps:
                    bins = find_pt_bins(dps)
                if not bins and dpf:
                    bins = find_pt_bins(dpf)
                if bins:
                    for (lo, hi, name) in bins:
                        # pass
                        hp_s = dps.Get(name) if dps and dps.Get(name) else None
                        hp_m = mps.Get(name) if mps and mps.Get(name) else None
                        hf_s = dpf.Get(name) if dpf and dpf.Get(name) else None
                        hf_m = mpf.Get(name) if mpf and mpf.Get(name) else None
                        pass_s = float(hp_s.Integral()) if hp_s else 0.0
                        pass_m = float(hp_m.Integral()) if hp_m else 0.0
                        fail_s = float(hf_s.Integral()) if hf_s else 0.0
                        fail_m = float(hf_m.Integral()) if hf_m else 0.0
                        total_s = pass_s + fail_s
                        total_m = pass_m + fail_m
                        pass_ratio = pass_m / pass_s if pass_s > 0 else (float('inf') if pass_m > 0 else 1.0)
                        fail_ratio = fail_m / fail_s if fail_s > 0 else (float('inf') if fail_m > 0 else 1.0)
                        total_ratio = total_m / total_s if total_s > 0 else (float('inf') if total_m > 0 else 1.0)
                        eff_s = pass_s / total_s if total_s > 0 else 0.0
                        eff_m = pass_m / total_m if total_m > 0 else 0.0
                        eff_diff = abs(eff_s - eff_m)
                        writer.writerow([prefix, flav, wp, lo, hi, f"{pass_s:.6f}", f"{pass_m:.6f}", f"{pass_ratio:.6f}", f"{fail_s:.6f}", f"{fail_m:.6f}", f"{fail_ratio:.6f}", f"{total_s:.6f}", f"{total_m:.6f}", f"{total_ratio:.6f}", f"{eff_s:.6f}", f"{eff_m:.6f}", f"{eff_diff:.6e}"])
                else:
                    # no pT-split histos: write a single aggregated row
                    pass_s = total_jet1_sv_mass(dps)
                    fail_s = total_jet1_sv_mass(dpf)
                    pass_m = total_jet1_sv_mass(mps)
                    fail_m = total_jet1_sv_mass(mpf)
                    total_s = pass_s + fail_s
                    total_m = pass_m + fail_m
                    pass_ratio = pass_m / pass_s if pass_s > 0 else (float('inf') if pass_m > 0 else 1.0)
                    fail_ratio = fail_m / fail_s if fail_s > 0 else (float('inf') if fail_m > 0 else 1.0)
                    total_ratio = total_m / total_s if total_s > 0 else (float('inf') if total_m > 0 else 1.0)
                    eff_s = pass_s / total_s if total_s > 0 else 0.0
                    eff_m = pass_m / total_m if total_m > 0 else 0.0
                    eff_diff = abs(eff_s - eff_m)
                    writer.writerow([prefix, flav, wp, 'all', 'all', f"{pass_s:.6f}", f"{pass_m:.6f}", f"{pass_ratio:.6f}", f"{fail_s:.6f}", f"{fail_m:.6f}", f"{fail_ratio:.6f}", f"{total_s:.6f}", f"{total_m:.6f}", f"{total_ratio:.6f}", f"{eff_s:.6f}", f"{eff_m:.6f}", f"{eff_diff:.6e}"])

    f_s.Close()
    f_m.Close()


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--sherpa', required=True)
    p.add_argument('--mg', required=True)
    p.add_argument('--prefix', required=True, help='NOSYS or pTSplits')
    p.add_argument('--out', required=True)
    p.add_argument('--wps', default='90,85,77,70,65')
    p.add_argument('--flavours', default='b,c,l')
    args = p.parse_args()
    wps = [w.strip() for w in args.wps.split(',') if w.strip()]
    flavours = [f.strip() for f in args.flavours.split(',') if f.strip()]
    process(args.sherpa, args.mg, args.prefix, args.out, wps, flavours)
