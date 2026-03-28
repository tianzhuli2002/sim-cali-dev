#!/usr/bin/env python3
"""
Generate per-region closure summary using token-set (order-insensitive) matching
between Map_region names and Sample blocks in the generated config. Writes a CSV
to Fit/outputs with source/target totals and residuals.

Usage: generate_closure_summary.py [--settings SETTINGS.INI] [--config CONFIG] [--debug]
"""
import os
import sys
import csv
import argparse
import re
from pathlib import Path

try:
    import uproot
except Exception:
    uproot = None
    try:
        import ROOT
    except Exception:
        ROOT = None


def dprint(debug, *args):
    if debug:
        print(*args)


def parse_config(path):
    """Parse Samples and NormFactor Map_ blocks from a trex config file."""
    samples = {}
    maps = {}
    with open(path, 'r') as f:
        lines = [l.rstrip('\n') for l in f]
    i = 0
    n = len(lines)
    while i < n:
        line = lines[i].lstrip()
        if line.startswith('Sample:'):
            name = line.split(':',1)[1].strip()
            block = {'HistoFiles': None, 'HistoNames': None}
            j = i+1
            while j < n and lines[j].strip() != '' and not lines[j].lstrip().startswith('Sample:') and not lines[j].lstrip().startswith('NormFactor:'):
                l = lines[j].lstrip()
                if l.startswith('HistoFiles:'):
                    block['HistoFiles'] = l.split(':',1)[1].strip()
                if l.startswith('HistoNames:'):
                    block['HistoNames'] = l.split(':',1)[1].strip()
                j += 1
            samples[name] = block
            i = j
            continue

        if line.startswith('NormFactor:'):
            name = line.split(':',1)[1].strip()
            block = {'Nominal': None, 'Samples': None}
            j = i+1
            while j < n and lines[j].strip() != '' and not lines[j].lstrip().startswith('NormFactor:'):
                l = lines[j].lstrip()
                if l.startswith('Nominal:'):
                    try:
                        block['Nominal'] = float(l.split(':',1)[1].strip())
                    except Exception:
                        block['Nominal'] = None
                if l.startswith('Samples:'):
                    block['Samples'] = l.split(':',1)[1].strip()
                j += 1
            maps[name] = block
            i = j
            continue
        i += 1
    return samples, maps


def tokenize(s):
    if not s:
        return set()
    s = re.sub(r'(^Map_region_|^Map_pass_|^Map_fail_|^Map_yield_)', '', s)
    toks = re.split(r'[^0-9A-Za-z]+', s)
    return set([t for t in toks if t])


def best_sample_match(map_name, samples, debug=False):
    mtoks = tokenize(map_name)
    best = None
    best_score = 0

    if debug:
        print(f"\nToken match for: {map_name}")
        print(f"  map tokens: {mtoks}")

    for sname in samples:
        stoks = tokenize(sname)
        score = len(mtoks & stoks)
        if debug:
            print(f"  vs {sname}: tokens={stoks}, score={score}")
        if score > best_score:
            best_score = score
            best = sname

    if debug:
        print(f"  -> best match: {best} (score={best_score})")

    return best if best_score > 0 else None


def read_hist_integral(file_path, hist_name):
    if uproot is not None:
        f = uproot.open(file_path)
        try:
            h = f[hist_name]
        except Exception:
            key = hist_name.split('/')[-1]
            h = None
            for k in f.keys():
                if k.endswith(key):
                    h = f[k]
                    break
            if h is None:
                raise KeyError(f'{hist_name} not found in {file_path}')
        vals = h.values()
        return float(sum(vals))

    elif 'ROOT' in globals() and ROOT is not None:
        f = ROOT.TFile.Open(file_path)
        if not f or f.IsZombie():
            raise IOError(f'Cannot open ROOT file {file_path}')
        h = f.Get(hist_name) or f.Get(hist_name.split('/')[-1])
        if not h:
            raise KeyError(f'histogram {hist_name} not found in {file_path}')
        s = 0.0
        for b in range(1, h.GetNbinsX()+1):
            s += h.GetBinContent(b)
        f.Close()
        return float(s)

    else:
        raise RuntimeError('No ROOT/uproot available')


def find_file_for_base(base, search_dirs):
    for d in search_dirs:
        cand = os.path.join(d, base + '.root')
        if os.path.exists(cand):
            return cand
        cand = os.path.join(d, base + '_run2.root')
        if os.path.exists(cand):
            return cand
        cand = os.path.join(d, base + '_run3.root')
        if os.path.exists(cand):
            return cand

        import glob
        found = glob.glob(os.path.join(d, base + '*'))
        if found:
            return found[0]
    return None


def map_target_base(base, source_sample, target_sample):
    if not source_sample or not target_sample:
        return base
    if base == source_sample:
        return target_sample
    if base.startswith(source_sample + '_'):
        return target_sample + base[len(source_sample):]
    return base


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--settings', default='Fit/settings_SherpaShapes_MGyields_UnitaryNorm.ini')
    p.add_argument('--config', default='Fit/trex-output-sim/configs_pcbt/config_PCBT_HyPER_SherpaShapes_MGyields_UnitaryNorm.config')
    p.add_argument('--map-input-dir', default=None)
    p.add_argument('--out', default='Fit/outputs/closure_summary_auto.csv')
    p.add_argument('--debug', action='store_true')
    p.add_argument('--filter', default=None, help='Only process maps containing this substring')
    args = p.parse_args()

    import configparser
    cfg = configparser.ConfigParser()
    cfg.read(args.settings)

    input_dir = cfg.get('defaults', 'input_dir', fallback=None)
    map_input_dir = cfg.get('special', 'map_input_dir', fallback=None)
    closure_source_sample = cfg.get('closure_test', 'source_sample', fallback=None)
    closure_target_sample = cfg.get('closure_test', 'target_sample', fallback=None)

    if args.map_input_dir:
        map_input_dir = args.map_input_dir

    if not input_dir:
        input_dir = '/data/leet/FFTutorial/Simons_hists/postFastFrames/splitByPt'
    if not map_input_dir:
        map_input_dir = input_dir

    samples, maps = parse_config(args.config)

    dprint(args.debug, "\n=== Samples ===")
    for s, v in samples.items():
        dprint(args.debug, s, v)

    dprint(args.debug, "\n=== Maps ===")
    for m, v in maps.items():
        dprint(args.debug, m, v)

    os.makedirs(os.path.dirname(args.out), exist_ok=True)
    rows = []

    for mname, mblock in maps.items():
        if not mname.startswith('Map_'):
            continue

        # NEW: filter
        if args.filter and args.filter not in mname:
            continue
        
        k = mblock.get('Nominal')
        dprint(args.debug, f"\n--- Processing {mname} ---")
        dprint(args.debug, f"k = {k}")

        matched = []
        samples_field = mblock.get('Samples')

        if samples_field:
            targets = [s.strip() for s in samples_field.split(',') if s.strip()]
            for t in targets:
                if t in samples:
                    matched.append(t)
                else:
                    b = best_sample_match(t, samples, args.debug)
                    if b:
                        matched.append(b)
        else:
            b = best_sample_match(mname, samples, args.debug)
            if b:
                matched.append(b)

        dprint(args.debug, f"Matched samples: {matched}")

        source_total = 0.0
        target_total = 0.0
        files_used = set()
        missing = []

        for sname in matched:
            info = samples.get(sname, {})
            files = (info.get('HistoFiles') or '').split(',')
            hnames = (info.get('HistoNames') or '').split(',')

            for fb in files:
                base = fb.strip()
                if not base:
                    continue

                target_base = map_target_base(base, closure_source_sample, closure_target_sample)

                src_file = find_file_for_base(base, [input_dir])
                tgt_file = find_file_for_base(target_base, [map_input_dir, input_dir])

                dprint(args.debug, f"\nFile base: {base}")
                dprint(args.debug, f"Target base: {target_base}")
                dprint(args.debug, f"Source file: {src_file}")
                dprint(args.debug, f"Target file: {tgt_file}")

                for hname in hnames:
                    hname = hname.strip()
                    if not hname:
                        continue
                    try:
                        if src_file:
                            val = read_hist_integral(src_file, hname)
                            dprint(args.debug, f"[SRC] {src_file} :: {hname} = {val}")
                            source_total += val
                        else:
                            missing.append(f"src:{base}")

                        if tgt_file:
                            val = read_hist_integral(tgt_file, hname)
                            dprint(args.debug, f"[TGT] {tgt_file} :: {hname} = {val}")
                            target_total += val
                        else:
                            missing.append(f"tgt:{target_base}")

                    except Exception as e:
                        missing.append(str(e))

        predicted = source_total * k if k is not None else 0.0
        abs_res = abs(predicted - target_total)
        rel_res = abs_res / max(1e-9, abs(target_total)) if target_total else float('nan')

        dprint(args.debug, f"\nResult:")
        dprint(args.debug, f"source_total = {source_total}")
        dprint(args.debug, f"predicted = {predicted}")
        dprint(args.debug, f"target_total = {target_total}")
        dprint(args.debug, f"abs_res = {abs_res}")
        dprint(args.debug, f"rel_res = {rel_res}")
        dprint(args.debug, f"missing = {missing}")

        rows.append((mname, k, source_total, predicted, target_total, abs_res, rel_res))

    with open(args.out, 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow(['map_name','k','source_total','predicted','target_total','abs_residual','rel_residual'])
        w.writerows(rows)

    print("Wrote", args.out)


if __name__ == '__main__':
    main()