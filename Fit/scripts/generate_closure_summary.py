#!/usr/bin/env python3
"""
Generate per-region closure summary using token-set (order-insensitive) matching
between Map_region names and Sample blocks in the generated config. Writes a CSV
to Fit/outputs with source/target totals and residuals.

Usage: generate_closure_summary.py [--settings SETTINGS.INI] [--config CONFIG]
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


def best_sample_match(map_name, samples):
    mtoks = tokenize(map_name)
    best = None
    best_score = 0
    for sname in samples:
        stoks = tokenize(sname)
        # score = size of intersection
        score = len(mtoks & stoks)
        if score > best_score:
            best_score = score
            best = sname
    return best if best_score > 0 else None


def read_hist_integral(file_path, hist_name):
    if uproot is not None:
        try:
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
        except Exception:
            raise
    elif 'ROOT' in globals() and ROOT is not None:
        f = ROOT.TFile.Open(file_path)
        if not f or f.IsZombie():
            raise IOError(f'Cannot open ROOT file {file_path}')
        h = f.Get(hist_name)
        if not h:
            h = f.Get(hist_name.split('/')[-1])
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
    # try exact, then with run tag variants, then glob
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
        # try glob
        import glob
        found = glob.glob(os.path.join(d, base + '*'))
        if found:
            return found[0]
    return None


def map_target_base(base, source_sample, target_sample):
    """Replace only the source sample stem with target sample stem in file base names."""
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
    p.add_argument('--map-input-dir', default=None, help='Directory containing scaled MG/map input ROOT files')
    p.add_argument('--out', default='Fit/outputs/closure_summary_auto.csv')
    args = p.parse_args()

    settings = args.settings
    cfg = None
    try:
        import configparser
        cfg = configparser.ConfigParser()
        cfg.read(settings)
    except Exception:
        cfg = None

    input_dir = None
    map_input_dir = None
    closure_source_sample = None
    closure_target_sample = None
    if cfg and 'defaults' in cfg:
        input_dir = cfg['defaults'].get('input_dir')
    if cfg and 'special' in cfg:
        map_input_dir = cfg['special'].get('map_input_dir') if 'map_input_dir' in cfg['special'] else None
    if cfg and 'closure_test' in cfg:
        closure_source_sample = cfg['closure_test'].get('source_sample')
        closure_target_sample = cfg['closure_test'].get('target_sample')
        if not map_input_dir and 'map_input_dir' in cfg['closure_test']:
            map_input_dir = cfg['closure_test'].get('map_input_dir')
    # allow CLI override for map input directory
    if args.map_input_dir:
        map_input_dir = args.map_input_dir
    # fallback directories
    if not input_dir:
        input_dir = '/data/leet/FFTutorial/Simons_hists/postFastFrames/splitByPt'
    if not map_input_dir:
        map_input_dir = input_dir

    samples, maps = parse_config(args.config)

    os.makedirs(os.path.dirname(args.out), exist_ok=True)
    rows = []
    for mname, mblock in maps.items():
        if not mname.startswith('Map_'):
            continue
        k = mblock.get('Nominal')
        matched = []
        files_used = set()
        missing = []
        # If NormFactor lists Samples explicitly, use those tokens
        samples_field = mblock.get('Samples')
        if samples_field:
            targets = [s.strip() for s in samples_field.split(',') if s.strip()]
            for t in targets:
                # try to find exact sample
                if t in samples:
                    matched.append(t)
                else:
                    # fallback to best approximate match
                    b = best_sample_match(t, samples)
                    if b:
                        matched.append(b)
        else:
            # find best sample(s) whose tokens overlap
            b = best_sample_match(mname, samples)
            if b:
                matched.append(b)

        source_total = 0.0
        target_total = 0.0
        # For matched sample(s), sum histograms from input_dir (source) and map_input_dir (target)
        for sname in matched:
            info = samples.get(sname, {})
            hf = info.get('HistoFiles') or ''
            hn = info.get('HistoNames') or ''
            files = [x.strip() for x in hf.split(',') if x.strip()]
            hnames = [x.strip() for x in hn.split(',') if x.strip()]
            if not hnames:
                # nothing to read
                missing.append(sname)
                continue
            for fb in files:
                base = fb
                target_base = map_target_base(base, closure_source_sample, closure_target_sample)
                # prefer files in input_dir for source, and map_input_dir for target
                src_file = find_file_for_base(base, [input_dir])
                tgt_file = find_file_for_base(target_base, [map_input_dir, input_dir])
                for hname in hnames:
                    try:
                        if src_file:
                            val = read_hist_integral(src_file, hname)
                            source_total += val
                            files_used.add(src_file)
                        else:
                            missing.append(f"src:{base}")
                        if tgt_file:
                            val = read_hist_integral(tgt_file, hname)
                            target_total += val
                            files_used.add(tgt_file)
                        else:
                            missing.append(f"tgt:{target_base}")
                    except Exception as e:
                        missing.append(f"{sname}:{fb}:{hname}:{e}")

        predicted = (source_total * k) if k is not None else 0.0
        abs_res = abs(predicted - target_total)
        rel_res = abs_res / max(1e-9, abs(target_total)) if target_total != 0 else float('nan')
        rows.append((mname, k, source_total, predicted, target_total, abs_res, rel_res, ';'.join(sorted(files_used)), ';'.join(missing)))

    # write CSV header similar to previous extractor
    with open(args.out, 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow(['map_name','k','source_total','predicted','target_total','abs_residual','rel_residual','files_used','missing_target_files'])
        for r in rows:
            w.writerow(r)

    print('Wrote', args.out)


if __name__ == '__main__':
    main()
