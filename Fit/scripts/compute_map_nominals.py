#!/usr/bin/env python3
import os, sys, re, csv
from collections import defaultdict

CONFIG = '/data/leet/FFTutorial/myanalysis-fastframes/Fit/trex-output-sim/configs_pcbt/config_PCBT_HyPER_LCali_full_preweighted_test_fixbc_cdi_prepared_mapMG.config'
OUTCSV = 'Fit/outputs/map_nominals_check.csv'

def parse_config(path):
    with open(path) as f:
        lines = [l.rstrip('\n') for l in f]
    histo_path = None
    samples = {}
    normfactors = {}
    i = 0
    n = len(lines)
    while i < n:
        line = lines[i].lstrip()
        if line.startswith('HistoPath:'):
            histo_path = line.split(':',1)[1].strip()
        if line.startswith('Sample:'):
            name = line.split(':',1)[1].strip()
            hf = None
            hn = None
            j = i+1
            while j < n and lines[j].strip() != '' and not lines[j].lstrip().startswith(('Sample:','NormFactor:','Region:')):
                l = lines[j].lstrip()
                if l.startswith('HistoFiles:'):
                    hf = l.split(':',1)[1].strip()
                if l.startswith('HistoNames:'):
                    hn = l.split(':',1)[1].strip()
                j += 1
            samples[name] = {'HistoFiles': hf, 'HistoNames': hn}
            i = j
            continue
        if line.startswith('NormFactor:'):
            name = line.split(':',1)[1].strip()
            nf = {'Nominal': None, 'Samples': None}
            j = i+1
            while j < n and lines[j].strip() != '' and not lines[j].lstrip().startswith(('Sample:','NormFactor:','Region:')):
                l = lines[j].lstrip()
                if l.startswith('Nominal:'):
                    nf['Nominal'] = float(l.split(':',1)[1].strip())
                if l.startswith('Samples:'):
                    nf['Samples'] = l.split(':',1)[1].strip()
                j += 1
            normfactors[name] = nf
            i = j
            continue
        i += 1
    return histo_path, samples, normfactors


def find_alt_file(base, files):
    # prefer explicit MadGraph file if present
    candidates = [f for f in files if base in f and 'MadGraph' in f]
    if candidates:
        return candidates[0]
    # try appended _MadGraph
    appended = base + '_MadGraph'
    for f in files:
        if appended in f:
            return f
    # fallback: try any file containing base prefix
    for f in files:
        if base in f:
            return f
    return None


def try_imports():
    uproot = None
    ROOT = None
    try:
        import uproot
        uproot.open # check
        uproot_present = True
        return 'uproot', uproot
    except Exception:
        try:
            import ROOT
            return 'pyroot', ROOT
        except Exception:
            return None, None


def read_histogram_sum_uproot(file_path, histo_name):
    import uproot
    try:
        obj = uproot.open(file_path)
        # allow leading slash mismatch
        if histo_name in obj:
            h = obj[histo_name]
        else:
            # try stripping or toggling leading path components
            for k in obj.keys():
                if k.endswith(histo_name.split('/')[-1]):
                    h = obj[k]
                    break
            else:
                raise KeyError('histo not found')
        vals = h.values()
        return float(sum(vals))
    except Exception as e:
        raise


def read_histogram_sum_pyroot(file_path, histo_name):
    import ROOT
    f = ROOT.TFile.Open(file_path)
    if not f or f.IsZombie():
        raise IOError('Cannot open ROOT file %s' % file_path)
    h = f.Get(histo_name)
    if not h:
        # try last component
        h = f.Get(histo_name.split('/')[-1])
    if not h:
        raise KeyError('histogram %s not found in %s' % (histo_name, file_path))
    s = 0.0
    for b in range(1, h.GetNbinsX()+1):
        s += h.GetBinContent(b)
    f.Close()
    return float(s)


def main():
    histo_path, samples, normfactors = parse_config(CONFIG)
    if histo_path is None:
        print('HistoPath not found in config; aborting')
        sys.exit(1)
    # list files in histo_path
    if not os.path.isdir(histo_path):
        print('HistoPath directory not found:', histo_path)
        sys.exit(1)
    files = os.listdir(histo_path)
    importer, module = try_imports()
    if importer is None:
        print('Neither uproot nor PyROOT available in Python environment. Cannot read ROOT files.')
        sys.exit(2)
    results = []
    for nf_name, nf in sorted(normfactors.items()):
        if not nf_name.startswith('Map_'):
            continue
        sample_ref = nf.get('Samples')
        cfg_nom = nf.get('Nominal')
        note = ''
        if sample_ref not in samples:
            note = 'sample not found in config'
            results.append((nf_name, cfg_nom, None, None, None, None, None, None, note))
            continue
        s = samples[sample_ref]
        hf_field = s.get('HistoFiles')
        hn_field = s.get('HistoNames')
        if not hf_field or not hn_field:
            note = 'HistoFiles or HistoNames missing'
            results.append((nf_name, cfg_nom, None, None, None, None, None, None, note))
            continue
        # choose first HistoFiles entry
        hf_base = hf_field.split(',')[0].strip()
        # candidate files in histo_path
        sherpa_file = None
        mg_file = None
        # find exact sherpa file
        for f in files:
            if f.startswith(hf_base) and f.endswith('.root'):
                sherpa_file = os.path.join(histo_path, f)
                break
        # find mg alternative
        alt = find_alt_file(hf_base, files)
        if alt and alt.endswith('.root') and alt != os.path.basename(sherpa_file or ''):
            mg_file = os.path.join(histo_path, alt)
        else:
            # try explicit MadGraph variant
            alt_try = hf_base + '_MadGraph_run2.root'
            if alt_try in files:
                mg_file = os.path.join(histo_path, alt_try)
        # fallbacks
        if not mg_file:
            # look for any file with MadGraph in name
            for f in files:
                if 'MadGraph' in f and hf_base.split('_run2')[0] in f:
                    mg_file = os.path.join(histo_path, f)
                    break
        # decide histogram name inside file
        histo_name = hn_field.split(',')[0].strip()
        sherpa_y = None
        mg_y = None
        try:
            if importer == 'uproot':
                if sherpa_file:
                    sherpa_y = read_histogram_sum_uproot(sherpa_file, histo_name)
                if mg_file:
                    mg_y = read_histogram_sum_uproot(mg_file, histo_name)
            else:
                if sherpa_file:
                    sherpa_y = read_histogram_sum_pyroot(sherpa_file, histo_name)
                if mg_file:
                    mg_y = read_histogram_sum_pyroot(mg_file, histo_name)
        except Exception as e:
            note = 'read error: %s' % str(e)
        computed = None
        if sherpa_y is None or mg_y is None:
            note = note or 'missing sherpa/mg file or histo'
        else:
            if sherpa_y == 0:
                computed = None
                note = 'sherpa yield zero'
            else:
                computed = mg_y / sherpa_y
        results.append((nf_name, cfg_nom, computed, sample_ref, histo_name, os.path.basename(sherpa_file) if sherpa_file else None, os.path.basename(mg_file) if mg_file else None, sherpa_y, mg_y, note))
    # write CSV
    os.makedirs(os.path.dirname(OUTCSV), exist_ok=True)
    with open(OUTCSV, 'w', newline='') as csvfile:
        writer = csv.writer(csvfile)
        writer.writerow(['NormFactor','ConfigNominal','ComputedNominal','SampleRef','HistoName','SherpaFile','MGFile','SherpaYield','MGYield','Note'])
        for row in results:
            writer.writerow(row)
    print('Wrote', OUTCSV)

if __name__ == '__main__':
    main()
