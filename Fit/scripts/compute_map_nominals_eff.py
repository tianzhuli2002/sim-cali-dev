#!/usr/bin/env python3
import os, sys, csv, re
import configparser
import ast

SETTINGS = 'settings_LCali_full_preweighted_test_fixbc_cdi_prepared_mapMG_efficiency.ini'
CONFIG = '/data/leet/FFTutorial/myanalysis-fastframes/Fit/trex-output-sim/configs_pcbt/config_PCBT_HyPER_LCali_full_preweighted_test_fixbc_cdi_prepared_mapMG_efficiency.config'
OUTCSV = 'Fit/outputs/map_nominals_eff_check.csv'

try:
    import uproot
except Exception:
    uproot = None
    try:
        import ROOT
    except Exception:
        print('Neither uproot nor PyROOT available; cannot read ROOT files')
        sys.exit(2)


def read_settings(path):
    cfg = configparser.ConfigParser()
    cfg.read(path)
    wps = ast.literal_eval(cfg.get('working_points','wp'))
    jet_pt = {k: ast.literal_eval(v) for k,v in cfg.items('jet_pt')}
    input_dir = cfg.get('defaults','input_dir')
    return wps, jet_pt, input_dir


def parse_config(path):
    with open(path) as f:
        lines = [l.rstrip('\n') for l in f]
    normfactors = {}
    i=0
    n=len(lines)
    while i<n:
        line = lines[i].lstrip()
        if line.startswith('NormFactor:'):
            name = line.split(':',1)[1].strip()
            nf={'Samples':None,'Nominal':None}
            j=i+1
            while j<n and lines[j].strip()!='' and not lines[j].lstrip().startswith('NormFactor:'):
                l=lines[j].lstrip()
                if l.startswith('Samples:'):
                    nf['Samples']=l.split(':',1)[1].strip()
                if l.startswith('Nominal:'):
                    try:
                        nf['Nominal']=float(l.split(':',1)[1].strip())
                    except Exception:
                        nf['Nominal']=None
                j+=1
            normfactors[name]=nf
            i=j
            continue
        i+=1
    return normfactors


def find_root_file(base, files):
    # prefer exact base + .root
    candidates=[f for f in files if f.startswith(base) and f.endswith('.root')]
    if candidates:
        return candidates[0]
    # prefer MadGraph variant
    for f in files:
        if base in f and 'MadGraph' in f:
            return f
    # fallback: any file containing base
    for f in files:
        if base in f:
            return f
    return None


def read_hist_sum(file_path, hist_name):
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
                    raise KeyError(f'hist {hist_name} not found in {file_path}')
            vals = h.values()
            return float(sum(vals))
        except Exception:
            raise
    else:
        # use PyROOT fallback
        import ROOT
        f = ROOT.TFile.Open(file_path)
        if not f or f.IsZombie():
            raise IOError('Cannot open ROOT file %s' % file_path)
        h = f.Get(hist_name)
        if not h:
            h = f.Get(hist_name.split('/')[-1])
        if not h:
            raise KeyError('histogram %s not found in %s' % (hist_name, file_path))
        s = 0.0
        for b in range(1, h.GetNbinsX()+1):
            s += h.GetBinContent(b)
        f.Close()
        return float(s)


def compute_from_efficiency(nf_name, nf, wps, jet_pt, input_dir, files):
    # detect pass vs fail
    if nf_name.startswith('Map_pass_'):
        m = re.match(r'Map_pass_(?:closure_|eff_)?([a-z]+)_pcbt(\d+)_(\d+)_(\d+)', nf_name)
        if not m:
            return nf_name, nf.get('Nominal'), None, 'parse_err'
        flav, wp_param, lo, hi = m.groups()
        # map sample pattern
        sample_pass = f'Zll_Zjets_{flav}_jets_pass_pcbt{wp_param}_{lo}_{hi}'
        # corresponding pass and fail histo names are encoded in Samples block; we need to locate HistoFiles and HistoNames from config
        # We'll open the Sherpa and MG files by base name: Zll_Z_jets_run2.root and Zll_Z_jets_MadGraph_run2.root
        sherpa_base = 'Zll_Z_jets_run2'
        mg_base = 'Zll_Z_jets_MadGraph_run2'
        sherpa_file = find_root_file(sherpa_base, files)
        mg_file = find_root_file(mg_base, files)
        if not sherpa_file or not mg_file:
            return nf_name, nf.get('Nominal'), None, 'missing_root'
        sherpa_file = os.path.join(input_dir, sherpa_file)
        mg_file = os.path.join(input_dir, mg_file)
        # construct histo names as in template convention
        # pass histo pattern example: pTSplits/Zll_basic_final_passPCBTWP85_b/jet1_SV_mass_pt20to50_Zll_basic_final_passPCBTWP85_b
        # need WP string like '65' or '90'
        wp = wp_param
        # flav 'light' corresponds to 'l'
        hist_flav = flav if flav!='light' else 'l'
        pass_histo = f'pTSplits/Zll_basic_final_passPCBTWP{wp}_{hist_flav}/jet1_SV_mass_pt{lo}to{hi}_Zll_basic_final_passPCBTWP{wp}_{hist_flav}'
        fail_histo = f'pTSplits/Zll_basic_final_failPCBTWP{wp}/{ {0} }'
        # For fail histo, template uses failPCBTWP90_b etc (no flavor suffix for fail directory for some templates). We'll try common patterns:
        fail_histo1 = f'pTSplits/Zll_basic_final_failPCBTWP90_{hist_flav}/jet1_SV_mass_pt{lo}to{hi}_Zll_basic_final_failPCBTWP90_{hist_flav}'
        fail_histo2 = f'pTSplits/Zll_basic_final_failPCBTWP{wp}_{hist_flav}/jet1_SV_mass_pt{lo}to{hi}_Zll_basic_final_failPCBTWP{wp}_{hist_flav}'
        # Try reading pass and fail for both files
        try:
            pass_sh = read_hist_sum(sherpa_file, pass_histo)
            fail_sh = None
            # try fail patterns
            try:
                fail_sh = read_hist_sum(sherpa_file, fail_histo2)
            except Exception:
                try:
                    fail_sh = read_hist_sum(sherpa_file, fail_histo1)
                except Exception:
                    # fallback: try a generic fail histo without flavor suffix
                    fail_histo3 = f'pTSplits/Zll_basic_final_failPCBTWP90/jet1_SV_mass_pt{lo}to{hi}_Zll_basic_final_failPCBTWP90'
                    fail_sh = read_hist_sum(sherpa_file, fail_histo3)
            pass_mg = read_hist_sum(mg_file, pass_histo)
            fail_mg = None
            try:
                fail_mg = read_hist_sum(mg_file, fail_histo2)
            except Exception:
                try:
                    fail_mg = read_hist_sum(mg_file, fail_histo1)
                except Exception:
                    fail_mg = read_hist_sum(mg_file, f'pTSplits/Zll_basic_final_failPCBTWP90/jet1_SV_mass_pt{lo}to{hi}_Zll_basic_final_failPCBTWP90')
        except Exception as e:
            return nf_name, nf.get('Nominal'), None, f'read_err:{e}'
        denom_sh = pass_sh + fail_sh if (pass_sh is not None and fail_sh is not None) else 0
        denom_mg = pass_mg + fail_mg if (pass_mg is not None and fail_mg is not None) else 0
        if denom_sh <= 0 or denom_mg < 0:
            return nf_name, nf.get('Nominal'), None, 'zero_denom'
        eps_sh = pass_sh / denom_sh
        eps_mg = pass_mg / denom_mg
        if eps_sh == 0:
            return nf_name, nf.get('Nominal'), None, 'eps_sh_zero'
        k_pass = eps_mg / eps_sh
        return nf_name, nf.get('Nominal'), k_pass, ''
    elif nf_name.startswith('Map_fail_'):
        m = re.match(r'Map_fail_(?:closure_|eff_)?([a-z]+)_(\d+)_(\d+)', nf_name)
        if not m:
            return nf_name, nf.get('Nominal'), None, 'parse_err'
        flav, lo, hi = m.groups()
        # use loosest WP = max(wps)
        loosest = max(wps, key=lambda x: int(x))
        wp = str(loosest)
        hist_flav = flav if flav!='light' else 'l'
        pass_histo = f'pTSplits/Zll_basic_final_passPCBTWP{wp}_{hist_flav}/jet1_SV_mass_pt{lo}to{hi}_Zll_basic_final_passPCBTWP{wp}_{hist_flav}'
        fail_histo = f'pTSplits/Zll_basic_final_failPCBTWP{wp}_{hist_flav}/jet1_SV_mass_pt{lo}to{hi}_Zll_basic_final_failPCBTWP{wp}_{hist_flav}'
        sherpa_base = 'Zll_Z_jets_run2'
        mg_base = 'Zll_Z_jets_MadGraph_run2'
        sherpa_file = find_root_file(sherpa_base, files)
        mg_file = find_root_file(mg_base, files)
        if not sherpa_file or not mg_file:
            return nf_name, nf.get('Nominal'), None, 'missing_root'
        sherpa_file = os.path.join(input_dir, sherpa_file)
        mg_file = os.path.join(input_dir, mg_file)
        try:
            pass_sh = read_hist_sum(sherpa_file, pass_histo)
            fail_sh = read_hist_sum(sherpa_file, fail_histo)
            pass_mg = read_hist_sum(mg_file, pass_histo)
            fail_mg = read_hist_sum(mg_file, fail_histo)
        except Exception as e:
            return nf_name, nf.get('Nominal'), None, f'read_err:{e}'
        denom_sh = pass_sh + fail_sh
        denom_mg = pass_mg + fail_mg
        if denom_sh <= 0 or denom_mg < 0:
            return nf_name, nf.get('Nominal'), None, 'zero_denom'
        eps_sh = pass_sh / denom_sh
        eps_mg = pass_mg / denom_mg
        if (1.0 - eps_sh) == 0:
            return nf_name, nf.get('Nominal'), None, 'one_minus_eps_sh_zero'
        k_fail = (1.0 - eps_mg) / (1.0 - eps_sh)
        return nf_name, nf.get('Nominal'), k_fail, ''
    else:
        return nf_name, nf.get('Nominal'), None, 'not_map'


def main():
    wps, jet_pt, input_dir = read_settings(SETTINGS)
    files = os.listdir(input_dir)
    normfactors = parse_config(CONFIG)
    rows=[]
    for name, nf in normfactors.items():
        if not name.startswith('Map_'):
            continue
        nf_name, cfg_nom, comp, note = compute_from_efficiency(name, nf, wps, jet_pt, input_dir, files)
        rows.append((nf_name, cfg_nom, comp, note))
    os.makedirs(os.path.dirname(OUTCSV), exist_ok=True)
    with open(OUTCSV,'w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['NormFactor','ConfigNominal','ComputedNominal','Note'])
        for r in rows:
            w.writerow(r)
    print('Wrote', OUTCSV)

if __name__=='__main__':
    main()
