#!/usr/bin/env python3
import sys
import os
import configparser
import re
from types import SimpleNamespace

# Ensure src path for imports
ROOT_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), '..'))
SRC_DIR = os.path.join(ROOT_DIR, 'src')
if SRC_DIR not in sys.path:
    sys.path.insert(0, SRC_DIR)

import config_tools.effmc_utils as effmc_utils
import config_tools.samples_utils as samples_utils
import ROOT
import traceback
import copy

# Paths (adjust if needed)
SETTINGS_INI = os.path.join(ROOT_DIR, 'settings_LCali_full_preweighted_test_fixbc_cdi_prepared_mapMG_efficiency.ini')
# default map config; can be overridden by passing a path as first script argument
MAP_CONFIG = os.path.join(ROOT_DIR, 'trex-output-sim', 'configs_pcbt', 'config_PCBT_HyPER_LCali_full_preweighted_test_fixbc_cdi_prepared_mapMG_efficiency.config')

if len(sys.argv) > 1:
    MAP_CONFIG = sys.argv[1]

# Read settings
cfg = configparser.ConfigParser()
cfg.read(SETTINGS_INI)

def load_args_from_settings(cfg):
    s = cfg['defaults']
    special = cfg['special'] if 'special' in cfg else {}
    wp_section = cfg['working_points'] if 'working_points' in cfg else {}
    pts = cfg['jet_pt'] if 'jet_pt' in cfg else {}

    args = SimpleNamespace()
    args.input_dir = s.get('input_dir')
    # sanitize samples string to avoid duplicated run-tags like `_run2_run2`
    def _sanitize_samples(ss):
        if not ss:
            return ss
        parts = [p.strip() for p in ss.split(',') if p.strip()]
        out = []
        for p in parts:
            # remove any existing run-tag suffix so samples_utils can append the correct one
            p = re.sub(r'(_run2|_run3)$', '', p)
            out.append(p)
        return ','.join(out)
    args.samples = _sanitize_samples(s.get('samples'))
    args.split = cfg.getboolean('special', 'split', fallback=False)
    args.isRun2 = cfg.getboolean('special', 'isRun2', fallback=True)
    args.reco_alg = s.get('reco_alg', 'HyPER')
    # parse WPs and pT bins
    try:
        wps = eval(cfg.get('working_points', 'wp'))
    except Exception:
        wps = ['90','85','77','70','65']
    # parse pt bins
    ptbins = []
    for k in pts:
        v = eval(pts.get(k))
        ptbins.append(tuple(v))
    return args, wps, ptbins

args, WPS, PT_BINS = load_args_from_settings(cfg)

# Parse map config NormFactor blocks
map_yield = {}
map_pass = {}
map_fail = {}

with open(MAP_CONFIG) as f:
    lines = f.readlines()

i = 0
while i < len(lines):
    line = lines[i].strip()
    if line.startswith('NormFactor:'):
        name = line.split(':',1)[1].strip()
        # read subsequent lines until next blank or next NormFactor
        j = i+1
        block = {'name': name}
        while j < len(lines) and lines[j].strip() != '' and not lines[j].strip().startswith('NormFactor:'):
            l = lines[j].strip()
            if l.startswith('Nominal:'):
                val = float(l.split(':',1)[1].strip())
                block['nominal'] = val
            j += 1
        # categorize
        if name.startswith('Map_yield_'):
            # Map_yield_{flav}_pcbt{wp}_{lo}_{hi}
            map_yield[name] = block.get('nominal')
        elif name.startswith('Map_pass_'):
            # Map_pass_light_pcbt90_20_50
            map_pass[name] = block.get('nominal')
        elif name.startswith('Map_fail_'):
            # Map_fail_light_20_50
            map_fail[name] = block.get('nominal')
        i = j
    else:
        i += 1

# Helper to find map values
def find_map_yield(flavour, wp, lo, hi):
    key = f"Map_yield_{flavour}_pcbt{wp}_{lo}_{hi}"
    return map_yield.get(key, None)

def find_map_pass(flavour, wp, lo, hi):
    for key in (
        f"Map_pass_{flavour}_pcbt{wp}_{lo}_{hi}",
        f"Map_pass_closure_{flavour}_pcbt{wp}_{lo}_{hi}",
        f"Map_pass_eff_{flavour}_pcbt{wp}_{lo}_{hi}",
    ):
        if key in map_pass:
            return map_pass[key]
    return None

def find_map_fail(flavour, lo, hi):
    for key in (
        f"Map_fail_{flavour}_{lo}_{hi}",
        f"Map_fail_closure_{flavour}_{lo}_{hi}",
        f"Map_fail_eff_{flavour}_{lo}_{hi}",
    ):
        if key in map_fail:
            return map_fail[key]
    return None

print('Running closure sweep: comparing k_yield*k_pass/k_fail * Sherpa -> MG')
print(f"Using settings: {SETTINGS_INI}\nUsing map config: {MAP_CONFIG}\n")

for (lo, hi) in PT_BINS:
    print(f"\nPT bin: {lo}-{hi}")
    for wp in WPS:
        try:
            ky = find_map_yield('light', wp, lo, hi)
            kp = find_map_pass('light', wp, lo, hi)
            kf = find_map_fail('light', lo, hi)
            # If Map_yield is not present in this config, assume ky=1 (no yield remap)
            if ky is None:
                ky = 1.0
            if kp is None or kf is None:
                print(f"  WP {wp}: missing Map_pass or Map_fail (kp={kp}, kf={kf})")
                continue

            # get Sherpa yields (use short flavour label 'l')
            flavour_short = 'l'
            pass_sh = fail_sh = pass_mg = fail_mg = 0.0
            pass_sh, fail_sh = effmc_utils.get_mc_pass_fail_yields_pt_sim(flavour_short, args, wp, lo, hi, zll_alt=False)
            # get MG yields
            pass_mg, fail_mg = effmc_utils.get_mc_pass_fail_yields_pt_sim(flavour_short, args, wp, lo, hi, zll_alt=True)

            # If the pTSplits layout in these files uses names without flavour
            # suffix (observed in some input files), the utility above may
            # return zeros. Fallback: read histograms directly from Zll files
            # under pTSplits/Zll_basic_final_passPCBTWP{wp} and
            # pTSplits/Zll_basic_final_failPCBTWP{wp}.
            if pass_sh == 0.0 and fail_sh == 0.0 and pass_mg == 0.0 and fail_mg == 0.0:
                # resolve sample lists
                # remove any run-tag suffixes before asking samples_utils to append them
                samples_base = re.sub(r'(_run2|_run3)\b', '', args.samples)
                sh_list = samples_utils.extract_MC_Zll_samples(samples_base, args.split, args.isRun2, isAlt=False)
                mg_list = samples_utils.extract_MC_Zll_samples(samples_base, args.split, args.isRun2, isAlt=True)

                # sanitize possible duplicated run-tags in the sample lists
                def _sanitize_list(sample_csv):
                    if not sample_csv:
                        return sample_csv
                    parts = [p.strip() for p in sample_csv.split(',') if p.strip()]
                    out = []
                    for p in parts:
                        p = p.replace('_run2_run2', '_run2')
                        p = p.replace('_run3_run3', '_run3')
                        out.append(p)
                    return ','.join(out)

                sh_list = _sanitize_list(sh_list)
                mg_list = _sanitize_list(mg_list)

                def read_yields_from_files(sample_csv, flavour, is_alt=False):
                    total_pass = 0.0
                    total_fail = 0.0
                    if not sample_csv:
                        return 0.0, 0.0
                    for s in sample_csv.split(','):
                        sname = s.strip()
                        if not sname:
                            continue
                        # normalize base name: strip any trailing _run2/_run3 and any trailing .root
                        base = re.sub(r'(?:_run2|_run3)(?:\.root)?$', '', sname)
                        base = re.sub(r'\.root$', '', base)
                        # try a handful of possible filename patterns to be robust
                        candidates = []
                        # explicit filename if someone passed a .root directly
                        if sname.endswith('.root'):
                            candidates.append(os.path.join(args.input_dir, sname))
                        # common variants built from sanitized base
                        candidates.append(os.path.join(args.input_dir, base + '.root'))
                        candidates.append(os.path.join(args.input_dir, base + ('_run2.root' if args.isRun2 else '_run3.root')))
                        candidates.append(os.path.join(args.input_dir, base.replace('_run2', '').replace('_run3', '') + '.root'))
                        # also try collapsing duplicated tags
                        candidates.append(os.path.join(args.input_dir, (base + '_run2').replace('_run2_run2', '_run2') + '.root'))
                        candidates.append(os.path.join(args.input_dir, (base + '_run3').replace('_run3_run3', '_run3') + '.root'))
                        # check splitByPt directory variants
                        candidates.append(os.path.join(args.input_dir, 'splitByPt', base + '.root'))
                        candidates.append(os.path.join(args.input_dir, 'splitByPt', base + ('_run2.root' if args.isRun2 else '_run3.root')))

                        fname = None
                        for cand in candidates:
                            try:
                                if os.path.exists(cand):
                                    fname = cand
                                    break
                            except Exception:
                                continue
                        if fname is None:
                            # last resort: glob for files starting with base
                            try:
                                import glob
                                pattern = os.path.join(args.input_dir, base + '*')
                                found = glob.glob(pattern)
                                if found:
                                    fname = found[0]
                            except Exception:
                                pass
                        if not fname:
                            print(f"WARNING: cannot find file for sample {sname} (tried {len(candidates)} patterns)")
                            continue
                        f = ROOT.TFile.Open(fname, 'READ')
                        if not f or f.IsZombie():
                            print(f"WARNING: cannot open {fname}")
                            continue
                        # Try multiple histogram path variants to be robust against
                        # differences in pTSplits naming conventions across inputs.
                        # Histogram flavour in the ROOT files uses short labels like
                        # 'l'/'b'/'c' while our code may use 'light' etc. Map to
                        # short flavour label for path construction.
                        flavour_short = flavour
                        if flavour_short == 'light':
                            flavour_short = 'l'

                        hist_candidates_pass = [
                            f"pTSplits/Zll_basic_final_passPCBTWP{wp}_{flavour_short}/jet1_SV_mass_pt{lo}to{hi}_Zll_basic_final_passPCBTWP{wp}_{flavour_short}",
                            f"pTSplits/Zll_basic_final_passPCBTWP{wp}_{flavour_short}/jet1_SV_mass_pt{lo}to{hi}",
                            f"pTSplits/Zll_basic_final_passPCBTWP{wp}/jet1_SV_mass_pt{lo}to{hi}_Zll_basic_final_passPCBTWP{wp}",
                            f"pTSplits/Zll_basic_final_passPCBTWP{wp}/jet1_SV_mass_pt{lo}to{hi}",
                            f"pTSplits/Zll_basic_final_{flavour_short}/jet1_SV_mass_pt{lo}to{hi}_Zll_basic_final_{flavour_short}",
                            f"pTSplits/Zll_basic_final_{flavour_short}/jet1_SV_mass_pt{lo}to{hi}",
                            f"pTSplits/Zll_basic_final/jet1_SV_mass_pt{lo}to{hi}_Zll_basic_final_{flavour_short}",
                            f"pTSplits/jet1_SV_mass_pt{lo}to{hi}_Zll_basic_final_passPCBTWP{wp}_{flavour_short}",
                            f"pTSplits/jet1_SV_mass_pt{lo}to{hi}"
                        ]
                        hist_candidates_fail = [
                            f"pTSplits/Zll_basic_final_failPCBTWP{wp}_{flavour_short}/jet1_SV_mass_pt{lo}to{hi}_Zll_basic_final_failPCBTWP{wp}_{flavour_short}",
                            f"pTSplits/Zll_basic_final_failPCBTWP{wp}_{flavour_short}/jet1_SV_mass_pt{lo}to{hi}",
                            f"pTSplits/Zll_basic_final_failPCBTWP{wp}/jet1_SV_mass_pt{lo}to{hi}_Zll_basic_final_failPCBTWP{wp}",
                            f"pTSplits/Zll_basic_final_failPCBTWP{wp}/jet1_SV_mass_pt{lo}to{hi}",
                            f"pTSplits/Zll_basic_final_{flavour_short}/jet1_SV_mass_pt{lo}to{hi}_Zll_basic_final_{flavour_short}",
                            f"pTSplits/Zll_basic_final_{flavour_short}/jet1_SV_mass_pt{lo}to{hi}",
                            f"pTSplits/Zll_basic_final/jet1_SV_mass_pt{lo}to{hi}_Zll_basic_final_{flavour_short}",
                            f"pTSplits/jet1_SV_mass_pt{lo}to{hi}_Zll_basic_final_failPCBTWP{wp}_{flavour_short}",
                            f"pTSplits/jet1_SV_mass_pt{lo}to{hi}"
                        ]

                        def _pick_hist(fobj, candidates_list):
                            for p in candidates_list:
                                h = fobj.Get(p)
                                if h and not h.IsZombie():
                                    return h, p
                            return None, None

                        ph, ppath = _pick_hist(f, hist_candidates_pass)
                        fh, fpath = _pick_hist(f, hist_candidates_fail)
                        if ph:
                            total_pass += ph.Integral()
                        else:
                            print(f"WARNING: cannot find any pass histogram in {fname} (tried {len(hist_candidates_pass)} patterns)")
                        if fh:
                            total_fail += fh.Integral()
                        else:
                            print(f"WARNING: cannot find any fail histogram in {fname} (tried {len(hist_candidates_fail)} patterns)")
                        f.Close()
                    return total_pass, total_fail

                pass_sh, fail_sh = read_yields_from_files(sh_list, 'light', is_alt=False)
                pass_mg, fail_mg = read_yields_from_files(mg_list, 'light', is_alt=True)

            # predicted from maps
            pred_pass = ky * kp * pass_sh
            pred_fail = ky * kf * fail_sh

            # Also compute kp strictly from Zll-only efficiencies (recommended)
            try:
                args_z_nom = copy.copy(args)
                args_z_nom.samples = samples_utils.extract_MC_Zll_samples(args.samples, args.split, args.isRun2, isAlt=False)
                args_z_alt = copy.copy(args)
                args_z_alt.samples = samples_utils.extract_MC_Zll_samples(args.samples, args.split, args.isRun2, isAlt=True)

                # sanitize potential double-run-tag (e.g., _run2_run2) produced
                # when settings already contain run tags; collapse duplicates
                def _sanitize(samples_str):
                    if not samples_str:
                        return samples_str
                    parts = [p.strip() for p in samples_str.split(',') if p.strip()]
                    out = []
                    for p in parts:
                        p = p.replace('_run2_run2', '_run2')
                        p = p.replace('_run3_run3', '_run3')
                        out.append(p)
                    return ','.join(out)

                args_z_nom.samples = _sanitize(args_z_nom.samples)
                args_z_alt.samples = _sanitize(args_z_alt.samples)

                eff_nom_str, _ = effmc_utils.get_mc_eff_pt_sim(flavour_short, args_z_nom, wp, lo, hi, zll_alt=False)
                eff_alt_str, _ = effmc_utils.get_mc_eff_pt_sim(flavour_short, args_z_alt, wp, lo, hi, zll_alt=True)
                eff_nom = float(eff_nom_str)
                eff_alt = float(eff_alt_str)
                kp_zll = eff_alt / eff_nom if eff_nom > 0 else 1.0
                pred_pass_zll = ky * kp_zll * pass_sh
                ratio_pass_zll = pred_pass_zll / pass_mg if pass_mg > 0 else float('nan')
            except Exception:
                kp_zll = None
                ratio_pass_zll = None

            ratio_pass = pred_pass / pass_mg if pass_mg > 0 else float('nan')
            ratio_fail = pred_fail / fail_mg if fail_mg > 0 else float('nan')

            print(f"  WP {wp}: ky={ky:.6g} kp={kp:.6g} kf={kf:.6g}")
            print(f"    Sherpa pass={pass_sh:.1f} fail={fail_sh:.1f} | MG pass={pass_mg:.1f} fail={fail_mg:.1f}")
            print(f"    predicted/MG -> pass: {ratio_pass:.6f}, fail: {ratio_fail:.6f}")
            if kp_zll is not None:
                print(f"    kp_zll={kp_zll:.6g} -> predicted/MG pass (Zll-only kp): {ratio_pass_zll:.6f}")
        except Exception as e:
              print(f"  WP {wp}: error: {e}")
              traceback.print_exc()

print('\nDone.')
