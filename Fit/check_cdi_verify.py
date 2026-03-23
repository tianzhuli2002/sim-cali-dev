#!/usr/bin/env python3
import re, os, sys
import ROOT
ROOT.gROOT.SetBatch(True)

# Files
base = '/data/leet/FFTutorial/Simons_hists/postFastFrames/LCali_inputs_run2_fixbc_cdi'
orig = os.path.join(base, 'splitByPt_fine', 'Zll_Z_jets_run2.root')
scaled = os.path.join(base, 'splitByPt_fine_scaled', 'Zll_Z_jets_run2.root')

# Parse CDI files and assume WP from filename (e.g. b_Fixed90.txt -> WP 90)
def parse_cdi_file(path, flavour):
    bins = []
    s = open(path).read()
    for m in re.finditer(r"bin\((\d+)<pt<(\d+),[^)]*\)\s*\{([^}]*)\}", s, re.S):
        lo, hi, body = int(m.group(1)), int(m.group(2)), m.group(3)
        mc = re.search(r"central_value\(\s*([\d.]+|nan|-?nan)\s*,", body)
        if mc:
            val = mc.group(1)
            try:
                v = float(val)
            except:
                v = 1.0
            bins.append((lo, hi, v))
    bins.sort()
    return bins

# Build sf_pass mapping (flav, wp, lo, hi) -> sf by inferring WP from filename
sf_pass = {}
for fn in ['b_Fixed90.txt', 'c_Fixed90.txt']:
    p = os.path.join('/data/leet/FFTutorial/myanalysis-fastframes/Fit/CDI', fn)
    if not os.path.exists(p):
        continue
    m = re.search(r'Fixed(\d+)', fn)
    wp = m.group(1) if m else '90'
    flav = 'b' if fn.startswith('b_') else 'c'
    bins = parse_cdi_file(p, flav)
    for lo, hi, v in bins:
        sf_pass[(flav, wp, str(lo), str(hi))] = float(v)

if not sf_pass:
    print('No CDI pass SFs found; exiting')
    sys.exit(1)

# recursive iterator for TH1 paths

def iter_hist_paths(tfile):
    def walk(dir_obj, prefix=''):
        for key in dir_obj.GetListOfKeys():
            name = key.GetName()
            obj = key.ReadObj()
            full = f"{prefix}/{name}" if prefix else name
            if obj.InheritsFrom('TDirectory'):
                yield from walk(obj, full)
            elif obj.InheritsFrom('TH1'):
                yield full
    yield from walk(tfile)

# helpers to find pass SF with containment/center fallback

def build_bins_from_sf(sf_pass):
    bins = {}
    for (flav, wp, lo, hi), sf in sf_pass.items():
        key = (flav, wp)
        bins.setdefault(key, []).append((float(lo), float(hi), float(sf)))
    for k in bins:
        bins[k].sort(key=lambda x: x[0])
    return bins

sf_bins = build_bins_from_sf(sf_pass)

# open files
src = ROOT.TFile.Open(orig, 'READ')
dst = ROOT.TFile.Open(scaled, 'READ')
if not src or src.IsZombie() or not dst or dst.IsZombie():
    print('Error opening files')
    sys.exit(1)

# compute eff_map from src (pass+fail integrals)
PASS_RE = re.compile(r"pTSplits/.+_passPCBTWP(?P<wp>\d+)_?(?P<flav>[bc])/.+pt(?P<lo>\d+)to(?P<hi>\d+).*")
FAIL_RE = re.compile(r"pTSplits/.+_failPCBTWP(?P<wp>\d+)_?(?P<flav>[bc])/.+pt(?P<lo>\d+)to(?P<hi>\d+).*")

pass_y = {}
fail_y = {}
for path in iter_hist_paths(src):
    m = PASS_RE.match(path)
    if m:
        key = (m.group('flav'), m.group('wp'), m.group('lo'), m.group('hi'))
        obj = src.Get(path)
        pass_y[key] = pass_y.get(key, 0.0) + float(obj.Integral())
    m2 = FAIL_RE.match(path)
    if m2:
        key = (m2.group('flav'), m2.group('wp'), m2.group('lo'), m2.group('hi'))
        obj = src.Get(path)
        fail_y[key] = fail_y.get(key, 0.0) + float(obj.Integral())

eff_map = {}
for k, yp in pass_y.items():
    yf = fail_y.get(k, 0.0)
    tot = yp + yf
    eff_map[k] = yp / tot if tot > 0 else 0.0

# now check observed ratios vs expected for pTSplits paths
pass_rows = []
fail_rows = []
max_print = 200
for path in iter_hist_paths(src):
    pm = PASS_RE.match(path)
    if pm:
        wp = pm.group('wp'); flav = pm.group('flav'); lo = pm.group('lo'); hi = pm.group('hi')
        key = (flav, wp)
        # find sf
        sf = None
        if (flav, wp, lo, hi) in sf_pass:
            sf = sf_pass[(flav, wp, lo, hi)]
        else:
            # containment
            bins = sf_bins.get(key, [])
            lo_f = float(lo); hi_f = float(hi)
            containing = [(plo,phi,sf2) for (plo,phi,sf2) in bins if plo <= lo_f and hi_f <= phi]
            if containing:
                containing.sort(key=lambda x: (x[1]-x[0], x[0]))
                sf = containing[0][2]
            else:
                center = 0.5*(lo_f+hi_f)
                for plo,phi,sf2 in bins:
                    if plo <= center < phi:
                        sf = sf2; break
        if sf is None:
            continue
        h_src = src.Get(path); h_dst = dst.Get(path)
        if not h_src or not h_dst: continue
        i_src = float(h_src.Integral(0, h_src.GetNbinsX()+1))
        i_dst = float(h_dst.Integral(0, h_dst.GetNbinsX()+1))
        if i_src == 0: continue
        ratio = i_dst / i_src
        pass_rows.append((path, ratio, sf, i_src))
    fm = FAIL_RE.match(path)
    if fm:
        wp = fm.group('wp'); flav = fm.group('flav'); lo = fm.group('lo'); hi = fm.group('hi')
        # find pass SF (same method)
        sf = None
        if (flav, wp, lo, hi) in sf_pass:
            sf = sf_pass[(flav, wp, lo, hi)]
        else:
            bins = sf_bins.get((flav, wp), [])
            lo_f = float(lo); hi_f = float(hi)
            containing = [(plo,phi,sf2) for (plo,phi,sf2) in bins if plo <= lo_f and hi_f <= phi]
            if containing:
                containing.sort(key=lambda x: (x[1]-x[0], x[0]))
                sf = containing[0][2]
            else:
                center = 0.5*(lo_f+hi_f)
                for plo,phi,sf2 in bins:
                    if plo <= center < phi:
                        sf = sf2; break
        if sf is None:
            continue
        key4 = (flav, wp, lo, hi)
        eff = eff_map.get(key4, 0.0)
        if eff >= 1.0:
            anti = 1.0
        else:
            denom = (1.0 - eff)
            anti = (1.0 - sf * eff) / denom if denom > 0 else 1.0
        h_src = src.Get(path); h_dst = dst.Get(path)
        if not h_src or not h_dst: continue
        i_src = float(h_src.Integral(0, h_src.GetNbinsX()+1))
        if i_src == 0: continue
        i_dst = float(h_dst.Integral(0, h_dst.GetNbinsX()+1))
        ratio = i_dst / i_src
        fail_rows.append((path, ratio, anti, eff, i_src))

# print concise summary
import statistics

def summarize(rows, kind):
    if not rows:
        print(kind, 'none')
        return
    diffs = []
    for r in rows:
        if kind == 'PASS':
            _, ratio, expected, _ = r
            diffs.append(abs(ratio-expected)/expected if expected!=0 else abs(ratio-expected))
        else:
            _, ratio, expected, _, _ = r
            diffs.append(abs(ratio-expected)/expected if expected!=0 else abs(ratio-expected))
    print(f"{kind}: checked={len(rows)} mean_rel_dev={statistics.mean(diffs):.4g} max_rel_dev={max(diffs):.4g}")
    for row in rows[:20]:
        print(row)

summarize(pass_rows, 'PASS')
summarize(fail_rows, 'FAIL')

src.Close(); dst.Close()
