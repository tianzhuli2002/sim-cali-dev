import re, os, math
import ROOT
ROOT.gROOT.SetBatch(True)
base = '/data/leet/FFTutorial/Simons_hists/postFastFrames/LCali_inputs_run2_fixbc_cdi'
orig = os.path.join(base,'all','Zll_Z_jets_run2.root')
scaled = os.path.join(base,'splitByPt_fine_scaled','Zll_Z_jets_run2.root')
print('orig',orig)
print('scaled',scaled)

def parse_cdi_simple(path):
    bins = []
    s = open(path).read()
    for m in re.finditer(r"bin\((\d+)<pt<(\d+),[^)]*\)\s*\{([^}]*)\}", s, re.S):
        lo,hi,body = m.group(1), m.group(2), m.group(3)
        mc = re.search(r"central_value\(\s*([\d.]+|nan|-?nan)\s*,", body)
        if mc:
            val = mc.group(1)
            try:
                v = float(val)
            except:
                v = 1.0
            bins.append((int(lo), int(hi), v))
    bins.sort()
    return bins

b90 = parse_cdi_simple('/data/leet/FFTutorial/myanalysis-fastframes/Fit/CDI/b_Fixed90.txt')
c90 = parse_cdi_simple('/data/leet/FFTutorial/myanalysis-fastframes/Fit/CDI/c_Fixed90.txt')
print('b90 bins:',len(b90),'c90 bins:',len(c90))

f_orig = ROOT.TFile.Open(orig,'READ')
f_scaled = ROOT.TFile.Open(scaled,'READ')

PASS_RE = re.compile(r".*_passPCBTWP(?P<wp>\d+)_(?P<flav>[bc])/.+pt(?P<lo>\d+)to(?P<hi>\d+).*")
FAIL_RE = re.compile(r".*_failPCBTWP(?P<wp>\d+)_(?P<flav>[bc])/.+pt(?P<lo>\d+)to(?P<hi>\d+).*")

paths = []
for key in f_orig.GetListOfKeys():
    name = key.GetName()
    obj = key.ReadObj()
    if obj.IsA().InheritsFrom('TDirectory'):
        for k2 in obj.GetListOfKeys():
            p = name + '/' + k2.GetName()
            o2 = k2.ReadObj()
            if o2.InheritsFrom('TH1'):
                paths.append(p)

pass_stats = []
fail_stats = []

def find_sf_from_bins(bins, lo, hi):
    sf=None
    for (plo,phi,v) in bins:
        if plo<=lo and hi<=phi:
            sf=v; break
    if sf is None:
        center = 0.5*(lo+hi)
        for (plo,phi,v) in bins:
            if plo<=center<phi:
                sf=v; break
    return sf

for path in paths:
    m = PASS_RE.match(path)
    if m and m.group('wp')=='90':
        flav = m.group('flav')
        lo = int(m.group('lo'))
        hi = int(m.group('hi'))
        bins = b90 if flav=='b' else c90
        sf = find_sf_from_bins(bins, lo, hi)
        if sf is None: continue
        h_orig = f_orig.Get(path); h_scaled = f_scaled.Get(path)
        if not h_orig or not h_scaled: continue
        i_orig = h_orig.Integral(0,h_orig.GetNbinsX()+1)
        i_scaled = h_scaled.Integral(0,h_scaled.GetNbinsX()+1)
        if i_orig==0: continue
        ratio = i_scaled / i_orig
        pass_stats.append((path, ratio, sf, i_orig))

for path in paths:
    m = FAIL_RE.match(path)
    if m and m.group('wp')=='90':
        flav = m.group('flav')
        lo = int(m.group('lo'))
        hi = int(m.group('hi'))
        bins = b90 if flav=='b' else c90
        sf = find_sf_from_bins(bins, lo, hi)
        if sf is None: continue
        pass_path = path.replace('_failPCBTWP90_','_passPCBTWP90_')
        h_pass = f_orig.Get(pass_path); h_fail = f_orig.Get(path)
        if not h_pass or not h_fail: continue
        y_pass = h_pass.Integral(0,h_pass.GetNbinsX()+1)
        y_fail = h_fail.Integral(0,h_fail.GetNbinsX()+1)
        tot = y_pass + y_fail
        eff = y_pass / tot if tot>0 else 0.0
        anti_expected = 1.0 if eff>=1.0 else (1.0 - sf*eff)/(1.0 - eff) if (1.0-eff)>0 else 1.0
        h_scaled = f_scaled.Get(path)
        if not h_scaled: continue
        i_orig = y_fail
        i_scaled = h_scaled.Integral(0,h_scaled.GetNbinsX()+1)
        if i_orig==0: continue
        ratio = i_scaled / i_orig
        fail_stats.append((path, ratio, anti_expected, eff, i_orig))

# summary
import statistics

def summarize(stats, kind):
    if not stats:
        print(kind, 'none')
        return
    diffs = [(abs(r - e)/e if e!=0 else abs(r-e)) for (_,r,e, *rest) in stats]
    print(f"{kind}: checked={len(stats)} mean_rel_dev={statistics.mean(diffs):.4g} max_rel_dev={max(diffs):.4g}")
    for s in stats[:10]:
        print(s)

summarize(pass_stats, 'PASS')
summarize(fail_stats, 'FAIL')

f_orig.Close(); f_scaled.Close()
