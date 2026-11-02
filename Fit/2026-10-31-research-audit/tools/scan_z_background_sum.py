"""Audit complete exact fixed-background histogram sums, without rewriting inputs."""
from pathlib import Path
import json,math,sys
import ROOT
repo=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(repo/'Postprocess'))
from zll_shape_binning import _hist_paths,_axis_edges
base=Path('/data/leet/FFTutorial/sim_cali_postprocess_16_10/splitByPt')
sources=('Zll_VBS','Zll_W_jets_Sherpa','Zll_ttbar','Zll_ZZ','Zll_WZ','Zll_single_top')
handles=[];records=[]
try:
 for s in sources:
  f=ROOT.TFile.Open(str(base/f'{s}_run3.root'))
  if not f or f.IsZombie():raise RuntimeError(s)
  handles.append(f);records.append(dict(_hist_paths(f.GetDirectory('pTSplits'),'pTSplits/')))
 sets=[set(r) for r in records]
 if any(s!=sets[0] for s in sets):
  raise RuntimeError('Fixed-background object inventories differ: '+str({s:len(r) for s,r in zip(sources,records)}))
 negative=[];negative_totals=[]
 for path in sorted(sets[0]):
  hs=[r[path] for r in records];edges=_axis_edges(hs[0])
  if any(_axis_edges(h)!=edges for h in hs):raise RuntimeError('Incompatible axis '+path)
  values=[math.fsum(h.GetBinContent(i) for h in hs) for i in range(hs[0].GetNbinsX()+2)]
  variances=[math.fsum(h.GetBinError(i)**2 for h in hs) for i in range(hs[0].GetNbinsX()+2)]
  if not all(math.isfinite(v) for v in values+variances):raise RuntimeError('Nonfinite '+path)
  if min(values)<0:negative.append({'path':path,'sumw':sum(values),'min_bin':min(values)})
  if sum(values)<0:negative_totals.append(path)
 result={'files':[str(base/f'{s}_run3.root') for s in sources],'histograms':len(sets[0]),'negative_histograms':negative,'negative_integrated_parents':negative_totals,
 'scope':'Exact fixed-background sum used by current shared-flavour Sample. No file rewritten, no component clipped. Archived input provenance not validated here.'}
 p=repo/'Fit/2026-10-31-research-audit/results/Z_BACKGROUND_FULL_SUM.json';p.write_text(json.dumps(result,indent=2,allow_nan=False))
 print('Checked',len(sets[0]),'histograms; negative bins in',len(negative),'histograms; negative totals',len(negative_totals),flush=True)
finally:
 for f in handles:f.Close()
