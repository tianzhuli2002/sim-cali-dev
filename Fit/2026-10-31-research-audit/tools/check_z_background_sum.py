"""Check an existing likelihood-summed background at the negative W parent.

This is a diagnostic only: source files, bins and fit settings are unchanged.
"""
from pathlib import Path
import json,math
import ROOT
base=Path('/data/leet/FFTutorial/sim_cali_postprocess_16_10/splitByPt')
sources=('Zll_VBS','Zll_W_jets_Sherpa','Zll_ttbar','Zll_ZZ','Zll_WZ','Zll_single_top')
result={}
for tagger in ('GN2Flip','GN2v01'):
 name=f'Zll_basic_final_{tagger}_passPCBTWP65_l'
 path=f'pTSplits/{name}/jet1_SV_mass_pt60to140_{name}'
 rows=[];values=None;variance=None;edges=None
 for source in sources:
  file=base/f'{source}_run3.root';f=ROOT.TFile.Open(str(file))
  if not f or f.IsZombie():raise RuntimeError(str(file))
  h=f.Get(path)
  if not h or not h.InheritsFrom('TH1') or h.GetDimension()!=1:raise RuntimeError(f'{file}/{path}')
  e=[h.GetXaxis().GetBinLowEdge(i) for i in range(1,h.GetNbinsX()+2)]
  v=[h.GetBinContent(i) for i in range(h.GetNbinsX()+2)]
  w=[h.GetBinError(i)**2 for i in range(h.GetNbinsX()+2)]
  if not all(math.isfinite(x) for x in v+w):raise RuntimeError('nonfinite '+str(file))
  if edges is None:edges=e;values=[0.]*len(v);variance=[0.]*len(v)
  if e!=edges:raise RuntimeError('incompatible exact SV axes')
  values=[a+b for a,b in zip(values,v)];variance=[a+b for a,b in zip(variance,w)]
  rows.append({'file':str(file),'sumw':sum(v),'sumw2':sum(w)})
  f.Close()
 result[tagger]={'path':path,'sources':rows,'combined_sumw':sum(values),'combined_sumw2':sum(variance),
                 'combined_min_bin':min(values),'combined_negative_bins':sum(x<0 for x in values),
                 'values_including_flows':values,'variance_including_flows':variance}
 print(tagger,result[tagger]['combined_sumw'],result[tagger]['combined_negative_bins'],flush=True)
p=Path(__file__).resolve().parents[1]/'results/Z_BACKGROUND_SUM.json';p.write_text(json.dumps(result,indent=2,allow_nan=False))
