"""Validate the exact newly regenerated joint source, never a historical child."""
from pathlib import Path
import json,math
import sys
import ROOT
repo=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(repo/'Postprocess'))
from projection_core import _read_parent
from zll_projection import JOINT_ZLL_TRUTH_PARENT,JOINT_ZLL_TRUTH_VARIABLES
p=repo/'Fit/2026-10-31-research-audit/z_joint_production/histograms/Zll_Z_jets_Sherpa_2022_Njobs_1000_jobIndex_0.root'
f=ROOT.TFile.Open(str(p))
if not f or f.IsZombie() or f.TestBit(ROOT.TFile.kRecovered):raise RuntimeError(str(p))
h=_read_parent(f,JOINT_ZLL_TRUTH_PARENT,JOINT_ZLL_TRUTH_VARIABLES)
if h.GetEntries()<=0 or h.GetNbins()<=0:raise RuntimeError('Empty regenerated joint parent')
result={'file':str(p),'entries':h.GetEntries(),'occupied_bins':h.GetNbins(),
        'dimensions':h.GetNdimensions(),'axes':[h.GetAxis(i).GetTitle() for i in range(h.GetNdimensions())]}
values=[float(h.GetBinContent(i)) for i in range(h.GetNbins())]
variances=[float(h.GetBinError2(i)) for i in range(h.GetNbins())]
if not all(math.isfinite(v) for v in values+variances) or any(v<0 for v in variances):
    raise RuntimeError('Non-finite content or invalid error in regenerated joint')
result.update(sumw=math.fsum(values),sumw2=math.fsum(variances),
              negative_occupied_cells=sum(v<0 for v in values))
if result['sumw']<=0 or result['sumw2']<=0:
    raise RuntimeError('Nonpositive integrated joint support')
print(json.dumps(result,indent=2),flush=True)
(repo/'Fit/2026-10-31-research-audit/results/Z_JOINT_PILOT_VALIDATION.json').write_text(json.dumps(result,indent=2))
f.Close()
