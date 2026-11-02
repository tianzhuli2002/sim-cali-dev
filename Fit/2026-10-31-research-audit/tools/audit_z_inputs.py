"""Exact current Z parent inventory and signed expected-yield diagnostic."""
from pathlib import Path
import json
import math
import ROOT
from config_tools import arguments_utils
from types import SimpleNamespace
from config_tools.samples_utils import resolve_template_samples
fit=Path(__file__).resolve().parents[2]
a=arguments_utils.args_from_config(SimpleNamespace(settings_file=str(fit/'settings_combined.ini')))
root=Path('/data/leet/FFTutorial/sim_cali_postprocess_16_10')
out=Path(__file__).resolve().parents[1]/'results'
result={'inventory':[]}
for source in [*resolve_template_samples(a,'zll'), 'Zll_Z_jets_Sherpa_run3','Zll_Z_jets_MadGraph_run3','Zll_data_run3']:
 path=root/'all'/f'{source}.root'
 record={'file':str(path),'exists':path.is_file()}
 if path.is_file():
  f=ROOT.TFile.Open(str(path))
  if not f or f.IsZombie():raise RuntimeError(path)
  d=f.Get('NOSYS')
  record['joint_parents']=[k.GetName() for k in d.GetListOfKeys() if 'Joint' in k.GetName()]
  f.Close()
 result['inventory'].append(record)
 print(record,flush=True)
 (out/'Z_INPUT_AUDIT.json').write_text(json.dumps(result,indent=2))
p=root/'splitByPt/Zll_W_jets_Sherpa_run3.root'
f=ROOT.TFile.Open(str(p))
if not f or f.IsZombie():raise RuntimeError(p)
name='Zll_basic_final_GN2Flip_passPCBTWP65_l'
hpath=f'pTSplits/{name}/jet1_SV_mass_pt60to140_{name}'
h=f.Get(hpath)
if not h or h.ClassName()!='TH1D':raise RuntimeError((p,hpath))
v=[h.GetBinContent(i) for i in range(h.GetNbinsX()+2)]
e=[h.GetBinError(i) for i in range(h.GetNbinsX()+2)]
if not all(math.isfinite(x) for x in v+e):raise RuntimeError('nonfinite parent')
sw=sum(v);sw2=sum(x*x for x in e)
result['signed_parent']={'file':str(p),'histogram':hpath,'sumw':sw,'sumw2':sw2,
 'neff':sw**2/sw2,'positive_bin_sum':sum(x for x in v if x>0),
 'negative_bin_sum':sum(x for x in v if x<0),
 'note':'Signed BIN sums are not positive/negative EVENT sums. Aggregation erased event signs and cancellations; neither counts nor event origin can be reconstructed uniquely.'}
(out/'Z_INPUT_AUDIT.json').write_text(json.dumps(result,indent=2,allow_nan=False))
print(result['signed_parent'],flush=True)
