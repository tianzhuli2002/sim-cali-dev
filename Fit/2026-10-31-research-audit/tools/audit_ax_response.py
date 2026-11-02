"""Real-template AntiSF conservation and physicality audit, no fit."""
from pathlib import Path
from types import SimpleNamespace
from functools import partial
from dataclasses import replace
import json
import numpy as np
from config_tools import arguments_utils, antisf_policy, effmc_utils, sample_renderer
from config_tools.fit_paths import FitPaths
fit=Path(__file__).resolve().parents[2]
root=Path('/data/leet/FFTutorial/sim_cali_postprocess_1_10')
a=arguments_utils.args_from_config(SimpleNamespace(settings_file=str(fit/'settings_ttbar_sl.ini')))
a=replace(a,input_dir=str(root/'all'),split_dir=str(root/'splitByPt'),
          fit_paths=FitPaths(root/'all',root/'splitByPt',Path(a.config_dir),Path(a.fit_dir)))
blocks=sample_renderer.build_samples(a)
from config_tools.region_splits import active_ttbar_b_enh_partition
categories=active_ttbar_b_enh_partition(a)
print('Categories',[c.token for c in categories],flush=True)
posterior=json.loads((fit/'2026-10-31-research-audit/results/ANTISF_POSTERIOR_SUPPORT.json').read_text())['fits']['C7_AZBG']['vectors']
results=[]
for f in ('b','c','l'):
 for lo,hi in a.jet_pt.values():
  probabilities=[]
  for category in categories:
   args=replace(a,blep_tagging_reference_category=category.token)
   c=antisf_policy.antisf_coefficients(args,args.working_points,f,lo,hi,
     yield_reader=partial(effmc_utils.response_population_yields,population='blep'),sample_blocks=blocks)
   probabilities.append(np.r_[c.fail_efficiency,list(c.pass_coefficients.values())])
  vector=next(v for v in posterior if v['population']=='blep' and v['flavour']==f and v['pt_low']==lo)
  sf=np.array(vector['sf_mean'])
  pA,pX=probabilities
  antiA=(1-pA[1:]@sf)/pA[0]
  row=dict(flavour=f,low=lo,high=hi,A=pA.tolist(),X=pX.tolist(),sf=sf.tolist(),
           X_response_sum_using_A_complement=float(pX[0]*antiA+pX[1:]@sf))
  print(row,flush=True);results.append(row)
(fit/'2026-10-31-research-audit/results/AX_RESPONSE_AUDIT.json').write_text(json.dumps(results,indent=2))
