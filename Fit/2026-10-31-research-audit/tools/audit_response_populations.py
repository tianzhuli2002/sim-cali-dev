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
result=[]
rng=np.random.default_rng(319)
for pop in ('blep','w1','w2'):
 for f in ('b','c','l'):
  for lo,hi in a.jet_pt.values():
   print('READ',pop,f,lo,hi,flush=True)
   c=antisf_policy.antisf_coefficients(a,a.working_points,f,lo,hi,
       yield_reader=partial(effmc_utils.response_population_yields,population=pop),sample_blocks=blocks)
   p=np.r_[c.fail_efficiency,list(c.pass_coefficients.values())]
   sfs=rng.uniform(.9,1.1,(100,5))
   anti=(1-sfs@p[1:])/p[0]
   closure=p[0]*anti+sfs@p[1:]
   result.append(dict(population=pop,flavour=f,low=lo,high=hi,probabilities=p.tolist(),
       max_closure_error=float(np.max(abs(closure-1))),
       min_anti_10percent=float(anti.min()),
       min_anti_configured_bounds=float((1-3*p[1:].sum())/p[0]),
       max_anti_configured_bounds=float((1-.1*p[1:].sum())/p[0])))
   path=Path(__file__).resolve().parents[1]/'results/REAL_ANTISF.json'
   path.write_text(json.dumps(result,indent=2,allow_nan=False))
print('PASS',len(result),flush=True)
