"""Local SV-source intervention, preserving every non-SV truth-cell yield.

No generator-fit bias claim: J/I project the intervention locally. Conditional
SV probabilities are exchanged only where both sources have positive totals
and nonnegative contents; unsupported cells are reported, never substituted.
"""
import json
import sys
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(HERE.parent/'2026-11-02-identifiability/tools'))
import run_wprobe_study as S
import wprobe_identifiability as W
out=[]; cache={}
for groups in [(0,),(0,1,2)]:
 cfg=W.Config(name='sv_source_local',groups=groups,sv_mode='prod',other_rates='free',kappa_prior=(None,None,None))
 m,d=S.build(cfg,cache)
 I,J,weights=W.fisher(m)
 cov=np.linalg.pinv(I,rcond=1e-14)
 baseline=m.mu(m.p0)
 nominal=m.t
 total=nominal.sum(axis=5,keepdims=True)
 for gen in ['Herwig','Sherpa']:
  alternative=d[gen][0]
  alt_total=alternative.sum(axis=5,keepdims=True)
  valid=(total>0)&(alt_total>0)&(nominal.min(axis=5,keepdims=True)>=0)&(alternative.min(axis=5,keepdims=True)>=0)
  unsupported=(total!=0)&~valid
  # Report failure of full conditional transport explicitly; partial projector
  # below quantifies only supported cells, not a full source-swap experiment.
  transported=np.zeros_like(nominal)
  np.divide(alternative,alt_total,out=transported,where=valid)
  transported*=total
  changed=np.where(valid,transported,nominal)
  original=m.t
  m.t=changed
  delta=m.mu(m.p0)-baseline
  m.t=original
  shift=cov@(J.T@(weights*delta))
  th=m.names.index('thetaA')
  charm=[i for i,n in enumerate(m.names) if n.startswith('SFc_')]
  out.append(dict(groups=groups,source=gen,scope='supported-cell local projection',unsupported_absolute_sumw=float(np.abs(np.where(unsupported,total,0)).sum()),total_absolute_sumw=float(np.abs(total).sum()),parent_closure_max=float(np.max(np.abs(changed.sum(axis=5,keepdims=True)-total))),theta_shift=float(shift[th]),theta_sigma=float(np.sqrt(cov[th,th])),charm_shift={m.names[i]:float(shift[i]) for i in charm},charm_variance={m.names[i]:float(cov[i,i]) for i in charm},weighted_residual=float(np.sum(weights*(delta-J@shift)**2))))
  print(groups,gen,'theta shift',shift[th],'unsupported abs sumw',out[-1]['unsupported_absolute_sumw'],flush=True)
(HERE/'results/SV_SOURCE_LOCAL.json').write_text(json.dumps(out,indent=2))
