"""Reproduce W information and identify every nonpositive combined expectation."""
import json
import sys
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HERE.parent / '2026-11-02-identifiability/tools'))
import run_wprobe_study as S
import wprobe_identifiability as W
import run_combined_fisher as C
import trex_like as T
rows = []
cache = {}
for groups in [(0,), (0,1,2)]:
    for sv in ['prod','collapsed']:
        cfg = W.Config(name='reproduction', groups=groups, sv_mode=sv, other_rates='free', kappa_prior=(None,None,None))
        model,_ = S.build(cfg,cache)
        info,_,_ = W.fisher(model)
        row = dict(groups=groups,sv=sv,**S.theta_summary(model,info))
        rows.append(row)
        print(groups,sv,row['sigma_theta'],flush=True)
(HERE/'results/W_REPRODUCTION.json').write_text(json.dumps(rows,indent=2))
m = T.load(C.CFG,virtual=C.VIRTUAL,skip_data=True)
v = m.nf_values(m.p0)
mu = m.mu(m.p0)
bad=[]
for b in np.flatnonzero(mu<=0):
    region=next(r for r in m.regions if m.offset[r]<=b<m.offset[r]+len(m.edges[r])-1)
    contributions=[]
    for s,indices,attachments in zip(m.mc,m.sample_bins,m.attach):
        loc=np.flatnonzero(indices==b)
        if loc.size:
            factor=np.prod([v[n] for n in attachments])
            contributions.append(dict(sample=s['name'],value=float(s['values'][loc[0]]*factor),source=[{k:block[k] for k in ('HistoFiles','HistoNames') if k in block} for block in m.spec['samples'] if block['Sample']==s['name']]))
    bad.append(dict(region=region,bin=int(b-m.offset[region]+1),mu=float(mu[b]),contributions=contributions))
(HERE/'results/NONPOSITIVE_MEANS.json').write_text(json.dumps(bad,indent=2))
print('Nonpositive means:',[(x['region'],x['bin'],x['mu']) for x in bad],flush=True)
