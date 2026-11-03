"""One-charm log-odds across observed reconstructed tag-side populations.

Pre-tag here already requires reconstructed/assigned W probes and valid b-leg
ranks. It is not a hard-process flavour fraction. No SF or SV source is varied.
"""
import json
import sys
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(HERE.parent/'2026-11-02-identifiability/tools'))
import wprobe_identifiability as W
SOURCES={'Py8':'ttbar_nonallhad','Herwig':'ttbar_nonallhad_Herwig','Sherpa':'ttbar_nonallhad_Sherpa'}
levels={}
for gen,stem in SOURCES.items():
 t,t2,el,eh,pre=W.load_groups(HERE.parent/'2026-11-02-identifiability/results'/f'W_SV_{stem}_run3.npz','collapsed',(0,1,2))
 selected=t.sum(axis=(3,4,5,7,8)) # g,i,j,pair
 levels[gen]={'reconstructed_pretag_valid_b_ranks':pre,**{f'G{g}':selected[g] for g in range(3)},'G012':selected.sum(axis=0)}
rows=[]
for stage,nominal in levels['Py8'].items():
 for gen in ['Herwig','Sherpa']:
  alternative=levels[gen][stage]
  nll=nominal[...,0]; none=nominal[...,1]+nominal[...,3]
  all_=alternative[...,0]; aone=alternative[...,1]+alternative[...,3]
  occupied=(nll+none)!=0
  valid=(nll>0)&(none>0)&(all_>0)&(aone>0)
  if (occupied&~valid).any(): raise ValueError((stage,gen,'nonpositive lcl populations',np.argwhere(occupied&~valid).tolist()))
  theta=np.zeros_like(nll)
  theta[valid]=np.log(aone[valid]/all_[valid])-np.log(none[valid]/nll[valid])
  weights=nll+none
  row=dict(stage=stage,generator=gen,weighted_log_odds_shift=float(np.sum(theta*weights)/weights.sum()),pooled_log_odds_shift=float(np.log(aone.sum()/all_.sum())-np.log(none.sum()/nll.sum())),nominal_one_charm_fraction=float(none.sum()/weights.sum()),alternative_one_charm_fraction=float(aone.sum()/(aone+all_).sum()),cells=[dict(pt1=W.PT_EDGES[i],pt2=W.PT_EDGES[j],theta=float(theta[i,j]),nominal_lcl=float(weights[i,j])) for i,j in np.argwhere(valid)])
  rows.append(row)
  print(stage,gen,row['weighted_log_odds_shift'],flush=True)
(HERE/'results/THETA_SELECTION_LEVELS.json').write_text(json.dumps(rows,indent=2))
