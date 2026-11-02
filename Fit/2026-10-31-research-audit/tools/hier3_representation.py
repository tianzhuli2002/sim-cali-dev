"""Source-only HIER3 information ablation; not a production fit.

Compare three HIER3 children to two raw-GN2 children (merge the two RAW_LOW
CvsLight children). Uses exact archived input parents, all b/c/l SFs free,
per-flavour/pT rates and unit Gaussian conditional CxV/bCV modes. Poisson
Fisher with diagonal template variance, not an exact BB profile likelihood.
"""
from pathlib import Path
import json
import sys
import numpy as np
import ROOT
ROOT.gROOT.SetBatch(True)
fit=Path(__file__).resolve().parents[2]
sys.path[:0]=[str(fit/'2026-10-20-causal-integration/z')]
import zll_cv_analysis as cva
print('LOAD exact archived templates',flush=True)
T,B=cva.load_templates()
print('LOADED',len(T),len(B),flush=True)
ptbins=cva.oracle.PT_BINS
flavours=('b','c','l')
wps=('90','85','77','70','65')
params=[f'SF{f}_{wp}_{lo}_{hi}' for lo,hi in ptbins for f in flavours for wp in wps]
params += [f'N{f}_{lo}_{hi}' for lo,hi in ptbins for f in flavours]
params += ['CV','bCV65']
rows=[]
# Keep exact three SV bins of archived campaign; no bin remapping.
for lo,hi in ptbins:
 for r in cva.oracle.REGIONS:
  for b in range(3):
   y=np.array([T[('Powheg',f,lo,hi,r)][0][b]+B[(f,lo,hi,r)][0][b] for f in flavours])
   v=sum(T[('Powheg',f,lo,hi,r)][1][b]+B[(f,lo,hi,r)][1][b] for f in flavours)
   derivative=np.zeros(len(params))
   for fi,f in enumerate(flavours):
    derivative[params.index(f'N{f}_{lo}_{hi}')]=y[fi]
    for wp in wps:
     if r.wp==wp:
      derivative[params.index(f'SF{f}_{wp}_{lo}_{hi}')]=y[fi]
     elif r.wp=='100':
      total=lambda state:sum(T[('Powheg',f,lo,hi,rr)][0].sum()+B[(f,lo,hi,rr)][0].sum() for rr in cva.oracle.REGIONS if rr.wp==state)
      derivative[params.index(f'SF{f}_{wp}_{lo}_{hi}')]=-y[fi]*total(wp)/total('100')
   for mode,f in [('CV','c'),('bCV65','b')]:
    if mode=='bCV65' and r.wp!='65':continue
    rs=[rr for rr in cva.oracle.REGIONS if rr.wp==r.wp]
    n0=sum(T[('Powheg',f,lo,hi,rr)][0].sum() for rr in rs)
    na=sum(T[('Sherpa',f,lo,hi,rr)][0].sum() for rr in rs)
    if n0<=0 or na<=0:raise RuntimeError((f,lo,hi,r.wp,n0,na))
    derivative[params.index(mode)]=n0/na*T[('Sherpa',f,lo,hi,r)][0][b]-T[('Powheg',f,lo,hi,r)][0][b]
   rows.append((lo,hi,r,b,float(y.sum()),float(v),derivative))

def calculate(full, category_only=False):
 groups={}
 for lo,hi,r,b,mu,var,j in rows:
  child=r.child
  if not full and r.kind=='hier3' and child.startswith('RAW_LOW'):child='RAW_LOW'
  key=(lo,hi,r.wp,child,0 if category_only and r.kind=="hier3" else b)
  if key not in groups:groups[key]=[0.,0.,np.zeros(len(params))]
  groups[key][0]+=mu;groups[key][1]+=var;groups[key][2]+=j
 F=np.zeros((len(params),len(params)))
 for mu,var,j in groups.values():
  if mu<=0 or var<0 or not np.all(np.isfinite(j)):raise RuntimeError((mu,var))
  F+=np.outer(j,j)/(mu+var)
 for i,p in enumerate(params):
  if p.startswith('SFl_65'):F[i,i]+=25
 F[-1,-1]+=1;F[-2,-2]+=1
 eig,V=np.linalg.eigh(F)
 if eig[0]<=0:raise RuntimeError(('nonpositive fisher',eig[:5]))
 cov=np.linalg.inv(F)
 sigma=np.sqrt(np.diag(cov));corr=cov/np.outer(sigma,sigma)
 return dict(bins=len(groups),parameters=params,sigma=sigma.tolist(),correlation=corr.tolist(),
             eigenvalues=eig.tolist(),weakest=sorted(zip(params,V[:,0].tolist()),key=lambda x:abs(x[1]),reverse=True)[:12],
             condition=float(eig[-1]/eig[0]))
full=calculate(True);simple=calculate(False);categories=calculate(True, category_only=True)
result={'caveat':__doc__,'full':full,'raw_only':simple,'category_only':categories,
        'sigma_full_over_simple':dict(zip(params,(np.array(full['sigma'])/simple['sigma']).tolist()))}
out=Path(__file__).resolve().parents[1]/'results/HIER3_REPRESENTATION.json'
out.write_text(json.dumps(result,indent=2,allow_nan=False))
for p in params:
 if '_65_' in p or p in ('CV','bCV65'): print(p,result['sigma_full_over_simple'][p],flush=True)
