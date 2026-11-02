#!/usr/bin/env python3
"""Read-only BNF3 source/likelihood test. C2 preserves pair/pT/PCBT child totals."""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import uproot
HERE=Path(__file__).resolve().parent
FIT=HERE.parents[1]
sys.path.insert(0,str(FIT/'2026-10-22-final-mcmc-closure/ttbar'))
sys.path.insert(0,str(FIT/'2026-10-20-causal-integration/w'))
import w_residual_space as w
import prepare_wb_bnf3_candidate as prep
INPUT=Path('/data/leet/FFTutorial/sim_cali_postprocess_16_10/splitByPt')
STEMS=dict(Pythia='ttbar_nonallhad_run3',Herwig='ttbar_nonallhad_Herwig_run3',Sherpa='ttbar_nonallhad_SherpaSL_run3',DL='ttbar_dilep_PPy8_fixed_run3')
HCFG=w.REF/'tt_hw_bnf3/trex/configs/config_SIM_CAL_GN2v01_PCBT_HyPER_tt_hw_bnf3.config'
SCFG=w.K1/'configs/config_SIM_CAL_GN2v01_PCBT_HyPER_K1_CORRECTED_SHERPA_SL_FIXED_PPDL.config'
def read(f,path,edges):
 h=f[path]
 if not h.classname.startswith('TH1'):raise TypeError((path,h.classname))
 he=h.axis().edges();y=h.values(flow=True);v=h.variances(flow=True)
 if v is None or not np.isfinite(y).all() or not np.isfinite(v).all() or (v<0).any():raise ValueError((path,'invalid contents/errors'))
 pos=[]
 for e in edges:
  q=np.flatnonzero(he==e)
  if len(q)!=1:raise ValueError((path,e,'missing exact edge'))
  pos.append(int(q[0])+1)
 out=[]
 for arr in (y,v):
  a=np.array([arr[l:r].sum() for l,r in zip(pos[:-1],pos[1:])]);a[0]+=arr[:pos[0]].sum();a[-1]+=arr[pos[-1]:].sum();out.append(a)
 return out

def ptgroup(m):
 low=[m[c] in ('2040','4060') for c in ('c1','c2')]
 return 'lowxlow' if all(low) else 'highxhigh' if not any(low) else 'lowxhigh'

def main():
 fits=w.baselines();files={g:uproot.open(INPUT/(s+'.root')) for g,s in STEMS.items()}
 rows=[];details=[];projections=[];coords=[];decompositions=[];amplitudes=[];noise_rows=[]
 truth=w.load_tt()
 for target,L in fits.items():
  blocks=prep.blocks((HCFG if target=='herwig' else SCFG).read_text());own='Herwig' if target=='herwig' else 'Sherpa';refs={};groups={};refs_support={}
  for ch,s,i,m in w.w_samples(L):
   if m['pair'] not in ('ll','lc','cl'):continue
   path=prep.field(blocks['Sample',s],'HistoNames');nb=len(L.width[ch]);axis=L.obs[ch].getBinning();edges=[axis.binLow(b) for b in range(nb)]+[axis.binHigh(nb-1)]
   vals={g:read(f,path,edges) for g,f in files.items()}
   if target=='sherpa':
    a,b=vals['Pythia'],vals['DL'];dv=a[1]-b[1]
    if (dv < -1e-8*np.maximum(1,a[1])).any():raise ValueError((path,'negative disjoint SL variance'))
    vals['Pythia']=[a[0]-b[0],np.maximum(dv,0)]
   raw={};support=True
   for gen in ('Herwig','Sherpa'):
    a,va=vals['Pythia'];b,vb=vals[gen];na,ng=a.sum(),b.sum();ea=na**2/va.sum() if va.sum()>0 else 0;eg=ng**2/vb.sum() if vb.sum()>0 else 0
    ok=na>0 and ng>0 and ea>=25 and eg>=25 and (a>=0).all() and (b>=0).all();support &= ok
    details.append(dict(metric=target,generator=gen,channel=ch,sample=s,group=ptgroup(m),pair=m['pair'],neff_pythia=ea,neff_model=eg,source_yield_pythia=na,source_yield_model=ng,usable=ok,reason='' if ok else 'Neff<25 / nonpositive parent / negative signed bin'))
    raw[gen]=a/na-b/ng if ok else np.zeros(len(a))
   scale=L._funcs[ch][i][1].getVal();gam=np.array([L.ws.var(f'gamma_stat_{ch}_bin_{b}').getVal() if L.ws.var(f'gamma_stat_{ch}_bin_{b}') else 1 for b in range(nb)])
   refs[ch,s]=(i,m,vals,scale*gam)
   refs_support[(target,ch,s)]=support
   for gen in raw:
    d=vals[own][0].sum()*raw[gen] if support else np.zeros(nb)
    if abs(d.sum())>1e-9*max(1,abs(vals[own][0].sum())):raise ValueError((path,'C2 conservation'))
    for label in ('global',ptgroup(m),m['pair'],ptgroup(m)+':'+m['pair']):
     groups.setdefault((gen,label),np.zeros(L.nbins))[L.offsets[ch]:L.offsets[ch]+nb]+=d*scale*gam
  dd=pd.DataFrame(details);dd=dd[dd.metric==target]
  for label in sorted({k[1] for k in groups}):
   dh,ds=groups['Herwig',label],groups['Sherpa',label];ph,ps=L.likelihood_direction(dh),L.likelihood_direction(ds)
   nh,ns=L.w_inner(ph,ph),L.w_inner(ps,ps);rh,rs=L.w_inner(dh,dh),L.w_inner(ds,ds)
   z=dd if label=='global' else dd[dd.group.eq(label)] if 'x' in label and ':' not in label else dd[dd.pair.eq(label)] if ':' not in label else dd[dd.group.eq(label.split(':')[0])&dd.pair.eq(label.split(':')[1])]
   contrib=np.abs(ph*ps/L.mu);ix=np.argsort(contrib)[-3:][::-1];names=[]
   for j in ix:
    for ch in L.channels:
     o=L.offsets[ch]
     if o<=j<o+len(L.width[ch]):names.append(f'{ch}/bin{j-o}');break
   rows.append(dict(metric=target,group=label,Herwig_norm=np.sqrt(nh),Sherpa_norm=np.sqrt(ns),cosine=L.w_inner(ph,ps)/np.sqrt(nh*ns) if nh*ns>0 else np.nan,raw_cosine=L.w_inner(dh,ds)/np.sqrt(rh*rs) if rh*rs>0 else np.nan,Herwig_raw_norm=np.sqrt(rh),Sherpa_raw_norm=np.sqrt(rs),effective_counts=float(z[['neff_pythia','neff_model']].min().min()),supported_source_fraction=float(z[z.usable].source_yield_pythia.sum()/z.source_yield_pythia.sum()),dominant_template_bins=';'.join(names)))
  # Estimate the source-MC noise in the same profiled metric. Shared Py noise
  # contributes to the cross product and must also be subtracted.
  J=L.jacobian(); A=np.eye(L.nbins)-J@L.covariance()@(J.T/L.mu)
  noise={lab:np.zeros(3) for lab in {k[1] for k in groups}}
  def pcov(y,v):
   N=y.sum();p=y/N;T=np.eye(len(y))-p[:,None]
   return (T*v[None,:])@T.T/N**2
  for (ch,s),(i,m,vals,scale) in refs.items():
   if not refs_support[target,ch,s]:continue
   o=L.offsets[ch];nb=len(scale);B=A[:,o:o+nb];G=B.T@(B/L.mu[:,None]);N=vals[own][0].sum();fac=N*scale
   covs={g:pcov(*vals[g])*fac[:,None]*fac[None,:] for g in ('Pythia','Herwig','Sherpa')}
   q=np.array([np.sum(G*(covs['Pythia']+covs['Herwig'])),np.sum(G*(covs['Pythia']+covs['Sherpa'])),np.sum(G*covs['Pythia'])])
   for label in ('global',ptgroup(m),m['pair'],ptgroup(m)+':'+m['pair']):noise[label]+=q
  for label,q in noise.items():
   h=L.likelihood_direction(groups['Herwig',label]);z=L.likelihood_direction(groups['Sherpa',label]);nh=L.w_inner(h,h);ns=L.w_inner(z,z);cross=L.w_inner(h,z);sh,ss=nh-q[0],ns-q[1]
   noise_rows.append(dict(metric=target,group=label,Herwig_norm2=nh,Sherpa_norm2=ns,Herwig_MC_noise_norm2=q[0],Sherpa_MC_noise_norm2=q[1],shared_Pythia_noise_inner=q[2],Herwig_signal_norm2=sh,Sherpa_signal_norm2=ss,noise_subtracted_cosine=(cross-q[2])/np.sqrt(sh*ss) if min(sh,ss)>0 else np.nan))
  idx,C,_=w.schur(L);berr=np.sqrt(np.diag(C));ownD=groups[own,'global']
  # C1 acts on primary ttbar only, with its PRETAG source fraction; backgrounds untouched.
  parent={}
  for (ch,s),(i,m,vals,scale) in refs.items():
   t=parent.setdefault((m['c1'],m['c2']),[0.,0.]);y=vals[own][0].sum();t[0]+=y if m['pair']!='ll' else 0.;t[1]+=y
  DA=np.zeros(L.nbins)
  for (ch,s),(i,m,vals,scale) in refs.items():
   a,b=parent[m['c1'],m['c2']];f=a/b;o=L.offsets[ch];DA[o:o+len(scale)]+=vals[own][0]*scale*((1-f) if m['pair']!='ll' else -f)
  # Own-generator C2 is an optimistic diagnostic, NOT an accepted universal basis.
  for name,D,names in [('BNF3',None,[]),('C1',DA[:,None],['comp']),('C2_own_oracle',ownD[:,None],['cond']),('C1+C2_own_oracle',np.column_stack([DA,ownD]),['comp','cond'])]:
   dt,a,cov=w.solve(L,D,[0.]*len(names));score,pf,pi,values=w.score(L,truth[target],idx,berr,dt,cov,names)
   r=dict(generator=target,candidate=name,semantics='own-generator C2 diagnostic; not universal',**score)
   residual=L.data-L.mu-L.jacobian()@dt-(D@a if D is not None else 0);r['residual_likelihood_chi2']=L.w_inner(residual,residual)
   for j,n in enumerate(names):r['theta_'+n]=a[j];r['error_'+n]=np.sqrt(cov[len(L.params)+j,len(L.params)+j])
   if len(names)==2:r['comp_cond_correlation']=cov[-1,-2]/np.sqrt(cov[-1,-1]*cov[-2,-2])
   if 'cond' in names:r['source_theta_cond']=1.
   projections.append(r)
   for n,v,p in zip(w.SF,values,pf):coords.append(dict(generator=target,candidate=name,parameter=n,value=v,pull=p))
  # Exact finite difference decomposition at fixed parent; Q includes PCBT, hence
  # does NOT define the allowed auxiliary-only C2. C and Q have an interference term.
  cellgroups={}
  for key,(i,m,vals,scale) in refs.items():cellgroups.setdefault((m['c1'],m['c2']),[]).append(key)
  dc=np.zeros(L.nbins);dq=np.zeros(L.nbins)
  for cell,keys in cellgroups.items():
   bypair={p:[k for k in keys if refs[k][1]['pair']==p] for p in ('ll','lc','cl')}
   nt={p:sum(refs[k][2][own][0].sum() for k in ks) for p,ks in bypair.items()};pt={p:sum(refs[k][2]['Pythia'][0].sum() for k in ks) for p,ks in bypair.items()};N,P=sum(nt.values()),sum(pt.values())
   if min(N,P,*nt.values(),*pt.values())<=0:raise ValueError((cell,'invalid composition denominator'))
   amplitudes.append(dict(generator=target,cell='_'.join(cell),source_theta_comp=np.log((pt['lc']+pt['cl'])/pt['ll'])-np.log((nt['lc']+nt['cl'])/nt['ll']),source_theta_cond=1.,weight=N))
   for p,ks in bypair.items():
    for key in ks:
     ch,s=key;i,m,vals,scale=refs[key];b=vals[own][0];a=vals['Pythia'][0];comp=(N*pt[p]/P/nt[p]-1)*b;cond=N/P*a-N*pt[p]/P/nt[p]*b;o=L.offsets[ch]
     dc[o:o+len(b)]+=comp*scale;dq[o:o+len(b)]+=cond*scale
  pc,pq=L.likelihood_direction(dc),L.likelihood_direction(dq);total=pc+pq;norm=L.w_inner(total,total)
  decompositions.append(dict(generator=target,composition_norm2=L.w_inner(pc,pc),conditional_including_PCBT_norm2=L.w_inner(pq,pq),cross_term=2*L.w_inner(pc,pq),total_norm2=norm,composition_additive_fraction=L.w_inner(pc,total)/norm,conditional_additive_fraction=L.w_inner(pq,total)/norm,definition='fixed lcl total; conditional includes PCBT; not all admissible as C2'))
  print(target,'complete',flush=True)
 for name,data in [('CONDITIONAL_MC_NOISE',noise_rows),('FULL_TEMPLATE_CONDITIONAL_PORTABILITY',rows),('CONDITIONAL_SOURCE_SUPPORT',details),('OWN_GENERATOR_JOINT_PROJECTION',projections),('PROJECTION_COORDINATES',coords),('SOURCE_FACTORIZATION',decompositions),('CONDITIONAL_RESPONSE_SOURCE_AMPLITUDES',amplitudes)]:pd.DataFrame(data).to_csv(HERE/(name+'.csv'),index=False)
 for f in files.values():f.close()
 print(pd.DataFrame(rows)[['metric','group','cosine','Herwig_norm','Sherpa_norm']].to_string(index=False))
 print(pd.DataFrame(projections)[['generator','candidate','sfb_rms_fit','sfc_rms_fit','max_err_ratio']].to_string(index=False))
if __name__=='__main__':main()
