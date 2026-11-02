#!/usr/bin/env python3
"""Matched SL source cross-check, fixed pair and PCBT; SV availability only.

Source states map exactly to mean-SV fitted bins: none, both, W1only+W2only.
Conditional probabilities pooled only over native pT cells within the requested
three coarse pT groups. Raw-GN2 children share the measured parent response;
this assumption is explicit, not an additional per-child fit freedom.
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
HERE=Path(__file__).resolve().parent;FIT=HERE.parents[1]
sys.path.insert(0,str(HERE));sys.path.insert(0,str(FIT/'2026-10-22-final-mcmc-closure/ttbar'))
import w_residual_space as w
from factorised_screen import ptgroup, read, INPUT, STEMS, HCFG, SCFG, prep
import uproot

def main():
 sources={};source_rows=[]
 for gen in ('Pythia','Herwig','Sherpa'):
  d=w.source_table(gen);d=d[d.pair.isin(('ll','lc','cl'))].copy()
  d['group']=[ptgroup({'c1':a,'c2':b}) for a,b in d.cell]
  d['a']=d.W1_pcbt.map(w.PCBT);d['b']=d.W2_pcbt.map(w.PCBT)
  d=d[(d.a=='100')|(d.b=='100')].copy()
  d['sv']=d.sv_state.map({'none':0,'both':1,'W1only':2,'W2only':2})
  for key,g in d.groupby(['group','pair','a','b']):
   yy=g.groupby('sv')[['sumw','sumw2']].sum().reindex([0,1,2],fill_value=0)
   y=yy.sumw.to_numpy();v=yy.sumw2.to_numpy();N=y.sum()
   if N<=0 or not np.isfinite(y).all() or not np.isfinite(v).all():raise ValueError((gen,key))
   sources[gen,key]=(y/N,v/N**2,N**2/v.sum())
   for j in range(3):source_rows.append(dict(generator=gen,group=key[0],pair=key[1],pcbt1=key[2],pcbt2=key[3],sv_bin=j,probability=y[j]/N,neff=N**2/v.sum()))
 # Define the common log response ONCE from matched SL sources, independent
 # of either baseline likelihood. Equal normalized generator weights.
 norms={g:0. for g in ('Herwig','Sherpa')};supported=set();support_rows=[]
 for (gen,key),(p,v,n) in sources.items():
  if gen!='Pythia' or '100' not in key[2:]:continue
  ok=all((sources[g,key][0]>0).all() and sources[g,key][2]>=25 for g in ('Pythia','Herwig','Sherpa'))
  support_rows.append(dict(group=key[0],pair=key[1],pcbt1=key[2],pcbt2=key[3],usable=ok,pythia_neff=n))
  if not ok:continue
  supported.add(key)
  for g in norms:
   log=np.log(p/sources[g,key][0]);log-=np.dot(p,log);norms[g]+=n*np.dot(p,log**2)
 norms={g:np.sqrt(v) for g,v in norms.items()}
 fits=w.baselines();rows=[];projs=[];amps=[];coords=[];coverage=[];source_noise=[]
 for target,L in fits.items():
  dirs={};own='Herwig' if target=='herwig' else 'Sherpa';rawlogs={};parent={};members=[]
  cfg=prep.blocks((HCFG if target=='herwig' else SCFG).read_text());primary={};primary_raw={};primary_factor={};pttot={};DA=np.zeros(L.nbins)
  with uproot.open(INPUT/(STEMS[own]+'.root')) as rf:
   for ch,s,i,m in w.w_samples(L):
    if m['pair'] not in ('ll','lc','cl'):continue
    axis=L.obs[ch].getBinning();nb=len(L.width[ch]);edges=[axis.binLow(j) for j in range(nb)]+[axis.binHigh(nb-1)]
    y,v=read(rf,prep.field(cfg['Sample',s],'HistoNames'),edges)
    scale=L._funcs[ch][i][1].getVal();gam=np.array([L.ws.var(f'gamma_stat_{ch}_bin_{j}').getVal() if L.ws.var(f'gamma_stat_{ch}_bin_{j}') else 1 for j in range(nb)])
    primary[ch,s]=y*scale*gam;primary_raw[ch,s]=y;primary_factor[ch,s]=scale*gam;t=pttot.setdefault((m['c1'],m['c2']),[0.,0.]);t[0]+=y.sum() if m['pair']!='ll' else 0.;t[1]+=y.sum()
  for ch,s,i,m in w.w_samples(L):
   if (ch,s) not in primary:continue
   a,b=pttot[m['c1'],m['c2']];f=a/b;y=primary[ch,s];o=L.offsets[ch];DA[o:o+len(y)]+=y*((1-f) if m['pair']!='ll' else -f)
  supported_yield=0.;all_yield=0.;transfers={};conservation=[]
  for ch,s,i,m in w.w_samples(L):
   if m['pair'] not in ('ll','lc','cl') or len(L.width[ch])!=3:continue
   key=(ptgroup(m),m['pair'],m['a'],m['b']);p,_,neff=sources['Pythia',key]
   y=primary[ch,s];N=y.sum();all_yield+=N
   if key not in supported:continue # Explicit common-support screen, recorded in SL_SOURCE_SUPPORT.csv.
   supported_yield+=N
   y0=primary_raw[ch,s];N0=y0.sum();fac=primary_factor[ch,s]
   B=transfers.setdefault(key,np.zeros((L.nbins,3)));o=L.offsets[ch];B[o:o+3,:]+=fac[:,None]*(np.diag(y0)-np.outer(y0,y0)/N0)
   for gen in ('Herwig','Sherpa','common','common_minus'):
    log=np.log(p/sources[gen,key][0]) if gen in ('Herwig','Sherpa') else 0.5*(np.log(p/sources['Herwig',key][0])+(1 if gen=='common' else -1)*norms['Herwig']/norms['Sherpa']*np.log(p/sources['Sherpa',key][0]))
    # Exponential weights are normalized BEFORE SF and binwise MCstat factors.
    # No exact endpoint is published by this screen. Derivative at zero:
    delta0=y0*(log-np.dot(y0,log)/N0);delta=delta0*fac
    conservation.append(abs(delta0.sum())/max(1,N0))
    if abs(delta0.sum())>1e-9*max(1,N0):raise ValueError((ch,s,'source conservation'))
    for label in ('global',key[0],key[1],key[0]+':'+key[1]):
     dirs.setdefault((gen,label),np.zeros(L.nbins))[L.offsets[ch]:L.offsets[ch]+3]+=delta
  coverage.append(dict(metric=target,supported_primary_yield=supported_yield,total_auxiliary_primary_yield=all_yield,supported_fraction=supported_yield/all_yield,max_C2_relative_conservation_error=max(conservation)))
  for label in sorted({k[1] for k in dirs}):
   a,b=dirs['Herwig',label],dirs['Sherpa',label];pa,pb=L.likelihood_direction(a),L.likelihood_direction(b);nh,ns=L.w_inner(pa,pa),L.w_inner(pb,pb)
   top=np.argsort(np.abs(pa*pb/L.mu))[-3:][::-1];dominant=[]
   for j in top:
    for ch in L.channels:
     o=L.offsets[ch]
     if o<=j<o+len(L.width[ch]):dominant.append(f'{ch}/bin{j-o}');break
   relevant=[k for k in supported if label=='global' or k[0]==label or k[1]==label or k[0]+':'+k[1]==label]
   neff=min(sources[g,k][2] for k in relevant for g in ('Pythia','Herwig','Sherpa'))
   rows.append(dict(metric=target,group=label,effective_counts=neff,dominant_template_bins=';'.join(dominant),Herwig_norm=np.sqrt(nh),Sherpa_norm=np.sqrt(ns),cosine=L.w_inner(pa,pb)/np.sqrt(nh*ns),definition='matched SL only; coarse pT conditional SV odds at fixed pair and PCBT; not mass within SV state'))
  # Compare one common, generator-independent basis: balanced unit-length mean of
  # the source log-probability directions. Each source's amplitude is its Fisher
  # projection; orthogonal source residual is retained, not hidden by amplitude.
  H=dirs['Herwig','global'];S=dirs['Sherpa','global'];common=dirs['common','global']
  for basis in ('common','common_minus'):
   vector=dirs[basis,'global']
   for gen,D in [('Herwig',H),('Sherpa',S)]:
    a=L.w_inner(D,vector)/L.w_inner(vector,vector);res=D-a*vector;variance=0.
    for key,B in transfers.items():
     py,vpy,_=sources['Pythia',key];q,vq,_=sources[gen,key];u=B.T@(vector/L.mu)/L.w_inner(vector,vector);variance+=np.sum(u*u*(vpy/py**2+vq/q**2))
    amps.append(dict(metric=target,generator=gen,basis=basis,source_theta_cond=a,source_theta_error_fixed_basis=np.sqrt(variance),source_orthogonal_fraction=L.w_inner(res,res)/L.w_inner(D,D)))
  idx,C,_=w.schur(L);berr=np.sqrt(np.diag(C))
  for name,D,names in [('BNF3',None,[]),('C1',DA[:,None],['comp']),('C2_SL_common',common[:,None],['cond']),('C1+C2_SL_common',np.column_stack([DA,common]),['comp','cond']),('C1+C2_SL_common_minus',np.column_stack([DA,dirs['common_minus','global']]),['comp','cond'])]:
   dt,a,cov=w.solve(L,D,[0.]*len(names));score,pf,pi,vals=w.score(L,w.load_tt()[target],idx,berr,dt,cov,names);r=dict(generator=target,candidate=name,**score)
   for j,n in enumerate(names):r['theta_'+n]=a[j];r['error_'+n]=np.sqrt(cov[len(L.params)+j,len(L.params)+j])
   if len(names)==2:r['comp_cond_correlation']=cov[-1,-2]/np.sqrt(cov[-1,-1]*cov[-2,-2])
   res=L.data-L.mu-L.jacobian()@dt-(D@a if D is not None else 0);r['residual_likelihood_chi2']=L.w_inner(res,res);r['min_linear_prediction']=float(np.min(L.data-res));r['nonpositive_linear_bins']=int(np.sum(L.data-res<=0))
   if 'cond' in names:r['source_theta_cond']=next(x['source_theta_cond'] for x in amps if x['metric']==target and x['generator']==own and x['basis']==('common_minus' if 'minus' in name else 'common'))
   projs.append(r)
   for n,v,p in zip(w.SF,vals,pf):coords.append(dict(generator=target,candidate=name,parameter=n,value=v,pull=p))
 for name,data in [('SL_SOURCE_COVERAGE',coverage),('SL_SOURCE_SUPPORT',support_rows),('SL_CONDITIONAL_SOURCE',source_rows),('SL_CONDITIONAL_PORTABILITY',rows),('SL_COMMON_MODE_AMPLITUDES',amps),('SL_COMMON_JOINT_PROJECTION',projs),('SL_COMMON_COORDINATES',coords)]:pd.DataFrame(data).to_csv(HERE/(name+'.csv'),index=False)
 print(pd.DataFrame(rows).to_string(index=False));print(pd.DataFrame(projs).to_string(index=False))
if __name__=='__main__':main()
