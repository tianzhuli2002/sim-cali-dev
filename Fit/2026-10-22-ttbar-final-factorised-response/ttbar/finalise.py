#!/usr/bin/env python3
"""Write decision tables and three plots from the completed read-only screens."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
HERE=Path(__file__).resolve().parent;CAM=HERE.parent;FIT=HERE.parents[1]

def main():
 # These two names were used by the initial source screen; keep its oracle
 # results separately from the actual common-basis decision products.
 for old,new in [('CONDITIONAL_RESPONSE_PORTABILITY','FULL_TEMPLATE_CONDITIONAL_PORTABILITY'),('JOINT_COMP_COND_PROJECTION','OWN_GENERATOR_JOINT_PROJECTION')]:
  if not (HERE/(new+'.csv')).exists():(HERE/(old+'.csv')).rename(HERE/(new+'.csv'))
 p=pd.read_csv(HERE/'SL_COMMON_JOINT_PROJECTION.csv');own=pd.read_csv(HERE/'OWN_GENERATOR_JOINT_PROJECTION.csv')
 amps=pd.read_csv(HERE/'CONDITIONAL_RESPONSE_SOURCE_AMPLITUDES.csv');support=pd.read_csv(HERE/'CONDITIONAL_SOURCE_SUPPORT.csv')
 means={};errs={}
 for gen,d in amps.groupby('generator'):
  means[gen]=np.average(d.source_theta_comp,weights=d.weight)
  dd=support[(support.metric==gen)&(support.generator==('Herwig' if gen=='herwig' else 'Sherpa'))].copy()
  parts=dd['sample'].str.extract(r'_(ll|lc|cl)_(\d+)_(\d+)$');dd['pair']=parts[0];dd['cell']=parts[1]+'_'+parts[2]
  variance=0.
  for cell,g in dd.groupby('cell'):
   a=g[g.pair!='ll'];b=g[g.pair=='ll'];v=0.
   for side in ('pythia','model'):
    for z in (a,b):
     y=z['source_yield_'+side];n=z['neff_'+side];V=np.sum(np.divide(y*y,n,out=np.zeros(len(y)),where=n>0));v+=V/y.sum()**2
   weight=float(d[d.cell==cell].weight.iloc[0])/d.weight.sum();variance+=weight**2*v
  errs[gen]=np.sqrt(variance)
  for _,r in d.iterrows():
   if not np.isfinite(r.source_theta_comp):raise ValueError(('invalid source amplitude',gen))
 for d in (p,own):
  d['source_theta_comp']=d.generator.map(means);d['source_theta_comp_error_fixed_weights']=d.generator.map(errs)
  d['method']='LINEARISED';d['fit_orientation']='alternative model -> Pythia data'
 p['semantics']='same source-defined common C2, primary ttbar only; two source orientations screened'
 joint=pd.concat([p,own[own.candidate.isin(['C2_own_oracle','C1+C2_own_oracle'])]],ignore_index=True)
 joint.to_csv(HERE/'JOINT_COMP_COND_PROJECTION.csv',index=False)
 p.to_csv(HERE/'UNIVERSAL_CONFIG_SCOREBOARD.csv',index=False)
 port=pd.read_csv(HERE/'SL_CONDITIONAL_PORTABILITY.csv');port.to_csv(HERE/'CONDITIONAL_RESPONSE_PORTABILITY.csv',index=False)
 source=pd.DataFrame([dict(generator=g,source_theta_comp=means[g],source_theta_comp_error_fixed_weights=errs[g],definition='Run3 primary pretag source, model-yield weighted native-cell log-odds') for g in means]);source.to_csv(HERE/'SOURCE_COMP_AMPLITUDE_SUMMARY.csv',index=False)
 decision=[]
 for name,g in p.groupby('candidate',sort=False):
  h=g[g.generator=='herwig'].iloc[0];s=g[g.generator=='sherpa'].iloc[0]
  reason='frozen central baseline' if name=='BNF3' else 'Sherpa charm closure deteriorates; source amplitudes incompatible' if name.startswith('C1') else 'does not resolve Herwig charm closure'
  decision.append(dict(candidate=name,Herwig_RMSb=h.sfb_rms_fit,Herwig_RMSc=h.sfc_rms_fit,Sherpa_RMSb=s.sfb_rms_fit,Sherpa_RMSc=s.sfc_rms_fit,worst_generator_RMSc=max(h.sfc_rms_fit,s.sfc_rms_fit),decision='RETAIN' if name=='BNF3' else 'REJECT',reason=reason,exact_gate='NOT_PASSED' if name!='BNF3' else 'EXISTING_EXACT_REUSED'))
 pd.DataFrame(decision).to_csv(CAM/'DECISION_MATRIX.csv',index=False)
 # Decision plot 1: same source/metric comparisons, not the old joint-PCBT statistic.
 fig,ax=plt.subplots(1,2,figsize=(10,3.5),sharey=True)
 labels=['lowxlow','lowxhigh','highxhigh','global']
 for a,metric in zip(ax,['herwig','sherpa']):
  z=port[port.metric==metric].set_index('group').loc[labels];a.bar(labels,z.cosine,color=['#386cb0']*3+['#777777']);a.axhline(0,color='k',lw=.7);a.set_ylim(-1,1);a.set_title(metric+' BNF3 Fisher metric');a.tick_params(axis='x',rotation=20)
 ax[0].set_ylabel('Conditional-response cosine');fig.tight_layout();fig.savefig(CAM/'plots/conditional_portability.png',dpi=150);plt.close(fig)
 # Plot 2: paired-generator closure and source-amplitude failure.
 fig,axs=plt.subplots(1,3,figsize=(13,3.8));names=['BNF3','C1','C1+C2_SL_common','C1+C2_SL_common_minus'];x=np.arange(len(names))
 for gen,color in [('herwig','#386cb0'),('sherpa','#e6550d')]:
  z=p[p.generator==gen].set_index('candidate').loc[names];axs[0].plot(x,z.sfc_rms_fit,'o-',label=gen,color=color)
 axs[0].set_xticks(x,['BNF3','C1','C1+C2 +','C1+C2 −'],rotation=20);axs[0].set_ylabel('SFc RMS / fitted error');axs[0].legend()
 a=p[p.candidate=='C1+C2_SL_common_minus'].set_index('generator')
 for j,gen in enumerate(['herwig','sherpa']):
  axs[1].errorbar(j-.08,a.loc[gen,'theta_comp'],yerr=a.loc[gen,'error_comp'],fmt='o',color='k',label='fit' if j==0 else None);axs[1].errorbar(j+.08,means[gen],yerr=errs[gen],fmt='s',color='#31a354',label='source' if j==0 else None)
  axs[2].errorbar(j-.08,a.loc[gen,'theta_cond'],yerr=a.loc[gen,'error_cond'],fmt='o',color='k');src=pd.read_csv(HERE/'SL_COMMON_MODE_AMPLITUDES.csv');r=src[(src.metric==gen)&(src.generator==gen.title())&(src.basis=='common_minus')].iloc[0];axs[2].errorbar(j+.08,r.source_theta_cond,yerr=r.source_theta_error_fixed_basis,fmt='s',color='#31a354')
 for k,title in [(1,'Composition log-odds'),(2,'Common conditional amplitude (− basis)')]:axs[k].set_xticks([0,1],['Herwig','Sherpa']);axs[k].set_title(title);axs[k].axhline(0,color='grey',lw=.5)
 axs[1].legend();fig.tight_layout();fig.savefig(CAM/'plots/closure_and_source_amplitudes.png',dpi=150);plt.close(fig)
 # Plot 3: SF pull coordinates retain the bad Sherpa coordinates.
 c=pd.read_csv(HERE/'SL_COMMON_COORDINATES.csv');fig,ax=plt.subplots(2,1,figsize=(11,5),sharex=True)
 for a,gen in zip(ax,['herwig','sherpa']):
  for name,label in [('BNF3','BNF3'),('C1+C2_SL_common_minus','C1+C2 common −')]:
   z=c[(c.generator==gen)&(c.candidate==name)];a.plot(np.arange(len(z)),z.pull,'o-',ms=3,label=label)
  a.axhspan(-2,2,color='grey',alpha=.13);a.axhline(0,color='grey',lw=.5);a.set_ylabel(gen+' SF pull');a.legend(loc='upper right')
 ax[-1].set_xlabel('SF coordinate: b then c; PCBT 90,85,77,70,65; four pT bins each');fig.tight_layout();fig.savefig(CAM/'plots/SF_pulls.png',dpi=150);plt.close(fig)
 coverage=pd.read_csv(HERE/'SL_SOURCE_COVERAGE.csv')
 assert (coverage.supported_fraction>.99).all()
 assert (coverage.max_C2_relative_conservation_error<1e-12).all()
 assert (p.nonpositive_linear_bins==0).all()
 required=['sfb_rms_fit','sfc_rms_fit','worst_pull_fit','median_err_ratio','max_err_ratio','residual_likelihood_chi2']
 assert np.isfinite(p[required]).all().all()
 hist=pd.read_csv(HERE/'ONE_CHARM_HISTORY_AUDIT.csv')
 summary=dict(likelihood_bins=868,baseline_status=0,baseline_covQual=3,historical_settings=int(hist.config.str.startswith('Fit/').sum()),historical_status_counts=hist.status.value_counts().to_dict(),source_composition_means=means,source_composition_errors_fixed_weights=errs,source_coverage=coverage.to_dict('records'),new_exact_fits=0,decision='freeze BNF3; generator alternatives external',validation='finite nontrivial scores, source conservation, >99% supported auxiliary yield, positive projected totals; three plots')
 (CAM/'VALIDATION.json').write_text(json.dumps(summary,indent=2)+'\n')
 print(pd.DataFrame(decision).to_string(index=False));print(source.to_string(index=False));print('Validation passed; 3 plots written.')
if __name__=='__main__':main()
