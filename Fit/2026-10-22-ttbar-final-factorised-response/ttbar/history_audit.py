#!/usr/bin/env python3
"""Recover retained one-charm settings and exact outputs without refitting."""
import configparser
from pathlib import Path
import sys
import numpy as np
import pandas as pd
HERE=Path(__file__).resolve().parent;FIT=HERE.parents[1];REPO=FIT.parent
sys.path.insert(0,str(FIT/'2026-10-20-causal-integration/tools'))
import ttbar_closure as tc

def main():
 # Retained, contemporaneous direct MC/MC truth; never invert October truth for September.
 pts=pd.read_csv(REPO/'Postprocess/diagnostics_output/fullstat_run3/fit_comparisons/ttbar/T0/sf_comparisons/base_vs_optimal/tables/sf_compare_points.csv')
 pts=pts[(pts.fit_label=='base')&pts.flavour.isin(['b','c'])&pts.wp.isin([90,85,77,70,65])]
 truth={f'SF{r.flavour}_pcbt{int(r.wp)}_{int(r.pt_low)}_{int(r.pt_high)}':r.reference_sf for _,r in pts.iterrows()}
 if set(truth)!=set(tc.SF_NAMES) or not np.isfinite(list(truth.values())).all():raise ValueError('incomplete historical truth')
 paths=sorted(p for p in (FIT/'settings/fullstat_run3').rglob('*.ini') if any(t in p.name for t in ('one_charm','exact1c','d1c')))
 cache={};rows=[]
 for p in paths:
  c=configparser.ConfigParser(interpolation=None);c.read(p)
  get=lambda section,key,default='':c.get(section,key,fallback=default)
  score=get('region_split.wprobe_charm','score');migration=get('normalisation.d1c_migration','enabled')=='true'
  model=get('normalisation.wprobe','model',get('ttbar.wprobe','composition_model'))
  family='factorised_one_charm' if model=='factorised_one_charm' else model or 'shared_parent'
  math='N_ll=B_cell; N_lc=B_cell*R_charmPT2; N_cl=B_cell*R_charmPT1' if family=='factorised_one_charm' else 'N_ll,N_lc,N_cl share parent NF'
  if score:
   family+=' + observation_'+score;math+='; observed split '+score+' at '+get('region_split.wprobe_charm','edges')
  if migration:
   family+=' + conditional_D1c_odds';math+='; w_low=1/(1-f+mu*f), w_high=mu/(1-f+mu*f)'
  out=Path(get('paths','output_root'));out=out if out.is_absolute() else p.parent/out
  name=get('fit','name');job='SIM_CAL_GN2v01_PCBT_HyPER_'+name
  fits=[q for q in out.rglob(job+'.root') if q.parent.name=='Fits'] if out.is_dir() else []
  fitpath=fits[0] if len(fits)==1 else None
  r=dict(family=family,config=str(p.relative_to(REPO)),mathematical_definition=math,total_preserving='D1c valid low+high at fixed sample/PCBT; factorised rates do not preserve lcl' if migration else 'score partitions exhaustive; factorised rate freedom does not preserve lcl',pT_structure=get('normalisation.wprobe','charm_pt_bins'),parameter_names='Ratio_W_1c_cPT; Norm_W_recoPair_cell'+('; D1cMig' if migration else ''),parent_held_fixed='valid low+high per sample' if migration else 'none for composition NF; observed split preserves parent',samples_move='lc+cl tied by charm-leg pT; ll unchanged at fixed B',ll_opposite=False,lc_cl_tied=True,rates_only=not bool(score or migration),SV_template_structure='observed score x SV children' if score else 'D1c low/high migration with fixed child SV shapes' if migration else 'unchanged',prior=get('normalisation.d1c_migration','parameter',get('normalisation.wprobe','one_charm','float')),score_parents=get('region_split.wprobe_charm','parents'),migration_scope=get('normalisation.d1c_migration','model'),Herwig_RMSb=np.nan,Herwig_RMSc=np.nan,Sherpa_RMSb=np.nan,Sherpa_RMSc=np.nan,max_error_inflation=np.nan,max_SFc_correlation=np.nan,fitted_amplitude='',source_expected_amplitude='not evaluated for old score migrations',status='NO_EXACT_OUTPUT_AT_CONFIGURED_PATH',interpretation='historical Herwig study; no corrected-Sherpa exact1c evidence',output_path=str(out),fit_path=str(fitpath or ''),output_candidates=len(fits))
  if fitpath and 'Sherpa' in (get('ttbar_samples','nominal')+get('ttbar_samples','alternative')):
   r['status']='EXACT_UNCORRECTED_SHERPA';r['Herwig_RMSb']=np.nan;r['Herwig_RMSc']=np.nan;r['interpretation']='September Sherpa source before corrected SL/fixed-DL routing; not corrected-Sherpa closure evidence';rows.append(r);continue
  if fitpath:
   fit=tc.read_fit(fitpath);cache[str(p)]=fit
   r['fit_status']=fit['status'];r['covQual']=fit['covQual']
   if set(tc.SF_NAMES)<=set(fit['values']):
    z=tc.summary(fit,truth,None);r['Herwig_RMSb']=z['sfb_rms'];r['Herwig_RMSc']=z['sfc_rms']
    ns=[n for n in fit['names'] if n.startswith(('Ratio_W_1c','D1cMig'))];ix=[fit['names'].index(n) for n in ns];jx=[fit['names'].index(n) for n in tc.SF_NAMES if n.startswith('SFc')]
    r['max_SFc_correlation']=float(np.abs(fit['corr'][np.ix_(ix,jx)]).max()) if ix else np.nan
    r['fitted_amplitude']=';'.join(f'{n}={fit["values"][n]:.6g} +/- {fit["errors"][n]:.5g}' for n in ns)
    r['status']='EXACT_HISTORICAL_HERWIG' if (fit['status'],fit['covQual'])==(0,3) else 'UNHEALTHY_HISTORICAL_FIT'
  rows.append(r)
 # Same-era simple factorised model gives a transparent uncertainty comparison.
 base=next((f for p,f in cache.items() if Path(p).name=='ttbar_base_plus_raw_gn2_factorised_one_charm.ini'),None)
 if base:
  for r in rows:
   if r['fit_path'] and r['status']!='EXACT_UNCORRECTED_SHERPA':
    f=cache[str(REPO/r['config'])];rat=[f['errors'][n]/base['errors'][n] for n in tc.SF_NAMES]
    r['max_error_inflation']=max(rat);r['error_inflation_reference']='September factorised_one_charm; not BNF3'
 # Preserve the modern exact free1c/R1c results as separate rows and orientations.
 modern=pd.read_csv(FIT/'2026-10-16-corrected-sherpa-closure/results/TTBAR_MODEL_COMPARISON.csv')
 for fid,g in modern.groupby('fit_id'):
  if not any(t in fid for t in ('_1c','_r1c')):continue
  r=dict(family='R1c total-preserving odds' if '_r1c' in fid else 'free1c charm-pT rates',config=fid,mathematical_definition='w_1c=r/(1-f+r*f);w_ll=1/(1-f+r*f)' if '_r1c' in fid else 'lc/cl multiply R(charm pT), ll fixed at parent NF',total_preserving='_r1c' in fid,status='EXACT_OCTOBER_REUSED',interpretation='alternative model -> Pythia pseudo-data; corrected Sherpa where labelled Sherpa',source_table=str(tc.COMPARISON),Herwig_RMSb=np.nan,Herwig_RMSc=np.nan,Sherpa_RMSb=np.nan,Sherpa_RMSc=np.nan)
  gen='Sherpa' if 'sherpa' in fid else 'Herwig'
  for fl in ('b','c'):
   z=g[g.flavour==fl];r[f'{gen}_RMS{fl}']=float(np.sqrt(np.mean(z.naive_pull_fit_error_only**2)))
  rows.append(r)
 pd.DataFrame(rows).to_csv(HERE/'ONE_CHARM_HISTORY_AUDIT.csv',index=False)
 print(pd.DataFrame(rows)[['config','status','Herwig_RMSb','Herwig_RMSc','Sherpa_RMSb','Sherpa_RMSc']].to_string(index=False))
if __name__=='__main__':main()
