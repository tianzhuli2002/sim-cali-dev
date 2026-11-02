#!/usr/bin/env python3
"""Add independent truth-statistical errors and fix exact clone paths in the Z scoreboard."""
from __future__ import annotations
import csv
import math
from pathlib import Path
import numpy as np
import pandas as pd
import ROOT
import zll_cv_analysis as analysis

HERE = Path(__file__).resolve().parent
CAMPAIGN = Path('/data/leet/FF/campaign_outputs/causal_integration_20_10/z_charm_cv_powheg_logit')
VALIDATION = HERE / 'results/ZLL_EXACT_CHARM_CV_VALIDATION.csv'
SCORE = HERE / 'ZLL_CANDIDATE_SCOREBOARD.csv'
TRUTH_CSV = analysis.oracle.TRUTH_CSV


def exact_fr(gen):
    fit_id = analysis.FITS[gen]
    job = f'SIM_CAL_GN2v01_PCBT_HyPER_{fit_id}'
    path = CAMPAIGN / f'exact_{gen.lower()}_rate_linear_root637_copy2/trex/{job}/Fits/{job}.root'
    f = ROOT.TFile.Open(str(path), 'READ')
    if not f or f.IsZombie(): raise OSError(path)
    keys = [k.GetName() for k in f.GetListOfKeys() if k.GetClassName() == 'RooFitResult']
    if len(keys) != 1: raise RuntimeError(f'{gen}: expected one RooFitResult, found {keys}')
    fr=f.Get(keys[0])
    if fr.status()!=0 or fr.covQual()!=3: raise RuntimeError(f'{gen}: unhealthy status/covQual')
    return f, fr, path


def main():
    truth = analysis.oracle.load_direct_truth()
    raw = list(csv.DictReader(TRUTH_CSV.open(newline='', encoding='utf-8')))
    truth_err = {}
    for row in raw:
        gen = {'MadGraph+Pythia8':'MadGraph','Powheg+Pythia8':'Powheg'}.get(row['generator_alternative'])
        if gen is None: continue
        wp = row['working_point']
        if wp.startswith('65 union'): wp='65'
        key=(gen,int(row['pt_low_GeV']),int(row['pt_high_GeV']),row['flavour'],wp)
        truth_err[key]=float(row['independent_direct_truth_error'])
    df=pd.read_csv(VALIDATION)
    for i,row in df.iterrows():
        gen=row['fit_generator']
        f,fr,path=exact_fr(gen)
        try:
            pars=fr.floatParsFinal(); names=[str(pars.at(j).GetName()) for j in range(pars.getSize())]
            vals=np.asarray([float(pars.at(j).getVal()) for j in range(pars.getSize())])
            cov=fr.covarianceMatrix(); errs=np.asarray([math.sqrt(max(0.0,float(cov[j][j]))) for j in range(pars.getSize())])
            idx=[names.index(n) for n in analysis.NORMAL_SFL]
            true=np.asarray([truth[(gen,int(n.split('_')[2]),int(n.split('_')[3]),'l',n.split('_')[1][4:])] for n in analysis.NORMAL_SFL])
            terr=np.asarray([truth_err[(gen,int(n.split('_')[2]),int(n.split('_')[3]),'l',n.split('_')[1][4:])] for n in analysis.NORMAL_SFL])
            pulls=(vals[idx]-true)/np.sqrt(errs[idx]**2+terr**2)
            w=int(np.argmax(np.abs(pulls)))
            df.loc[i,'independent_truth_error_pull_rms']=float(np.sqrt(np.mean(pulls**2)))
            df.loc[i,'worst_pull_including_truth_error']=float(pulls[w])
            df.loc[i,'worst_param_including_truth_error']=analysis.NORMAL_SFL[w]
            df.loc[i,'statistical_method']='independent fit and direct-truth errors in quadrature; no paired covariance available'
            fit_id=analysis.FITS[gen]; job=f'SIM_CAL_GN2v01_PCBT_HyPER_{fit_id}'
            df.loc[i,'workspace']=str(CAMPAIGN/f'exact_{gen.lower()}_rate_linear_root637_copy2/trex/{job}/RooStats/{job}_combined_{job}_model.root')
            df.loc[i,'roo_fit_result']=str(path)
        finally: f.Close()
    df.to_csv(VALIDATION,index=False)

    score=pd.read_csv(SCORE)
    mask=score['candidate'].eq('Powheg-derived parent-preserving charm CxV logit mode exact')
    if mask.sum()!=2: raise RuntimeError(f'Expected 2 appended exact score rows, found {mask.sum()}')
    for i in score.index[mask]:
        val=df.loc[df.fit_generator.eq(score.loc[i,'fit_generator'])].iloc[0]
        score.loc[i,'workspace']=val.workspace
        score.loc[i,'roo_fit_result']=val.roo_fit_result
        score.loc[i,'independent_truth_error_pull_rms']=val.independent_truth_error_pull_rms
        score.loc[i,'worst_pull_including_truth_error']=val.worst_pull_including_truth_error
        score.loc[i,'worst_param_including_truth_error']=val.worst_param_including_truth_error
        score.loc[i,'statistical_method']=val.statistical_method
    score.to_csv(SCORE,index=False)
    print(df.to_string(index=False))
    print(f'updated {VALIDATION} and {SCORE}; direct truth errors from {TRUTH_CSV}')

if __name__=='__main__': main()
