#!/usr/bin/env python3
"""Score completed exact Powheg-derived charm C×V candidate fits."""
from __future__ import annotations
import csv
import math
from pathlib import Path
import numpy as np
import ROOT
import zll_cv_analysis as analysis

HERE = Path(__file__).resolve().parent
CAMPAIGN = Path('/data/leet/FF/campaign_outputs/causal_integration_20_10/z_charm_cv_powheg_logit')
SCORE = HERE / 'ZLL_CANDIDATE_SCOREBOARD.csv'
OUT = HERE / 'results/ZLL_EXACT_CHARM_CV_VALIDATION.csv'
FITS = {'MadGraph': analysis.FITS['MadGraph'], 'Powheg': analysis.FITS['Powheg']}


def fit_path(gen):
    job = f'SIM_CAL_GN2v01_PCBT_HyPER_{FITS[gen]}'
    return CAMPAIGN / f'exact_{gen.lower()}_rate_linear_root637_copy2/trex/{job}/Fits/{job}.root'


def fr_from(path):
    f = ROOT.TFile.Open(str(path), 'READ')
    if not f or f.IsZombie():
        raise OSError(f'Cannot open exact RooFitResult {path}')
    keys = [k.GetName() for k in f.GetListOfKeys() if k.GetClassName() == 'RooFitResult']
    if len(keys) != 1:
        f.Close()
        raise RuntimeError(f'Expected one RooFitResult in {path}, got {keys}')
    fr = f.Get(keys[0])
    if not fr:
        f.Close()
        raise RuntimeError(f'Cannot read RooFitResult {keys[0]} from {path}')
    return f, fr


def collect(fr, names):
    pars = fr.floatParsFinal()
    all_names = [str(pars.at(i).GetName()) for i in range(pars.getSize())]
    values = np.asarray([float(pars.at(i).getVal()) for i in range(pars.getSize())])
    cov = fr.covarianceMatrix()
    errors = np.asarray([math.sqrt(max(0.0, float(cov[i][i]))) for i in range(pars.getSize())])
    missing = [name for name in names if name not in all_names]
    if missing:
        raise RuntimeError(f'Fit result lacks required parameters {missing}')
    idx = [all_names.index(name) for name in names]
    return all_names, values, errors, cov, idx


def exact_baseline(gen):
    if gen == 'MadGraph':
        path = Path('/data/leet/FF/campaign_outputs/sim_cali_reference_2026_10_20/z_mg_base/trex/SIM_CAL_GN2v01_PCBT_HyPER_z_mg_base/Fits/SIM_CAL_GN2v01_PCBT_HyPER_z_mg_base.root')
    else:
        path = analysis.RUNS / FITS[gen] / 'trex' / f'SIM_CAL_GN2v01_PCBT_HyPER_{FITS[gen]}' / 'Fits' / f'SIM_CAL_GN2v01_PCBT_HyPER_{FITS[gen]}.root'
    f, fr = fr_from(path)
    if fr.status() != 0 or fr.covQual() != 3:
        f.Close()
        raise RuntimeError(f'Unhealthy exact baseline {gen}: status={fr.status()}, covQual={fr.covQual()}')
    return f, fr, path


def main():
    if OUT.exists():
        raise FileExistsError(OUT)
    truth = analysis.oracle.load_direct_truth()
    rows = []
    for gen in ('MadGraph', 'Powheg'):
        path = fit_path(gen)
        f, fr = fr_from(path)
        try:
            status, cov_qual = int(fr.status()), int(fr.covQual())
            if status != 0 or cov_qual != 3:
                raise RuntimeError(f'Unhealthy exact {gen} candidate: status={status}, covQual={cov_qual}')
            names, values, errors, cov, idx = collect(fr, analysis.NORMAL_SFL)
            true = np.asarray([truth[(gen, int(n.split('_')[2]), int(n.split('_')[3]), 'l', n.split('_')[1][4:])]
                               for n in analysis.NORMAL_SFL])
            pulls = (values[idx] - true) / errors[idx]
            base_f, base_fr, base_path = exact_baseline(gen)
            try:
                _, base_values, base_errors, base_cov, base_idx = collect(base_fr, analysis.NORMAL_SFL)
                err_ratios = errors[idx] / base_errors[base_idx]
            finally:
                base_f.Close()
            alpha_name = 'alpha_Zll_CharmCV_PowhegLogit'
            if alpha_name not in names:
                raise RuntimeError(f'{gen}: exact fit result lacks {alpha_name}')
            ai = names.index(alpha_name)
            aerr = errors[ai]
            corr = []
            for j in idx:
                denom = math.sqrt(max(0.0, float(cov[ai][ai]) * float(cov[j][j])))
                corr.append(float(cov[ai][j]) / denom if denom > 0 else float('nan'))
            worst = int(np.argmax(np.abs(pulls)))
            row = {
                'fit_generator': gen,
                'candidate': 'Powheg-derived parent-preserving charm CxV logit mode exact',
                'method': 'EXACT', 'classification': 'EXACT',
                'parent_normalisation_preserved': True,
                'sfl_normal_rms': float(np.sqrt(np.mean(pulls ** 2))),
                'worst_pull': float(pulls[worst]), 'worst_param': analysis.NORMAL_SFL[worst],
                'median_sfl_error_ratio': float(np.median(err_ratios)),
                'max_sfl_error_ratio': float(np.max(err_ratios)),
                'nuisance_amplitudes_errors': f'CVcharm[PowhegLogit]={values[ai]:.6f} +/- {aerr:.6f}',
                'max_abs_nuisance_sfl_correlation': float(np.nanmax(np.abs(corr))),
                'fit_status': status, 'cov_qual': cov_qual,
                'workspace': str(CAMPAIGN / f'exact_{gen.lower()}_rate_linear_root637_copy2/trex/{FITS[gen]}/RooStats/{FITS[gen]}_combined_{FITS[gen]}_model.root'),
                'roo_fit_result': str(path),
                'direct_truth_source': str(analysis.oracle.TRUTH_TABLE if hasattr(analysis.oracle, 'TRUTH_TABLE') else 'analysis.oracle.load_direct_truth()'),
                'baseline_roo_fit_result': str(base_path),
            }
            rows.append(row)
        finally:
            f.Close()
    with OUT.open('x', newline='', encoding='utf-8') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    if not SCORE.is_file():
        raise FileNotFoundError(SCORE)
    with SCORE.open('a', newline='', encoding='utf-8') as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
        writer.writerows(rows)
    print(f'wrote {OUT} and appended {len(rows)} exact rows to {SCORE}')
    for row in rows:
        print(row)


if __name__ == '__main__':
    main()
