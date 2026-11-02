#!/usr/bin/env python3
"""Closure metrics for ttbar alternative-MC fits, read directly from the RooFitResult.

Truth SFs are the validated direct-truth efficiency ratios in
2026-10-16-corrected-sherpa-closure/results/TTBAR_MODEL_COMPARISON.csv; every fit of
one generator comparison shares the same pseudo-data and nominal templates, so the
truth vector is common. Pulls are fit-error-only, as in the reference scoreboards.
"""
from __future__ import annotations

import csv
import math
from pathlib import Path

import numpy as np
import ROOT

ROOT.gErrorIgnoreLevel = ROOT.kError
COMPARISON = Path('/home/leet/FF/sim_cali_test/Fit/2026-10-16-corrected-sherpa-closure/results/TTBAR_MODEL_COMPARISON.csv')
TRUTH_FIT_ID = {'herwig': 'ttbar_herwig_pythia_bnf2_lcl', 'sherpa': 'ttbar_sherpa_pythia_bnf3_lcl'}
SF_NAMES = [f'SF{f}_pcbt{wp}_{lo}_{hi}' for f in 'bc' for wp in (90, 85, 77, 70, 65)
            for lo, hi in ((20, 40), (40, 60), (60, 140), (140, 400))]


def truth(generator: str) -> dict[str, float]:
    rows = [r for r in csv.DictReader(COMPARISON.open()) if r['fit_id'] == TRUTH_FIT_ID[generator]]
    out = {r['parameter']: float(r['direct_truth_sf']) for r in rows}
    missing = set(SF_NAMES) - set(out)
    if missing:
        raise RuntimeError(f'missing truth SFs for {generator}: {sorted(missing)}')
    return out


def read_fit(path: Path):
    f = ROOT.TFile.Open(str(path))
    if not f or f.IsZombie():
        raise FileNotFoundError(path)
    keys = [k.GetName() for k in f.GetListOfKeys() if k.GetClassName() == 'RooFitResult']
    if len(keys) != 1:
        raise RuntimeError(f'expected one RooFitResult in {path}: {keys}')
    fr = f.Get(keys[0])
    pars = fr.floatParsFinal()
    names = [pars.at(i).GetName() for i in range(pars.getSize())]
    vals = {n: pars.at(i).getVal() for i, n in enumerate(names)}
    errs = {n: pars.at(i).getError() for i, n in enumerate(names)}
    cor = fr.correlationMatrix()
    corr = np.array([[cor[i][j] for j in range(len(names))] for i in range(len(names))])
    out = {'status': int(fr.status()), 'covQual': int(fr.covQual()), 'edm': fr.edm(), 'nll': fr.minNll(),
           'names': names, 'values': vals, 'errors': errs, 'corr': corr}
    f.Close()
    return out


def summary(fit: dict, truth_sf: dict, baseline: dict | None, nuisance_prefixes=('Ratio_W', 'theta_', 'alpha_')):
    missing = set(SF_NAMES) - set(fit['values'])
    if missing:
        raise RuntimeError(f'fit lacks SF parameters: {sorted(missing)[:5]}')
    pulls = {n: (fit['values'][n] - truth_sf[n]) / fit['errors'][n] for n in SF_NAMES}
    b = [pulls[n] for n in SF_NAMES if n.startswith('SFb')]
    c = [pulls[n] for n in SF_NAMES if n.startswith('SFc')]
    rms = lambda x: math.sqrt(sum(v * v for v in x) / len(x))
    worst = max(SF_NAMES, key=lambda n: abs(pulls[n]))
    out = {'fit_status': fit['status'], 'covQual': fit['covQual'], 'sfb_rms': rms(b), 'sfc_rms': rms(c), 'combined_rms': rms(b + c),
           'worst_pull': pulls[worst], 'worst_pull_parameter': worst,
           'pull_SFc_pcbt85_20_40': pulls['SFc_pcbt85_20_40'], 'pull_SFc_pcbt90_20_40': pulls['SFc_pcbt90_20_40']}
    if baseline is not None:
        ratios = {n: fit['errors'][n] / baseline['errors'][n] for n in SF_NAMES}
        mx = max(ratios, key=ratios.get)
        out.update({'max_sf_error_ratio': ratios[mx], 'max_sf_error_ratio_parameter': mx,
                    'median_sf_error_ratio': float(np.median(list(ratios.values()))),
                    'max_sfc_20_40_error_ratio': max(ratios[n] for n in SF_NAMES if n.startswith('SFc') and n.endswith('_20_40'))})
    nuis = [n for n in fit['names'] if n.startswith(nuisance_prefixes)]
    idx = {n: i for i, n in enumerate(fit['names'])}
    sf_idx = [idx[n] for n in SF_NAMES]
    out['nuisances'] = []
    for n in nuis:
        row = fit['corr'][idx[n], sf_idx]
        j = int(np.argmax(np.abs(row)))
        out['nuisances'].append({'name': n, 'value': fit['values'][n], 'error': fit['errors'][n],
                                 'max_abs_corr_sf': float(abs(row[j])), 'max_corr_sf': SF_NAMES[j], 'max_corr_sf_signed': float(row[j])})
    out['pulls'] = pulls
    return out
