#!/usr/bin/env python3
"""Add the missing charm-rate control and summarize Zll projector candidates.

All non-oracle scores in this file are first-order projections from the saved
Sherpa likelihood workspaces and RooFitResults. No TREx fit is run here.
"""
from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import pandas as pd
import ROOT

import zll_cv_analysis as analysis
from linear_projection import LinearFit

HERE = Path(__file__).resolve().parent
FIT = HERE.parents[1]
RUNS = FIT / '2026-10-18-causal-physics-next/runs'
SCORE = HERE / 'ZLL_CANDIDATE_SCOREBOARD.csv'
NORMAL_SFL = analysis.NORMAL_SFL
MANUAL_BASES = {
    'MadGraph': Path('/data/leet/FF/campaign_outputs/sim_cali_reference_2026_10_20/z_mg_base/trex/SIM_CAL_GN2v01_PCBT_HyPER_z_mg_base/Fits/SIM_CAL_GN2v01_PCBT_HyPER_z_mg_base.root'),
    # No 20 October z_pw_base output directory exists. Reuse the exact healthy
    # RooFitResult already recorded as the Powheg reference in FITS.csv.
    'Powheg': RUNS / analysis.FITS['Powheg'] / 'trex' /
        f'SIM_CAL_GN2v01_PCBT_HyPER_{analysis.FITS["Powheg"]}' / 'Fits' /
        f'SIM_CAL_GN2v01_PCBT_HyPER_{analysis.FITS["Powheg"]}.root',
}


def charm_normalisation_direction(T):
    """Change charm parent totals to the alternative generator, retaining Sherpa CxV."""
    out = {}
    for (flav, low, high, kind, wp), regions in analysis.parents().items():
        if flav != 'c':
            continue
        vS, _ = analysis.cat_vector(T, 'Sherpa', flav, low, high, regions)
        for gen in ('MadGraph', 'Powheg'):
            vA, _ = analysis.cat_vector(T, gen, flav, low, high, regions)
            if vS.sum() == 0:
                raise RuntimeError(f'empty Sherpa charm parent {low}-{high} {kind}:{wp}')
            # Rate only: keep the Sherpa child probabilities and change the parent yield.
            delta = (vA.sum() - vS.sum()) * vS / vS.sum()
            for i, region in enumerate(regions):
                out[(gen, flav, low, high, region)] = delta[i * 3:(i + 1) * 3]
    return out


def relative_from_source(L, T, B, source_deltas, gen):
    deltas = {(flav, low, high, region): d
              for (g, flav, low, high, region), d in source_deltas.items() if g == gen}
    return analysis.relative_changes(L, T, B, deltas)


def norm_relative(L, T, B, gen):
    deltas = charm_normalisation_direction(T)
    return relative_from_source(L, T, B, deltas, gen)


def charm_logit_direction(T, alt):
    """Parent-normalized charm CV logit tangent from Sherpa to one generator."""
    out = {}
    for (flav, low, high, kind, wp), regions in analysis.parents().items():
        if flav != 'c' or kind != 'normal':
            continue
        vS, _ = analysis.cat_vector(T, 'Sherpa', flav, low, high, regions)
        vA, _ = analysis.cat_vector(T, alt, flav, low, high, regions)
        N = float(vS.sum())
        if N <= 0 or vA.sum() <= 0 or np.any(vS <= 0) or np.any(vA <= 0):
            raise RuntimeError(f'Unsupported positive logit parent: {alt}/{flav}/{low}-{high}/{wp}')
        pS = vS / N
        pA = vA / vA.sum()
        log_ratio = np.log(pA / pS)
        tangent = N * pS * (log_ratio - float(pS @ log_ratio))
        if not np.isclose(tangent.sum(), 0.0, rtol=0, atol=1e-10 * N):
            raise RuntimeError(f'Logit tangent does not preserve parent: {alt}/{low}-{high}/{wp}')
        for i, region in enumerate(regions):
            out[(flav, low, high, region)] = tangent[i * 3:(i + 1) * 3]
    return out


def score_fit(L, truth, fitgen, name, method, directions, parent_preserving):
    idx = [L.params.index(n) for n in NORMAL_SFL]
    base_cov = L.covariance()
    base_err = np.sqrt(np.diag(base_cov)[idx])
    source_names = list(directions)
    if method == 'ORACLE':
        if len(source_names) != 1:
            raise ValueError('oracle candidate needs exactly one source direction')
        dtheta = L.project(directions[source_names[0]])
        cov = base_cov
        alphas = [1.0]
        alpha_errors = [float('nan')]
        correlations = [float('nan')]
    else:
        D = np.column_stack(list(directions.values()))
        dtheta, alpha, cov_aug = L.profile(D, np.zeros(D.shape[1]))
        cov = cov_aug[:len(L.params), :len(L.params)]
        alphas = alpha.tolist()
        alpha_errors = [math.sqrt(max(0.0, cov_aug[len(L.params) + i, len(L.params) + i]))
                        for i in range(len(source_names))]
        correlations = []
        for i in range(len(source_names)):
            ni = len(L.params) + i
            corr = cov_aug[ni, idx] / np.sqrt(cov_aug[ni, ni] * np.diag(cov_aug)[idx])
            correlations.append(float(corr[np.argmax(np.abs(corr))]))
    vals = L.fit_values[idx] + dtheta[idx]
    errs = np.sqrt(np.diag(cov)[idx])
    truth_vals = np.array([
        truth[(fitgen, int(n.split('_')[2]), int(n.split('_')[3]), 'l', n.split('_')[1][4:])]
        for n in NORMAL_SFL
    ])
    pulls = (vals - truth_vals) / errs
    err_ratios = errs / base_err
    return {
        'fit_generator': fitgen,
        'candidate': name,
        'method': method,
        'classification': method,
        'parent_normalisation_preserved': parent_preserving,
        'sfl_normal_rms': float(np.sqrt(np.mean(pulls ** 2))),
        'worst_pull': float(pulls[np.argmax(np.abs(pulls))]),
        'worst_param': NORMAL_SFL[int(np.argmax(np.abs(pulls)))],
        'median_sfl_error_ratio': float(np.median(err_ratios)),
        'max_sfl_error_ratio': float(np.max(err_ratios)),
        'nuisance_amplitudes_errors': '; '.join(
            f'{nm}={a:.3f} +/- {e:.3f}' if np.isfinite(e) else f'{nm}={a:.3f} (fixed source)'
            for nm, a, e in zip(source_names, alphas, alpha_errors)),
        'max_abs_nuisance_sfl_correlation': max((abs(x) for x in correlations if np.isfinite(x)), default=float('nan')),
        'fit_status': L.fit_status,
        'cov_qual': L.cov_qual,
        'workspace': str(L.workspace_path),
        'roo_fit_result': str(L.fit_path),
    }


def exact_baseline_row(fitgen, truth):
    path = MANUAL_BASES[fitgen]
    if not path.is_file():
        raise FileNotFoundError(f'Latest manual baseline fit is missing: {path}')
    f = ROOT.TFile.Open(str(path), 'READ')
    if not f or f.IsZombie():
        raise OSError(f'Cannot open exact baseline fit: {path}')
    try:
        keys = [k.GetName() for k in f.GetListOfKeys() if k.GetClassName() == 'RooFitResult']
        if len(keys) != 1:
            raise RuntimeError(f'Expected one RooFitResult in {path}, found {keys}')
        fr = f.Get(keys[0])
        if not fr or fr.status() != 0 or fr.covQual() != 3:
            raise RuntimeError(f'Unhealthy exact {fitgen} baseline: {fr.status()}, {fr.covQual()}')
        pars = fr.floatParsFinal()
        names = [pars.at(i).GetName() for i in range(pars.getSize())]
        vals = np.asarray([pars.at(i).getVal() for i in range(pars.getSize())])
        c = fr.covarianceMatrix()
        errs = np.asarray([math.sqrt(c[i][i]) for i in range(pars.getSize())])
        idx = [names.index(n) for n in NORMAL_SFL]
        true = np.asarray([
            truth[(fitgen, int(n.split('_')[2]), int(n.split('_')[3]), 'l', n.split('_')[1][4:])]
            for n in NORMAL_SFL
        ])
        pulls = (vals[idx] - true) / errs[idx]
        return {
            'fit_generator': fitgen, 'candidate': 'baseline exact RooFitResult',
            'method': 'EXACT', 'classification': 'EXACT',
            'parent_normalisation_preserved': True,
            'sfl_normal_rms': float(np.sqrt(np.mean(pulls ** 2))),
            'worst_pull': float(pulls[np.argmax(np.abs(pulls))]),
            'worst_param': NORMAL_SFL[int(np.argmax(np.abs(pulls)))],
            'median_sfl_error_ratio': 1.0, 'max_sfl_error_ratio': 1.0,
            'nuisance_amplitudes_errors': '',
            'max_abs_nuisance_sfl_correlation': float('nan'),
            'fit_status': int(fr.status()), 'cov_qual': int(fr.covQual()),
            'workspace': '', 'roo_fit_result': str(path),
        }
    finally:
        f.Close()


def main():
    T, B = analysis.load_templates()
    truth = analysis.oracle.load_direct_truth()
    norm_dirs = charm_normalisation_direction(T)
    rows = []
    for fitgen in ('MadGraph', 'Powheg'):
        fit_id = analysis.FITS[fitgen]
        job = f'SIM_CAL_GN2v01_PCBT_HyPER_{fit_id}'
        base = RUNS / fit_id / 'trex' / job
        L = LinearFit(base / 'RooStats' / f'{job}_combined_{job}_model.root',
                      base / 'Fits' / f'{job}.root')
        if L.fit_status != 0 or L.cov_qual != 3:
            raise RuntimeError(f'{fitgen} projector baseline unhealthy: status={L.fit_status}, covQual={L.cov_qual}')
        rows.append(exact_baseline_row(fitgen, truth))

        # Build the required flavour/component directions on the same saved workspace.
        dirs = {}
        for gen in ('MadGraph', 'Powheg'):
            for mode in ('CV', 'C', 'VgC', 'INT'):
                dirs[f'{mode}[{gen}]'] = analysis.relative_changes(
                    L, T, B, analysis.direction_vectors(T, gen, ('c',), mode))
            for flav, key in (('l', 'light'), ('c', 'charm'), ('b', 'bottom')):
                dirs[f'CV{key}[{gen}]'] = analysis.relative_changes(
                    L, T, B, analysis.direction_vectors(T, gen, (flav,), 'CV'))
            dirs[f'CVcharm+bottom[{gen}]'] = dirs[f'CVcharm[{gen}]'] + dirs[f'CVbottom[{gen}]']
            dirs[f'charm_norm[{gen}]'] = norm_relative(L, T, B, gen)
        dirs['CVcharm[mean]'] = 0.5 * (dirs['CVcharm[MadGraph]'] + dirs['CVcharm[Powheg]'])
        dirs['CVcharm[PW-MG]'] = dirs['CVcharm[Powheg]'] - dirs['CVcharm[MadGraph]']
        # Global difference is the generator-specific pair of full CxV directions.
        full_mg = analysis.relative_changes(L, T, B, analysis.direction_vectors(T, 'MadGraph', ('l','c','b'), 'CV'))
        full_pw = analysis.relative_changes(L, T, B, analysis.direction_vectors(T, 'Powheg', ('l','c','b'), 'CV'))
        dirs['CVall[mean]'] = 0.5 * (full_mg + full_pw)
        dirs['CVall[PW-MG]'] = full_pw - full_mg
        # Explicit source-tied one-mode candidate; the endpoints are generated
        # by softmax(log(pSherpa) ± log(pPowheg/pSherpa)), hence positive and
        # parent-normalized at every interpolation point in the underlying model.
        dirs['CVcharm[PowhegLogit]'] = analysis.relative_changes(
            L, T, B, charm_logit_direction(T, 'Powheg'))

        candidates = [
            ('baseline', 'BASELINE', {}, False),
            ('charm normalisation only', 'LINEARISED', {f'charm_norm[{fitgen}]': dirs[f'charm_norm[{fitgen}]']}, False),
            ('light CxV only', 'LINEARISED', {f'CVlight[{fitgen}]': dirs[f'CVlight[{fitgen}]']}, True),
            ('charm CxV only', 'LINEARISED', {f'CVcharm[{fitgen}]': dirs[f'CVcharm[{fitgen}]']}, True),
            ('bottom CxV only', 'LINEARISED', {f'CVbottom[{fitgen}]': dirs[f'CVbottom[{fitgen}]']}, True),
            ('charm + bottom CxV', 'LINEARISED', {f'CVcharm+bottom[{fitgen}]': dirs[f'CVcharm+bottom[{fitgen}]']}, True),
            ('charm C marginal only', 'LINEARISED', {f'C[{fitgen}]': dirs[f'C[{fitgen}]']}, True),
            ('charm V conditional on C only', 'LINEARISED', {f'VgC[{fitgen}]': dirs[f'VgC[{fitgen}]']}, True),
            ('charm CxV interaction only', 'LINEARISED', {f'INT[{fitgen}]': dirs[f'INT[{fitgen}]']}, True),
            ('charm C + V conditional', 'LINEARISED', {f'C[{fitgen}]': dirs[f'C[{fitgen}]'], f'VgC[{fitgen}]': dirs[f'VgC[{fitgen}]']}, True),
            ('charm C + V conditional + interaction', 'LINEARISED', {f'C[{fitgen}]': dirs[f'C[{fitgen}]'], f'VgC[{fitgen}]': dirs[f'VgC[{fitgen}]'], f'INT[{fitgen}]': dirs[f'INT[{fitgen}]']}, True),
            ('full CxV all flavours, source fixed', 'ORACLE', {f'CVall[{fitgen}]': analysis.relative_changes(L, T, B, analysis.direction_vectors(T, fitgen, ('l','c','b'), 'CV'))}, True),
            ('full CxV all flavours, profiled', 'LINEARISED', {f'CVall[{fitgen}]': analysis.relative_changes(L, T, B, analysis.direction_vectors(T, fitgen, ('l','c','b'), 'CV'))}, True),
            ('charm CxV one generator-specific mode', 'LINEARISED', {f'CVcharm[{fitgen}]': dirs[f'CVcharm[{fitgen}]']}, True),
            ('Powheg-derived charm CxV mode', 'LINEARISED', {'CVcharm[Powheg]': dirs['CVcharm[Powheg]']}, True),
            ('Powheg-derived charm CxV logit mode', 'LINEARISED', {'CVcharm[PowhegLogit]': dirs['CVcharm[PowhegLogit]']}, True),
            ('MadGraph-derived charm CxV mode', 'LINEARISED', {'CVcharm[MadGraph]': dirs['CVcharm[MadGraph]']}, True),
            ('charm CxV common mode', 'LINEARISED', {'CVcharm[mean]': dirs['CVcharm[mean]']}, True),
            ('charm CxV common + generator difference', 'LINEARISED', {'CVcharm[mean]': dirs['CVcharm[mean]'], 'CVcharm[PW-MG]': dirs['CVcharm[PW-MG]']}, True),
            ('all-flavour CxV common + generator difference', 'LINEARISED', {'CVall[mean]': dirs['CVall[mean]'], 'CVall[PW-MG]': dirs['CVall[PW-MG]']}, True),
        ]
        for name, method, candidate_dirs, preserved in candidates:
            # baseline has no nuisance and should use an empty profile with unchanged covariance.
            if name == 'baseline':
                dtheta = np.zeros(len(L.params)); cov = L.covariance(); idx = [L.params.index(n) for n in NORMAL_SFL]
                vals = L.fit_values[idx]; errs = np.sqrt(np.diag(cov)[idx])
                truth_vals = np.array([truth[(fitgen, int(n.split('_')[2]), int(n.split('_')[3]), 'l', n.split('_')[1][4:])] for n in NORMAL_SFL])
                pulls = (vals - truth_vals) / errs
                rows.append({'fit_generator': fitgen, 'candidate': 'baseline Fisher projector', 'method': 'LINEARISED', 'classification': 'LINEARISED',
                             'parent_normalisation_preserved': True, 'sfl_normal_rms': float(np.sqrt(np.mean(pulls**2))),
                             'worst_pull': float(pulls[np.argmax(np.abs(pulls))]), 'worst_param': NORMAL_SFL[int(np.argmax(np.abs(pulls)))],
                             'median_sfl_error_ratio': 1.0, 'max_sfl_error_ratio': 1.0, 'nuisance_amplitudes_errors': '',
                             'max_abs_nuisance_sfl_correlation': float('nan'), 'fit_status': L.fit_status, 'cov_qual': L.cov_qual,
                             'workspace': str(L.workspace_path), 'roo_fit_result': str(L.fit_path)})
                continue
            row = score_fit(L, truth, fitgen, name, method, candidate_dirs, preserved)
            rows.append(row)
    pd.DataFrame(rows).to_csv(SCORE, index=False)
    print(f'wrote {SCORE} with {len(rows)} rows')


if __name__ == '__main__':
    main()
