#!/usr/bin/env python3
"""ttbar universal-configuration scoreboard (exact where available) and the
correlated generator-modelling non-closure vectors of the frozen BNF3 model.

Exact rows: exact/ttbar_modes/<gen>_<mode>/ (RooFit refits of the TREx BNF3
workspaces; M0 reproduces TREx) and the 16 Oct exact R1c (= Mode A) Sherpa fit.
Linear rows: ttbar/PHYSICAL_MODE_PROJECTIONS.csv.

Systematic vectors: ΔSF_g = SF_fit,g - SF_truth,g for the BNF3 closure with model g
and Powheg+Py8 pseudo-data, with the fit correlation matrix of the 40 b/c SFs.
Outputs: ttbar/UNIVERSAL_CONFIG_SCOREBOARD.csv, ttbar/GENERATOR_SYSTEMATIC_VECTORS.csv,
ttbar/GENERATOR_SYSTEMATIC_CORRELATION_<gen>.csv
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import ROOT

HERE = Path(__file__).resolve().parent
CAMP = HERE.parent
sys.path.insert(0, str(HERE))
import w_residual_space as wr  # noqa: E402

COMPARISON = CAMP.parent / '2026-10-16-corrected-sherpa-closure/results/TTBAR_MODEL_COMPARISON.csv'


def exact_rows():
    rows = []
    for p in sorted((CAMP / 'exact/ttbar_modes').glob('*/SUMMARY.csv')):
        d = pd.read_csv(p).iloc[0].to_dict()
        tag = p.parent.name
        if 'INVALID' in tag:
            d['note'] = 'INVALID: fine-granularity B, theta at positivity limit (sparse Sherpa-SL source)'
            d['mode'] = 'Bfine_INVALID'
        if tag.endswith('Bfine'):
            d['mode'] = 'Bfine'
        d['method'] = 'EXACT (RooFit refit of TREx BNF3 workspace)'
        rows.append(d)
    c = pd.read_csv(COMPARISON)
    g = c[c.fit_id == 'ttbar_sherpa_pythia_bnf3_r1c']
    rms = lambda x: float(np.sqrt(np.mean(np.square(x))))  # noqa: E731
    rows.append({'generator': 'sherpa', 'mode': 'A', 'method': 'EXACT (16 Oct TREx R1c = global Mode A)',
                 'sfb_rms_fit': rms(g[g.flavour == 'b'].naive_pull_fit_error_only),
                 'sfc_rms_fit': rms(g[g.flavour == 'c'].naive_pull_fit_error_only),
                 'sfb_rms_indep': rms(g[g.flavour == 'b'].independent_pull_fit_and_truth_errors),
                 'sfc_rms_indep': rms(g[g.flavour == 'c'].independent_pull_fit_and_truth_errors),
                 'max_err_ratio': g.uncertainty_ratio_vs_lcl.max(), 'status': 0, 'covQual': 3})
    return pd.DataFrame(rows)


def systematic_vectors():
    L = wr.baselines()
    tt = wr.load_tt()
    rows = []
    for g, Lg in L.items():
        f = ROOT.TFile.Open(str(Lg.fit_path))
        fr = [k.ReadObj() for k in f.GetListOfKeys() if k.GetClassName() == 'RooFitResult'][0]
        corr = np.array([[fr.correlation(a, b) for b in wr.SF] for a in wr.SF])
        pd.DataFrame(corr, index=wr.SF, columns=wr.SF).to_csv(HERE / f'GENERATOR_SYSTEMATIC_CORRELATION_{g}.csv')
        for n in wr.SF:
            v = Lg.fit_values[Lg.params.index(n)]; e = Lg.fit_errors[Lg.params.index(n)]
            t, te = tt[g][n]
            rows.append({'generator_model': g, 'parameter': n, 'fit': v, 'fit_error': e, 'truth': t,
                         'truth_error': te, 'delta_sf': v - t, 'delta_over_fit_error': (v - t) / e,
                         'delta_over_indep_error': (v - t) / np.hypot(e, te)})
        f.Close()
    return pd.DataFrame(rows)


def main():
    E = exact_rows()
    Lin = pd.read_csv(HERE / 'PHYSICAL_MODE_PROJECTIONS.csv')
    Lin['method'] = 'LINEARISED projector'
    Lin['mode'] = Lin.candidate
    board = pd.concat([E, Lin], ignore_index=True, sort=False)
    board.to_csv(HERE / 'UNIVERSAL_CONFIG_SCOREBOARD.csv', index=False)
    V = systematic_vectors()
    V.to_csv(HERE / 'GENERATOR_SYSTEMATIC_VECTORS.csv', index=False)
    pd.set_option('display.width', 250)
    print(E[['generator', 'mode', 'method', 'status', 'covQual', 'sfb_rms_fit', 'sfc_rms_fit', 'sfb_rms_indep',
             'sfc_rms_indep', 'worst_pull_fit', 'max_err_ratio', 'theta', 'theta_error']].round(3).to_string(index=False))
    s = V.groupby('generator_model').apply(lambda d: pd.Series({
        'rms_delta_over_indep': np.sqrt(np.mean(d.delta_over_indep_error ** 2)),
        'max_abs_delta_sf': d.delta_sf.abs().max(), 'param': d.parameter.iloc[d.delta_sf.abs().argmax()]}))
    print(s)


if __name__ == '__main__':
    main()
