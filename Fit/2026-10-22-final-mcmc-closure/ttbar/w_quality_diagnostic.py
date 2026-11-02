#!/usr/bin/env python3
"""Coarse W-assignment-quality split: does it carry generator-discriminating information?

Source: 2026-10-20 W_QUALITY_SOURCE_<gen>SL.csv (selected W-probe pairs, all fitted
W-pT cells, ge400 excluded), split by
  hyper : HyPER max assignment score  >= 0.5 (high) / < 0.5 (low)
  mjj   : 60 <= m_jj < 100 GeV (high) / otherwise (low)
For each generator and category: selected-pair composition and correct-W (2W)
fraction; then alt - Pythia shifts and their relative size per category.

Predictions: association/replacement => generator one-charm shift concentrated in
low quality; pure charm response => shift roughly uniform in relative terms;
no information => drop the split.
Output: ttbar/W_QUALITY_DIAGNOSTIC.csv
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
SRC = HERE.parents[1] / '2026-10-20-causal-integration/w/source'
CELLS = {'20_40', '40_60', '60_140', '140_400'}


def load(gen):
    d = pd.read_csv(SRC / f'W_QUALITY_SOURCE_{gen}SL.csv')
    d = d[d.W1_pt.isin(CELLS) & d.W2_pt.isin(CELLS)].copy()
    unknown = set(d.max_score) - {'0_0.25', '0.25_0.5', '0.5_0.75', '0.75_1'}
    if unknown:
        raise RuntimeError(f'{gen}: unexpected score labels {unknown}')
    d['hyper'] = np.where(d.max_score.isin(['0.5_0.75', '0.75_1']), 'high', 'low')
    d['mjj_cat'] = np.where(d.mjj.isin(['60_80', '80_100']), 'high', 'low')
    return d


def frac(sel, d):
    w, w2 = d.sumw.sum(), d.sumw2.sum()
    a, a2 = d[sel].sumw.sum(), d[sel].sumw2.sum()
    p = a / w
    return p, np.sqrt(((1 - p) ** 2 * a2 + p ** 2 * (w2 - a2))) / w


def main():
    gens = {g: load(g) for g in ('Pythia', 'Herwig', 'Sherpa')}
    defs = {'one_charm': lambda d: d.pair.isin(['lc', 'cl']), 'zero_charm_ll': lambda d: d.pair == 'll',
            'b_containing': lambda d: d.pair.str.contains('b'), 'correct_W_2W': lambda d: d.M == '2W'}
    rows = []
    for var in ('hyper', 'mjj_cat'):
        for cat in ('low', 'high', 'all'):
            vals = {}
            for g, d in gens.items():
                dd = d if cat == 'all' else d[d[var] == cat]
                vals[g] = {k: frac(f(dd), dd) for k, f in defs.items()}
                vals[g]['category_fraction'] = (dd.sumw.sum() / d.sumw.sum(), 0.0)
            for k in list(defs) + ['category_fraction']:
                row = {'split': var, 'category': cat, 'quantity': k}
                for g in gens:
                    row[f'{g}'] = vals[g][k][0]; row[f'{g}_err'] = vals[g][k][1]
                for g in ('Herwig', 'Sherpa'):
                    dlt = vals[g][k][0] - vals['Pythia'][k][0]
                    e = np.hypot(vals[g][k][1], vals['Pythia'][k][1])
                    row[f'{g}_minus_Pythia'] = dlt
                    row[f'{g}_minus_Pythia_z'] = dlt / e if e > 0 else np.nan
                    row[f'{g}_rel_shift'] = dlt / vals['Pythia'][k][0]
                rows.append(row)
    R = pd.DataFrame(rows)
    # low-vs-high difference of the generator shift (the discriminating quantity)
    tests = []
    for var in ('hyper', 'mjj_cat'):
        for k in ('one_charm', 'correct_W_2W', 'b_containing'):
            lo = R[(R.split == var) & (R.category == 'low') & (R.quantity == k)].iloc[0]
            hi = R[(R.split == var) & (R.category == 'high') & (R.quantity == k)].iloc[0]
            for g in ('Herwig', 'Sherpa'):
                d_lo, d_hi = lo[f'{g}_minus_Pythia'], hi[f'{g}_minus_Pythia']
                e = np.hypot(np.hypot(lo[f'{g}_err'], lo['Pythia_err']), np.hypot(hi[f'{g}_err'], hi['Pythia_err']))
                tests.append({'split': var, 'quantity': k, 'generator': g, 'shift_low': d_lo, 'shift_high': d_hi,
                              'rel_shift_low': lo[f'{g}_rel_shift'], 'rel_shift_high': hi[f'{g}_rel_shift'],
                              'low_minus_high': d_lo - d_hi, 'z_low_minus_high': (d_lo - d_hi) / e})
    T = pd.DataFrame(tests)
    R.to_csv(HERE / 'W_QUALITY_DIAGNOSTIC.csv', index=False)
    T.to_csv(HERE / 'W_QUALITY_SHIFT_TESTS.csv', index=False)
    pd.set_option('display.width', 250)
    print(R[R.quantity.isin(['one_charm', 'correct_W_2W', 'category_fraction'])][
        ['split', 'category', 'quantity', 'Pythia', 'Herwig_minus_Pythia', 'Herwig_minus_Pythia_z',
         'Sherpa_minus_Pythia', 'Sherpa_minus_Pythia_z']].round(4).to_string(index=False))
    print(T.round(4).to_string(index=False))


if __name__ == '__main__':
    main()
