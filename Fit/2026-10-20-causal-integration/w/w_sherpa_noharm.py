#!/usr/bin/env python3
"""No-harm and portability of the W composition directions on the corrected Sherpa reference.

Baseline: tt_sh_bnf3 (Sherpa SL + fixed Pythia DL, C2 split). Directions are applied to the
calibrated Sherpa-SL W-probe samples only (fixed_ppdl__ blocks untouched):
  actual_source[Herwig]  Herwig -> Pythia net pair composition (portability of the Herwig shape)
  actual_source[Sherpa]  Sherpa -> Pythia net pair composition (Sherpa's own source change)
  free1c                 four charm-leg pT NFs (validated against the exact Sherpa free1c fit)
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE)); sys.path.insert(0, str(HERE.parent / 'tools'))
import w_likelihood_directions as wl  # noqa: E402
import ttbar_closure as tc  # noqa: E402
from linear_projection import LinearFit  # noqa: E402

K1 = Path('/home/leet/FF/campaign_outputs/sim_cali_fit_1_10/2026-10-07-fit-convergence/corrected_sherpa_recovered_2026_10_15/fit/K1_CORRECTED_SHERPA_SL_FIXED_PPDL/trex')
JOB = 'SIM_CAL_GN2v01_PCBT_HyPER_K1_CORRECTED_SHERPA_SL_FIXED_PPDL'
EXACT_1C = Path('/data/leet/FF/campaign_outputs/sim_cali_fit_16_10/ttbar_sherpa_pythia_bnf3_1c')
CELL = {'20_40': '2040', '40_60': '4060', '60_140': '60140', '140_400': '140400'}


def main():
    L = LinearFit(K1 / JOB / 'RooStats' / f'{JOB}_combined_{JOB}_model.root', K1 / JOB / 'Fits' / f'{JOB}.root')
    if L.fit_status != 0 or L.cov_qual != 3:
        raise RuntimeError('Sherpa baseline unhealthy')
    truth = tc.truth('sherpa'); sf = tc.SF_NAMES
    dec = pd.read_csv(HERE / 'results' / 'W_MIXTURE_WITHINM_DECOMPOSITION.csv')
    dirs = {}
    for gen in ('HerwigSL', 'SherpaSL'):
        h = dec[dec.alternative == gen]
        src = {(r.pair, CELL[r.W1_pt], CELL[r.W2_pt]): (r.P_pythia - r.P_alt) / r.P_alt for _, r in h.iterrows() if r.P_alt > 0}
        rel = {}
        for ch, s, m in wl.w_samples(L):
            v = src.get((m['pair'], m['c1'], m['c2']))
            if v is not None:
                rel[(ch, s)] = v
        dirs[f'actual_source[{gen}]'] = L.delta_mu(rel)
    for cell in ('2040', '4060', '60140', '140400'):
        rel = {(ch, s): 1.0 for ch, s, m in wl.w_samples(L)
               if (m['pair'] == 'lc' and m['c2'] == cell) or (m['pair'] == 'cl' and m['c1'] == cell)}
        dirs[f'free1c_c{wl.PT_CELL[cell]}'] = L.delta_mu(rel)
    idx = [L.params.index(s) for s in sf]
    base_err = np.sqrt(np.diag(L.covariance()))[idx]
    rows = []
    base = wl.closure_from(L, np.zeros(len(L.params)), L.covariance()[np.ix_(idx, idx)], truth, sf)
    rows.append({'candidate': 'baseline', **{k: v for k, v in base.items() if not isinstance(v, np.ndarray)}})
    for cname, names, prior in (
            ('actual_source[Herwig] free', ['actual_source[HerwigSL]'], [0]),
            ('actual_source[Herwig] constrained N(0,1)', ['actual_source[HerwigSL]'], [1]),
            ('actual_source[Sherpa] free', ['actual_source[SherpaSL]'], [0]),
            ('free1c', ['free1c_c20_40', 'free1c_c40_60', 'free1c_c60_140', 'free1c_c140_400'], [0, 0, 0, 0])):
        r = wl.profiled(L, dirs, names, prior, truth, sf, base_err)
        row = {'candidate': cname, **{k: v for k, v in r.items() if not isinstance(v, (np.ndarray, list))}}
        for k, n in enumerate(names):
            row[f'alpha_{n}'] = float(r['alpha'][k]); row[f'alpha_err_{n}'] = float(r['alpha_error'][k]); row[f'maxcorr_{n}'] = r['max_corr'][k][0]
        rows.append(row)
    for cname in ('actual_source[HerwigSL]', 'actual_source[SherpaSL]'):
        dtheta = L.project(dirs[cname])
        vals = L.fit_values[idx] + dtheta[idx]
        p = (vals - np.array([truth[n] for n in sf])) / base_err
        rows.append({'candidate': f'{cname} fixed alpha=1', 'sfb_rms': float(np.sqrt(np.mean(p[:20] ** 2))), 'sfc_rms': float(np.sqrt(np.mean(p[20:] ** 2))),
                     'combined_rms': float(np.sqrt(np.mean(p ** 2)))})
    ex = tc.summary(tc.read_fit(EXACT_1C / 'trex' / 'SIM_CAL_GN2v01_PCBT_HyPER_ttbar_sherpa_pythia_bnf3_1c_C2_SPLIT' / 'Fits' / 'SIM_CAL_GN2v01_PCBT_HyPER_ttbar_sherpa_pythia_bnf3_1c_C2_SPLIT.root'), truth, None)
    rows.append({'candidate': 'EXACT free1c (16 Oct fit)', 'sfb_rms': ex['sfb_rms'], 'sfc_rms': ex['sfc_rms'], 'combined_rms': ex['combined_rms'],
                 **{f"alpha_{n['name']}": n['value'] - 1 for n in ex['nuisances']}})
    out = pd.DataFrame(rows)
    out.to_csv(HERE / 'results' / 'W_SHERPA_NOHARM.csv', index=False)
    pd.set_option('display.width', 250); pd.set_option('display.max_columns', 40)
    print(out.round(3).to_string(index=False))


if __name__ == '__main__':
    main()
