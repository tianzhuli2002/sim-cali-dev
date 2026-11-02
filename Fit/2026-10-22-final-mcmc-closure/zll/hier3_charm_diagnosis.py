#!/usr/bin/env python3
"""Localise the Z-driven SFc_pcbt65_60_140 bias (HIER3 65-0 interval).

1. Routing checks: Powheg obsData == sum of truth-flavour pseudo-data templates;
   template truth reproduces the fixed SFc/SFb config values.
2. Pre-fit: per-flavour HIER3 child x SV probability vectors (Sherpa, Powheg, MG)
   and parent efficiency ratios.
3. Projector: release SFc_pcbt65_* (and optionally SFb_pcbt65_*) in the exact
   standalone Powheg/MG workspaces and decompose the linearised shift of each
   released SF by likelihood bin (region, child, SV bin) and by residual flavour.

Outputs: zll/HIER3_65_CHARM_DIAGNOSIS.csv, zll/HIER3_65_PREFIT.csv,
zll/HIER3_65_RELEASE_SCENARIOS.csv
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'tools'))
import zcommon as zc  # noqa: E402

OUT = zc.CAMPAIGN / 'zll'
SV = ('noSV', 'SV0_3000', 'SV3000_6000')


def total_gradient(lf, g_lik):
    """Likelihood score plus Gaussian-constraint gradient (alpha centred 0, gamma centred 1)."""
    K = lf.constraint_curvature()
    centre = np.array([1.0 if p.startswith('gamma_') else 0.0 for p in lf.params])
    vals = np.array([v.getVal() for v in lf.vars])
    return g_lik - K * (vals - centre) * (K > 0)


def prefit(T, B):
    rows = []
    for flav in ('b', 'c', 'l'):
        for low, high in zc.PT_BINS:
            eff = {g: zc.efficiency(T, B, g, flav, low, high, zc.HIER3) for g in ('Sherpa', 'Powheg', 'MadGraph')}
            vec = {}
            for g in ('Sherpa', 'Powheg', 'MadGraph'):
                v = np.concatenate([T[(g, flav, low, high, r)][0] + B[(flav, low, high, r)][0] for r in zc.HIER3])
                w = np.concatenate([T[(g, flav, low, high, r)][1] + B[(flav, low, high, r)][1] for r in zc.HIER3])
                vec[g] = (v / v.sum(), w / v.sum() ** 2, v.sum())
            k = 0
            for r in zc.HIER3:
                for s in range(3):
                    ps = vec['Sherpa'][0][k]
                    row = {'flavour': flav, 'pt': f'{low}_{high}', 'child': r.child, 'sv': SV[s],
                           'p_sherpa': ps}
                    for g in ('Powheg', 'MadGraph'):
                        pg = vec[g][0][k]
                        err = np.sqrt(vec[g][1][k] + vec['Sherpa'][1][k])
                        row[f'p_{g.lower()}'] = pg
                        row[f'ratio_{g.lower()}'] = pg / ps if ps > 0 else np.nan
                        row[f'z_{g.lower()}'] = (pg - ps) / err if err > 0 else np.nan
                        row[f'parent_eff_ratio_{g.lower()}'] = eff[g] / eff['Sherpa']
                    row['parent_sumw_sherpa'] = vec['Sherpa'][2]
                    rows.append(row); k += 1
    return pd.DataFrame(rows)


def run(gen, T, B):
    ws, fr = zc.exact_paths(gen)
    release = [f'SFc_pcbt65_{lo}_{hi}' for lo, hi in zc.PT_BINS] + [f'SFb_pcbt65_{lo}_{hi}' for lo, hi in zc.PT_BINS]
    lf = zc.ReleasedFit(ws, fr, release=release)
    # --- routing checks
    flav_data = {f: zc.pseudo_flavour_vector(lf, T, B, gen, f) for f in ('b', 'c', 'l')}
    recon = sum(flav_data.values())
    # TREx rounds obsData to integers; anything beyond rounding is a routing failure.
    if np.max(np.abs(recon - lf.data)) > 0.5 + 1e-6:
        bad = np.argmax(np.abs(recon - lf.data))
        raise RuntimeError(f'{gen}: obsData != sum of flavour templates; worst bin {lf.bin_labels()[bad]} {recon[bad]} vs {lf.data[bad]}')
    flav_model = {f: lf.flavour_yields(f) for f in ('b', 'c', 'l')}
    if not np.allclose(sum(flav_model.values()), lf.mu, rtol=1e-9):
        raise RuntimeError('model flavour split does not sum to mu')
    for name in release:
        flav, rest = name[2], name.split('_pcbt')[1]
        wp, lo, hi = rest.split('_')
        t = zc.direct_truth(T, B, gen, flav, wp, int(lo), int(hi))
        cfg = lf.ws.var(name).getVal()
        if abs(t - cfg) > 2e-5 * max(1, abs(t)):
            raise RuntimeError(f'{name}: template truth {t} != config fixed {cfg}')
    J = lf.jacobian()
    W = 1.0 / np.clip(lf.mu, 1e-12, None)
    g_lik = lf.score()
    g = total_gradient(lf, g_lik)
    n_fit = len(lf.params) - len(release)
    resid_float = np.max(np.abs(g[:n_fit]) * np.sqrt(np.diag(lf.covariance())[:n_fit]))
    labels = lf.bin_labels()
    F_full = J.T @ (W[:, None] * J) + np.diag(lf.constraint_curvature())
    scen_rows, decomp_rows = [], []
    scenarios = {
        'c65_60_140_only': ['SFc_pcbt65_60_140'],
        'c65_all_pt': [f'SFc_pcbt65_{lo}_{hi}' for lo, hi in zc.PT_BINS],
        'c65_b65_all_pt': release,
    }
    for sname, rel in scenarios.items():
        idx = list(range(n_fit)) + [lf.params.index(p) for p in rel]
        F = F_full[np.ix_(idx, idx)]
        C = np.linalg.inv(F)
        # gradient restricted to the active set; floating-parameter gradient kept (≈0 check)
        step = C @ g[idx]
        # bin-resolved gain: delta = C J^T W r  (linear in residual r)
        gain = C @ (J[:, idx].T * W[None, :])     # (nactive, nbins)
        for p in rel:
            k = idx.index(lf.params.index(p))
            truth = lf.ws.var(p).getVal()
            scen_rows.append({'generator': gen, 'scenario': sname, 'parameter': p, 'truth_fixed': truth,
                              'linear_fit': truth + step[k], 'shift': step[k], 'sigma': np.sqrt(C[k, k]),
                              'pull_fit': step[k] / np.sqrt(C[k, k]),
                              'max_float_grad_in_sigma_units': resid_float})
            for f in ('b', 'c', 'l', 'rounding'):
                r = (lf.data - recon) if f == 'rounding' else flav_data[f] - flav_model[f]
                contrib = gain[k] * r
                for i, (ch, b) in enumerate(labels):
                    if abs(contrib[i]) < 1e-6 * max(abs(step[k]), 1e-9):
                        continue
                    decomp_rows.append({'generator': gen, 'scenario': sname, 'parameter': p, 'residual_flavour': f,
                                        'channel': ch, 'sv_bin': SV[b], 'data_flav': flav_data.get(f, lf.data)[i],
                                        'model_flav': flav_model.get(f, recon)[i],
                                        'rel_residual': r[i] / flav_model.get(f, recon)[i] if flav_model.get(f, recon)[i] else np.nan,
                                        'contribution': contrib[i]})
            # parameters strongly shifted alongside
    print(f'{gen}: max |floating gradient| x sigma = {resid_float:.3g} (should be << 1)')
    return pd.DataFrame(scen_rows), pd.DataFrame(decomp_rows), lf


def main():
    T, B = zc.load_templates()
    pf = prefit(T, B)
    pf.to_csv(OUT / 'HIER3_65_PREFIT.csv', index=False)
    S, D = [], []
    for gen in ('Powheg', 'MadGraph'):
        s, d, _ = run(gen, T, B)
        S.append(s); D.append(d)
    S = pd.concat(S); D = pd.concat(D)
    S.to_csv(OUT / 'HIER3_65_RELEASE_SCENARIOS.csv', index=False)
    D.to_csv(OUT / 'HIER3_65_CHARM_DIAGNOSIS.csv', index=False)
    pd.set_option('display.width', 220)
    print(S.to_string(index=False))
    sel = D[(D.scenario == 'c65_60_140_only')]
    for gen in ('Powheg', 'MadGraph'):
        x = sel[sel.generator == gen]
        print(f'\n{gen}: SFc_pcbt65_60_140 shift by residual flavour')
        print(x.groupby('residual_flavour').contribution.sum())
        x = x.assign(region=x.channel.str.replace(r'_\d+_\d+$', '', regex=True))
        print(x.groupby(['region', 'residual_flavour']).contribution.sum().unstack().round(4))
        top = x.reindex(x.contribution.abs().sort_values(ascending=False).index).head(12)
        print(top[['channel', 'sv_bin', 'residual_flavour', 'data_flav', 'model_flav', 'rel_residual', 'contribution']].to_string(index=False))


if __name__ == '__main__':
    main()
