#!/usr/bin/env python3
"""Decision plots for the 2026-10-20 causal-integration package (reads result CSVs only)."""
from __future__ import annotations

from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'plots'
C = ['#2a78d6', '#eb6834', '#1baf7a', '#eda100', '#e87ba4', '#008300']
INK, MUTED, GRID = '#0b0b0b', '#52514e', '#e4e3df'
plt.rcParams.update({'font.size': 9, 'axes.edgecolor': MUTED, 'axes.labelcolor': INK, 'xtick.color': MUTED, 'ytick.color': MUTED,
                     'axes.grid': True, 'grid.color': GRID, 'grid.linewidth': 0.6, 'axes.spines.top': False, 'axes.spines.right': False,
                     'legend.frameon': False, 'figure.facecolor': '#fcfcfb', 'axes.facecolor': '#fcfcfb'})


def save(fig, name):
    OUT.mkdir(exist_ok=True)
    for ext in ('png', 'pdf'):
        fig.savefig(OUT / f'{name}.{ext}', dpi=160, bbox_inches='tight')
    plt.close(fig)


def light_qg():
    d = pd.read_csv(ROOT / 'light/results/QG_COMPOSITION_STANDARDISATION.csv')
    d = d[(d.truth_flavour == 'light') & d.eta_integrated & d.pcbt_interval.isin(['90-85', '85-77', '77-70'])]
    fig, axes = plt.subplots(1, 2, figsize=(10, 3.6), sharey=True)
    for ax, (comp, title) in zip(axes, (('clean_PP8', 'tt PhPy8/Sherpa vs Zll PhPy8/Sherpa'), ('calibration_PP8_vs_MG', 'tt PhPy8/Sherpa vs Zll MGPy8/Sherpa'))):
        g = d[d.comparison == comp].reset_index(drop=True)
        x = np.arange(len(g))
        ax.errorbar(x - 0.15, 100 * (g.Q - 1), yerr=100 * g.Q_err, fmt='o', ms=5, color=C[0], label='nominal composition')
        ax.errorbar(x + 0.15, 100 * (g.Q_star_pooled - 1), yerr=100 * g.Q_star_err_pooled, fmt='s', ms=5, color=C[1], label='common q/g composition (pooled)')
        ax.axhline(0, color=MUTED, lw=0.8)
        ax.set_xticks(x); ax.set_xticklabels([f'{r.pcbt_interval}\n{int(r.pt_low)}-{int(r.pt_high)}' for r in g.itertuples()], fontsize=7)
        ax.set_title(title, fontsize=9); ax.set_ylim(-25, 30)
    axes[0].set_ylabel('Q - 1 = SF_tt/SF_Z - 1 [%] (light)')
    axes[0].legend(loc='upper left')
    save(fig, 'light_qg_standardised_residual')


def w_decomposition():
    d = pd.read_csv(ROOT / 'w/results/W_MIXTURE_WITHINM_DECOMPOSITION.csv')
    w = pd.read_csv(ROOT / 'w/results/W_COMPOSITION_BY_WDECAY.csv')
    fig, axes = plt.subplots(1, 2, figsize=(10, 3.6), sharey=True)
    for ax, gen in zip(axes, ('HerwigSL', 'SherpaSL')):
        g = d[(d.alternative == gen) & d.pair.isin(['lc', 'cl'])].groupby(['W1_pt', 'W2_pt'], sort=False)[['delta', 'mix_shapley', 'within_shapley']].sum().reset_index()
        order = ['20_40x20_40', '40_60x20_40', '40_60x40_60', '60_140x20_40', '60_140x40_60', '60_140x60_140', '140_400x140_400']
        g['cell'] = g.W1_pt + 'x' + g.W2_pt; g = g.set_index('cell').loc[order]
        ww = w[w.alternative == gen].set_index('cell').loc[order]
        x = np.arange(len(g)); bw = 0.2
        ax.bar(x - 1.5 * bw, 100 * g.mix_shapley, bw, color=C[0], label='M-mixture')
        ax.bar(x - 0.5 * bw, 100 * g.within_shapley, bw, color=C[1], label='within-M')
        ax.bar(x + 0.5 * bw, 100 * ww.from_Wc_events_pp / 100, bw, color=C[2], label='W->cX events (M-free)')
        ax.bar(x + 1.5 * bw, 100 * ww.from_Wlight_events_pp / 100, bw, color=C[3], label='W->light events (M-free)')
        ax.plot(x, 100 * g.delta, 'k_', ms=14, mew=2, label='actual net change')
        ax.axhline(0, color=MUTED, lw=0.8)
        ax.set_xticks(x); ax.set_xticklabels([c.replace('_', '-').replace('x', '\nx ') for c in order], fontsize=7)
        ax.set_title(f'{gen[:-2]} - Pythia: selected lc+cl fraction', fontsize=9)
    axes[0].set_ylabel('change [percentage points]'); axes[0].legend(fontsize=7, loc='lower right')
    save(fig, 'w_mixture_vs_withinM')


def w_directions():
    v = pd.read_csv(ROOT / 'w/results/W_SOURCE_SF_SHIFT_VECTORS.csv', index_col=0)
    prof = pd.read_csv(ROOT / 'w/results/W_CANDIDATE_LINEAR_PROFILE.csv')
    import sys
    sys.path.insert(0, str(ROOT / 'tools'))
    import ttbar_closure as tc
    truth = tc.truth('herwig')
    base = prof[(prof.baseline == 'bnf3') & (prof.candidate == 'baseline')]
    sfc = [n for n in v.index if n.startswith('SFc')]
    # baseline pulls and errors are recovered from the BNF3 exact fit result
    fit = tc.read_fit(Path('/data/leet/FF/campaign_outputs/sim_cali_fit_16_10/ttbar_herwig_pythia_bnf3_lcl_bridge/trex/SIM_CAL_GN2v01_PCBT_HyPER_ttbar_herwig_pythia_bnf3_lcl_bridge/Fits/SIM_CAL_GN2v01_PCBT_HyPER_ttbar_herwig_pythia_bnf3_lcl_bridge.root'))
    p0 = np.array([(fit['values'][n] - truth[n]) / fit['errors'][n] for n in sfc])
    err = np.array([fit['errors'][n] for n in sfc])
    fig, ax = plt.subplots(figsize=(11, 3.8))
    x = np.arange(len(sfc))
    ax.plot(x, p0, 'o', color=MUTED, ms=6, label='BNF3 baseline (SFc RMS %.2f)' % base.sfc_rms.iloc[0])
    for i, (key, lab) in enumerate((('bnf3|fixed_alpha1:actual_source', 'net source composition, alpha=1 fixed'),
                                    ('bnf3|fixed_alpha1:WB', 'W-B (conditional-SV) oracle, alpha=1'),
                                    ('bnf3|fixed_alpha1:M_mix', 'M-mixture only, alpha=1'),
                                    ('bnf3|fixed_alpha1:within_M', 'within-M only, alpha=1'))):
        ax.plot(x + 0.12 * (i + 1) - 0.3, p0 + v.loc[sfc, key].values / err, 'o', ms=5, color=C[i], label=lab)
    ax.axhline(0, color=MUTED, lw=0.8); ax.axhspan(-1, 1, color=GRID, alpha=0.5, lw=0)
    ax.set_xticks(x); ax.set_xticklabels([n.replace('SFc_pcbt', '') for n in sfc], rotation=60, fontsize=7)
    ax.set_ylabel('Herwig SFc closure pull (baseline errors)'); ax.legend(fontsize=7, ncol=3, loc='upper right')
    save(fig, 'w_direction_sfc_pulls')


def zll_flavour():
    d = pd.read_csv(ROOT / 'z/results/ZLL_CV_MODE_DECOMPOSITION.csv')
    cands = ['baseline', 'CVlight[own] free', 'CVb[own] free', 'CVc[own] free', 'C[own] free', 'VgC[own] free', 'C+VgC[own] free', 'CV[own] free',
             'CV[mean] free (common mode)', 'CV[mean]+CV[PW-MG] free']
    fig, ax = plt.subplots(figsize=(10, 3.6))
    x = np.arange(len(cands)); bw = 0.38
    for i, gen in enumerate(('MadGraph', 'Powheg')):
        g = d[d.fit_generator == gen].set_index('candidate').loc[cands]
        ax.bar(x + (i - 0.5) * bw, g.sfl_normal_rms, bw * 0.95, color=C[i], label=f'{gen} pseudo-data')
    ax.set_xticks(x); ax.set_xticklabels([c.replace(' free', '').replace('[own]', '') for c in cands], rotation=25, ha='right', fontsize=7)
    ax.set_ylabel('normal-WP SFl closure RMS (linearised)'); ax.legend()
    save(fig, 'zll_cv_flavour_and_mode_decomposition')


def zll_linearity():
    d = pd.read_csv(ROOT / 'z/results/ZLL_QG_LINEARITY_TEST.csv')
    fig, ax = plt.subplots(figsize=(5.5, 4))
    for i, pt in enumerate(sorted(d.pt_low.unique())):
        g = d[d.pt_low == pt]
        ax.plot(g.lambda_pred.clip(-1.5, 2), g.proj_dMG_on_dPW.clip(-1.5, 2), 'o', color=C[i], ms=6, label=f'{pt}-{int(g.pt_high.iloc[0])} GeV')
    ax.plot([-1.5, 2], [-1.5, 2], color=MUTED, lw=0.8, ls='--')
    ax.set_xlabel('q/g-composition prediction  lambda = df_g(MG) / df_g(Powheg)')
    ax.set_ylabel('measured projection of dMG on dPowheg (light C x V)')
    ax.set_title('Zll light C x V: composition-only predicts the dashed line', fontsize=8)
    ax.legend(fontsize=7)
    save(fig, 'zll_qg_linearity_test')


if __name__ == '__main__':
    light_qg(); w_decomposition(); w_directions(); zll_flavour(); zll_linearity()
    print('plots written to', OUT)
