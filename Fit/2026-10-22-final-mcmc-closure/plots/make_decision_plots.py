#!/usr/bin/env python3
"""Minimum decision plots for the final MC->MC closure campaign (reads campaign CSVs only)."""
from __future__ import annotations

from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

CAMP = Path(__file__).resolve().parents[1]
OUT = CAMP / 'plots'
C = ['#2a78d6', '#eb6834', '#1baf7a', '#eda100', '#e87ba4', '#6250d6']   # fixed categorical order
INK, MUTED, GRID = '#0b0b0b', '#52514e', '#e4e3df'
plt.rcParams.update({'axes.edgecolor': MUTED, 'axes.labelcolor': INK, 'xtick.color': MUTED, 'ytick.color': MUTED,
                     'axes.grid': True, 'grid.color': GRID, 'grid.linewidth': 0.6, 'axes.axisbelow': True,
                     'font.size': 9, 'legend.frameon': False, 'axes.spines.top': False, 'axes.spines.right': False})
PT = ['20_40', '40_60', '60_140', '140_400']


def band(ax):
    ax.axhspan(-2, 2, color='#f2f1ee', zorder=0)
    ax.axhline(0, color=MUTED, lw=0.8)


def zll_sfl65():
    d = pd.concat([pd.read_csv(p) for p in sorted((CAMP / 'exact/zll_standalone').glob('*/SFL_COORDINATES.csv'))])
    variants = [('M0', 'current (C×V only)'), ('B', '+bCV65, SFl65 free'), ('BF', '+bCV65, SFl65 = 1'),
                ('BG0.2', '+bCV65, log SFl65 ~ N(0,0.2)')]
    fig, axes = plt.subplots(1, 2, figsize=(10, 3.6), sharey=True)
    for ax, gen, title in zip(axes, ('Powheg', 'MadGraph'), ('Powheg+Py8 pseudo-data', 'MG+Py8 pseudo-data (no-harm)')):
        band(ax)
        for k, (v, lab) in enumerate(variants):
            x = d[(d.generator == gen) & (d.variant == v) & d.parameter.str.startswith('SFl_pcbt65')]
            x = x.set_index('parameter').loc[[f'SFl_pcbt65_{p}' for p in PT]]
            ax.plot(np.arange(4) + (k - 1.5) * 0.15, x.pull_independent, 'o', ms=6, color=C[k], label=lab,
                    mec='white', mew=1)
        ax.set_xticks(range(4), [p.replace('_', '–') + ' GeV' for p in PT])
        ax.set_title(title, loc='left', color=INK)
        ax.set_ylim(-4.5, 4.5)
    axes[0].set_ylabel('SFl 65–0 pull (fit ⊕ truth)')
    h, l = axes[0].get_legend_handles_labels()
    fig.legend(h, l, loc='lower center', ncol=4, fontsize=8)
    fig.suptitle('Zll standalone exact closure of SFl 65–0 (SFb/SFc at truth)', x=0.01, ha='left', color=INK)
    fig.tight_layout(rect=(0, 0.08, 1, 1)); fig.savefig(OUT / 'zll_sfl65_strategies.png', dpi=160); plt.close(fig)


def zll_hier3_decomp():
    d = pd.read_csv(CAMP / 'zll/HIER3_65_CHARM_DIAGNOSIS.csv')
    d = d[d.scenario == 'c65_60_140_only'].copy()
    d['region'] = d.channel.str.replace(r'_\d+_\d+$', '', regex=True)
    d.loc[~d.region.str.startswith('Zll_HIER3'), 'region'] = 'normal PCBT regions'
    d['region'] = d.region.str.replace('Zll_HIER3_', 'HIER3 ')
    regs = ['HIER3 RAW_HIGH', 'HIER3 RAW_LOW_C_HIGH', 'HIER3 RAW_LOW_C_LOW', 'normal PCBT regions']
    fig, axes = plt.subplots(1, 2, figsize=(10, 3.4), sharey=True)
    for ax, gen in zip(axes, ('Powheg', 'MadGraph')):
        x = d[d.generator == gen].groupby(['region', 'residual_flavour']).contribution.sum().unstack().reindex(regs).fillna(0)
        for k, f in enumerate(['b', 'c', 'l']):
            ax.bar(np.arange(4) + (k - 1) * 0.26, x.get(f, 0), 0.24, color=C[k], label=f'truth-{f} residual')
        ax.axhline(0, color=MUTED, lw=0.8)
        ax.set_xticks(range(4), [r.replace('HIER3 ', 'HIER3\n') for r in regs], fontsize=8)
        tot = x.values.sum()
        ax.set_title(f'{gen}: sum of data-residual terms {tot:+.3f}', loc='left', color=INK)
    axes[0].set_ylabel('contribution to ΔSFc_pcbt65_60_140')
    axes[0].legend(fontsize=8)
    fig.suptitle('What pulls SFc 65–0 (60–140 GeV) up when released in Zll: b-template child×SV mismatch',
                 x=0.01, ha='left', color=INK)
    fig.text(0.01, 0.005, 'Linear projector, SFc_pcbt65_60_140 released in the exact standalone Zll fit. MC-stat '
             'constraint-gradient term (not shown) brings the totals to the Newton shifts +0.279 (Powheg), +0.281 (MG).',
             fontsize=7, color=MUTED)
    fig.tight_layout(rect=(0, 0.04, 1, 1)); fig.savefig(OUT / 'zll_sfc65_60_140_decomposition.png', dpi=160); plt.close(fig)


def zll_combined():
    s = pd.read_csv(CAMP / 'exact/combined_zfinal/scores_c6c7/PRODUCT_FIT_SCORES_SUMMARY.csv')
    keys = [('ttbar', 'c'), ('zll', 'c'), ('zll', 'l'), ('ttbar', 'l')]
    fig, axes = plt.subplots(1, 2, figsize=(10, 3.2), sharey=True)
    for ax, sc in zip(axes, ('C6', 'C7')):
        for k, arch in enumerate(('AZ', 'AZB', 'AZBG')):
            v = [s[(s.scenario == sc) & (s.architecture == arch) & (s.scope == a) & (s.flavour == f)].rms_independent.iloc[0]
                 for a, f in keys]
            ax.bar(np.arange(4) + (k - 1) * 0.26, v, 0.24, color=C[k], label=arch)
        ax.axhline(1, color=MUTED, lw=0.8, ls='--')
        ax.set_xticks(range(4), [f'{a} SF{f}' for a, f in keys])
        ax.set_title(f'{sc} (Sherpa models, Py8 data in both; Z data {"Powheg" if sc == "C6" else "MG"})', loc='left', color=INK, fontsize=9)
    axes[0].set_ylabel('pull RMS (fit ⊕ truth)'); axes[0].legend(fontsize=8)
    fig.tight_layout(); fig.savefig(OUT / 'zll_combined_coherent_closure.png', dpi=160); plt.close(fig)


def ttbar_closure():
    rows = []
    for g in ('herwig', 'sherpa'):
        for m in ('M0', 'A', 'B'):
            p = CAMP / f'exact/ttbar_modes/{g}_{m}/SF_COORDINATES.csv'
            if p.exists():
                x = pd.read_csv(p); x['generator'] = g; x['mode'] = m; rows.append(x)
    d = pd.concat(rows)
    lin = pd.read_csv(CAMP / 'ttbar/PHYSICAL_MODE_COORDINATES.csv')   # Sherpa +A from the projector (exact R1c agrees)
    la = lin[(lin.generator == 'sherpa') & (lin.candidate == 'BNF3+A')].rename(columns={'pull_fit': 'pull_fit'})
    la = la.assign(mode='A')
    d = pd.concat([d, la[['parameter', 'pull_fit', 'generator', 'mode']]])
    sfc = [n for n in d.parameter.unique() if n.startswith('SFc')]
    fig, axes = plt.subplots(2, 1, figsize=(11, 5.6), sharex=True)
    lab = {'M0': 'BNF3', 'A': 'BNF3 + A (c-retention)', 'B': 'BNF3 + B (association)'}
    for ax, g in zip(axes, ('herwig', 'sherpa')):
        band(ax)
        for k, m in enumerate(('M0', 'A', 'B')):
            x = d[(d.generator == g) & (d['mode'] == m)].set_index('parameter').reindex(sfc)
            r = np.sqrt(np.mean(x.pull_fit ** 2))
            ax.plot(np.arange(len(sfc)) + (k - 1) * 0.22, x.pull_fit, 'o', ms=5, color=C[k], mec='white', mew=0.8,
                    label=f'{lab[m]}  (RMS {r:.2f})')
        ax.set_title({'herwig': 'Herwig model → Py8 data', 'sherpa': 'corrected Sherpa model → Py8 data'}[g], loc='left', color=INK)
        ax.set_ylabel('SFc pull (fit)'); ax.legend(fontsize=8, ncol=3, loc='upper right'); ax.set_ylim(-5, 5.5)
    axes[1].set_xticks(range(len(sfc)), [n.replace('SFc_pcbt', '') for n in sfc], rotation=60, fontsize=7)
    fig.text(0.01, 0.005, 'Exact RooFit refits of the TREx BNF3 workspaces, except Sherpa + A (projector; the exact '
             '16 Oct TREx R1c fit gives RMS 1.74).', fontsize=7, color=MUTED)
    fig.tight_layout(rect=(0, 0.03, 1, 1)); fig.savefig(OUT / 'ttbar_universal_mode_closure.png', dpi=160); plt.close(fig)


def ttbar_residual():
    v = pd.read_csv(CAMP / 'ttbar/GENERATOR_SYSTEMATIC_VECTORS.csv')
    h = v[v.generator_model == 'herwig'].set_index('parameter'); s = v[v.generator_model == 'sherpa'].set_index('parameter')
    rk = pd.read_csv(CAMP / 'ttbar/GENERATOR_RESIDUAL_RANK.csv').set_index('block')
    amp = pd.read_csv(CAMP / 'ttbar/UNIVERSAL_CONFIG_SCOREBOARD.csv')
    fig, axes = plt.subplots(1, 2, figsize=(10, 3.8))
    ax = axes[0]
    for k, f in enumerate('bc'):
        idx = [n for n in h.index if n.startswith(f'SF{f}')]
        ax.plot(h.loc[idx, 'delta_over_fit_error'], s.loc[idx, 'delta_over_fit_error'], 'o', color=C[k], mec='white',
                label=f'SF{f}')
    ax.axhline(0, color=MUTED, lw=0.8); ax.axvline(0, color=MUTED, lw=0.8)
    ax.set_xlabel('Herwig BNF3 bias (σ_fit)'); ax.set_ylabel('Sherpa BNF3 bias (σ_fit)')
    ax.set_title(f"SF-bias vectors: Fisher cosine {rk.loc['all_b_c', 'cosine_H_S']:+.2f}, "
                 f"mode 1 {rk.loc['all_b_c', 'mode1_fraction']:.0%}", loc='left', color=INK, fontsize=9)
    ax.legend(fontsize=8)
    ax = axes[1]
    ex = amp[amp.method.str.startswith('EXACT') & amp['mode'].isin(['A', 'B']) & amp.theta.notna()]
    lin = pd.read_csv(CAMP / 'ttbar/PHYSICAL_MODE_PROJECTIONS.csv')
    src = lin[lin.candidate == 'BNF3'].set_index('generator')
    labels, fitted, err, source = [], [], [], []
    for m in ('A', 'B'):
        for g in ('herwig', 'sherpa'):
            r = ex[(ex.generator == g) & (ex['mode'] == m)]
            if r.empty:
                r = lin[(lin.generator == g) & (lin.candidate == f'BNF3+{m}')]
                val, e = r[f'amp_{m}'].iloc[0], r[f'amp_err_{m}'].iloc[0]
            else:
                val, e = r.theta.iloc[0], r.theta_error.iloc[0]
            labels.append(f'{m}\n{g}'); fitted.append(val); err.append(e); source.append(src.loc[g, f'source_amp_{m}'])
    x = np.arange(len(labels))
    ax.errorbar(x - 0.12, fitted, yerr=err, fmt='o', color=C[0], label='fitted amplitude', ms=6)
    ax.plot(x + 0.12, source, 'D', color=C[1], label='true generator response (source)', ms=6)
    ax.axhline(0, color=MUTED, lw=0.8)
    ax.set_xticks(x, labels); ax.set_ylabel('log-odds amplitude')
    ax.set_title('Physical W modes: fitted vs actual generator response', loc='left', color=INK, fontsize=9)
    ax.legend(fontsize=8)
    fig.tight_layout(); fig.savefig(OUT / 'ttbar_residual_space_and_modes.png', dpi=160); plt.close(fig)


def wquality():
    t = pd.read_csv(CAMP / 'ttbar/W_QUALITY_DIAGNOSTIC.csv')
    t = t[(t.split == 'hyper') & (t.quantity == 'one_charm') & t.category.isin(['low', 'high'])]
    fig, ax = plt.subplots(figsize=(5, 3.2))
    for k, g in enumerate(('Herwig', 'Sherpa')):
        y = 100 * t[f'{g}_minus_Pythia'].values
        e = 100 * np.hypot(t[f'{g}_err'].values, t['Pythia_err'].values)
        ax.errorbar(np.arange(2) + (k - 0.5) * 0.15, y, yerr=e, fmt='o', color=C[k], label=f'{g} − Pythia', ms=6)
    ax.axhline(0, color=MUTED, lw=0.8)
    ax.set_xticks([0, 1], t.category.map({'low': 'HyPER score < 0.5', 'high': 'HyPER score ≥ 0.5'}))
    ax.set_ylabel('selected one-charm fraction shift [pp]')
    ax.set_title('W-quality split: shift not concentrated at low quality', loc='left', color=INK, fontsize=9)
    ax.legend(fontsize=8); fig.tight_layout(); fig.savefig(OUT / 'ttbar_w_quality.png', dpi=160); plt.close(fig)


if __name__ == '__main__':
    zll_sfl65(); zll_hier3_decomp(); zll_combined(); ttbar_closure(); ttbar_residual(); wquality()
    print('plots written to', OUT)
