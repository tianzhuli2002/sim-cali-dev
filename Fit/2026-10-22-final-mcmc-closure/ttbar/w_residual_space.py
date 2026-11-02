#!/usr/bin/env python3
"""ttbar generator residual space after BNF3 and physical W-response modes (linearised).

Baselines (exact BNF3 workspaces; alternative generator is the nominal model, Powheg+Py8
is the pseudo-data):
  H : tt_hw_bnf3   (Herwig model -> Pythia data)
  S : tt_sh_bnf3   (corrected Sherpa SL + fixed Py8 DL model -> Pythia data)

1. Residual rank. The closure-relevant generator residual after every existing
   freedom is profiled is the SF bias Δs_g = ŝ_g - s_truth,g, whose likelihood
   weight is the Schur-complement Fisher S_g = (C_ss)^-1: Δsᵀ S Δs is the χ² cost of
   forcing SFs to truth. Gram matrix G_ij = Δs_iᵀ M Δs_j, M = (S_H + S_S)/2.
2. Physical modes, one global log-odds amplitude each, built on each model's own
   templates, uniform over SV bins (composition level), parent totals preserved:
     A  c_ret : selected one-charm (lc+cl) <-> zero-charm (ll) within each W-pT cell
                (identical to the exact global R1c)
     B  assoc : truth-matched 2W <-> non-2W selected pair within each W-pT cell, each
                class keeping the model generator's own P(pair | M); PCBT and SV given the
                pair flavour stay nominal (association changes which flavour is selected,
                not the tagging response). Source: W_ROLE_SOURCE_<gen>SL tables.
     Bfine      same with P(pair, PCBT1, PCBT2 | M): retained only as a diagnostic, the
                small Sherpa-SL source makes it MC-stat dominated (|r| up to 9).
3. Candidates BNF3, +A, +B, +A+B (and free1c for reference) scored on both generators.

Outputs: ttbar/GENERATOR_RESIDUAL_RANK.csv, ttbar/PHYSICAL_MODE_PROJECTIONS.csv,
ttbar/PHYSICAL_MODE_COORDINATES.csv, ttbar/MODE_SOURCE_AMPLITUDES.csv
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
FIT = HERE.parents[1]
sys.path.insert(0, str(FIT / '2026-10-20-causal-integration/tools'))
sys.path.insert(0, str(FIT / '2026-10-22-architecture-audit/t0'))
from linear_projection import LinearFit  # noqa: E402
import ttbar_closure as tc  # noqa: E402
from truth_compatibility import load_tt  # noqa: E402

REF = Path('/data/leet/FF/campaign_outputs/sim_cali_reference_2026_10_20')
K1 = Path('/home/leet/FF/campaign_outputs/sim_cali_fit_1_10/2026-10-07-fit-convergence/'
          'corrected_sherpa_recovered_2026_10_15/fit/K1_CORRECTED_SHERPA_SL_FIXED_PPDL/trex')
SOURCE = FIT / '2026-10-20-causal-integration/w/source'
SAMPLE = re.compile(r'^(?P<ppdl>fixed_ppdl__)?clenh_PCBT(?P<a>\d+)_PCBT(?P<b>\d+)(?:_GN2(?:ge|lt)6)?_'
                    r'(?P<pair>ll|lc|cl|cc|lb|bl|cb|bc|bb)_(?P<c1>\d+)_(?P<c2>\d+)$')
PCBT = {'100_90': '100', '90_85': '90', '85_77': '85', '77_70': '77', '70_65': '70', '65_0': '65'}
CELL = {'20_40': '2040', '40_60': '4060', '60_140': '60140', '140_400': '140400'}
SF = tc.SF_NAMES


def baselines():
    hw = REF / 'tt_hw_bnf3/trex/SIM_CAL_GN2v01_PCBT_HyPER_tt_hw_bnf3'
    job_h = 'SIM_CAL_GN2v01_PCBT_HyPER_tt_hw_bnf3'
    job_s = 'SIM_CAL_GN2v01_PCBT_HyPER_K1_CORRECTED_SHERPA_SL_FIXED_PPDL'
    LH = LinearFit(hw / 'RooStats' / f'{job_h}_combined_{job_h}_model.root', hw / 'Fits' / f'{job_h}.root')
    LS = LinearFit(K1 / job_s / 'RooStats' / f'{job_s}_combined_{job_s}_model.root', K1 / job_s / 'Fits' / f'{job_s}.root')
    for L in (LH, LS):
        if L.fit_status != 0 or L.cov_qual != 3:
            raise RuntimeError(f'unhealthy baseline {L.fit_path}')
    return {'herwig': LH, 'sherpa': LS}


def w_samples(L):
    for ch in L.channels:
        for i, s in enumerate(L.samples[ch]):
            m = SAMPLE.match(s)
            if m and not m['ppdl']:
                yield ch, s, i, m


def mode_A(L):
    rel, f = mode_A_relative(L)
    return L.delta_mu(rel), f


def mode_A_relative(L):
    tot = {}
    for ch, s, i, m in w_samples(L):
        if m['pair'] in ('ll', 'lc', 'cl'):
            y = L.mu_samples[ch][i].sum()
            t = tot.setdefault((m['c1'], m['c2']), [0.0, 0.0])
            t[0] += y if m['pair'] != 'll' else 0.0
            t[1] += y
    f = {k: v[0] / v[1] for k, v in tot.items()}
    rel = {}
    for ch, s, i, m in w_samples(L):
        if m['pair'] in ('lc', 'cl'):
            rel[(ch, s)] = 1.0 - f[(m['c1'], m['c2'])]
        elif m['pair'] == 'll':
            rel[(ch, s)] = -f[(m['c1'], m['c2'])]
    return rel, f


def source_table(gen):
    d = pd.read_csv(SOURCE / f'W_ROLE_SOURCE_{gen}SL.csv')
    # W legs above 400 GeV are outside every fitted W-probe cell.
    d = d[(d.W1_pt != 'ge400') & (d.W2_pt != 'ge400')].copy()
    unknown = set(d.W1_pt) | set(d.W2_pt) | set(d.W1_pcbt) | set(d.W2_pcbt)
    unknown -= set(CELL) | set(PCBT)
    if unknown:
        raise RuntimeError(f'{gen}: unmapped source labels {unknown}')
    d['x'] = list(zip(d.pair, d.W1_pcbt.map(PCBT), d.W2_pcbt.map(PCBT)))
    d['cell'] = list(zip(d.W1_pt.map(CELL), d.W2_pt.map(CELL)))
    d['is2W'] = d.M == '2W'
    return d


def mode_B(L, src, granularity='pair'):
    rel, f2 = mode_B_relative(L, src, granularity)
    return L.delta_mu(rel), f2


def mode_B_relative(L, src, granularity='pair'):
    if granularity not in ('pair', 'fine'):
        raise ValueError(granularity)
    src = src.copy()
    if granularity == 'pair':
        src['x'] = src.pair
    sums = {}
    for (cell, is2, x), w in src.groupby(['cell', 'is2W', 'x']).sumw.sum().items():
        sums.setdefault(cell, {True: {}, False: {}})[is2][x] = w
    rel = {}
    f2 = {}
    for cell, by in sums.items():
        n2, nn = sum(by[True].values()), sum(by[False].values())
        if n2 <= 0 or nn <= 0:
            raise RuntimeError(f'empty M class in cell {cell}')
        f = n2 / (n2 + nn)
        f2[cell] = f
        p2 = {x: w / n2 for x, w in by[True].items()}
        pn = {x: w / nn for x, w in by[False].items()}
        p = {x: (by[True].get(x, 0.0) + by[False].get(x, 0.0)) / (n2 + nn) for x in set(by[True]) | set(by[False])}
        for ch, s, i, m in w_samples(L):
            if (m['c1'], m['c2']) != cell:
                continue
            x = m['pair'] if granularity == 'pair' else (m['pair'], m['a'], m['b'])
            px = p.get(x, 0.0)
            if px <= 0:
                continue
            rel[(ch, s)] = f * (1 - f) * (p2.get(x, 0.0) - pn.get(x, 0.0)) / px
    return rel, f2


def logit(p):
    return np.log(p / (1 - p))


def source_amplitudes(srcs):
    """Pythia-minus-model log-odds per cell, the amplitude each mode should take if physical."""
    rows = []
    py = srcs['Pythia']
    for gen in ('Herwig', 'Sherpa'):
        alt = srcs[gen]
        for cell in sorted(py.cell.unique()):
            a, b = py[py.cell == cell], alt[alt.cell == cell]
            def onec(d):
                s = d.groupby('pair').sumw.sum()
                return (s.get('lc', 0) + s.get('cl', 0)) / (s.get('lc', 0) + s.get('cl', 0) + s.get('ll', 0))
            def two(d):
                return d[d.is2W].sumw.sum() / d.sumw.sum()
            rows.append({'model': gen, 'cell': '_'.join(cell), 'weight': b.sumw.sum(),
                         'A_source_logodds': logit(onec(a)) - logit(onec(b)),
                         'B_source_logodds': logit(two(a)) - logit(two(b))})
    df = pd.DataFrame(rows)
    out = []
    for gen, g in df.groupby('model'):
        w = g.weight / g.weight.sum()
        out.append({'model': gen, 'cell': 'weighted_mean', 'weight': g.weight.sum(),
                    'A_source_logodds': float((w * g.A_source_logodds).sum()),
                    'B_source_logodds': float((w * g.B_source_logodds).sum())})
    return pd.concat([df, pd.DataFrame(out)])


def schur(L):
    idx = [L.params.index(n) for n in SF]
    C = L.covariance()[np.ix_(idx, idx)]
    return idx, C, np.linalg.inv(C)


def solve(L, D, prior):
    if D is None:
        n = len(L.params)
        return np.zeros(n), np.zeros(0), L.covariance()
    return L.profile(D, prior)


def score(L, truth, idx, base_err, dtheta, cov, names_extra):
    vals = L.fit_values[idx] + dtheta[idx]
    errs = np.sqrt(np.diag(cov)[idx])
    t = np.array([truth[n][0] for n in SF]); te = np.array([truth[n][1] for n in SF])
    pf = (vals - t) / errs
    pi = (vals - t) / np.hypot(errs, te)
    isb = np.array([n.startswith('SFb') for n in SF])
    rms = lambda x: float(np.sqrt(np.mean(x ** 2)))  # noqa: E731
    ratio = errs / base_err
    n = len(L.params)
    out = {'sfb_rms_fit': rms(pf[isb]), 'sfc_rms_fit': rms(pf[~isb]), 'sfb_rms_indep': rms(pi[isb]),
           'sfc_rms_indep': rms(pi[~isb]), 'worst_pull_fit': float(pf[np.argmax(np.abs(pf))]),
           'worst_parameter': SF[int(np.argmax(np.abs(pf)))],
           'median_err_ratio': float(np.median(ratio)), 'max_err_ratio': float(ratio.max()),
           'max_err_ratio_parameter': SF[int(np.argmax(ratio))]}
    Csf = cov[np.ix_(idx, idx)]
    out['bias_chi2_fraction'] = float(((vals - t) @ np.linalg.solve(Csf, vals - t)))
    for k, name in enumerate(names_extra):
        a = n + k
        row = cov[a, idx] / np.sqrt(cov[a, a] * np.diag(Csf))
        j = int(np.argmax(np.abs(row)))
        out[f'max_corr_{name}'] = float(row[j]); out[f'max_corr_param_{name}'] = SF[j]
    return out, pf, pi, vals


def main():
    L = baselines()
    tt = load_tt()
    truth = {g: {n: tt[g][n] for n in SF} for g in ('herwig', 'sherpa')}
    for g in L:  # truth source consistency with the 20 Oct scorer
        old = tc.truth(g)
        dev = max(abs(old[n] - truth[g][n][0]) for n in SF)
        if dev > 5e-3:
            raise RuntimeError(f'{g}: truth tables disagree by {dev}')
    srcs = {g: source_table(g) for g in ('Pythia', 'Herwig', 'Sherpa')}
    amp = source_amplitudes(srcs)
    amp.to_csv(HERE / 'MODE_SOURCE_AMPLITUDES.csv', index=False)

    # 1. residual rank in SF-bias space
    bias, S = {}, {}
    for g, Lg in L.items():
        idx, C, Sg = schur(Lg)
        bias[g] = Lg.fit_values[idx] - np.array([truth[g][n][0] for n in SF])
        S[g] = Sg
    M = 0.5 * (S['herwig'] + S['sherpa'])
    rank_rows = []
    for label, sel in (('all_b_c', slice(None)), ('b_only', slice(0, 20)), ('c_only', slice(20, 40))):
        Ms = M[sel, sel]
        dh, ds = bias['herwig'][sel], bias['sherpa'][sel]
        G = np.array([[dh @ Ms @ dh, dh @ Ms @ ds], [ds @ Ms @ dh, ds @ Ms @ ds]])
        ev = np.sort(np.linalg.eigvalsh(G))[::-1]
        rank_rows.append({'block': label, 'chi2_herwig': G[0, 0], 'chi2_sherpa': G[1, 1],
                          'cosine_H_S': G[0, 1] / np.sqrt(G[0, 0] * G[1, 1]),
                          'mode1_fraction': ev[0] / ev.sum(), 'mode2_fraction': ev[1] / ev.sum()})
    pd.DataFrame(rank_rows).to_csv(HERE / 'GENERATOR_RESIDUAL_RANK.csv', index=False)
    print(pd.DataFrame(rank_rows).round(3).to_string(index=False))

    # 2-3. physical modes and candidates
    rows, coords = [], []
    gen_src = {'herwig': 'Herwig', 'sherpa': 'Sherpa'}
    for g, Lg in L.items():
        idx, C, _ = schur(Lg)
        base_err = np.sqrt(np.diag(C))
        DA, fA = mode_A(Lg)
        DB, fB = mode_B(Lg, srcs[gen_src[g]], 'pair')
        DBf, _ = mode_B(Lg, srcs[gen_src[g]], 'fine')
        free1c = []
        for cell in ('2040', '4060', '60140', '140400'):
            rel = {(ch, s): 1.0 for ch, s, i, m in w_samples(Lg)
                   if (m['pair'] == 'lc' and m['c2'] == cell) or (m['pair'] == 'cl' and m['c1'] == cell)}
            free1c.append(Lg.delta_mu(rel))
        cands = {'BNF3': (None, [], []), 'BNF3+A': (DA[:, None], [0.0], ['A']),
                 'BNF3+B': (DB[:, None], [0.0], ['B']),
                 'BNF3+A+B': (np.column_stack([DA, DB]), [0.0, 0.0], ['A', 'B']),
                 'BNF3+Bfine (diagnostic)': (DBf[:, None], [0.0], ['B']),
                 'BNF3+free1c': (np.column_stack(free1c), [0.0] * 4, [f'f1c{k}' for k in range(4)])}
        src_amp = amp[(amp.model == gen_src[g]) & (amp.cell == 'weighted_mean')].iloc[0]
        for cname, (D, prior, names) in cands.items():
            dtheta, alpha, cov = solve(Lg, D, prior)
            s, pf, pi, vals = score(Lg, truth[g], idx, base_err, dtheta, cov, names)
            row = {'generator': g, 'candidate': cname, **s}
            for k, nm in enumerate(names):
                row[f'amp_{nm}'] = float(alpha[k]); row[f'amp_err_{nm}'] = float(np.sqrt(cov[len(Lg.params) + k, len(Lg.params) + k]))
            row['source_amp_A'] = src_amp.A_source_logodds; row['source_amp_B'] = src_amp.B_source_logodds
            rows.append(row)
            for n, v, a, b in zip(SF, vals, pf, pi):
                coords.append({'generator': g, 'candidate': cname, 'parameter': n, 'value': v,
                               'truth': truth[g][n][0], 'pull_fit': a, 'pull_indep': b})
        # source-fixed amplitudes (mode at its generator-predicted size, no fit freedom)
        for nm, D, a0 in (('A', DA, src_amp.A_source_logodds), ('B', DB, src_amp.B_source_logodds)):
            dth = Lg.project(D * a0)
            s, pf, pi, vals = score(Lg, truth[g], idx, base_err, dth, Lg.covariance(), [])
            rows.append({'generator': g, 'candidate': f'BNF3+{nm} fixed at source amplitude', **s,
                         f'amp_{nm}': a0})
    R = pd.DataFrame(rows)
    R.to_csv(HERE / 'PHYSICAL_MODE_PROJECTIONS.csv', index=False)
    pd.DataFrame(coords).to_csv(HERE / 'PHYSICAL_MODE_COORDINATES.csv', index=False)
    pd.set_option('display.width', 250); pd.set_option('display.max_columns', 30)
    cols = ['generator', 'candidate', 'sfb_rms_fit', 'sfc_rms_fit', 'sfb_rms_indep', 'sfc_rms_indep', 'worst_pull_fit',
            'worst_parameter', 'max_err_ratio', 'bias_chi2_fraction', 'amp_A', 'amp_err_A', 'amp_B', 'amp_err_B',
            'max_corr_A', 'max_corr_B', 'source_amp_A', 'source_amp_B']
    print(R[[c for c in cols if c in R]].round(3).to_string(index=False))


if __name__ == '__main__':
    main()
