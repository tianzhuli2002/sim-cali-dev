#!/usr/bin/env python3
"""Exact M-mixture / within-M decomposition of the selected W-pair flavour composition.

For each reconstructed (W1, W2) pT cell and ordered pair-flavour category k:

  P_A(k) - P_P(k) = sum_m [f_A(m) - f_P(m)] P_P(k|m)     (M-mixture, Pythia response)
                  + sum_m f_A(m) [P_A(k|m) - P_P(k|m)]   (within-M, alternative weights)

and the reverse ordering (mixture with alternative response, within-M with Pythia
weights). The Shapley average of the two orderings is reported as the primary split.
M has four explicit states (2W, 1W, 0W, unknown). The within-M term is further split by
the replacement category r of the selected legs (what replaced a missing hard-W daughter):

  P(k|m) = sum_r P(r|m) P(k|m,r)

Inputs are the full-pass W_ROLE_SOURCE_<generator>.csv tables (MC23E).
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
CELLS = [('20_40', '20_40'), ('40_60', '20_40'), ('40_60', '40_60'), ('60_140', '20_40'), ('60_140', '40_60'),
         ('60_140', '60_140'), ('140_400', '20_40'), ('140_400', '40_60'), ('140_400', '60_140'), ('140_400', '140_400')]
PAIRS = ['ll', 'lc', 'lb', 'cl', 'cc', 'cb', 'bl', 'bc', 'bb']
STATES = ['2W', '1W', '0W', 'unknown']
W_ROLES = {'Wd', 'Wu', 'Ws', 'Wc', 'Wb'}


def replacement(role1, role2):
    def c(r):
        return 'W' if r in W_ROLES else r
    a, b = sorted((c(role1), c(role2)))
    return f'{a}+{b}'


def load(gen):
    d = pd.read_csv(HERE / 'source' / f'W_ROLE_SOURCE_{gen}.csv')
    d = d[d.pair.isin(PAIRS)]
    d['cell'] = list(zip(d.W1_pt, d.W2_pt))
    d = d[d.cell.isin(CELLS)]
    d['repl'] = [replacement(a, b) for a, b in zip(d.role1, d.role2)]
    return d


def prop_var(sw_k, sw2_k, sw_tot, sw2_tot):
    p = sw_k / sw_tot
    return ((1 - p) ** 2 * sw2_k + p ** 2 * (sw2_tot - sw2_k)) / sw_tot ** 2


def decompose(P, A, alt_name):
    rows = []
    for cell in CELLS:
        p = P[P.cell == cell]; a = A[A.cell == cell]
        tp, ta = p.sumw.sum(), a.sumw.sum()
        tp2, ta2 = p.sumw2.sum(), a.sumw2.sum()
        fP = {m: p[p.M == m].sumw.sum() / tp for m in STATES}
        fA = {m: a[a.M == m].sumw.sum() / ta for m in STATES}
        cond = {}
        for g, frame in (('P', p), ('A', a)):
            for m in STATES:
                fm = frame[frame.M == m]; tot = fm.sumw.sum()
                for k in PAIRS:
                    cond[(g, m, k)] = fm[fm.pair == k].sumw.sum() / tot if tot > 0 else 0.0
        for k in PAIRS:
            PP = p[p.pair == k].sumw.sum() / tp; PA = a[a.pair == k].sumw.sum() / ta
            vP = prop_var(p[p.pair == k].sumw.sum(), p[p.pair == k].sumw2.sum(), tp, tp2)
            vA = prop_var(a[a.pair == k].sumw.sum(), a[a.pair == k].sumw2.sum(), ta, ta2)
            mix1 = sum((fA[m] - fP[m]) * cond[('P', m, k)] for m in STATES)
            within1 = sum(fA[m] * (cond[('A', m, k)] - cond[('P', m, k)]) for m in STATES)
            mix2 = sum((fA[m] - fP[m]) * cond[('A', m, k)] for m in STATES)
            within2 = sum(fP[m] * (cond[('A', m, k)] - cond[('P', m, k)]) for m in STATES)
            row = {'alternative': alt_name, 'W1_pt': cell[0], 'W2_pt': cell[1], 'pair': k,
                   'P_pythia': PP, 'P_alt': PA, 'delta': PA - PP, 'delta_err': np.sqrt(vP + vA),
                   'mix_pythia_response': mix1, 'within_alt_weights': within1,
                   'mix_alt_response': mix2, 'within_pythia_weights': within2,
                   'mix_shapley': 0.5 * (mix1 + mix2), 'within_shapley': 0.5 * (within1 + within2),
                   'closure': PA - PP - mix1 - within1}
            for m in STATES:
                row[f'f_pythia_{m}'] = fP[m]; row[f'f_alt_{m}'] = fA[m]
                row[f'P_pythia_k_given_{m}'] = cond[('P', m, k)]; row[f'P_alt_k_given_{m}'] = cond[('A', m, k)]
                row[f'within_contrib_{m}'] = 0.5 * (fA[m] + fP[m]) * (cond[('A', m, k)] - cond[('P', m, k)])
            rows.append(row)
    return pd.DataFrame(rows)


def replacement_split(P, A, alt_name):
    """Within-M term per state split into replacement-mixture and fixed-replacement response."""
    rows = []
    for cell in CELLS:
        p = P[P.cell == cell]; a = A[A.cell == cell]
        for m in ('1W', '0W', '2W', 'unknown'):
            pm = p[p.M == m]; am = a[a.M == m]
            tp, ta = pm.sumw.sum(), am.sumw.sum()
            if tp <= 0 or ta <= 0:
                continue
            reps = sorted(set(pm.repl) | set(am.repl))
            rP = {r: pm[pm.repl == r].sumw.sum() / tp for r in reps}
            rA = {r: am[am.repl == r].sumw.sum() / ta for r in reps}

            def ck(frame, r, k):
                t = frame[frame.repl == r].sumw.sum()
                return frame[(frame.repl == r) & (frame.pair == k)].sumw.sum() / t if t > 0 else 0.0
            for k in PAIRS:
                d = am[am.pair == k].sumw.sum() / ta - pm[pm.pair == k].sumw.sum() / tp
                rmix = sum((rA[r] - rP[r]) * 0.5 * (ck(pm, r, k) + ck(am, r, k)) for r in reps)
                rresp = sum(0.5 * (rA[r] + rP[r]) * (ck(am, r, k) - ck(pm, r, k)) for r in reps)
                row = {'alternative': alt_name, 'W1_pt': cell[0], 'W2_pt': cell[1], 'M': m, 'pair': k,
                       'delta_P_k_given_M': d, 'replacement_mixture': rmix, 'response_at_fixed_replacement': rresp}
                for r in reps:
                    row[f'P_pythia_repl_{r}'] = rP[r]; row[f'P_alt_repl_{r}'] = rA[r]
                rows.append(row)
    return pd.DataFrame(rows)


def daughter_label_map(frames):
    """Hard-W daughter identity versus HadronConeExcl jet flavour of the same leg."""
    rows = []
    for gen, d in frames.items():
        for leg, role, pos in (('W1', 'role1', 0), ('W2', 'role2', 1)):
            x = d[d[role].isin(['Wd', 'Wu', 'Ws', 'Wc', 'Wb'])]
            fl = x.pair.str[pos]
            pt = x[f'{leg}_pt']
            for (r, f, ptb), w in x.groupby([x[role], fl, pt]).sumw.sum().items():
                rows.append({'generator': gen, 'leg': leg, 'daughter': r, 'jet_label': f, 'pt': ptb, 'sumw': w})
    t = pd.DataFrame(rows).groupby(['generator', 'daughter', 'jet_label', 'pt'], as_index=False).sumw.sum()
    t['fraction'] = t.sumw / t.groupby(['generator', 'daughter', 'pt']).sumw.transform('sum')
    return t


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--alternatives', nargs='+', default=['HerwigSL', 'SherpaSL'])
    ap.add_argument('--output-dir', type=Path, default=HERE / 'results')
    args = ap.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    frames = {'PythiaSL': load('PythiaSL')}
    for g in args.alternatives:
        frames[g] = load(g)
    dec = pd.concat([decompose(frames['PythiaSL'], frames[g], g) for g in args.alternatives], ignore_index=True)
    if dec.closure.abs().max() > 1e-12:
        raise RuntimeError(f'decomposition does not close: {dec.closure.abs().max()}')
    dec.to_csv(args.output_dir / 'W_MIXTURE_WITHINM_DECOMPOSITION.csv', index=False)
    rep = pd.concat([replacement_split(frames['PythiaSL'], frames[g], g) for g in args.alternatives], ignore_index=True)
    rep.to_csv(args.output_dir / 'W_WITHINM_REPLACEMENT_SPLIT.csv', index=False)
    lab = daughter_label_map(frames)
    lab.to_csv(args.output_dir / 'W_HARD_DAUGHTER_LABEL_MAP.csv', index=False)
    # Global M fractions (all selected pairs, valid cells) for provenance
    glob = []
    for g, d in frames.items():
        t = d.sumw.sum()
        glob.append({'generator': g, **{m: d[d.M == m].sumw.sum() / t for m in STATES}})
    pd.DataFrame(glob).to_csv(args.output_dir / 'W_M_FRACTIONS_FIT_CELLS.csv', index=False)
    pd.set_option('display.width', 250)
    s = dec[dec.pair.isin(['ll', 'lc', 'cl'])].copy()
    oc = s[s.pair.isin(['lc', 'cl'])].groupby(['alternative', 'W1_pt', 'W2_pt'])[['delta', 'mix_shapley', 'within_shapley', 'mix_pythia_response', 'within_alt_weights']].sum()
    print('one-charm (lc+cl) fraction change, percentage points')
    print((100 * oc).round(2).to_string())
    print(pd.DataFrame(glob).round(4).to_string(index=False))


if __name__ == '__main__':
    main()
