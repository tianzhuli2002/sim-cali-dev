#!/usr/bin/env python3
"""Linearised screen of the Zll final-model choices (projector, not exact).

Model columns added to the exact standalone workspaces (Sherpa model + C×V):
  bCV65[src]   parent-preserving b child×SV logit response in the 65-0 (HIER3)
               interval only, endpoint = generator `src` (one N(0,1) mode)
  bCVall[src]  same, all six PCBT intervals
  cCV65[src]   the charm analogue in HIER3 (the support the existing C×V lacks)

SFl 65-0 treatments: A free, B fixed at 1, C Gaussian around 1 (width s),
D neighbour-tied log SFl65 - log SFl70 ~ N(0, s).

b/c context: `oracle` (SFb/SFc fixed at generator truth, as in the exact
standalone fits) or `ttprior` (all 40 Z SFb/SFc released with Gaussian priors
at truth and the ttbar-only Sherpa-closure errors, emulating the combined fit).

Linearised: one Newton step from the exact optimum. Truth for SFl65 is the
exclusive 65-0 interval (the NormFactor's own definition).
"""
from __future__ import annotations

import itertools
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'tools'))
import zcommon as zc  # noqa: E402

OUT = zc.CAMPAIGN / 'zll'
TT_FIT_TXT = Path('/data/leet/FF/campaign_outputs/sim_cali_reference_2026_10_20/tt_sh_bnf3/trex/'
                  'SIM_CAL_GN2v01_PCBT_HyPER_tt_sh_bnf3/Fits/SIM_CAL_GN2v01_PCBT_HyPER_tt_sh_bnf3.txt')
SF_RE = re.compile(r'^SF([bcl])_pcbt(\d+)_(\d+)_(\d+)$')
BC_SF = [f'SF{f}_pcbt{wp}_{lo}_{hi}' for f in 'bc' for wp in zc.WPS for lo, hi in zc.PT_BINS]
SFL = [f'SFl_pcbt{wp}_{lo}_{hi}' for wp in zc.WPS for lo, hi in zc.PT_BINS]


def tt_errors():
    out = {}
    for line in TT_FIT_TXT.read_text().splitlines():
        parts = line.split()
        if parts and parts[0] in BC_SF:
            out[parts[0]] = float(parts[2])
    missing = set(BC_SF) - set(out)
    if missing:
        raise RuntimeError(f'ttbar fit lacks errors for {sorted(missing)}')
    return out


def response_direction(lf, T, B, flav, src, regions_by_parent):
    """dmu/dbeta for a parent-preserving child×SV endpoint equal to `src` shapes (Sherpa parent total)."""
    rel = {}
    for (low, high), regions in regions_by_parent:
        vs = np.concatenate([T[('Sherpa', flav, low, high, r)][0] for r in regions])
        vp = np.concatenate([T[(src, flav, low, high, r)][0] for r in regions])
        if vs.sum() <= 0 or vp.sum() <= 0:
            raise RuntimeError(f'non-positive parent {flav} {low}-{high}')
        delta = vs.sum() * vp / vp.sum() - vs
        for i, r in enumerate(regions):
            ch = zc.channel(r, low, high)
            sample = zc.cva.sample_name(r, flav, low, high)
            nom = T[('Sherpa', flav, low, high, r)][0] + B[(flav, low, high, r)][0]
            d = delta[i * 3:(i + 1) * 3]
            ratio = np.zeros(3)
            for k in range(3):
                if nom[k] == 0:
                    if d[k] != 0:
                        raise RuntimeError(f'response on empty nominal {ch}/{sample}/{k}')
                    continue
                ratio[k] = d[k] / nom[k]
            rel[(ch, sample)] = ratio
    return lf.delta_mu(rel)


def parents_for(kind):
    out = []
    for low, high in zc.PT_BINS:
        if kind in ('hier3', 'all'):
            out.append(((low, high), zc.HIER3))
        if kind == 'all':
            for wp in ('100', '90', '85', '77', '70'):
                out.append(((low, high), [r for r in zc.NORMAL if r.wp == wp]))
    return out


class Screen:
    def __init__(self, gen, T, B):
        self.gen = gen
        ws, fr = zc.exact_paths(gen)
        self.lf = zc.ReleasedFit(ws, fr, release=BC_SF)
        lf = self.lf
        self.J = lf.jacobian()
        self.W = 1.0 / np.clip(lf.mu, 1e-12, None)
        self.K = lf.constraint_curvature()
        centre = np.array([1.0 if p.startswith('gamma_') else 0.0 for p in lf.params])
        self.theta0 = np.array([v.getVal() for v in lf.vars])
        self.g0 = lf.score() - self.K * (self.theta0 - centre)
        self.truth = {}
        for p in lf.params:
            m = SF_RE.match(p)
            if m:
                f, wp, lo, hi = m.groups()
                self.truth[p] = zc.direct_truth(T, B, gen, f, wp, int(lo), int(hi))
        self.T, self.B = T, B
        self.n_float = len(lf.params) - len(BC_SF)

    def solve(self, columns, context, sfl65, width, tt_err):
        lf = self.lf
        npar = len(lf.params)
        active = list(range(self.n_float))
        if context == 'ttprior':
            active += [lf.params.index(p) for p in BC_SF]
        names = [lf.params[i] for i in active] + [f'beta_{c}' for c in columns]
        m = len(columns)
        D = np.column_stack([self.cols[c] for c in columns]) if m else np.zeros((lf.nbins, 0))
        Ja = np.hstack([self.J[:, active], D])
        F = Ja.T @ (self.W[:, None] * Ja)
        F[np.arange(len(active)), np.arange(len(active))] += self.K[active]
        F[len(active):, len(active):] += np.eye(m)          # N(0,1) response modes
        g = np.concatenate([self.g0[active], D.T @ (self.W * (lf.data - lf.mu))])
        pos = {n: i for i, n in enumerate(names)}
        if context == 'ttprior':
            for p in BC_SF:
                i = pos[p]
                F[i, i] += 1.0 / tt_err[p] ** 2
                g[i] -= (self.theta0[lf.params.index(p)] - self.truth[p]) / tt_err[p] ** 2
        for lo, hi in zc.PT_BINS:
            i65 = pos[f'SFl_pcbt65_{lo}_{hi}']
            v65 = self.theta0[lf.params.index(f'SFl_pcbt65_{lo}_{hi}')]
            if sfl65 == 'B':
                P = 1e8; F[i65, i65] += P; g[i65] -= P * (v65 - 1.0)
            elif sfl65 == 'C':
                # log SF ~ N(0, s): curvature 1/(s*SF)^2 and gradient log(SF)/(s^2 SF) at SF
                F[i65, i65] += 1.0 / (width * v65) ** 2; g[i65] -= np.log(v65) / (width ** 2 * v65)
            elif sfl65 == 'D':
                i70 = pos[f'SFl_pcbt70_{lo}_{hi}']
                v70 = self.theta0[lf.params.index(f'SFl_pcbt70_{lo}_{hi}')]
                a = np.zeros(len(names)); a[i65] = 1.0 / v65; a[i70] = -1.0 / v70
                F += np.outer(a, a) / width ** 2
                g -= a * np.log(v65 / v70) / width ** 2
        C = np.linalg.inv(F)
        step = C @ g
        new = {}
        for i, n in enumerate(names):
            base = self.theta0[lf.params.index(n)] if n in lf.params else 0.0
            new[n] = (base + step[i], np.sqrt(C[i, i]))
        corr = C / np.sqrt(np.outer(np.diag(C), np.diag(C)))
        return new, names, corr

    def build_columns(self):
        self.cols = {}
        for flav, kind, src in itertools.product(('b',), ('hier3', 'all'), ('Powheg', 'MadGraph')):
            self.cols[f'{flav}CV{"65" if kind == "hier3" else "all"}_{src}'] = response_direction(
                self.lf, self.T, self.B, flav, src, parents_for(kind))
        for src in ('Powheg', 'MadGraph'):
            self.cols[f'cCV65_{src}'] = response_direction(self.lf, self.T, self.B, 'c', src, parents_for('hier3'))


def score(scr, new, names, corr, base_err, tag):
    rows = []
    out = dict(tag)
    pulls_l_normal, pulls_l65, pulls_c, pulls_b = [], [], [], []
    for p in SFL + BC_SF:
        if p not in new:
            continue
        v, e = new[p]
        pull = (v - scr.truth[p]) / e
        rows.append({**tag, 'parameter': p, 'value': v, 'error': e, 'truth': scr.truth[p], 'pull_fit': pull,
                     'error_ratio': e / base_err[p] if p in base_err else np.nan})
        if p.startswith('SFl_pcbt65'):
            pulls_l65.append(pull)
        elif p.startswith('SFl'):
            pulls_l_normal.append(pull)
        elif p.startswith('SFc'):
            pulls_c.append(pull)
        else:
            pulls_b.append(pull)
    rms = lambda x: float(np.sqrt(np.mean(np.square(x)))) if x else np.nan  # noqa: E731
    out.update({'rms_l_normal16': rms(pulls_l_normal), 'rms_l65': rms(pulls_l65),
                'rms_l_all20': rms(pulls_l_normal + pulls_l65), 'rms_c': rms(pulls_c), 'rms_b': rms(pulls_b),
                'worst_l': max(pulls_l_normal + pulls_l65, key=abs),
                'c65_60_140_pull': next((r['pull_fit'] for r in rows if r['parameter'] == 'SFc_pcbt65_60_140'), np.nan),
                'median_err_ratio_l': float(np.median([r['error_ratio'] for r in rows if r['parameter'].startswith('SFl')])),
                'max_err_ratio_l': float(np.max([r['error_ratio'] for r in rows if r['parameter'].startswith('SFl')]))})
    for n in names:
        if n.startswith('beta_'):
            out[n] = f'{new[n][0]:+.3f}±{new[n][1]:.3f}'
            i = names.index(n)
            sf_idx = [k for k, m in enumerate(names) if m.startswith('SF')]
            out[f'maxcorr_{n}'] = float(np.max(np.abs(corr[i, sf_idx])))
    return out, rows


MODELS = {
    'M0': [],
    'M0+cCV65': ['cCV65_{src}'],
    'M0+bCV65': ['bCV65_{src}'],
    'M0+bCVall': ['bCVall_{src}'],
    'M0+bCV65+cCV65': ['bCV65_{src}', 'cCV65_{src}'],
}


def main():
    T, B = zc.load_templates()
    tt_err = tt_errors()
    summary, coords = [], []
    for gen in ('Powheg', 'MadGraph'):
        scr = Screen(gen, T, B)
        scr.build_columns()
        other = 'MadGraph' if gen == 'Powheg' else 'Powheg'
        for context in ('oracle', 'ttprior'):
            base, bnames, _ = scr.solve([], context, 'A', None, tt_err)
            base_err = {p: base[p][1] for p in base if p.startswith('SF')}
            for (mname, cols), src in itertools.product(MODELS.items(), (gen, other)):
                if not cols and src != gen:
                    continue
                columns = [c.format(src=src) for c in cols]
                for sfl65, width in (('A', None), ('B', None), ('C', 0.1), ('C', 0.2), ('C', 0.3), ('D', 0.1), ('D', 0.2)):
                    new, names, corr = scr.solve(columns, context, sfl65, width, tt_err)
                    tag = {'generator': gen, 'context': context, 'model': mname,
                           'source': src if cols else '', 'loo': (src != gen) if cols else '',
                           'sfl65': sfl65, 'width': width}
                    s, r = score(scr, new, names, corr, base_err, tag)
                    summary.append(s); coords.extend(r)
    S = pd.DataFrame(summary)
    S.to_csv(OUT / 'ZLL_LINEAR_SCREEN.csv', index=False)
    pd.DataFrame(coords).to_csv(OUT / 'ZLL_LINEAR_SCREEN_COORDINATES.csv', index=False)
    pd.set_option('display.width', 250); pd.set_option('display.max_columns', 30)
    cols = ['generator', 'context', 'model', 'source', 'sfl65', 'width', 'rms_l_normal16', 'rms_l65', 'rms_l_all20',
            'rms_c', 'rms_b', 'c65_60_140_pull', 'worst_l', 'max_err_ratio_l']
    print(S[S.sfl65 == 'A'][cols + [c for c in S.columns if c.startswith('beta_')]].round(3).to_string(index=False))


if __name__ == '__main__':
    main()
