#!/usr/bin/env python3
"""Zll CvsLight-child x SV (C x V) response: q/g linearity test and likelihood decomposition.

Inputs are the relineaged Zll fit inputs used by the 18 October C+V oracle (truth-flavour
split Z+jets templates for Sherpa, MadGraph+Pythia8 and Powheg+Pythia8, plus common
nominal backgrounds) and the validated flavour-origin gluon fractions.

1. q/g linearity test (light). If the generator differences in the per-parent C x V
   probability vector v_G were caused by q/g composition with generator-independent
   per-origin responses, then v_G - v_Sh = (f_g^G - f_g^Sh) s for one slope vector s per
   parent, so v_MG - v_Sh = lambda (v_PW - v_Sh) with lambda = df_MG / df_PW.

2. Likelihood decomposition. Each direction replaces the Sherpa per-parent (pT, PCBT
   interval, flavour) C x V distribution of the Z+jets template, preserving the parent total:
     CV      full alternative distribution
     C       alternative child fractions, Sherpa V|C
     VgC     Sherpa child fractions, alternative V|C
     INT     CV - C - VgC
   Directions are projected and profiled in the exact Zll baseline workspaces.
"""
from __future__ import annotations

import argparse
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
FIT = HERE.parents[1]
sys.path.insert(0, str(FIT / '2026-10-18-causal-physics-next/tools'))
sys.path.insert(0, str(HERE.parent / 'tools'))
import analyze_zll_causal_oracles as oracle  # noqa: E402
from linear_projection import LinearFit  # noqa: E402

RUNS = FIT / '2026-10-18-causal-physics-next/runs'
FITS = {'MadGraph': 'zll_causal_sherpa_madgraph_cvslall_hier3_sf65_start_1p0',
        'Powheg': 'zll_causal_sherpa_powheg_cvslall_hier3_sf65_start_1p0'}
ORIGIN_TABLE = Path('/data/leet/FF/campaign_outputs/flavour_origin_19_10/results/FULL_FLAVOUR_ORIGIN_SF_TABLE.csv')
ORIGIN_GEN = {'MadGraph': 'madgraph', 'Powheg': 'pp8'}
INTERVAL = {'100': '100-90', '90': '90-85', '85': '85-77', '77': '77-70', '70': '70-65', '65': '65-0'}
NORMAL_SFL = [f'SFl_pcbt{wp}_{lo}_{hi}' for wp in (90, 85, 77, 70) for lo, hi in oracle.PT_BINS]
HIER3_SFL = [f'SFl_pcbt65_{lo}_{hi}' for lo, hi in oracle.PT_BINS]
FLAV_SAMPLE = {'l': 'light', 'c': 'c', 'b': 'b'}


def sample_name(region, flav, low, high):
    if region.kind == 'normal':
        return f'Zll_{FLAV_SAMPLE[flav]}_jets_pass_pcbt{region.wp}_{low}_{high}_{region.child}'
    return f'Zll_{FLAV_SAMPLE[flav]}_jets_pass_pcbt65_HIER3_{region.child}_{low}_{high}'


def load_templates():
    files = oracle.load_files()
    try:
        oracle.verify_partitions(files)
        T = {}; B = {}
        for flav in oracle.FLAVOURS:
            for low, high in oracle.PT_BINS:
                for region in oracle.REGIONS:
                    key = (flav, low, high, region)
                    for gen, sample in oracle.PRIMARY.items():
                        T[(gen,) + key] = oracle.read_hist(files[sample], oracle.hist_path(region, flav, low, high), f'{sample}/{key}')
                    bv = np.zeros(3); bw = np.zeros(3)
                    for sample in oracle.COMMON:
                        v, w = oracle.read_hist(files[sample], oracle.hist_path(region, flav, low, high), f'{sample}/{key}')
                        bv += v; bw += w
                    B[key] = (bv, bw)
    finally:
        for f in files.values():
            f.Close()
    return T, B


def parents():
    out = {}
    for flav in oracle.FLAVOURS:
        for low, high in oracle.PT_BINS:
            for region in oracle.REGIONS:
                out.setdefault((flav, low, high, region.kind, region.wp), []).append(region)
    return out


def cat_vector(T, gen, flav, low, high, regions):
    v = np.concatenate([T[(gen, flav, low, high, r)][0] for r in regions])
    w2 = np.concatenate([T[(gen, flav, low, high, r)][1] for r in regions])
    return v, w2


def prob_cov(v, w2):
    W = v.sum(); p = v / W; S2 = w2.sum()
    cov = (np.diag(w2) - np.outer(p, w2) - np.outer(w2, p) + np.outer(p, p) * S2) / W ** 2
    return p, cov


def gluon_fractions():
    d = pd.read_csv(ORIGIN_TABLE, low_memory=False)
    d = d[(d.period == 'Run3') & (d.probe_population == 'zll_leading') & (d.truth_flavour == 'light')
          & d.origin.isin(['quark-associated', 'gluon-associated', 'other-or-unclassified'])]
    g = d.groupby(['generator', 'origin', 'pt_low', 'wp'])[['num_sumw', 'reference_num_sumw']].sum().reset_index()
    out = {}
    for (gen, ptl, wp), x in g.groupby(['generator', 'pt_low', 'wp']):
        tot = x.num_sumw.sum(); rtot = x.reference_num_sumw.sum()
        fg = x[x.origin == 'gluon-associated'].num_sumw.sum() / tot
        rfg = x[x.origin == 'gluon-associated'].reference_num_sumw.sum() / rtot
        out[(gen, int(ptl), wp)] = fg
        out[('sherpa', int(ptl), wp)] = rfg
    return out


def linearity_test(T):
    fg = gluon_fractions()
    rows = []
    for (flav, low, high, kind, wp), regions in parents().items():
        if flav != 'l':
            continue
        pS, cS = prob_cov(*cat_vector(T, 'Sherpa', flav, low, high, regions))
        pM, cM = prob_cov(*cat_vector(T, 'MadGraph', flav, low, high, regions))
        pP, cP = prob_cov(*cat_vector(T, 'Powheg', flav, low, high, regions))
        interval = INTERVAL[wp]
        fS = fg[('sherpa', low, interval)]; fM = fg[('madgraph', low, interval)]; fP = fg[('pp8', low, interval)]
        lam = (fM - fS) / (fP - fS)
        dM = pM - pS; dP = pP - pS
        # drop one category (probabilities sum to one) to make covariances invertible
        k = slice(0, len(pS) - 1)
        r = (pM - lam * pP - (1 - lam) * pS)[k]
        C = (cM + lam ** 2 * cP + (1 - lam) ** 2 * cS)[k, k]
        chi2_h0 = float(r @ np.linalg.solve(C, r))
        CdM = (cM + cS)[k, k]; CdP = (cP + cS)[k, k]
        chi2_mg = float(dM[k] @ np.linalg.solve(CdM, dM[k])); chi2_pw = float(dP[k] @ np.linalg.solve(CdP, dP[k]))
        # cosine of MG and PW movements in a common (pooled-error) metric
        Cp = 0.5 * (CdM + CdP)
        ip = lambda a, b: float(a[k] @ np.linalg.solve(Cp, b[k]))
        cos = ip(dM, dP) / math.sqrt(ip(dM, dM) * ip(dP, dP)) if ip(dM, dM) > 0 and ip(dP, dP) > 0 else float('nan')
        proj = ip(dM, dP) / ip(dP, dP) if ip(dP, dP) > 0 else float('nan')
        dPM = pP - pM
        chi2_pm = float(dPM[k] @ np.linalg.solve((cP + cM)[k, k], dPM[k]))
        # implied per-origin slope if all of PW-Sherpa were composition: positivity check
        s = dP / (fP - fS)
        pq = pS - fS * s; pg = pq + s
        rows.append({'pt_low': low, 'pt_high': high, 'parent': f'{kind}:{interval}', 'n_categories': len(pS),
                     'fg_sherpa': fS, 'fg_madgraph': fM, 'fg_powheg': fP, 'lambda_pred': lam,
                     'chi2_MG_vs_Sh': chi2_mg, 'chi2_PW_vs_Sh': chi2_pw, 'chi2_PW_vs_MG': chi2_pm, 'ndf': len(pS) - 1,
                     'cos_dMG_dPW': cos, 'proj_dMG_on_dPW': proj, 'chi2_H0_composition_only': chi2_h0,
                     'implied_min_P_quark': float(pq.min()), 'implied_min_P_gluon': float(pg.min()), 'implied_max_P_gluon': float(pg.max()),
                     'max_abs_dMG': float(np.abs(dM).max()), 'max_abs_dPW': float(np.abs(dP).max()), 'max_abs_dPW_minus_dMG': float(np.abs(dPM).max())})
    return pd.DataFrame(rows)


def direction_vectors(T, alt, flavours=('l',), mode='CV', alt_mix=None):
    """Absolute Z+jets template change per (flav, low, high, region) for one direction."""
    out = {}
    for (flav, low, high, kind, wp), regions in parents().items():
        if flav not in flavours:
            continue
        vS, _ = cat_vector(T, 'Sherpa', flav, low, high, regions)
        vA, _ = cat_vector(T, alt, flav, low, high, regions)
        nC = len(regions); N = vS.sum()
        pS = (vS / N).reshape(nC, 3); pA = (vA / vA.sum()).reshape(nC, 3)
        cS = pS.sum(axis=1); cA = pA.sum(axis=1)
        vgcS = np.divide(pS, cS[:, None], out=np.zeros_like(pS), where=cS[:, None] > 0)
        vgcA = np.divide(pA, cA[:, None], out=np.zeros_like(pA), where=cA[:, None] > 0)
        if mode == 'CV':
            pN = pA
        elif mode == 'C':
            pN = cA[:, None] * vgcS
        elif mode == 'VgC':
            pN = cS[:, None] * vgcA
        elif mode == 'INT':
            pN = pA - (cA[:, None] * vgcS - pS) - (cS[:, None] * vgcA - pS)
        else:
            raise ValueError(mode)
        delta = (pN - pS) * N
        for i, r in enumerate(regions):
            out[(flav, low, high, r)] = delta[i]
    return out


def relative_changes(L, T, B, deltas):
    rel = {}
    for (flav, low, high, region), d in deltas.items():
        nominal = T[('Sherpa', flav, low, high, region)][0] + B[(flav, low, high, region)][0]
        sample = sample_name(region, flav, low, high)
        ch = [c for c in L.channels if sample in L.samples[c]]
        if len(ch) != 1:
            raise RuntimeError(f'sample {sample} found in {len(ch)} channels')
        with np.errstate(divide='ignore', invalid='ignore'):
            r = np.where(nominal != 0, d / nominal, 0.0)
        if np.any((nominal == 0) & (d != 0)):
            raise RuntimeError(f'direction has support where nominal is empty: {sample}')
        rel[(ch[0], sample)] = r
    return L.delta_mu(rel)


def closure(L, truth, gen, dtheta, cov):
    idx = [L.params.index(n) for n in NORMAL_SFL]
    vals = L.fit_values[idx] + dtheta[idx]
    errs = np.sqrt(np.diag(cov)[idx])
    t = np.array([truth[(gen, int(n.split('_')[2]), int(n.split('_')[3]), 'l', n.split('_')[1][4:])] for n in NORMAL_SFL])
    pulls = (vals - t) / errs
    return float(np.sqrt(np.mean(pulls ** 2))), pulls, errs


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--output-dir', type=Path, default=HERE / 'results')
    args = ap.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    T, B = load_templates()
    lin = linearity_test(T)
    lin.to_csv(args.output_dir / 'ZLL_QG_LINEARITY_TEST.csv', index=False)
    truth = oracle.load_direct_truth()
    rows = []; geom = []; vecs = {}
    for fitgen, fit_id in FITS.items():
        job = f'SIM_CAL_GN2v01_PCBT_HyPER_{fit_id}'
        base = RUNS / fit_id / 'trex' / job
        L = LinearFit(base / 'RooStats' / f'{job}_combined_{job}_model.root', base / 'Fits' / f'{job}.root')
        if L.fit_status != 0 or L.cov_qual != 3:
            raise RuntimeError(f'{fitgen} baseline unhealthy')
        idx = [L.params.index(n) for n in NORMAL_SFL]
        base_err = np.sqrt(np.diag(L.covariance()))[idx]
        rms0, pulls0, _ = closure(L, truth, fitgen, np.zeros(len(L.params)), L.covariance())
        rows.append({'fit_generator': fitgen, 'candidate': 'baseline', 'sfl_normal_rms': rms0,
                     'worst_pull': float(pulls0[np.argmax(np.abs(pulls0))]), 'worst_param': NORMAL_SFL[int(np.argmax(np.abs(pulls0)))]})
        dirs = {}
        for src in ('MadGraph', 'Powheg'):
            for mode in ('CV', 'C', 'VgC', 'INT'):
                dirs[f'{mode}[{src}]'] = relative_changes(L, T, B, direction_vectors(T, src, ('l', 'c', 'b'), mode))
            dirs[f'CVlight[{src}]'] = relative_changes(L, T, B, direction_vectors(T, src, ('l',), 'CV'))
            dirs[f'CVc[{src}]'] = relative_changes(L, T, B, direction_vectors(T, src, ('c',), 'CV'))
            dirs[f'CVb[{src}]'] = relative_changes(L, T, B, direction_vectors(T, src, ('b',), 'CV'))
            dirs[f'Cc[{src}]'] = relative_changes(L, T, B, direction_vectors(T, src, ('c',), 'C'))
            dirs[f'VgCc[{src}]'] = relative_changes(L, T, B, direction_vectors(T, src, ('c',), 'VgC'))
            dirs[f'Cl[{src}]'] = relative_changes(L, T, B, direction_vectors(T, src, ('l',), 'C'))
            dirs[f'VgCl[{src}]'] = relative_changes(L, T, B, direction_vectors(T, src, ('l',), 'VgC'))
        dirs['CV[PW-MG]'] = dirs['CV[Powheg]'] - dirs['CV[MadGraph]']
        dirs['CVc[PW-MG]'] = dirs['CVc[Powheg]'] - dirs['CVc[MadGraph]']
        dirs['CVc[mean]'] = 0.5 * (dirs['CVc[Powheg]'] + dirs['CVc[MadGraph]'])
        dirs['CV[mean]'] = 0.5 * (dirs['CV[Powheg]'] + dirs['CV[MadGraph]'])
        cands = {
            'fixed CV[own] (oracle, alpha=1)': None,
            'CV[own] free': ([f'CV[{fitgen}]'], [0]), 'CVlight[own] free': ([f'CVlight[{fitgen}]'], [0]),
            'C[own] free': ([f'C[{fitgen}]'], [0]), 'VgC[own] free': ([f'VgC[{fitgen}]'], [0]), 'INT[own] free': ([f'INT[{fitgen}]'], [0]),
            'C+VgC[own] free': ([f'C[{fitgen}]', f'VgC[{fitgen}]'], [0, 0]),
            'C+VgC+INT[own] free': ([f'C[{fitgen}]', f'VgC[{fitgen}]', f'INT[{fitgen}]'], [0, 0, 0]),
            'CVc[own] free': ([f'CVc[{fitgen}]'], [0]), 'CVb[own] free': ([f'CVb[{fitgen}]'], [0]),
            'CVlight+CVc[own] free': ([f'CVlight[{fitgen}]', f'CVc[{fitgen}]'], [0, 0]),
            'Cc+VgCc[own] free': ([f'Cc[{fitgen}]', f'VgCc[{fitgen}]'], [0, 0]),
            'Cc[own] free': ([f'Cc[{fitgen}]'], [0]), 'VgCc[own] free': ([f'VgCc[{fitgen}]'], [0]),
            'Cl+VgCl[own] free': ([f'Cl[{fitgen}]', f'VgCl[{fitgen}]'], [0, 0]),
            'CVc[MadGraph] free': (['CVc[MadGraph]'], [0]), 'CVc[Powheg] free': (['CVc[Powheg]'], [0]),
            'CV[MadGraph] free': (['CV[MadGraph]'], [0]), 'CV[Powheg] free': (['CV[Powheg]'], [0]),
            'CV[mean] free (common mode)': (['CV[mean]'], [0]),
            'CV[mean]+CV[PW-MG] free': (['CV[mean]', 'CV[PW-MG]'], [0, 0]),
            'CVc[mean] free': (['CVc[mean]'], [0]),
            'CVc[mean]+CVc[PW-MG] free': (['CVc[mean]', 'CVc[PW-MG]'], [0, 0]),
        }
        for cname, spec in cands.items():
            if spec is None:
                d = dirs[f'CV[{fitgen}]']
                dtheta = L.project(d)
                rms, pulls, _ = closure(L, truth, fitgen, dtheta, L.covariance())
                rows.append({'fit_generator': fitgen, 'candidate': cname, 'sfl_normal_rms': rms,
                             'worst_pull': float(pulls[np.argmax(np.abs(pulls))]), 'worst_param': NORMAL_SFL[int(np.argmax(np.abs(pulls)))]})
                vecs[(fitgen, cname)] = dtheta[idx]
                continue
            names, prior = spec
            D = np.column_stack([dirs[n] for n in names])
            dtheta, alpha, cov = L.profile(D, prior)
            rms, pulls, errs = closure(L, truth, fitgen, dtheta, cov)
            n = len(L.params)
            row = {'fit_generator': fitgen, 'candidate': cname, 'sfl_normal_rms': rms,
                   'worst_pull': float(pulls[np.argmax(np.abs(pulls))]), 'worst_param': NORMAL_SFL[int(np.argmax(np.abs(pulls)))],
                   'max_sfl_error_ratio': float((errs / base_err).max()), 'median_sfl_error_ratio': float(np.median(errs / base_err))}
            for k, nm in enumerate(names):
                a = n + k
                corr = cov[a, idx] / np.sqrt(cov[a, a] * np.diag(cov)[idx])
                row[f'alpha_{k}'] = f'{nm}={alpha[k]:.3f}+-{math.sqrt(cov[a, a]):.3f}'
                row[f'maxcorr_{k}'] = float(corr[np.argmax(np.abs(corr))])
            rows.append(row)
            vecs[(fitgen, cname)] = dtheta[idx]
        perp = {k: L.likelihood_direction(v) for k, v in dirs.items()}
        for k in dirs:
            raw = L.w_inner(dirs[k], dirs[k]); p = L.w_inner(perp[k], perp[k])
            geom.append({'fit_generator': fitgen, 'a': k, 'b': '(self)', 'fisher_norm_raw': math.sqrt(raw), 'fisher_norm_unabsorbed': math.sqrt(p),
                         'fraction_absorbed': 1 - p / raw if raw > 0 else float('nan')})
        names = list(dirs)
        for i, a in enumerate(names):
            for b in names[i + 1:]:
                na, nb = L.w_inner(perp[a], perp[a]), L.w_inner(perp[b], perp[b])
                geom.append({'fit_generator': fitgen, 'a': a, 'b': b, 'likelihood_cosine': L.w_inner(perp[a], perp[b]) / math.sqrt(na * nb)})
        for k in ('C', 'VgC', 'INT', 'CV'):
            for src in ('MadGraph', 'Powheg'):
                vecs[(fitgen, f'unit:{k}[{src}]')] = L.project(dirs[f'{k}[{src}]'])[idx]
    pd.DataFrame(rows).to_csv(args.output_dir / 'ZLL_CV_MODE_DECOMPOSITION.csv', index=False)
    pd.DataFrame(geom).to_csv(args.output_dir / 'ZLL_CV_DIRECTION_GEOMETRY.csv', index=False)
    pd.DataFrame({f'{a}|{b}': v for (a, b), v in vecs.items()}, index=NORMAL_SFL).to_csv(args.output_dir / 'ZLL_SFL_SHIFT_VECTORS.csv')
    pd.set_option('display.width', 250); pd.set_option('display.max_colwidth', 60)
    print(lin.round(3).to_string(index=False))
    print(pd.DataFrame(rows).round(3).to_string(index=False))


if __name__ == '__main__':
    main()
