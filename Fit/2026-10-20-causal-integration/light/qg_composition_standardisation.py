#!/usr/bin/env python3
"""Common-composition q/g counterfactual for the ttbar <-> Zll light transfer.

For each truth flavour, topology T, generator G, pT x |eta| cell and origin o
(uds-associated, g-associated, other) the six exclusive PCBT probabilities
p_{T,G,o}(j) are rebuilt from primitive weighted yields. The nominal mixture is

    p_{T,G}(j) = sum_o f_{T,G,o} p_{T,G,o}(j)

and the counterfactual uses one common mixture f*_o for all T and G in the cell

    p*_{T,G}(j) = sum_o f*_o p_{T,G,o}(j).

Generator-transfer SFs SF_T = p_{T,alt}/p_{T,Sherpa} and the topology ratio
Q = SF_tt/SF_Z are compared with their standardised values. Reference mixtures:
pooled (mean of the four T,G fractions), ttbar (mean of tt alt/ref) and zll
(mean of Z alt/ref). Errors use the delta method with independent exclusive
interval yields (Sumw2); event-level cross-jet correlations are neglected.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

SOURCE = Path('/data/leet/FF/campaign_outputs/flavour_origin_19_10/results/FULL_FLAVOUR_ORIGIN_SF_TABLE.csv')
HERE = Path(__file__).resolve().parent
WPS = ('100-90', '90-85', '85-77', '77-70', '70-65', '65-0')
ORIGINS = ('quark-associated', 'gluon-associated', 'other-or-unclassified')
COMPARISONS = {
    # name: (ttbar alternative generator, Zll alternative generator); reference is Sherpa for both
    'clean_PP8': ('pp8', 'pp8'),
    'calibration_PP8_vs_MG': ('pp8', 'madgraph'),
}
MIXTURES = ('pooled', 'ttbar', 'zll')


def load(eta_integrated: bool) -> dict:
    d = pd.read_csv(SOURCE, low_memory=False)
    d = d[(d.period == 'Run3') & d.probe_population.isin(['tt_combined', 'zll_leading']) & d.origin.isin(ORIGINS)]
    if eta_integrated:
        d = d.assign(eta_low=0.0, eta_high=2.5)
    keys = ['probe_population', 'generator', 'truth_flavour', 'origin', 'pt_low', 'pt_high', 'eta_low', 'eta_high', 'wp']
    g = d.groupby(keys, as_index=False)[['num_sumw', 'num_sumw2', 'reference_num_sumw', 'reference_num_sumw2']].sum()
    # yields[(pop, gen, flav, pt, eta)] -> dict side -> array[origin, wp] of (sumw, sumw2)
    out = {}
    for (pop, gen, flav, ptl, pth, etl, eth), grp in g.groupby(['probe_population', 'generator', 'truth_flavour', 'pt_low', 'pt_high', 'eta_low', 'eta_high']):
        arr = np.zeros((2, 2, len(ORIGINS), len(WPS)))  # side(alt, ref), moment(w, w2)
        seen = np.zeros((len(ORIGINS), len(WPS)), dtype=int)
        for _, r in grp.iterrows():
            io = ORIGINS.index(r.origin); iw = WPS.index(r.wp)
            seen[io, iw] += 1
            arr[0, 0, io, iw] = r.num_sumw; arr[0, 1, io, iw] = r.num_sumw2
            arr[1, 0, io, iw] = r.reference_num_sumw; arr[1, 1, io, iw] = r.reference_num_sumw2
        if not np.all(seen == 1):
            raise RuntimeError(f'incomplete origin x interval grid: {pop} {gen} {flav} {ptl} {etl}')
        out[(pop, gen, flav, ptl, pth, etl, eth)] = arr
    return out


def mixture_probs(n, v, f):
    """p*(j) = sum_o f_o n_oj/N_o and its delta-method variance; n, v: [origin, wp]."""
    N = n.sum(axis=1)
    if np.any(N <= 0):
        return None, None
    p_o = n / N[:, None]
    p = (f[:, None] * p_o).sum(axis=0)
    var = np.zeros(len(WPS))
    for j in range(len(WPS)):
        # dp_j/dn_ok = f_o (delta_jk - p_oj)/N_o
        grad = f[:, None] * ((np.arange(len(WPS)) == j)[None, :] - p_o[:, [j]]) / N[:, None]
        var[j] = (grad ** 2 * v).sum()
    return p, var


def own_fractions(n):
    N = n.sum(axis=1)
    return N / N.sum()


def analyse(eta_integrated: bool) -> pd.DataFrame:
    y = load(eta_integrated)
    rows = []
    cells = sorted({(k[2], k[3], k[4], k[5], k[6]) for k in y})
    for comp, (tt_alt, z_alt) in COMPARISONS.items():
        for flav, ptl, pth, etl, eth in cells:
            ktt = ('tt_combined', tt_alt, flav, ptl, pth, etl, eth); kz = ('zll_leading', z_alt, flav, ptl, pth, etl, eth)
            if ktt not in y or kz not in y:
                continue
            pops = {('tt', 'alt'): y[ktt][0], ('tt', 'ref'): y[ktt][1], ('Z', 'alt'): y[kz][0], ('Z', 'ref'): y[kz][1]}
            fr = {k: own_fractions(v[0]) for k, v in pops.items()}
            mix = {
                'pooled': np.mean([fr[k] for k in pops], axis=0),
                'ttbar': 0.5 * (fr[('tt', 'alt')] + fr[('tt', 'ref')]),
                'zll': 0.5 * (fr[('Z', 'alt')] + fr[('Z', 'ref')]),
            }
            nominal = {k: mixture_probs(v[0], v[1], fr[k]) for k, v in pops.items()}
            if any(p is None for p, _ in nominal.values()):
                continue
            std = {m: {k: mixture_probs(v[0], v[1], f) for k, v in pops.items()} for m, f in mix.items()}

            def ratio(pp):
                (pa, va), (pr, vr) = pp[('tt', 'alt')], pp[('tt', 'ref')]
                (za, zva), (zr, zvr) = pp[('Z', 'alt')], pp[('Z', 'ref')]
                with np.errstate(divide='ignore', invalid='ignore'):
                    sf_tt = pa / pr; sf_z = za / zr
                    q = sf_tt / sf_z
                    rel = np.sqrt(va / pa ** 2 + vr / pr ** 2 + zva / za ** 2 + zvr / zr ** 2)
                    rel_tt = np.sqrt(va / pa ** 2 + vr / pr ** 2); rel_z = np.sqrt(zva / za ** 2 + zvr / zr ** 2)
                return sf_tt, sf_tt * rel_tt, sf_z, sf_z * rel_z, q, q * rel

            nom = ratio(nominal)
            stds = {m: ratio(std[m]) for m in MIXTURES}
            for j, wp in enumerate(WPS):
                row = {'comparison': comp, 'tt_alt': tt_alt, 'zll_alt': z_alt, 'reference': 'sherpa', 'truth_flavour': flav,
                       'pt_low': ptl, 'pt_high': pth, 'eta_low': etl, 'eta_high': eth, 'pcbt_interval': wp,
                       'eta_integrated': eta_integrated}
                for (t, s), f in fr.items():
                    for io, o in enumerate(ORIGINS):
                        row[f'f_{o.split("-")[0]}_{t}_{s}'] = f[io]
                for m in MIXTURES:
                    for io, o in enumerate(ORIGINS):
                        row[f'fstar_{o.split("-")[0]}_{m}'] = mix[m][io]
                row['p_tt_alt'] = nominal[('tt', 'alt')][0][j]; row['p_tt_ref'] = nominal[('tt', 'ref')][0][j]
                row['p_Z_alt'] = nominal[('Z', 'alt')][0][j]; row['p_Z_ref'] = nominal[('Z', 'ref')][0][j]
                row['sf_tt'], row['sf_tt_err'], row['sf_Z'], row['sf_Z_err'], row['Q'], row['Q_err'] = (x[j] for x in nom)
                for m in MIXTURES:
                    sft, sfte, sfz, sfze, q, qe = (x[j] for x in stds[m])
                    row[f'sf_tt_star_{m}'] = sft; row[f'sf_Z_star_{m}'] = sfz
                    row[f'Q_star_{m}'] = q; row[f'Q_star_err_{m}'] = qe
                    with np.errstate(divide='ignore', invalid='ignore'):
                        row[f'fraction_removed_{m}'] = 1.0 - (q - 1.0) / (row['Q'] - 1.0)
                row['Q_pull'] = (row['Q'] - 1.0) / row['Q_err'] if row['Q_err'] > 0 else np.nan
                rows.append(row)
    return pd.DataFrame(rows)


def summarise(df: pd.DataFrame) -> pd.DataFrame:
    out = []
    for keys, g in df.groupby(['comparison', 'truth_flavour', 'eta_integrated', 'pcbt_interval']):
        g = g[np.isfinite(g.Q) & (g.Q_err > 0) & (g.Q_err < 0.2)]
        if g.empty:
            continue
        w = 1.0 / g.Q_err ** 2
        r = dict(zip(['comparison', 'truth_flavour', 'eta_integrated', 'pcbt_interval'], keys))
        r['n_cells'] = len(g)
        r['chi2_Q'] = float((w * (g.Q - 1) ** 2).sum())
        r['wmean_Qm1_pct'] = float(100 * (w * (g.Q - 1)).sum() / w.sum())
        sig = g[np.abs(g.Q_pull) > 2]
        r['n_cells_Q_gt2sigma'] = len(sig)
        for m in MIXTURES:
            ws = 1.0 / g[f'Q_star_err_{m}'] ** 2
            r[f'chi2_Qstar_{m}'] = float((ws * (g[f'Q_star_{m}'] - 1) ** 2).sum())
            r[f'wmean_Qstarm1_pct_{m}'] = float(100 * (ws * (g[f'Q_star_{m}'] - 1)).sum() / ws.sum())
            # fraction of the nominal squared residual removed, error-weighted with nominal errors
            r[f'sq_residual_removed_{m}'] = float(1 - (w * (g[f'Q_star_{m}'] - 1) ** 2).sum() / (w * (g.Q - 1) ** 2).sum())
            # signed mean-shift removed: projection of (Q - Q*) on (Q - 1)
            num = (w * (g.Q - g[f'Q_star_{m}']) * (g.Q - 1)).sum(); den = (w * (g.Q - 1) ** 2).sum()
            r[f'projected_fraction_removed_{m}'] = float(num / den)
            if len(sig):
                ws2 = 1.0 / sig.Q_err ** 2
                r[f'sq_residual_removed_significant_{m}'] = float(1 - (ws2 * (sig[f'Q_star_{m}'] - 1) ** 2).sum() / (ws2 * (sig.Q - 1) ** 2).sum())
        out.append(r)
    return pd.DataFrame(out)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--output-dir', type=Path, default=HERE / 'results')
    args = ap.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    cells = pd.concat([analyse(False), analyse(True)], ignore_index=True)
    # Self-check: nominal-mixture p reproduces the inclusive primitive efficiency of the source table.
    src = pd.read_csv(SOURCE, low_memory=False)
    src = src[(src.period == 'Run3') & (src.origin == 'inclusive') & src.probe_population.isin(['tt_combined', 'zll_leading'])]
    chk = cells[~cells.eta_integrated].merge(
        src[src.probe_population == 'tt_combined'][['generator', 'truth_flavour', 'pt_low', 'eta_low', 'wp', 'efficiency', 'reference_efficiency']],
        left_on=['tt_alt', 'truth_flavour', 'pt_low', 'eta_low', 'pcbt_interval'], right_on=['generator', 'truth_flavour', 'pt_low', 'eta_low', 'wp'])
    dev = np.nanmax(np.abs(chk.p_tt_alt - chk.efficiency)) if len(chk) else np.inf
    dev_ref = np.nanmax(np.abs(chk.p_tt_ref - chk.reference_efficiency)) if len(chk) else np.inf
    if not (dev < 1e-9 and dev_ref < 1e-9):
        raise RuntimeError(f'nominal mixture does not reproduce inclusive efficiency: {dev}, {dev_ref}')
    cells.to_csv(args.output_dir / 'QG_COMPOSITION_STANDARDISATION.csv', index=False)
    summary = summarise(cells)
    summary.to_csv(args.output_dir / 'QG_COMPOSITION_STANDARDISATION_SUMMARY.csv', index=False)
    print(f'inclusive-efficiency reproduction max deviation alt={dev:.2e} ref={dev_ref:.2e}')
    pd.set_option('display.width', 250)
    cols = ['comparison', 'truth_flavour', 'eta_integrated', 'pcbt_interval', 'n_cells', 'n_cells_Q_gt2sigma', 'chi2_Q', 'wmean_Qm1_pct'] + \
        [f'chi2_Qstar_{m}' for m in MIXTURES] + [f'projected_fraction_removed_{m}' for m in MIXTURES]
    print(summary[summary.truth_flavour == 'light'][cols].round(3).to_string(index=False))


if __name__ == '__main__':
    main()
