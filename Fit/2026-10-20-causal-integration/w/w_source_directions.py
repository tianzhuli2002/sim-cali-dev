#!/usr/bin/env python3
"""Project the source-level M-mixture and within-M composition changes into the ttbar likelihood.

From W_MIXTURE_WITHINM_DECOMPOSITION.csv (Herwig vs Pythia, MC23E), per (W1, W2) cell and
ordered pair k, the Herwig -> Pythia composition change is split exactly into

  P_P - P_H = [P_H^mix - P_H] + [P_P - P_H^mix],  P_H^mix = sum_m f_P(m) P_H(k|m)

and each part is applied as a relative change of the Herwig W-probe templates of that
(cell, pair), uniformly over tag state and SV state (composition only, epsilon-neutral).
Alpha = 1 is the full source-predicted change. Compared with the template-level W-B
composition part, R1c and free1c on the BNF3 (and BNF2) Herwig baselines.
"""
from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / 'tools'))
import w_likelihood_directions as wl  # noqa: E402
import ttbar_closure as tc  # noqa: E402

CELL = {'20_40': '2040', '40_60': '4060', '60_140': '60140', '140_400': '140400'}


def source_relative(dec):
    out = {}
    h = dec[dec.alternative == 'HerwigSL']
    for _, r in h.iterrows():
        if r.P_alt <= 0:
            continue
        key = (r.pair, CELL[r.W1_pt], CELL[r.W2_pt])
        mix = -r.mix_alt_response / r.P_alt
        within = -r.within_pythia_weights / r.P_alt
        out[key] = {'M_mix': mix, 'within_M': within, 'actual_source': (r.P_pythia - r.P_alt) / r.P_alt}
    return out


def main():
    dec = pd.read_csv(HERE / 'results' / 'W_MIXTURE_WITHINM_DECOMPOSITION.csv')
    rel_src = source_relative(dec)
    sv = wl.read_sv_templates()
    truth = tc.truth('herwig'); sf = tc.SF_NAMES
    rows = []; geom = []; vecs = {}
    for bname in ('bnf3', 'bnf2'):
        L = wl.baseline(bname)
        dirs = wl.directions(L, sv)
        for comp in ('M_mix', 'within_M', 'actual_source'):
            rel = {}
            for ch, s, m in wl.w_samples(L):
                v = rel_src.get((m['pair'], m['c1'], m['c2']))
                if v is not None:
                    rel[(ch, s)] = v[comp]
            dirs[comp] = L.delta_mu(rel)
        idx = [L.params.index(s) for s in sf]
        base_err = np.sqrt(np.diag(L.covariance()))[idx]
        for cname, names, prior in (
                ('M_mix free', ['M_mix'], [0]), ('within_M free', ['within_M'], [0]),
                ('actual_source free', ['actual_source'], [0]), ('M_mix+within_M free', ['M_mix', 'within_M'], [0, 0]),
                ('actual_source+WB_shape free', ['actual_source', 'WB_shape'], [0, 0]),
                ('WB_comp free', ['WB_comp'], [0]), ('R1c free', ['R1c'], [0]), ('WB free', ['WB'], [0])):
            r = wl.profiled(L, dirs, names, prior, truth, sf, base_err)
            row = {'baseline': bname, 'candidate': cname, 'sfb_rms': r['sfb_rms'], 'sfc_rms': r['sfc_rms'], 'combined_rms': r['combined_rms'],
                   'worst_pull': r['worst_pull'], 'pull_SFc85_20_40': r['pull_SFc85_20_40'], 'pull_SFc90_20_40': r['pull_SFc90_20_40'],
                   'max_sf_error_ratio': r['max_sf_error_ratio'], 'median_sf_error_ratio': r['median_sf_error_ratio']}
            for k, n in enumerate(names):
                row[f'alpha_{n}'] = float(r['alpha'][k]); row[f'alpha_err_{n}'] = float(r['alpha_error'][k]); row[f'maxcorr_{n}'] = r['max_corr'][k][0]
            rows.append(row)
        for comp in ('M_mix', 'within_M', 'actual_source', 'WB_comp', 'WB', 'R1c', 'free1c_c20_40'):
            dtheta = L.project(dirs[comp])
            vecs[f'{bname}|fixed_alpha1:{comp}'] = dtheta[idx]
            vals = L.fit_values[idx] + dtheta[idx]
            p = (vals - np.array([truth[n] for n in sf])) / base_err
            rows.append({'baseline': bname, 'candidate': f'{comp} fixed alpha=1', 'sfc_rms': float(np.sqrt(np.mean(p[20:] ** 2))),
                         'sfb_rms': float(np.sqrt(np.mean(p[:20] ** 2))), 'combined_rms': float(np.sqrt(np.mean(p ** 2))),
                         'pull_SFc85_20_40': float(p[sf.index('SFc_pcbt85_20_40')]), 'pull_SFc90_20_40': float(p[sf.index('SFc_pcbt90_20_40')])})
        perp = {k: L.likelihood_direction(dirs[k]) for k in ('M_mix', 'within_M', 'actual_source', 'WB_comp', 'WB_shape', 'WB', 'R1c', 'free1c_c20_40', 'free1c_c40_60', 'BKG_LOSS')}
        names = list(perp)
        for i, a in enumerate(names):
            for b in names[i + 1:]:
                na, nb = L.w_inner(perp[a], perp[a]), L.w_inner(perp[b], perp[b])
                geom.append({'baseline': bname, 'direction_a': a, 'direction_b': b, 'likelihood_cosine': L.w_inner(perp[a], perp[b]) / math.sqrt(na * nb)})
        # raw (unprojected) data-space cosine as well, W metric
        for i, a in enumerate(names):
            for b in names[i + 1:]:
                da, db = dirs[a], dirs[b]
                geom.append({'baseline': bname, 'direction_a': a, 'direction_b': b,
                             'raw_cosine': L.w_inner(da, db) / math.sqrt(L.w_inner(da, da) * L.w_inner(db, db))})
        # SF-space cosine with the SF covariance metric for unit responses
        Csf = L.covariance()[np.ix_(idx, idx)]; Ci = np.linalg.inv(Csf)
        for i, a in enumerate(names):
            for b in names[i + 1:]:
                va, vb = L.project(dirs[a])[idx], L.project(dirs[b])[idx]
                den = math.sqrt((va @ Ci @ va) * (vb @ Ci @ vb))
                geom.append({'baseline': bname, 'direction_a': a, 'direction_b': b, 'sf_space_cosine': (va @ Ci @ vb) / den if den > 0 else float('nan')})
    out = HERE / 'results'
    pd.DataFrame(rows).to_csv(out / 'W_SOURCE_DIRECTION_PROFILE.csv', index=False)
    pd.DataFrame(geom).to_csv(out / 'W_DIRECTION_ALIGNMENT.csv', index=False)
    pd.DataFrame(vecs, index=sf).to_csv(out / 'W_SOURCE_SF_SHIFT_VECTORS.csv')
    pd.set_option('display.width', 250); pd.set_option('display.max_columns', 30)
    print(pd.DataFrame(rows).round(3).to_string(index=False))
    g = pd.DataFrame(geom); g = g[g.baseline == 'bnf3']
    for c in ('likelihood_cosine', 'sf_space_cosine', 'raw_cosine'):
        print(c); print(g.dropna(subset=[c]).pivot(index='direction_a', columns='direction_b', values=c).round(2).to_string())


if __name__ == '__main__':
    main()
