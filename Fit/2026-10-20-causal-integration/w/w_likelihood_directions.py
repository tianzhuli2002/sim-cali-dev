#!/usr/bin/env python3
"""Herwig W-probe candidate directions projected into the exact ttbar likelihood.

Directions (relative template changes on W-probe pair samples, evaluated at the
fitted normalisations of the chosen baseline):

  free1c_c<pt>   one-charm (lc+cl) samples x (1+eps), by charm-leg pT cell (4 free NFs)
  R1c            total-preserving one-charm odds: one-charm (1-f_k), ll -f_k per W-pT cell
  WB             intended conditional-SV (W-B) endpoint: ttbar W-B oracle - ttbar nominal
  WB_comp        composition part of WB: (cell, pair) total ratio applied to nominal ttbar shape
  WB_shape       WB - WB_comp (tag-state x SV redistribution at fixed (cell, pair) total)
  BKG_LOSS       artefact of the retained tt_hw_sv candidate: minus the non-ttbar component
                 of every ll/lc/cl template (its Up and Down endpoints omitted four HistoFiles)

Outputs: per-direction profiled closure (linearised), SF shift vectors, likelihood-direction
cosines and the validation of the projector against the exact free1c, R1c and tt_hw_sv fits.
"""
from __future__ import annotations

import argparse
import json
import math
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import ROOT

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'tools'))
from linear_projection import LinearFit  # noqa: E402
import ttbar_closure as tc  # noqa: E402

ROOT.gErrorIgnoreLevel = ROOT.kError
D16 = Path('/data/leet/FF/campaign_outputs/sim_cali_fit_16_10')
BASELINES = {
    'bnf2': ('ttbar_herwig_pythia_alt', 'SIM_CAL_GN2v01_PCBT_HyPER_ttbar_herwig_pythia_alt'),
    'bnf3': ('ttbar_herwig_pythia_bnf3_lcl_bridge', 'SIM_CAL_GN2v01_PCBT_HyPER_ttbar_herwig_pythia_bnf3_lcl_bridge'),
}
SV_DIR = D16 / 'ttbar_herwig_pythia_bnf2_lcl_wconditional_msv_common_support_exact/trex/SIM_CAL_GN2v01_PCBT_HyPER_ttbar_herwig_pythia_alt'
SV_SYST = 'W_CONDITIONAL_MSV_RESPONSE_COMMON_SUPPORT'
R1C_CONFIG = D16 / 'ttbar_herwig_pythia_alt_r1c/trex/configs/config_SIM_CAL_GN2v01_PCBT_HyPER_ttbar_herwig_pythia_alt_r1c.config'
EXACT = {
    'free1c': D16 / 'ttbar_herwig_pythia_alt_1c/trex/SIM_CAL_GN2v01_PCBT_HyPER_ttbar_herwig_pythia_alt_1c/Fits/SIM_CAL_GN2v01_PCBT_HyPER_ttbar_herwig_pythia_alt_1c.root',
    'R1c': D16 / 'ttbar_herwig_pythia_alt_r1c/trex/SIM_CAL_GN2v01_PCBT_HyPER_ttbar_herwig_pythia_alt_r1c/Fits/SIM_CAL_GN2v01_PCBT_HyPER_ttbar_herwig_pythia_alt_r1c.root',
    'sv_as_built': SV_DIR / 'Fits/SIM_CAL_GN2v01_PCBT_HyPER_ttbar_herwig_pythia_alt.root',
}
SAMPLE = re.compile(r'clenh_(?P<tag>.+)_(?P<pair>ll|lc|cl|cc|lb|bl|cb|bc|bb)_(?P<c1>\d+)_(?P<c2>\d+)$')
PT_CELL = {'2040': '20_40', '4060': '40_60', '60140': '60_140', '140400': '140_400'}


def baseline(name):
    d, job = BASELINES[name]
    base = D16 / d / 'trex' / job
    return LinearFit(base / 'RooStats' / f'{job}_combined_{job}_model.root', base / 'Fits' / f'{job}.root')


def read_sv_templates():
    """Nominal, Up and Down TREx templates (fit binning) of every W sample carrying the SV systematic."""
    out = {}
    for path in sorted((SV_DIR / 'Histograms').glob('*CL_ENHANCED*_histos.root')):
        f = ROOT.TFile.Open(str(path))
        region = path.name.split('_HyPER_ttbar_herwig_pythia_alt_')[1].removesuffix('_histos.root')
        for key in f.GetListOfKeys():
            n = key.GetName()
            if not n.endswith(f'_{SV_SYST}_Up'):
                continue
            sample = n[len(region) + 1:-len(f'_{SV_SYST}_Up')]
            arr = lambda h: np.array([h.GetBinContent(i) for i in range(1, h.GetNbinsX() + 1)])
            nom = arr(f.Get(f'{region}_{sample}')); up = arr(f.Get(n)); down = arr(f.Get(f'{region}_{sample}_{SV_SYST}_Down'))
            out[(region, sample)] = (nom, up, down)
        f.Close()
    if not out:
        raise RuntimeError('no SV templates found')
    return out


def r1c_fractions():
    text = R1C_CONFIG.read_text()
    out = {}
    for m in re.finditer(r'NormFactor: R1cDenominator_lead(\d+)_(\d+)_sub(\d+)_(\d+)\n(?:  .*\n)*?  Expression: 1/\(1-\(([0-9.eE+-]+)\)\+Ratio_W_1c\*\(([0-9.eE+-]+)\)\)', text):
        a, b, c, d, f1, f2 = m.groups()
        if f1 != f2:
            raise RuntimeError('inconsistent R1c fraction')
        out[(f'{a}{b}', f'{c}{d}')] = float(f1)
    if len(out) != 10:
        raise RuntimeError(f'expected 10 R1c cells, found {len(out)}')
    return out


def w_samples(L):
    for ch in L.channels:
        for s in L.samples[ch]:
            m = SAMPLE.match(s)
            if m:
                yield ch, s, m


def directions(L, sv):
    dirs = {}
    # free1c by charm-leg pT cell
    for cell in ('2040', '4060', '60140', '140400'):
        rel = {}
        for ch, s, m in w_samples(L):
            if (m['pair'] == 'lc' and m['c2'] == cell) or (m['pair'] == 'cl' and m['c1'] == cell):
                rel[(ch, s)] = 1.0
        dirs[f'free1c_c{PT_CELL[cell]}'] = L.delta_mu(rel)
    # R1c, total preserving
    fr = r1c_fractions(); rel = {}
    for ch, s, m in w_samples(L):
        f = fr.get((m['c1'], m['c2']))
        if f is None:
            continue
        if m['pair'] in ('lc', 'cl'):
            rel[(ch, s)] = 1.0 - f
        elif m['pair'] == 'll':
            rel[(ch, s)] = -f
    dirs['R1c'] = L.delta_mu(rel)
    # W-B oracle and artefact from the retained candidate templates
    groups = {}
    for (ch, s), (nom, up, down) in sv.items():
        m = SAMPLE.match(s)
        groups.setdefault((m['pair'], m['c1'], m['c2']), []).append((ch, s))
    wb, comp, shape, bkg = {}, {}, {}, {}
    for key, members in groups.items():
        up_tot = sum(sv[k][1].sum() for k in members); down_tot = sum(sv[k][2].sum() for k in members)
        ratio = up_tot / down_tot if down_tot > 0 else 1.0
        for k in members:
            nom, up, down = sv[k]
            with np.errstate(divide='ignore', invalid='ignore'):
                safe = np.where(nom != 0, nom, np.inf)
                wb[k] = (up - down) / safe
                comp[k] = (ratio - 1.0) * down / safe
                shape[k] = wb[k] - comp[k]
                bkg[k] = -(nom - down) / safe
    for name, rel in (('WB', wb), ('WB_comp', comp), ('WB_shape', shape), ('BKG_LOSS', bkg)):
        dirs[name] = L.delta_mu(rel)
    return dirs


def closure_from(L, dtheta, cov_sf, truth, sf_names):
    idx = [L.params.index(n) for n in sf_names]
    vals = L.fit_values[idx] + dtheta[idx]
    errs = np.sqrt(np.diag(cov_sf))
    pulls = (vals - np.array([truth[n] for n in sf_names])) / errs
    b = pulls[[i for i, n in enumerate(sf_names) if n.startswith('SFb')]]
    c = pulls[[i for i, n in enumerate(sf_names) if n.startswith('SFc')]]
    rms = lambda x: float(np.sqrt(np.mean(x ** 2)))
    return {'sfb_rms': rms(b), 'sfc_rms': rms(c), 'combined_rms': rms(pulls), 'worst_pull': float(pulls[np.argmax(np.abs(pulls))]),
            'worst_pull_parameter': sf_names[int(np.argmax(np.abs(pulls)))], 'pull_SFc85_20_40': float(pulls[sf_names.index('SFc_pcbt85_20_40')]),
            'pull_SFc90_20_40': float(pulls[sf_names.index('SFc_pcbt90_20_40')]), 'values': vals, 'errors': errs, 'pulls': pulls}


def profiled(L, dirs, names, prior, truth, sf_names, base_err):
    D = np.column_stack([dirs[n] for n in names])
    dtheta, alpha, cov = L.profile(D, prior)
    n = len(L.params); idx = [L.params.index(s) for s in sf_names]
    cov_sf = cov[np.ix_(idx, idx)]
    res = closure_from(L, dtheta, cov_sf, truth, sf_names)
    ratio = res['errors'] / base_err
    corr = []
    for k in range(len(names)):
        a = n + k
        row = cov[a, idx] / np.sqrt(cov[a, a] * np.diag(cov_sf))
        j = int(np.argmax(np.abs(row)))
        corr.append((float(row[j]), sf_names[j]))
    res.update({'alpha': alpha, 'alpha_error': np.sqrt(np.diag(cov)[n:]), 'max_sf_error_ratio': float(ratio.max()),
                'max_sf_error_ratio_parameter': sf_names[int(np.argmax(ratio))], 'median_sf_error_ratio': float(np.median(ratio)),
                'max_corr': corr, 'dtheta_sf': dtheta[idx]})
    return res


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--output-dir', type=Path, default=HERE / 'results')
    args = ap.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    truth = tc.truth('herwig'); sf = tc.SF_NAMES
    sv = read_sv_templates()
    # Integrity record of the retained candidate: Down must equal nominal by design.
    nom_tot = sum(v[0].sum() for v in sv.values()); down_tot = sum(v[2].sum() for v in sv.values()); up_tot = sum(v[1].sum() for v in sv.values())
    integrity = {'samples_with_sv_systematic': len(sv), 'nominal_total': nom_tot, 'down_total': down_tot, 'up_total': up_tot,
                 'down_minus_nominal_fraction': (down_tot - nom_tot) / nom_tot,
                 'samples_down_not_nominal': int(sum(not np.allclose(v[2], v[0], rtol=1e-6, atol=1e-6) for v in sv.values()))}
    rows = []; vectors = {}; validation = []; geometry = []
    for bname in ('bnf2', 'bnf3'):
        L = baseline(bname)
        if L.fit_status != 0 or L.cov_qual != 3:
            raise RuntimeError(f'baseline {bname} fit unhealthy')
        dirs = directions(L, sv)
        idx = [L.params.index(s) for s in sf]
        base_err = np.sqrt(np.diag(L.covariance()))[idx]
        base = closure_from(L, np.zeros(len(L.params)), L.covariance()[np.ix_(idx, idx)], truth, sf)
        rows.append({'baseline': bname, 'candidate': 'baseline', **{k: v for k, v in base.items() if not isinstance(v, np.ndarray)}})
        cands = {
            'free1c': (['free1c_c20_40', 'free1c_c40_60', 'free1c_c60_140', 'free1c_c140_400'], [0, 0, 0, 0]),
            'R1c': (['R1c'], [0]),
            'WB_free': (['WB'], [0]), 'WB_constrained': (['WB'], [1]),
            'WB_comp_free': (['WB_comp'], [0]), 'WB_shape_free': (['WB_shape'], [0]),
            'WB_comp+WB_shape_free': (['WB_comp', 'WB_shape'], [0, 0]),
            'BKG_LOSS_free': (['BKG_LOSS'], [0]),
            'R1c+WB_free': (['R1c', 'WB'], [0, 0]), 'R1c+WB_shape_free': (['R1c', 'WB_shape'], [0, 0]),
            'free1c+WB_free': (['free1c_c20_40', 'free1c_c40_60', 'free1c_c60_140', 'free1c_c140_400', 'WB'], [0, 0, 0, 0, 0]),
        }
        for cname, (names, prior) in cands.items():
            r = profiled(L, dirs, names, prior, truth, sf, base_err)
            row = {'baseline': bname, 'candidate': cname}
            row.update({k: v for k, v in r.items() if not isinstance(v, (np.ndarray, list))})
            for k, n in enumerate(names):
                row[f'alpha_{n}'] = float(r['alpha'][k]); row[f'alpha_err_{n}'] = float(r['alpha_error'][k])
                row[f'maxcorr_{n}'] = r['max_corr'][k][0]; row[f'maxcorr_sf_{n}'] = r['max_corr'][k][1]
            rows.append(row)
            vectors[(bname, cname)] = r['dtheta_sf']
        # unit SF response of each single direction (fixed alpha = 1, not profiled)
        for dname, d in dirs.items():
            vectors[(bname, f'unit:{dname}')] = L.project(d)[idx]
        # likelihood-direction geometry (W metric, baseline-absorbable part removed)
        perp = {k: L.likelihood_direction(v) for k, v in dirs.items()}
        names = list(perp)
        for i, a in enumerate(names):
            for b in names[i + 1:]:
                na = L.w_inner(perp[a], perp[a]); nb = L.w_inner(perp[b], perp[b])
                geometry.append({'baseline': bname, 'direction_a': a, 'direction_b': b,
                                 'likelihood_cosine': L.w_inner(perp[a], perp[b]) / math.sqrt(na * nb) if na > 0 and nb > 0 else float('nan')})
        for k in names:
            raw = L.w_inner(dirs[k], dirs[k]); p = L.w_inner(perp[k], perp[k])
            geometry.append({'baseline': bname, 'direction_a': k, 'direction_b': '(self)', 'fisher_norm_raw': math.sqrt(raw),
                             'fisher_norm_unabsorbed': math.sqrt(p), 'fraction_absorbed_by_baseline': 1 - p / raw if raw > 0 else float('nan'),
                             'data_score': float(np.sum(perp[k] / L.mu * (L.data - L.mu)))})
        if bname == 'bnf2':
            # Validation against exact fits on the same baseline.
            for ename, cname in (('free1c', 'free1c'), ('R1c', 'R1c')):
                ex = tc.summary(tc.read_fit(EXACT[ename]), truth, None)
                lin = [r for r in rows if r['baseline'] == 'bnf2' and r['candidate'] == cname][0]
                validation.append({'check': f'{ename} exact vs linearised profile', 'exact_sfc_rms': ex['sfc_rms'], 'linear_sfc_rms': lin['sfc_rms'],
                                   'exact_sfb_rms': ex['sfb_rms'], 'linear_sfb_rms': lin['sfb_rms'],
                                   'exact_pull_SFc85_20_40': ex['pull_SFc_pcbt85_20_40'], 'linear_pull_SFc85_20_40': lin['pull_SFc85_20_40'],
                                   'exact_nuisance': ';'.join(f"{n['name']}={n['value']:.4f}+-{n['error']:.4f}" for n in ex['nuisances']),
                                   'linear_nuisance': ';'.join(f"{k[6:]}={1 + v:.4f}" for k, v in lin.items() if k.startswith('alpha_') and not k.startswith('alpha_err'))})
            # As-built SV at its fitted theta: code-4 polynomial interpolation coefficients
            ex = tc.read_fit(EXACT['sv_as_built'])
            th = ex['values']['alpha_theta_W_CONDITIONAL_MSV_RESPONSE_COMMON_SUPPORT']
            a_odd = th; a_even = th * th * (15 - 10 * th * th + 3 * th ** 4) / 8
            # template(th) - nom ~ a_odd*(U-D)/2 + a_even*(U+D-2N)/2 with U=WBtt, D=Ntt=N-bkg
            d_eff = 0.5 * (a_odd + a_even) * dirs['WB'] + a_even * dirs['BKG_LOSS']
            pred = L.project(d_eff)[idx]
            exact_shift = np.array([ex['values'][s] for s in sf]) - L.fit_values[idx]
            pred_wb = L.project(0.5 * (a_odd + a_even) * dirs['WB'])[idx]
            pred_bkg = L.project(a_even * dirs['BKG_LOSS'])[idx]
            exs = tc.summary(ex, truth, None)
            fixed = closure_from(L, np.zeros(len(L.params)), L.covariance()[np.ix_(idx, idx)], truth, sf)
            def rms_after(shift, which):
                vals = L.fit_values[idx] + shift
                p = (vals - np.array([truth[n] for n in sf])) / base_err
                sel = [i for i, n in enumerate(sf) if n.startswith(which)]
                return float(np.sqrt(np.mean(p[sel] ** 2)))
            validation.append({'check': 'tt_hw_sv as built: exact fit shift vs fixed-theta projection', 'theta_hat': th,
                               'odd_coefficient': a_odd, 'even_coefficient': a_even,
                               'corr_exact_vs_pred_sf_shift': float(np.corrcoef(exact_shift, pred)[0, 1]),
                               'exact_shift_SFc85_20_40': float(exact_shift[sf.index('SFc_pcbt85_20_40')]), 'pred_shift_SFc85_20_40': float(pred[sf.index('SFc_pcbt85_20_40')]),
                               'pred_WB_part_SFc85_20_40': float(pred_wb[sf.index('SFc_pcbt85_20_40')]), 'pred_BKG_part_SFc85_20_40': float(pred_bkg[sf.index('SFc_pcbt85_20_40')]),
                               'exact_shift_SFc90_20_40': float(exact_shift[sf.index('SFc_pcbt90_20_40')]), 'pred_shift_SFc90_20_40': float(pred[sf.index('SFc_pcbt90_20_40')]),
                               'pred_WB_part_SFc90_20_40': float(pred_wb[sf.index('SFc_pcbt90_20_40')]), 'pred_BKG_part_SFc90_20_40': float(pred_bkg[sf.index('SFc_pcbt90_20_40')]),
                               'exact_sfc_rms': exs['sfc_rms'], 'pred_sfc_rms_baseline_errors': rms_after(pred, 'SFc'),
                               'pred_sfc_rms_WB_part_only': rms_after(pred_wb, 'SFc'), 'pred_sfc_rms_BKG_part_only': rms_after(pred_bkg, 'SFc'),
                               'baseline_sfc_rms': fixed['sfc_rms']})
            vectors[('bnf2', 'exact:sv_as_built')] = exact_shift
            vectors[('bnf2', 'pred:sv_as_built')] = pred
            vectors[('bnf2', 'pred:sv_as_built_WB_part')] = pred_wb
            vectors[('bnf2', 'pred:sv_as_built_BKG_part')] = pred_bkg
    pd.DataFrame(rows).to_csv(args.output_dir / 'W_CANDIDATE_LINEAR_PROFILE.csv', index=False)
    pd.DataFrame(geometry).to_csv(args.output_dir / 'W_DIRECTION_GEOMETRY.csv', index=False)
    pd.DataFrame(validation).to_csv(args.output_dir / 'W_PROJECTOR_VALIDATION.csv', index=False)
    vec = pd.DataFrame({f'{b}|{c}': v for (b, c), v in vectors.items()}, index=sf)
    vec.to_csv(args.output_dir / 'W_SF_SHIFT_VECTORS.csv')
    (args.output_dir / 'W_SV_CANDIDATE_INTEGRITY.json').write_text(json.dumps(integrity, indent=2) + '\n')
    pd.set_option('display.width', 250)
    print(json.dumps(integrity, indent=1))
    print(pd.DataFrame(validation).T.to_string())
    print(pd.DataFrame(rows)[['baseline', 'candidate', 'sfb_rms', 'sfc_rms', 'combined_rms', 'worst_pull', 'pull_SFc85_20_40', 'pull_SFc90_20_40', 'max_sf_error_ratio', 'median_sf_error_ratio']].round(3).to_string(index=False))


if __name__ == '__main__':
    main()
