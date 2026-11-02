#!/usr/bin/env python3
"""HERWIG_W_CANDIDATE_SCOREBOARD.csv: exact fits read directly from their RooFitResults plus
the validated linearised BNF3 projections (marked as such)."""
from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'tools'))
import ttbar_closure as tc  # noqa: E402

D16 = Path('/data/leet/FF/campaign_outputs/sim_cali_fit_16_10')
D20 = Path('/data/leet/FF/campaign_outputs/causal_integration_20_10')


def fitpath(base, job):
    return base / 'trex' / job / 'Fits' / f'{job}.root'


EXACT = [
    ('tt_hw_bnf2 manually completed 20 Oct', 'BNF2', 'exact', fitpath(Path('/data/leet/FF/campaign_outputs/sim_cali_reference_2026_10_20/tt_hw_bnf2'), 'SIM_CAL_GN2v01_PCBT_HyPER_tt_hw_bnf2'), 'bnf2', 'recovered; compare canonical anchor'),
    ('tt_hw_bnf3 manually completed 20 Oct', 'BNF3', 'exact', fitpath(Path('/data/leet/FF/campaign_outputs/sim_cali_reference_2026_10_20/tt_hw_bnf3'), 'SIM_CAL_GN2v01_PCBT_HyPER_tt_hw_bnf3'), 'bnf3', 'recovered; compare canonical anchor'),
    ('tt_hw_bnf2 (fixed lcl)', 'BNF2', 'exact', fitpath(D16 / 'ttbar_herwig_pythia_alt', 'SIM_CAL_GN2v01_PCBT_HyPER_ttbar_herwig_pythia_alt'), 'bnf2', 'valid'),
    ('tt_hw_bnf3 (fixed lcl)', 'BNF3', 'exact', fitpath(D16 / 'ttbar_herwig_pythia_bnf3_lcl_bridge', 'SIM_CAL_GN2v01_PCBT_HyPER_ttbar_herwig_pythia_bnf3_lcl_bridge'), 'bnf3', 'valid'),
    ('free1c (4 c-leg pT NFs)', 'BNF2', 'exact', fitpath(D16 / 'ttbar_herwig_pythia_alt_1c', 'SIM_CAL_GN2v01_PCBT_HyPER_ttbar_herwig_pythia_alt_1c'), 'bnf2', 'valid'),
    ('R1c (total-preserving one-charm odds)', 'BNF2', 'exact', fitpath(D16 / 'ttbar_herwig_pythia_alt_r1c', 'SIM_CAL_GN2v01_PCBT_HyPER_ttbar_herwig_pythia_alt_r1c'), 'bnf2', 'valid'),
    ('tt_hw_sv conditional-SV as built', 'BNF2', 'invalid', fitpath(D16 / 'ttbar_herwig_pythia_bnf2_lcl_wconditional_msv_common_support_exact', 'SIM_CAL_GN2v01_PCBT_HyPER_ttbar_herwig_pythia_alt'), 'bnf2',
     'INVALID/SUPERSEDED: Up and Down omit W+jets/Z+jets/single-top/diboson (single HistoFile); about 28% of the low-pT SFc movement is this artefact. Retain values only as failed historical provenance.'),
    ('W-B corrected (all 5 HistoFiles)', 'BNF3', 'exact', fitpath(D20 / 'tt_hw_bnf3_wb', 'SIM_CAL_GN2v01_PCBT_HyPER_tt_hw_bnf3_wb'), 'bnf3', 'valid; endpoint audit PASS'),
    ('R1c + W-B corrected (redundancy test)', 'BNF3', 'exact', fitpath(D20 / 'tt_hw_bnf3_r1c_wb', 'SIM_CAL_GN2v01_PCBT_HyPER_tt_hw_bnf3_r1c_wb'), 'bnf3', 'valid; endpoint audit PASS'),
]


def main():
    truth = tc.truth('herwig')
    truth_rows = pd.read_csv(tc.COMPARISON)
    truth_rows = truth_rows[truth_rows.fit_id == tc.TRUTH_FIT_ID['herwig']].set_index('parameter')
    truth_error = {n: float(truth_rows.loc[n, 'direct_truth_error_independent_mc']) for n in tc.SF_NAMES}
    base = {'bnf2': tc.read_fit(EXACT[2][3]), 'bnf3': tc.read_fit(EXACT[3][3])}
    rows = []
    for name, bnf, kind, path, bkey, status in EXACT:
        if not path.exists():
            rows.append({'candidate': name, 'baseline': bnf, 'method': kind, 'status': 'NOT AVAILABLE', 'result_path': str(path)})
            continue
        fit = tc.read_fit(path)
        s = tc.summary(fit, truth, base[bkey])
        row = {'candidate': name, 'baseline': bnf, 'method': kind, 'status': status, 'fit_status': s['fit_status'], 'covQual': s['covQual'],
               'sfb_rms': s['sfb_rms'], 'sfc_rms': s['sfc_rms'], 'combined_rms': s['combined_rms'], 'worst_pull': s['worst_pull'],
               'worst_pull_parameter': s['worst_pull_parameter'], 'pull_SFc85_20_40': s['pull_SFc_pcbt85_20_40'], 'pull_SFc90_20_40': s['pull_SFc_pcbt90_20_40'],
               'max_sf_error_ratio': s['max_sf_error_ratio'], 'max_sf_error_ratio_parameter': s['max_sf_error_ratio_parameter'],
               'median_sf_error_ratio': s['median_sf_error_ratio'],
               'nuisances': '; '.join(f"{n['name']}={n['value']:.4f}+-{n['error']:.4f} (max|rho|={n['max_abs_corr_sf']:.2f} {n['max_corr_sf']})" for n in s['nuisances']),
               'result_path': str(path)}
        row['max_abs_nuisance_sf_correlation'] = max((n['max_abs_corr_sf'] for n in s['nuisances']), default=0.0)
        independent = {n: (fit['values'][n]-truth[n]) / (fit['errors'][n]**2 + truth_error[n]**2)**0.5 for n in tc.SF_NAMES}
        for flavour in 'bc':
            values = [v for n,v in independent.items() if n.startswith(f'SF{flavour}')]
            row[f'independent_mc_sf{flavour}_rms'] = (sum(v*v for v in values)/len(values))**0.5
        row['truth_error_treatment'] = 'direct SumW2 independent MC; fit-truth covariance unavailable for these candidates; not paired significance'
        rows.append(row)
    lin = pd.read_csv(HERE / 'results' / 'W_SOURCE_DIRECTION_PROFILE.csv')
    lin2 = pd.read_csv(HERE / 'results' / 'W_CANDIDATE_LINEAR_PROFILE.csv')
    for df in (lin2, lin):
        for _, r in df[df.baseline == 'bnf3'].iterrows():
            if r.candidate == 'baseline':
                continue
            alphas = '; '.join(f"{c[6:]}={r[c]:.3f}+-{r['alpha_err_' + c[6:]]:.3f}" for c in df.columns if c.startswith('alpha_') and not c.startswith('alpha_err') and pd.notna(r[c]))
            rows.append({'candidate': r.candidate, 'baseline': 'BNF3', 'method': 'linearised profile (validated)', 'status': 'projection',
                         'sfb_rms': r.sfb_rms, 'sfc_rms': r.sfc_rms, 'combined_rms': r.combined_rms, 'worst_pull': r.get('worst_pull'),
                         'pull_SFc85_20_40': r.pull_SFc85_20_40, 'pull_SFc90_20_40': r.pull_SFc90_20_40,
                         'max_sf_error_ratio': r.get('max_sf_error_ratio'), 'median_sf_error_ratio': r.get('median_sf_error_ratio'), 'nuisances': alphas,
                         'max_abs_nuisance_sf_correlation': max((abs(float(r[c])) for c in df.columns if c.startswith('maxcorr_') and not c.startswith('maxcorr_sf_') and pd.notna(r[c])), default=float('nan'))})
    out = pd.DataFrame(rows).drop_duplicates(subset=['candidate', 'baseline', 'method'])
    out['method'] = out['method'].replace({'exact': 'EXACT', 'invalid': 'INVALID/SUPERSEDED', 'linearised profile (validated)': 'LINEARISED'})
    out.to_csv(HERE / 'HERWIG_W_CANDIDATE_SCOREBOARD.csv', index=False)
    pd.set_option('display.width', 250); pd.set_option('display.max_colwidth', 70)
    print(out[out.method == 'EXACT'][['candidate', 'baseline', 'fit_status', 'covQual', 'sfb_rms', 'sfc_rms', 'combined_rms', 'worst_pull', 'pull_SFc85_20_40', 'max_sf_error_ratio', 'nuisances']].round(3).to_string(index=False))


if __name__ == '__main__':
    main()
