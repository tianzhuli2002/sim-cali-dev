#!/usr/bin/env python3
"""Consolidate retained hard-W source and exact conditional-mSV fit evidence.

This script deliberately does not relabel the legacy match-count oracle as a
hard-W counterfactual. Raw event-linked MC23E ntuples are required for that.
"""
from __future__ import annotations
import csv
from pathlib import Path

HERE = Path(__file__).resolve().parent
CAMPAIGN = HERE.parents[2]
W = CAMPAIGN / "continuation" / "ttbar_w"
RESULTS = CAMPAIGN / "results"

def read(path):
    with path.open(newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))

def f(x): return float(x)

states = read(RESULTS / "TTBAR_W_TRUTH_MATCH_STATES_MC23E.csv")
lookup = {(r['generator'], r['hard_W_match_state']): r for r in states}
proxy = read(W / "W_MATCH_M_ORACLE_SUMMARY.csv")[0]
coords = read(W / "W_MATCH_M_SFC_COORDINATES.csv")
fit = read(W / "HERWIG_SFC_EXACT_FIT_COORDINATES.csv")
fit_by = {r['coordinate']: r for r in fit}

rows = []
for g in ('PythiaSL', 'HerwigSL', 'SherpaSL'):
    for state in ('2W', '1W', '0W', 'unknown'):
        r = lookup[(g, state)]
        rows.append({
            'record': 'direct_hard_W_selected_parent_fraction', 'generator': g,
            'coordinate': state, 'value': r['fraction_of_selected_parent'],
            'events': r['events'], 'sumw': r['sumw'], 'sumw2': r['sumw2'], 'neff': r['neff'],
            'interpretation': 'PDG plus distinct six-role truth match; unknown retained separately',
        })
for g in ('HerwigSL', 'SherpaSL'):
    for state in ('2W', '1W', '0W', 'unknown'):
        d = f(lookup[(g,state)]['fraction_of_selected_parent']) - f(lookup[('PythiaSL',state)]['fraction_of_selected_parent'])
        rows.append({
            'record': 'direct_hard_W_fraction_difference_vs_Pythia', 'generator': g,
            'coordinate': state, 'value': d, 'events': '', 'sumw': '', 'sumw2': '', 'neff': '',
            'interpretation': 'selected-parent percentage-point difference; no kinematic conditioning',
        })
rows.append({
    'record':'legacy_match_count_fit_support_oracle', 'generator':'Herwig', 'coordinate':'all supported bins',
    'value':proxy['known_only_M_residual_reduction'], 'events':'', 'sumw':'', 'sumw2':'', 'neff':'',
    'interpretation':'fractional diagonal source chi2 reduction after known-only (2 vs 0/1) reweight; -1 unknown untouched; not direct hard-W M',
})
for r in coords:
    if r['pt_bin'] == '20_40' and r['wp'] in ('85','90'):
        rows.append({
            'record':'legacy_match_count_fit_support_coordinate', 'generator':'Herwig',
            'coordinate':f"SFc WP{r['wp']} 20-40 GeV", 'value':float(r['known_only_M_source_chi2'])/float(r['raw_source_chi2'])-1,
            'events':'', 'sumw':'', 'sumw2':'', 'neff':'',
            'interpretation':f"known-only proxy source chi2 fractional change; P(2|known) delta={100*(float(r['delta_p2_given_known'])):.3f} pp; not direct hard-W M",
        })
for name in ('SFc_pcbt85_20_40','SFc_pcbt90_20_40'):
    r = fit_by[name]
    rows.append({
        'record':'exact_conditional_mSV_fit_coordinate', 'generator':'Herwig', 'coordinate':name,
        'value':r['baseline_pull'], 'events':'', 'sumw':'', 'sumw2':'', 'neff':'',
        'interpretation':f"baseline pull {r['baseline_pull']}; conditional-mSV pull {r['conditional_msv_pull']}; delta SF={float(r['conditional_msv_sf'])-float(r['baseline_sf']):+.6f}; status/covQual {r['fit_status_conditional_msv']}/{r['covQual_conditional_msv']}",
    })

# Put the two mandated high-influence coordinates on one line each. Direct
# hard-W source fractions and the legacy fit-support proxy remain explicitly
# separate observables.
direct={(r['generator'],r['hard_W_match_state']):r for r in states}
proxy_coord={(r['wp'],r['pt_bin']):r for r in coords}
comparison=[]
for wp,name in ((85,'SFc_pcbt85_20_40'),(90,'SFc_pcbt90_20_40')):
    p=proxy_coord[(str(wp),'20_40')]; q=fit_by[name]
    comparison.append({
        'coordinate':name,
        'direct_hard2W_fraction_Pythia_selected_parent':direct[('PythiaSL','2W')]['fraction_of_selected_parent'],
        'direct_hard2W_fraction_Herwig_selected_parent':direct[('HerwigSL','2W')]['fraction_of_selected_parent'],
        'direct_hard2W_delta_Herwig_minus_Pythia_pp':100*(f(direct[('HerwigSL','2W')]['fraction_of_selected_parent'])-f(direct[('PythiaSL','2W')]['fraction_of_selected_parent'])),
        'direct_unknown_fraction_Pythia':direct[('PythiaSL','unknown')]['fraction_of_selected_parent'],
        'direct_unknown_fraction_Herwig':direct[('HerwigSL','unknown')]['fraction_of_selected_parent'],
        'legacy_proxy_delta_P2_given_known_pp':100*f(p['delta_p2_given_known']),
        'legacy_proxy_source_chi2_raw':p['raw_source_chi2'],
        'legacy_proxy_source_chi2_known_only':p['known_only_M_source_chi2'],
        'legacy_proxy_source_chi2_fractional_change':f(p['known_only_M_source_chi2'])/f(p['raw_source_chi2'])-1,
        'baseline_SFc_pull':q['baseline_pull'],
        'conditional_mSV_SFc_pull':q['conditional_msv_pull'],
        'conditional_mSV_delta_SF':f(q['conditional_msv_sf'])-f(q['baseline_sf']),
        'conditional_mSV_error_ratio':q['candidate_over_baseline_error'],
        'direct_M_predicted_delta_SFc':'',
        'direct_M_vs_mSV_SFc_response_alignment':'not_calculable',
        'decision':'direct hard-W source difference established; SF leverage inconclusive; legacy proxy has negligible leverage; retain baseline',
        'limitation':'MC23E direct hard-W state is absent from exact fit templates and raw event-linked hard-W histogram projection; old match-count oracle is not equivalent; truth W daughter kinematics unavailable',
    })
with (HERE/'W_FIT_FACING_M_VS_MSV.csv').open('w',newline='',encoding='utf-8') as fobj:
    w=csv.DictWriter(fobj,fieldnames=list(comparison[0]));w.writeheader();w.writerows(comparison)

out = HERE / 'W_EXISTING_EVIDENCE_DECISION_TABLE.csv'
with out.open('w', newline='', encoding='utf-8') as fobj:
    w = csv.DictWriter(fobj, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)

# compact, exact-fit-facing pull comparison for the two designated first targets
fit_rows = []
for name in ('SFc_pcbt85_20_40','SFc_pcbt90_20_40'):
    r=fit_by[name]
    fit_rows.append({k:r[k] for k in ('coordinate','truth_sf','baseline_sf','baseline_error','baseline_pull','conditional_msv_sf','conditional_msv_error','conditional_msv_pull','candidate_over_baseline_error','rho_candidate_alpha','fit_status_conditional_msv','covQual_conditional_msv')})
with (HERE/'W_LOWPT_SFC_MSV_REFERENCE_COORDINATES.csv').open('w',newline='',encoding='utf-8') as fobj:
    w=csv.DictWriter(fobj,fieldnames=list(fit_rows[0]));w.writeheader();w.writerows(fit_rows)
print(f'wrote {out}')
print(f'wrote {HERE / "W_LOWPT_SFC_MSV_REFERENCE_COORDINATES.csv"}')
