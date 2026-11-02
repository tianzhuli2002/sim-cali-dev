#!/usr/bin/env python3
"""Summarise the existing representative MC23E b truth-chain products.

No ROOT production is performed. The analysis scope is the audited one-file-per-
generator diagnostic recorded in TTBAR_B_TRUTH_CHAIN_PROVENANCE.json.
"""
from __future__ import annotations
import csv, json, math, shutil
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parents[1]
CAMPAIGN = HERE.parents[2]
SOURCE_RESULTS = CAMPAIGN / 'results'
SOURCE_PLOTS = CAMPAIGN / 'plots'
OUT = HERE / 'results'
PLOTS = HERE / 'plots'
OUT.mkdir(parents=True, exist_ok=True)
PLOTS.mkdir(parents=True, exist_ok=True)

def read(name):
    with (SOURCE_RESULTS / name).open() as f:
        return list(csv.DictReader(f))
def write(name, rows):
    if not rows: return
    with (OUT / name).open('w', newline='') as f:
        w=csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
def val(x): return float(x) if x not in ('', None) else math.nan

prov=json.loads((SOURCE_RESULTS/'TTBAR_B_TRUTH_CHAIN_PROVENANCE.json').read_text())
counts=read('TTBAR_B_TRUTH_STAGE_COUNTS.csv')
transfers=read('TTBAR_B_TRUTH_STAGE_TRANSFERS.csv')
mlb=read('TTBAR_B_MLB_ASSIGNMENT_HANDLE.csv')
# Preserve the exact source tables alongside the derived decision products.
for name in ('TTBAR_B_TRUTH_STAGE_COUNTS.csv','TTBAR_B_TRUTH_STAGE_TRANSFERS.csv','TTBAR_B_MLB_ASSIGNMENT_HANDLE.csv','TTBAR_B_TRUTH_CHAIN_PROVENANCE.json','TTBAR_B_TRUTH_CHAIN_INPUT_SCHEMA.csv','TTBAR_B_TRUTH_CHAIN_SCHEMA.csv'):
    shutil.copy2(SOURCE_RESULTS/name, OUT/name)

# Fixed-truth-pT and eta transfer table already includes its effective denominator N.
first=[]
for generator in ('HerwigSL','SherpaSL'):
    cells={}
    for r in transfers:
        if r['generator'] != generator: continue
        key=(r['pt_low_GeV'],r['pt_high_GeV'],r['abs_eta_low'],r['abs_eta_high'])
        cells.setdefault(key,[]).append(r)
    for (pl,ph,el,eh), rows in cells.items():
        for r in rows:
            ratio,err=val(r['ratio_to_Pythia']),val(r['ratio_delta_method_error'])
            r['ratio_pull_from_unity'] = '' if not math.isfinite(err) or err==0 else (ratio-1)/err
        valid=[r for r in rows if math.isfinite(val(r['ratio_to_Pythia'])) and math.isfinite(val(r['ratio_delta_method_error'])) and val(r['ratio_delta_method_error'])>0]
        # The earliest transfer with >2 nominal standard errors from unity is a diagnostic flag,
        # not a multiple-testing-corrected discovery claim.
        first_row=next((r for r in valid if abs((val(r['ratio_to_Pythia'])-1)/val(r['ratio_delta_method_error']))>=2), None)
        first.append({'generator':generator,'pt_low_GeV':pl,'pt_high_GeV':ph,'abs_eta_low':el,'abs_eta_high':eh,
                      'first_stage_gt2sigma':first_row['stage'] if first_row else 'none',
                      'ratio':first_row['ratio_to_Pythia'] if first_row else '',
                      'ratio_error':first_row['ratio_delta_method_error'] if first_row else '',
                      'pull_from_unity':first_row['ratio_pull_from_unity'] if first_row else '',
                      'stage_order':'reconstructed -> unique_match -> pretag_selected -> correct_assignment -> final_selected'})
write('TTBAR_B_FIRST_DIVERGENT_STAGE.csv',first)

# Weighted correct-assignment purity vs m_lb, with simple independent-cell propagation.
idx={(r['generator'],r['assignment'],r['m_lb_low_GeV']):r for r in mlb}
purity=[]
for g in ('PythiaSL','HerwigSL','SherpaSL'):
  for low,high in [('0.0','60.0'),('60.0','100.0'),('100.0','150.0'),('150.0','inf')]:
    c,w=idx[(g,'correct',low)],idx[(g,'wrong',low)]
    a,b=val(c['sumw']),val(w['sumw']); va,vb=val(c['sumw2']),val(w['sumw2']); den=a+b
    p=a/den if den else math.nan
    # Delta-method for independent correct/wrong weighted sums; diagnostic with signed weights.
    e=math.sqrt((b*b*va+a*a*vb)/(den**4)) if den and va>=0 and vb>=0 else math.nan
    purity.append({'generator':g,'m_lb_low_GeV':low,'m_lb_high_GeV':high,'correct_sumw':a,'wrong_sumw':b,
                   'correct_assignment_purity':p,'delta_method_error':e,'correct_events':c['events'],'wrong_events':w['events']})
write('TTBAR_B_MLB_CORRECT_ASSIGNMENT_PURITY.csv',purity)

# Data handle plot: correct-assignment purity versus existing reconstructed m_lb regions.
fig,ax=plt.subplots(figsize=(8.2,5.2))
centres=[30,80,125,175]; xerr=[30,20,25,25]
for g,marker in [('PythiaSL','o'),('HerwigSL','s'),('SherpaSL','^')]:
    rr=[r for r in purity if r['generator']==g]
    ax.errorbar(centres,[val(r['correct_assignment_purity']) for r in rr],yerr=[val(r['delta_method_error']) for r in rr],xerr=xerr,marker=marker,capsize=2,label=g)
ax.axvline(153,color='black',ls='--',lw=1,label='kinematic endpoint ~153 GeV')
ax.set(xlabel=r'reconstructed $m_{\ell b}$ [GeV]',ylabel='correct assignment purity',ylim=(0,1.05),title='Representative MC23E: m_lb assignment handle')
ax.grid(alpha=.25); ax.legend(); fig.tight_layout(); fig.savefig(PLOTS/'TTBAR_B_MLB_CORRECT_ASSIGNMENT_PURITY.png',dpi=160); fig.savefig(PLOTS/'TTBAR_B_MLB_CORRECT_ASSIGNMENT_PURITY.pdf'); plt.close(fig)

# Fixed-truth stage ratios, shown separately for eta slices to avoid concealing topology dependence.
for gen in ('HerwigSL','SherpaSL'):
  fig,axes=plt.subplots(1,2,figsize=(12,4.7),sharey=True)
  for ie,(elo,ehi) in enumerate([('0.0','1.5'),('1.5','2.5')]):
    ax=axes[ie]
    for stage,mark in [('reconstructed','o'),('unique_match','s'),('pretag_selected','^'),('correct_assignment','D'),('final_selected','v')]:
      rr=[r for r in transfers if r['generator']==gen and r['abs_eta_low']==elo and r['stage']==stage]
      rr.sort(key=lambda r:val(r['pt_low_GeV']))
      xx=[(val(r['pt_low_GeV'])+val(r['pt_high_GeV']))/2 if r['pt_high_GeV']!='inf' else 450 for r in rr]
      yy=[val(r['ratio_to_Pythia']) for r in rr]; ee=[val(r['ratio_delta_method_error']) for r in rr]
      ax.errorbar(xx,yy,yerr=ee,marker=mark,ls='-',capsize=2,label=stage)
    ax.axhline(1,color='black',lw=1); ax.set_xscale('log'); ax.set_xlabel('truth leptonic-b pT [GeV]'); ax.set_title(f'{elo} <= |eta| < {ehi}'); ax.grid(alpha=.25)
  axes[0].set_ylabel(f'{gen} / Pythia conditional stage efficiency'); axes[1].legend(fontsize=8)
  fig.suptitle(f'Representative MC23E b truth-stage transfer: {gen}')
  fig.tight_layout(); fig.savefig(PLOTS/f'TTBAR_B_{gen}_TRUTH_STAGE_RATIOS.png',dpi=160); fig.savefig(PLOTS/f'TTBAR_B_{gen}_TRUTH_STAGE_RATIOS.pdf'); plt.close(fig)

# Compact machine-readable scope/consistency audit.
checks=[]
for g,s in prov['samples'].items():
    checks.append({'generator':g,'entries_in_tree':s['entries'],'valid_truth_events':s['valid_truth_events'],'fiducial_events':s['fiducial_truth_events'],
      'final_selected_events':s['final_selected_events'],'invalid_truth_side_or_coordinates':s['invalid_truth_side_or_coordinates'],
      'unique_index_truth_checks_pass':all(s['validated'].values()),'raw_root':s['input'],'scope':prov['scope']})
write('TTBAR_B_TRUTH_CHAIN_AUDIT.csv',checks)
print(f"scope={prov['scope']}; stage_count_rows={len(counts)}; transfer_rows={len(transfers)}; first_stage_rows={len(first)}; m_lb_purity_rows={len(purity)}")
for r in checks: print(r['generator'],r['entries_in_tree'],r['fiducial_events'],r['final_selected_events'])
