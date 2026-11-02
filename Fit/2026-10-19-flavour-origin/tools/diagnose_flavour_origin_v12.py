#!/usr/bin/env python3
"""Audit saved v11 support using pooled event-cluster statistics; no ntuple reads."""
import csv
import math
from collections import Counter
from pathlib import Path

SOURCE = Path('/data/leet/FF/campaign_outputs/flavour_origin_19_10/plots/final_v11')
OUT = SOURCE.parent / 'final_v12_diagnosis'
FIELDS = ('den_entries', 'num_entries', 'den_sumw', 'num_sumw', 'den_sumw2',
          'num_sumw2', 'cluster_sumw2_den', 'cluster_sumw2_num', 'cluster_cov_num_den',
          'denominator_events', 'numerator_events')

def read(path):
    with path.open(newline='') as f:
        return list(csv.DictReader(f))

def write(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open('w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=list(dict.fromkeys(k for r in rows for k in r)))
        writer.writeheader()
        writer.writerows(rows)

def primitive_support(row):
    """Established thresholds, applied after pooling; retain event-cluster moments."""
    p = {k: float(row[k]) for k in FIELDS}
    d, n = p['den_sumw'], p['num_sumw']
    cd, cn = p['cluster_sumw2_den'], p['cluster_sumw2_num']
    nd = d*d/cd if cd > 0 else 0.
    nn = n*n/cn if cn > 0 else 0.
    if not all(math.isfinite(v) for v in p.values()):
        status = 'SIGNED_WEIGHT_UNSTABLE'
    elif not p['den_entries'] or not d or p['den_sumw2'] <= 0 or cd <= 0:
        status = 'ZERO_DENOMINATOR'
    else:
        eff = n/d
        variance = (cn + eff*eff*cd - 2*eff*p['cluster_cov_num_den'])/(d*d)
        if not 0 <= eff <= 1 or variance < -1e-12:
            status = 'SIGNED_WEIGHT_UNSTABLE'
        elif nd < 25 or nn < 10:
            status = 'LOW_SUPPORT'
        else:
            stability = [abs(v)/math.sqrt(events*moment)
                         for v, events, moment in ((d,p['denominator_events'],cd),
                                                  (n,p['numerator_events'],cn))
                         if events > 0 and moment > 0]
            status = 'WEIGHT_STABILITY_UNVERIFIED' if stability and min(stability) < .05 else 'VALID'
    return status, nd, nn

def key(r):
    return tuple(r[k] for k in ('truth_flavour','origin','rank','pt_low','pt_high','generator'))

def main():
    rows = read(SOURCE/'12_diagnostics/ETA_INTEGRATED_PRIMITIVES.csv')
    idx = {(r['probe_population'],key(r)): r for r in rows}
    audit, pooling = [], []
    for r in rows:
        status, nd, nn = primitive_support(r)
        audit.append({**r, 'v11_support_status':r['support_status'],
                      'recomputed_support_status':status, 'neff_den':nd, 'neff_num':nn,
                      'support_changed':int(status != r['support_status'])})
        if r['probe_population'] == 'tt_combined':
            e, m = idx[('tt_e_blep',key(r))], idx[('tt_mu_wprobe',key(r))]
            for field in FIELDS:
                actual, expected = float(r[field]), float(e[field])+float(m[field])
                if not math.isclose(actual, expected, rel_tol=1e-11, abs_tol=1e-8):
                    raise ValueError(f'pooling fails: {key(r)} {field}: {actual} != {expected}')
            pooling.append({'source_key':'|'.join(key(r)), 'result':'PASS',
                            'e_status':e['support_status'], 'mu_status':m['support_status'],
                            'v11_combined_status':r['support_status'], 'pooled_status':status,
                            'neff_den':nd,'neff_num':nn})
    write(OUT/'PRIMITIVE_SUPPORT_RECOMPUTATION.csv',audit)
    write(OUT/'TTBAR_POOLING_AUDIT.csv',pooling)
    targeted = [r for r in audit if r['truth_flavour']=='light' and r['origin']=='inclusive'
                and r['probe_population'].startswith('tt_') and r['rank'] in ('3','4','5','6')]
    write(OUT/'LIGHT_INCLUSIVE_PRIMITIVES.csv',targeted)
    topo = {(r['region'],r['rank'],r['pt_low']):r for r in
            read(SOURCE/'TABLES/TOPOLOGY_FIXED_ASSOCIATION_PT.csv')
            if r['truth_flavour']=='light' and r['association']=='inclusive'}
    cf = []
    for r in read(SOURCE/'TABLES/COUNTERFACTUAL_PT.csv'):
        t = topo[(r['region'],r['rank'],r['pt_low'])]
        if not math.isclose(float(r['delta_observed_pct']),float(t['topology_residual_pct']),abs_tol=1e-9):
            raise ValueError(f'observed closure fails: {r}')
        cf.append({**r,'ordinary_topology_status':t['support_status'],
                   'observed_previously_hidden':int(t['support_status']=='VALID' and r['support_status']!='VALID')})
    write(OUT/'COUNTERFACTUAL_MASK_AUDIT.csv',cf)
    summary = [{'family':'primitive_support','reason':f'{old} -> {new}','count':n}
               for (old,new),n in Counter((r['v11_support_status'],r['recomputed_support_status']) for r in audit).items()]
    summary.append({'family':'counterfactual','reason':'valid observed hidden by shared matched mask',
                    'count':sum(r['observed_previously_hidden'] for r in cf)})
    write(OUT/'DIAGNOSIS_SUMMARY.csv',summary)
    print(f'Pooling: {len(pooling)} cells x {len(FIELDS)} primitive fields PASS')
    for r in summary:
        print(r)
    print(f'output={OUT}')

if __name__ == '__main__':
    main()
