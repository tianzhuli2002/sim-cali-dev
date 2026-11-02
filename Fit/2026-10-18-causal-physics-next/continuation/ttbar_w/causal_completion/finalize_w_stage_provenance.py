#!/usr/bin/env python3
"""Add resolved source paths and gate direct-M output on the saved validation."""
from __future__ import annotations
import csv, json
from pathlib import Path

HERE=Path(__file__).resolve().parent
PROV=HERE/'W_HARD_W_STAGE_PROVENANCE.json'
ORACLE=HERE/'W_DIRECT_M_FITVISIBLE_SV_ORACLE.csv'
TARGETS=HERE/'W_DIRECT_M_FITVISIBLE_SV_TARGETS.csv'

def main():
    d=json.loads(PROV.read_text(encoding='utf-8'))
    source_paths={}
    for src,info in d['samples'].items():
        path=Path(info['file'])
        if not path.is_file(): raise FileNotFoundError(f'{src}: scanned source missing after run: {path}')
        source_paths[src]={'path_seen_by_scan':str(path),'resolved_path':str(path.resolve()),
                           'is_symlink':path.is_symlink(),'size_bytes':path.stat().st_size}
    d['source_path_resolution']=source_paths
    d['fit_visible_pair_SV_contract']={
        'code_reference':'Root/Variables.cc:1584-1615 averageLightJetsSVMass and lightJetsSVState',
        'no_valid_SV':'encoded -1000 MeV; state code 3; fit bin [-1000,0)',
        'both_valid':'mean of two positive finite masses, capped at 9.9 GeV; state code 0; fit bin [0,10000) MeV',
        'W1_only':'10 GeV + W1 mass capped at 19.9 GeV; state code 1; fit bin [10000,26000) MeV',
        'W2_only':'20 GeV + W2 mass capped at 29.9 GeV; state code 2; fit bin [10000,26000) MeV when encoded below 26000 MeV',
        'above_fit_edge':'encoded mass >=26000 MeV is overflow and excluded from the three-bin oracle',
    }
    bad_sources=[]
    for src,v in d['samples'].items():
        if v.get('fit_target_sv_state_disagreements',0) or v.get('fit_target_sv_overflow',0): bad_sources.append(src)
    d['fit_target_sv_validation_decision']=('INCONCLUSIVE: direct M×SV oracle is not promoted because target events disagree with the state encoding or overflow the fit edge; affected event counts are retained below.'
        if bad_sources else 'PASS: zero targeted state/mass disagreements and zero targeted fit-edge overflows.')
    d['fit_target_sv_sources_with_nonzero_validation_counts']=bad_sources
    PROV.write_text(json.dumps(d,indent=2,sort_keys=True)+'\n',encoding='utf-8')
    if bad_sources:
        with ORACLE.open(newline='',encoding='utf-8') as f: oracle=list(csv.DictReader(f))
        fields=list(oracle[0])
        for row in oracle:
            src=row['generator']
            if 'PythiaSL' in bad_sources or src in bad_sources:
                row['status']='INCONCLUSIVE: see W_HARD_W_STAGE_PROVENANCE.json for target state disagreement/overflow counts'
        with ORACLE.open('w',newline='',encoding='utf-8') as f:
            wr=csv.DictWriter(f,fieldnames=fields);wr.writeheader();wr.writerows(oracle)
        with TARGETS.open(newline='',encoding='utf-8') as f: target=list(csv.DictReader(f))
        fields=list(target[0])
        for src in bad_sources:
            v=d['samples'][src]
            for kind in ('fit_target_sv_state_disagreements','fit_target_sv_overflow'):
                count=int(v.get(kind,0))
                if count:
                    target.append({'generator':src,'c_leg_pt_GeV':'20_40','c_leg_WP':'85,90','partner_rank':1,
                        'ordered_fit_flavour_pair':'combined','direct_hard_W_state':'unresolved_for_validation',
                        'fit_pair_SV_state':kind,'selected_c_origin':'not_binned_due_to_validation_failure',
                        'events':count,'sumw':'','sumw2':'','neff':'','validation':'inconclusive; see provenance'})
        with TARGETS.open('w',newline='',encoding='utf-8') as f:
            wr=csv.DictWriter(f,fieldnames=fields,extrasaction='ignore');wr.writeheader();wr.writerows(target)
    print(d['fit_target_sv_validation_decision'])
    print(f'updated {PROV}')

if __name__=='__main__':main()
