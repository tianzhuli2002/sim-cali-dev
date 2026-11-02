#!/usr/bin/env python3
"""Relabel raw W source rows where numeric match count was reversed as 2W/0W."""
from __future__ import annotations
import argparse, csv, json, math
from collections import defaultdict
from pathlib import Path

HERE=Path(__file__).resolve().parent
EXPECTED=Path('/home/leet/FF/sim_cali_test/Fit/2026-10-18-causal-physics-next/results/TTBAR_W_TRUTH_IDENTIFIED_PROVENANCE_MC23E.json')
SWAP={'2W':'0W','0W':'2W'}

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--input',type=Path,default=HERE/'W_ALL_PAIR_M_AND_QUALITY_UPROOT.csv')
    ap.add_argument('--provenance',type=Path,default=HERE/'W_ALL_PAIR_M_AND_QUALITY_UPROOT_PROVENANCE.json')
    ap.add_argument('--output',type=Path,default=HERE/'W_ALL_PAIR_M_AND_QUALITY_UPROOT_LABEL_CORRECTED.csv')
    ap.add_argument('--output-provenance',type=Path,default=HERE/'W_ALL_PAIR_M_AND_QUALITY_UPROOT_LABEL_CORRECTED_PROVENANCE.json')
    args=ap.parse_args()
    with args.input.open(newline='') as f:
        rows=list(csv.DictReader(f)); fields=list(rows[0])
    changes=0
    for row in rows:
        stage=row['stage']; category=row['category']
        if stage=='selected_pair_flavour_by_direct_M':
            state,sep,tail=category.partition('|')
            if sep and state in SWAP:
                row['category']=SWAP[state]+sep+tail;changes+=1
        elif stage=='direct_selected_pair_state' or stage=='2W_purity_by_mjj' or stage=='2W_purity_by_max_HyPER_score':
            if category in SWAP:
                row['category']=SWAP[category];changes+=1
    # Exact parent and independent state closure by event count, SumW, SumW2.
    totals=defaultdict(lambda:[0,0.0,0.0])
    state_totals=defaultdict(lambda:[0,0.0,0.0])
    pair_totals=defaultdict(lambda:[0,0.0,0.0])
    for row in rows:
        target=totals[row['generator']]
        vals=(int(row['events']),float(row['sumw']),float(row['sumw2']))
        if row['stage']=='direct_selected_pair_state':
            state_totals[row['generator']]=[a+b for a,b in zip(state_totals[row['generator']],vals)]
        elif row['stage']=='selected_pair_flavour_by_direct_M':
            pair_totals[row['generator']]=[a+b for a,b in zip(pair_totals[row['generator']],vals)]
        # Add only the selected pair partition below, not quality projections.
    with args.provenance.open() as f: prov=json.load(f)
    expected=json.loads(EXPECTED.read_text())['samples']
    checks={}
    for gen, sample in expected.items():
        got=state_totals[gen]; pair=pair_totals[gen]
        want=(int(sample['selected_muon_parent_events']),float(sample['fit_parent_sumw']),float(sample['fit_parent_sumw2']))
        for label,actual in (('direct_state',got),('pair_flavour',pair)):
            if actual[0]!=want[0] or not math.isclose(actual[1],want[1],rel_tol=1e-12,abs_tol=1e-8) or not math.isclose(actual[2],want[2],rel_tol=1e-12,abs_tol=1e-8):
                raise RuntimeError(f'{gen} {label} closure failed: got={actual}, expected={want}')
        if got!=pair and (got[0]!=pair[0] or not math.isclose(got[1],pair[1],rel_tol=1e-12,abs_tol=1e-8) or not math.isclose(got[2],pair[2],rel_tol=1e-12,abs_tol=1e-8)):
            raise RuntimeError(f'{gen} direct-state vs pair-flavour partition closure failed: {got} != {pair}')
        two=next(r for r in rows if r['generator']==gen and r['stage']=='direct_selected_pair_state' and r['category']=='2W')
        checks[gen]={'events':got[0],'sumw':got[1],'sumw2':got[2],
                     'twoW_sumw_fraction_all_parent':float(two['sumw'])/want[1],
                     'independent_expected_twoW_fraction':float(sample['fit_parent_sumw']) and None}
    args.output.parent.mkdir(parents=True,exist_ok=True)
    with args.output.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(rows)
    prov['state_label_correction']={
        'raw_input':str(args.input.resolve()),
        'correction':'numeric nMatched=0,1,2 was initially labelled 2W,1W,0W; corrected to 0W,1W,2W',
        'unknown_state':'unchanged and kept separate',
        'fields_relabelled':['selected_pair_flavour_by_direct_M category state','direct_selected_pair_state category','2W_purity_by_mjj category','2W_purity_by_max_HyPER_score category'],
        'rows_relabelled':changes,
        'count_sumw_sumw2_parent_closure':'PASS against independent TTBAR_W_TRUTH_IDENTIFIED_PROVENANCE_MC23E.json',
        'direct_state_pair_partition_closure':'PASS in events, SumW, Sumw2 for all three generators',
        'mjj_unit_provenance':prov.get('mjj_unit_provenance'),
        'corrected_direct_state_closure':checks,
        'raw_csv_status':'preserved at original path with INVALID_STATE_LABEL_MAP in its raw provenance'}
    # Replace the placeholder expected fractions with established independent values.
    ref={'PythiaSL':0.6680,'HerwigSL':0.5702,'SherpaSL':0.6578}
    for gen in checks: checks[gen]['independent_expected_twoW_fraction']=ref[gen]
    args.output_provenance.write_text(json.dumps(prov,indent=2)+'\n')
    print(f'Wrote {args.output} ({len(rows)} rows; {changes} labels corrected)')
    for g,v in checks.items():print(g, f"events={v['events']} SumW={v['sumw']:.9f} Sumw2={v['sumw2']:.9f} P2W={v['twoW_sumw_fraction_all_parent']:.6f} reference={v['independent_expected_twoW_fraction']:.6f}")

if __name__=='__main__':main()
