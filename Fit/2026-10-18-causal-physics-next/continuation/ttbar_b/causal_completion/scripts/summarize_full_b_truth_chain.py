#!/usr/bin/env python3
"""Summarise the full configured MC23E b truth-chain production scan.

No ROOT production is performed. Inputs are analyzer products under results/production_scan.
"""
from __future__ import annotations
import csv, json, math, os
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parents[1]
CAMPAIGN = HERE.parents[2]
SOURCE_RESULTS = HERE / 'results' / 'production_scan'
SOURCE_PLOTS = HERE / 'plots' / 'production_scan'
OUT = SOURCE_RESULTS / 'decision'
PLOTS = SOURCE_PLOTS / 'decision'
OUT.mkdir(parents=True, exist_ok=True)
PLOTS.mkdir(parents=True, exist_ok=True)

def read(name):
    with (SOURCE_RESULTS / name).open() as f:
        return list(csv.DictReader(f))
def read_path(path):
    with path.open() as f:
        return list(csv.DictReader(f))
def write(name, rows):
    if not rows: return
    with (OUT / name).open('w', newline='') as f:
        w=csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
def val(x): return float(x) if x not in ('', None) else math.nan

def cell_key(row):
    def edge(value): return math.inf if value == 'inf' else float(value)
    return (row['generator'], float(row['pt_low_GeV']), edge(row['pt_high_GeV']),
            float(row['abs_eta_low']), float(row['abs_eta_high']))

def validated_stage_counts(raw_rows, validation_rows):
    """Remove malformed matching sentinels and out-of-range unique indices.

    The raw analyzer deliberately remains an untouched record.  This derived
    table applies only corrections measured by the exact-source RDF audit.
    """
    audit = {}
    for row in validation_rows:
        if row['pt_low_GeV'] == 'all_truth': continue
        audit.setdefault(cell_key(row), {})[row['category']] = row
    grouped = {}
    for row in raw_rows:
        stages=grouped.setdefault(cell_key(row), {})
        stages[row['stage']] = {
            'events': int(row['numerator_events']),
            'sumw': float(row['numerator_sumw']),
            'sumw2': float(row['numerator_sumw2']),
        }
        if row['stage']=='matching_available':
            stages['fiducial_truth']={
                'events':int(row['denominator_events']),
                'sumw':float(row['denominator_sumw']),
                'sumw2':float(row['denominator_sumw2']),
            }
    correction_rows=[]
    for key, stages in grouped.items():
        source=key[0]
        if key not in audit:
            raise RuntimeError(f'{source} {key[1:]}: missing exact-source match-index validation cell')
        checks=audit[key]
        def measure(category):
            row=checks.get(category)
            return ({'events': int(row['events']), 'sumw': float(row['sumw']), 'sumw2': float(row['sumw2'])}
                    if row else {'events': 0, 'sumw': 0.0, 'sumw2': 0.0})
        malformed=measure('malformed_matching_state')
        missing=measure('missing_index_affects_matching_available_reconstructed')
        if any(malformed[k] != missing[k] for k in ('events','sumw','sumw2')):
            raise RuntimeError(f'{source} {key[1:]}: analyzer output includes malformed matching states beyond the explicitly correctable count==1/index<0 sentinel')
        oob=measure('unique_match_affected')
        pretag=measure('pretag_affected')
        correct=measure('correct_assignment_affected')
        final=measure('final_selected_affected')
        adjustments={
            'matching_available': missing,
            'reconstructed': missing,
            'unique_match': oob,
            'pretag_selected': pretag,
            'correct_assignment': correct,
            'final_selected': final,
        }
        for stage, delta in adjustments.items():
            target=stages[stage]
            if delta['events'] > target['events']:
                raise RuntimeError(f'{source} {key[1:]}: validation correction exceeds {stage} event count')
            target['events'] -= delta['events']
            target['sumw'] -= delta['sumw']
            target['sumw2'] -= delta['sumw2']
            if target['sumw2'] < -1e-8 * max(1.0, abs(delta['sumw2'])):
                raise RuntimeError(f'{source} {key[1:]}: validation correction makes {stage} Sumw2 negative')
            target['sumw2']=max(0.0,target['sumw2'])
        correction_rows.append({
            'generator':source,'pt_low_GeV':key[1],'pt_high_GeV':'inf' if math.isinf(key[2]) else key[2],
            'abs_eta_low':key[3],'abs_eta_high':key[4],
            'missing_index_events_removed_from_matching_available_reconstructed':missing['events'],
            'missing_index_sumw_removed':missing['sumw'],'missing_index_sumw2_removed':missing['sumw2'],
            'oob_unique_events_removed_from_unique_match':oob['events'],
            'oob_unique_sumw_removed':oob['sumw'],'oob_unique_sumw2_removed':oob['sumw2'],
            'oob_pretag_events_removed':pretag['events'],'oob_pretag_sumw_removed':pretag['sumw'],
            'oob_correct_assignment_events_removed':correct['events'],
            'oob_final_selected_events_removed':final['events'],
        })
    # Recompute each nested efficiency and denominator from the corrected stage
    # accumulators instead of mixing corrected numerators with raw denominators.
    validated=[]
    for row in raw_rows:
        key=cell_key(row); source_stages=grouped[key]
        numerator=source_stages[row['stage']]
        denominator=source_stages[row['denominator_stage']]
        out=dict(row)
        for name,acc in (('numerator',numerator),('denominator',denominator)):
            out[f'{name}_events']=acc['events']; out[f'{name}_sumw']=acc['sumw']; out[f'{name}_sumw2']=acc['sumw2']
        den=denominator['sumw']; num=numerator['sumw']; den2=denominator['sumw2']; num2=numerator['sumw2']
        if den == 0.0 or den2 <= 0.0:
            eff=err=neff=math.nan
        else:
            eff=num/den; neff=den*den/den2
            variance=(num2*(1.0-2.0*eff)+eff*eff*den2)/(den*den)
            err=math.sqrt(variance) if variance >= 0 and math.isfinite(variance) else math.nan
        out['efficiency']='' if not math.isfinite(eff) else eff
        out['delta_method_error']='' if not math.isfinite(err) else err
        out['denominator_neff']='' if not math.isfinite(neff) else neff
        validated.append(out)
    write('TTBAR_B_TRUTH_STAGE_COUNTS_VALIDATED.csv',validated)
    write('TTBAR_B_MATCH_INDEX_BOUNDS_CORRECTIONS.csv',correction_rows)
    return validated

def validated_stage_transfers(count_rows):
    index={(cell_key(row),row['stage']):row for row in count_rows}
    reference_cells={cell_key(row):row for row in count_rows if row['generator']=='PythiaSL'}
    rows=[]
    for generator in ('HerwigSL','SherpaSL'):
        for key,refrow in reference_cells.items():
            for stage in ('matching_available','reconstructed','unique_match','pretag_selected','correct_assignment','final_selected'):
                alt=index[((generator,*key[1:]),stage)]
                ref=index[(key,stage)]
                a=val(alt['efficiency']); p=val(ref['efficiency'])
                ae=val(alt['delta_method_error']); pe=val(ref['delta_method_error'])
                ratio=a/p if math.isfinite(a) and math.isfinite(p) and p!=0 else math.nan
                error=(abs(ratio)*math.sqrt((ae/a)**2+(pe/p)**2)
                       if math.isfinite(ratio) and a!=0 and p!=0 and math.isfinite(ae) and math.isfinite(pe) else math.nan)
                rows.append({'generator':generator,'reference':'PythiaSL','pt_low_GeV':refrow['pt_low_GeV'],
                    'pt_high_GeV':refrow['pt_high_GeV'],'abs_eta_low':refrow['abs_eta_low'],
                    'abs_eta_high':refrow['abs_eta_high'],'stage':stage,
                    'efficiency':alt['efficiency'],'reference_efficiency':ref['efficiency'],
                    'ratio_to_Pythia':'' if not math.isfinite(ratio) else ratio,
                    'ratio_delta_method_error':'' if not math.isfinite(error) else error,
                    'alt_neff':alt['denominator_neff'],'reference_neff':ref['denominator_neff']})
    write('TTBAR_B_TRUTH_STAGE_TRANSFERS_VALIDATED.csv',rows)
    return rows

def validated_mlb_rows(raw_rows, validation_rows):
    out=[dict(row) for row in raw_rows if row['m_lb_low_GeV'] != 'all']
    correction={(r['generator'],r['assignment'],int(r['category'].rsplit('bin',1)[1])):r
                for r in validation_rows if r['category'].startswith('oob_unique_pretag_mlb_')}
    edges=[(0.0,60.0),(60.0,100.0),(100.0,150.0),(150.0,math.inf)]
    by_key={(r['generator'],r['assignment'],float(r['m_lb_low_GeV'])):r for r in out}
    for (generator,assignment,ibin), row in correction.items():
        target=by_key.get((generator,assignment,edges[ibin][0]))
        if target is None: raise RuntimeError(f'Missing m_lb row for OOB correction: {generator} {assignment} {ibin}')
        target['events']=int(target['events'])-int(row['events'])
        target['sumw']=float(target['sumw'])-float(row['sumw'])
        target['sumw2']=float(target['sumw2'])-float(row['sumw2'])
        if int(target['events'])<0 or float(target['sumw2']) < -1e-8*max(1.0,abs(float(row['sumw2']))):
            raise RuntimeError(f'OOB validation correction exceeds m_lb support: {generator} {assignment} {ibin}')
        target['sumw2']=max(0.0,float(target['sumw2']))
    result=[]
    for generator in ('PythiaSL','HerwigSL','SherpaSL'):
        for assignment in ('correct','wrong'):
            bins=[by_key[(generator,assignment,low)] for low,_ in edges]
            totalw=sum(float(r['sumw']) for r in bins); totalw2=sum(float(r['sumw2']) for r in bins)
            tail=float(bins[3]['sumw'])
            for r in bins:
                r['fraction_above_150_GeV']=''
                result.append(r)
            result.append({'generator':generator,'assignment':assignment,'m_lb_low_GeV':'all','m_lb_high_GeV':'',
                'events':sum(int(r['events']) for r in bins),'sumw':totalw,'sumw2':totalw2,
                'fraction_above_150_GeV':'' if totalw==0 else tail/totalw})
    write('TTBAR_B_MLB_ASSIGNMENT_HANDLE_VALIDATED.csv',result)
    return result

def validate_stage_closure(count_rows, provenance):
    by_cell={}
    for row in count_rows:
        by_cell.setdefault(cell_key(row),{})[row['stage']]=row
        for field in ('numerator_sumw','denominator_sumw','numerator_sumw2','denominator_sumw2'):
            if not math.isfinite(float(row[field])):
                raise RuntimeError(f"Non-finite {field} in {row['generator']} {row['stage']} {cell_key(row)[1:]}")
    if len(by_cell)!=3*5*2:
        raise RuntimeError(f'Expected 30 generator x truth-pT x abs-eta cells, got {len(by_cell)}')
    order=('matching_available','reconstructed','unique_match','pretag_selected','correct_assignment','final_selected')
    for key, stages in by_cell.items():
        for stage in order:
            row=stages[stage]
            n,d=int(row['numerator_events']),int(row['denominator_events'])
            if n<0 or d<0 or n>d:
                raise RuntimeError(f"Non-nested event counts in {key[0]} {stage} {key[1:]}: {n}/{d}")
            if float(row['numerator_sumw2']) > float(row['denominator_sumw2']) + 1e-8*max(1.0,float(row['denominator_sumw2'])):
                raise RuntimeError(f"Nested Sumw2 does not close in {key[0]} {stage} {key[1:]}")
    for source, sample in provenance['samples'].items():
        source_cells=[(key,rows) for key,rows in by_cell.items() if key[0]==source]
        fid_events=sum(int(rows['matching_available']['denominator_events']) for _,rows in source_cells)
        if fid_events != int(sample['fiducial_truth_events']):
            raise RuntimeError(f'{source}: truth-pT x abs-eta fiducial event counts fail closure ({fid_events} vs {sample["fiducial_truth_events"]})')

prov=json.loads((SOURCE_RESULTS/'TTBAR_B_TRUTH_CHAIN_PROVENANCE.json').read_text())
raw_counts=read('TTBAR_B_TRUTH_STAGE_COUNTS.csv')
read('TTBAR_B_TRUTH_STAGE_TRANSFERS.csv')  # Require the analyzer's paired raw product to exist.
raw_mlb=read('TTBAR_B_MLB_ASSIGNMENT_HANDLE.csv')
validation_path=OUT/'TTBAR_B_MATCH_INDEX_BOUNDS.csv'
if not validation_path.is_file():
    raise FileNotFoundError(f'Run validate_full_truth_match_index_bounds_rdf.py after the full scan: {validation_path}')
validation=read_path(validation_path)
if {r['generator'] for r in validation} != {'PythiaSL','HerwigSL','SherpaSL'}:
    raise RuntimeError('Match-index validation does not contain exactly PythiaSL, HerwigSL and SherpaSL')
for source, sample in prov['samples'].items():
    source_rows=[r for r in validation if r['generator']==source]
    if {int(r['entries_source']) for r in source_rows} != {int(sample['entries'])}:
        raise RuntimeError(f'{source}: validator entry count does not match analyzer provenance')
    if {r['input'] for r in source_rows} != {sample['input']}:
        raise RuntimeError(f'{source}: validator input path does not match analyzer provenance')
counts=validated_stage_counts(raw_counts,validation)
transfers=validated_stage_transfers(counts)
mlb=validated_mlb_rows(raw_mlb,validation)
validate_stage_closure(counts,prov)

# Keep stage event/sumw/sumw2 and effective support beside every first-stage decision.
count_index={(r['generator'],r['pt_low_GeV'],r['pt_high_GeV'],r['abs_eta_low'],r['abs_eta_high'],r['stage']):r for r in counts}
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
        # Matching availability is a provenance/schema gate, not a physical R
        # transfer. Keep it visible and make downstream classification
        # inconclusive when this gate differs appreciably between sources.
        gate=next((r for r in valid if r['stage']=='matching_available'),None)
        gate_pull=((val(gate['ratio_to_Pythia'])-1)/val(gate['ratio_delta_method_error'])
                   if gate is not None else math.nan)
        physical_valid=[r for r in valid if r['stage']!='matching_available']
        # Earliest >2 nominal-error physical transfer is a diagnostic flag,
        # not a multiple-testing-corrected discovery claim.
        first_row=next((r for r in physical_valid if abs((val(r['ratio_to_Pythia'])-1)/val(r['ratio_delta_method_error']))>=2), None)
        stage=first_row['stage'] if first_row else ''
        a=count_index.get((generator,pl,ph,el,eh,stage),{}) if stage else {}
        ref=count_index.get(('PythiaSL',pl,ph,el,eh,stage),{}) if stage else {}
        audit=prov['samples'][generator]
        gate_flag=math.isfinite(gate_pull) and abs(gate_pull)>=2
        first.append({'generator':generator,'pt_low_GeV':pl,'pt_high_GeV':ph,'abs_eta_low':el,'abs_eta_high':eh,
                      'matching_available_gate_ratio':gate['ratio_to_Pythia'] if gate else '',
                      'matching_available_gate_error':gate['ratio_delta_method_error'] if gate else '',
                      'matching_available_gate_pull':gate_pull if math.isfinite(gate_pull) else '',
                      'matching_available_gate_status':'inconclusive_provenance_gate' if gate_flag else 'no_large_gate_difference_seen',
                      'first_physical_stage_gt2sigma':stage or 'none',
                      'physical_stage_decision':'inconclusive_provenance_gate' if gate_flag else (stage or 'no_stage_gt2sigma'),
                      'ratio':first_row['ratio_to_Pythia'] if first_row else '',
                      'ratio_error':first_row['ratio_delta_method_error'] if first_row else '',
                      'pull_from_unity':first_row['ratio_pull_from_unity'] if first_row else '',
                      'alt_num_events':a.get('numerator_events',''),'alt_den_events':a.get('denominator_events',''),
                      'alt_num_sumw':a.get('numerator_sumw',''),'alt_den_sumw':a.get('denominator_sumw',''),
                      'alt_num_sumw2':a.get('numerator_sumw2',''),'alt_den_sumw2':a.get('denominator_sumw2',''),
                      'alt_den_neff':a.get('denominator_neff',''),'pythia_den_neff':ref.get('denominator_neff',''),
                      'fiducial_unknown_match_events_source':audit.get('fiducial_truth_matching_unavailable_events',0),
                      'single_candidate_without_unique_index_source':audit.get('single_candidate_without_unique_index',0),
                      'invalid_truth_side_events_source':audit.get('invalid_truth_side_events',0),
                      'invalid_truth_kinematics_source':audit.get('invalid_truth_kinematics',0),
                      'invalid_truth_side_payload_mismatch_source':audit.get('invalid_truth_side_payload_mismatch',0),
                      'role_index_mismatch_source':audit.get('role_index_mismatch',0),
                      'count_index_mismatch_source':audit.get('count_index_mismatch',0),
                      'stage_order':'reconstructed -> unique_match -> pretag_selected -> correct_assignment -> final_selected; matching_available is a non-physical provenance gate'})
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
                   'correct_sumw2':va,'wrong_sumw2':vb,
                   'correct_assignment_purity':p,'delta_method_error':e,
                   'correct_neff':a*a/va if va>0 else '',
                   'wrong_neff':b*b/vb if vb>0 else '',
                   'combined_neff':den*den/(va+vb) if va+b!=0 and (va+vb)>0 else '',
                   'correct_events':c['events'],'wrong_events':w['events']})
write('TTBAR_B_MLB_CORRECT_ASSIGNMENT_PURITY.csv',purity)

# Data handle plot: correct-assignment purity versus existing reconstructed m_lb regions.
fig,ax=plt.subplots(figsize=(8.2,5.2))
positions=[0,1,2,3]
for g,marker in [('PythiaSL','o'),('HerwigSL','s'),('SherpaSL','^')]:
    rr=[r for r in purity if r['generator']==g]
    ax.errorbar(positions,[val(r['correct_assignment_purity']) for r in rr],yerr=[val(r['delta_method_error']) for r in rr],marker=marker,capsize=2,label=g)
ax.set_xticks(positions,['0–60','60–100','100–150','>150'])
ax.set(xlabel=r'reconstructed $m_{\ell b}$ region [GeV]',ylabel='correct assignment purity',ylim=(0,1.05),title='Full configured MC23E: m_lb assignment handle')
ax.text(0.99,0.03,'Correct assignments end near 153 GeV; the >150 bin includes a narrow edge region.',transform=ax.transAxes,ha='right',va='bottom',fontsize=8)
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
  fig.suptitle(f'Full configured MC23E b truth-stage transfer: {gen}')
  fig.tight_layout(); fig.savefig(PLOTS/f'TTBAR_B_{gen}_TRUTH_STAGE_RATIOS.png',dpi=160); fig.savefig(PLOTS/f'TTBAR_B_{gen}_TRUTH_STAGE_RATIOS.pdf'); plt.close(fig)

# Cross-check full tree entries against the direct hard-W scan. Tag-parent totals
# are recorded for context, but the selections are not equivalent to this b-chain.
wprov=json.loads((CAMPAIGN/'results'/'TTBAR_W_TRUTH_IDENTIFIED_PROVENANCE_MC23E.json').read_text())
wc=[]
for g,bs in prov['samples'].items():
    ws=wprov['samples'][g]
    bp=Path(bs['input']); wp=Path(ws['root_file'])
    wc.append({'generator':g,'b_tree_entries':bs['entries'],'w_tree_entries':ws['entries'],
      'entry_counts_equal':bs['entries']==ws['entries'],'same_resolved_file_inode':os.stat(bp).st_ino==os.stat(wp).st_ino and os.stat(bp).st_dev==os.stat(wp).st_dev,
      'w_selected_muon_parent_events':ws['selected_muon_parent_events'],'w_selected_muon_parent_sumw':ws['fit_parent_sumw'],
      'w_selected_muon_parent_sumw2':ws['fit_parent_sumw2'],
      'w_selection':wprov['event_selection'],
      'b_selection':'Electron or Muon basic, transverse mass, pT and Common MET/HyPER; unique-truth-match pretag stages; final also existing bhadtag_HyPER',
      'parent_sumw_comparison':'not equivalent: W parent is selected-muon with bLep WP85 and bHad WP77; b-stage denominators are fiducial truth b / unique-match pretag and combined e/mu'} )
write('TTBAR_B_W_PROVENANCE_CROSSCHECK.csv',wc)

# Compact machine-readable scope/consistency audit.
checks=[]
for g,s in prov['samples'].items():
    stage_den=[r for r in counts if r['generator']==g and r['stage']=='reconstructed']
    den_events=sum(int(r['denominator_events']) for r in stage_den)
    den_sumw=sum(val(r['denominator_sumw']) for r in stage_den)
    den_sumw2=sum(val(r['denominator_sumw2']) for r in stage_den)
    den_neff=den_sumw*den_sumw/den_sumw2 if den_sumw2>0 else math.nan
    checks.append({'generator':g,'entries_in_tree':s['entries'],'valid_truth_events':s['valid_truth_events'],'fiducial_truth_events':s['fiducial_truth_events'],
      'fiducial_matching_available_denominator_events':den_events,'fiducial_matching_available_sumw':den_sumw,
      'fiducial_matching_available_sumw2':den_sumw2,'fiducial_matching_available_neff':den_neff,
      'fiducial_unknown_match_events':s['fiducial_truth_matching_unavailable_events'],
      'pretag_unique_match_events':s['pretag_unique_match_events'],'correct_assignment_events':s['direct_correct_assignment_events'],
      'final_selected_events':s['final_selected_events'],'single_candidate_without_unique_index':s['single_candidate_without_unique_index'],
      'invalid_truth_side_events':s['invalid_truth_side_events'],'invalid_truth_kinematics':s['invalid_truth_kinematics'],
      'validated_checks_pass':all(s['validated'].values()),'raw_root':s['input'],'scope':prov['scope']})
write('TTBAR_B_TRUTH_CHAIN_AUDIT.csv',checks)
print(f"scope={prov['scope']}; stage_count_rows={len(counts)}; transfer_rows={len(transfers)}; first_stage_rows={len(first)}; m_lb_purity_rows={len(purity)}")
for r in checks: print(r['generator'],r['entries_in_tree'],r['fiducial_events'],r['final_selected_events'])
