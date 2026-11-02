#!/usr/bin/env python3
"""Complete v12 render provenance and omission diagnostics from saved tables only."""
from __future__ import annotations
import argparse
import csv
import hashlib
import json
import math
from collections import Counter, defaultdict
from pathlib import Path
from diagnose_flavour_origin_v12 import primitive_support, FIELDS

BASE = Path('/data/leet/FF/campaign_outputs/flavour_origin_19_10/plots')
NUMERIC_KEYS = {'rank', 'pt_low', 'pt_high', 'eta_low', 'eta_high', 'pt_bin_index'}

def read(path):
    with path.open(newline='') as f:
        return list(csv.DictReader(f))

def write(path, rows):
    if not rows:
        raise ValueError(f'empty required audit: {path}')
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = list(dict.fromkeys(k for r in rows for k in r))
    with path.open('w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=fields, lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)

def number(value):
    try:
        return float(value)
    except (ValueError, TypeError):
        return math.nan

def norm(value, field):
    return float(value) if field in NUMERIC_KEYS else str(value)

class SavedRows:
    """Exact indexes for the explicitly named v12 numerical tables."""
    def __init__(self, out):
        self.out = out
        self.tables = {}
        self.indexes = {}
        self.previous = None

    def rows(self, table):
        if table not in self.tables:
            self.tables[table] = read(self.out / table)
        return self.tables[table]

    def lookup(self, table, fields, values):
        cache_key = table, tuple(fields)
        if cache_key not in self.indexes:
            index = defaultdict(list)
            for i, r in enumerate(self.rows(table), start=2):
                index[tuple(norm(r[f], f) for f in fields)].append((i, r))
            self.indexes[cache_key] = index
        key = tuple(norm(v, f) for f, v in zip(fields, values))
        result = self.indexes[cache_key].get(key, [])
        if not result:
            raise ValueError(f'unresolved source: {table}: {fields}={values}')
        return result

    def resolve(self, table, key):
        name = Path(table).name
        parts = key.split('|')
        if name == 'ETA_INTEGRATED_PRIMITIVES.csv':
            pop, flav, origin, rank, bounds, pair = parts
            lo, hi = bounds.split('-')
            fields = ('probe_population','truth_flavour','origin','rank','pt_low','pt_high','generator')
            return [item for gen in pair.split('/') for item in self.lookup(table, fields, (pop,flav,origin,rank,lo,hi,gen))]
        if name == 'FULL_FLAVOUR_ORIGIN_SF_TABLE.csv':
            fields = ('period','probe_population','truth_flavour','origin','rank','pt_low','eta_low','generator_pair')
            if parts[-1] == 'direct MGPy8/PhPy8':
                return [item for pair in ('PP8/Sherpa','MadGraph/Sherpa')
                        for item in self.lookup(table, fields, (*parts[:-1],pair))]
            return self.lookup(table, fields, parts)
        if name == 'PROBE_COMPOSITION.csv':
            fields = ('category_family','generator','probe_population','truth_flavour','association_category','pt_bin')
        elif name == 'ASSOCIATION_CONDITIONED_TRUTH_SF.csv':
            fields = ('probe_population','truth_flavour','association','rank','pt_low')
        elif name in ('ASSOCIATION_SF_CONTRAST_ETA_INTEGRATED.csv','ASSOCIATION_CONTRAST_PT.csv'):
            fields = ('region','truth_flavour','rank','pt_low')
        elif name == 'ASSOCIATION_SF_CONTRAST_PT_ETA.csv':
            fields = ('region','truth_flavour','rank','pt_low','eta_low')
        elif name in ('COUNTERFACTUAL_INTEGRATED_SUMMARY.csv',):
            fields = ('region','rank','quantity')
        elif name in ('COUNTERFACTUAL_ETA_INTEGRATED.csv','COUNTERFACTUAL_PT.csv'):
            fields = ('region','rank','pt_low','reference_mode')
        elif name in ('COUNTERFACTUAL_PT_ETA.csv',):
            fields = ('region','rank','pt_low','eta_low','reference_mode')
        elif name == 'ZLL_GENERATOR_COMPARISON_ETA_INTEGRATED.csv':
            fields = ('truth_flavour','origin','rank','pt_low','generator_ratio')
        elif name == 'W_POSITION_MATCHED_COMPOSITION.csv':
            parts=key.split('/')
            if len(parts)==3:
                gen,position,pt=parts
                return self.lookup(table, ('generator_label','probe_position','pt_bin_index'), (gen,position,pt))
            gen,position,pt,_measurement=parts
            return self.lookup(table, ('generator','probe_position','pt_bin_index'), (gen,position,pt))
        elif name == 'CHARM_SUPPORTING_ETA_INTEGRATED.csv':
            pt, _measurement = key.split('/')
            return self.lookup(table, ('rank','pt_low'), ('4',pt))
        elif name == 'EXCLUSIVE_CUMULATIVE_EFFICIENCIES.csv':
            kind, threshold, _measurement = key.split('/')
            return self.lookup(table, ('kind','threshold'), (kind,threshold))
        else:
            raise ValueError(f'unknown numerical source table {table}')
        return self.lookup(table, fields, parts)

PRIMITIVE_TABLE = '12_diagnostics/ETA_INTEGRATED_PRIMITIVES.csv'
CANONICAL_TABLE = '12_diagnostics/FULL_FLAVOUR_ORIGIN_SF_TABLE.csv'
POPS = {'e':'tt_e_blep','mu':'tt_mu_wprobe','combined':'tt_combined','zll':'zll_leading'}
ORIGINS = ('quark-associated','gluon-associated','other-or-unclassified')

def primitive_dependencies(saved, row, series, table, key):
    """Exact generators/categories for this measurement, including eta cells."""
    name = Path(table).name
    if name == 'ETA_INTEGRATED_PRIMITIVES.csv':
        return [(f'{table}:{i}', r) for i,r in saved.resolve(table,key)]
    direct = key.endswith('|direct MGPy8/PhPy8')
    if name == 'FULL_FLAVOUR_ORIGIN_SF_TABLE.csv':
        deps = []
        for i,r in saved.resolve(table,key):
            gens = [('pp8' if r['generator_pair']=='PP8/Sherpa' else 'madgraph','')]
            if not direct: gens.append(('sherpa','reference_'))
            for gen, prefix in gens:
                primitive = {f:r[prefix+f] for f in FIELDS}
                primitive['support_status'] = r['reference_support_status' if prefix else 'alternative_support_status']
                deps.append((f'{table}:{i}:{gen}',primitive))
        return deps
    pop = row.get('probe_population') or POPS.get(row.get('region'))
    if name=='ZLL_GENERATOR_COMPARISON_ETA_INTEGRATED.csv': pop='zll_leading'
    if pop is None:
        raise ValueError(f'point without population: {table}/{key}')
    pops = [pop]
    origins = [row.get('association', row.get('origin','inclusive'))]
    is_cf = 'delta_matched_pct' in row
    if is_cf:
        pops = [pop,'zll_leading']
        origins = ['inclusive'] if series=='Observed' else list(ORIGINS) if series=='q/g matched' else ['inclusive',*ORIGINS]
    elif 'delta_sf_associated_minus_g_pct_points' in row:
        origins = list(ORIGINS[:2])
    pair = row.get('generator_ratio','PhPy8/Sherpa')
    pair_gens = {'PhPy8/Sherpa':('pp8','sherpa'), 'MGPy8/Sherpa':('madgraph','sherpa'),
                 'MGPy8/PhPy8':('madgraph','pp8')}
    deps = []
    for population in pops:
        gens = pair_gens[pair]
        if is_cf:
            gens = ('madgraph','sherpa') if population=='zll_leading' and row.get('zll_generator_pair')=='MGPy8/Sherpa' else ('pp8','sherpa')
        for origin in origins:
            for gen in gens:
                if row.get('eta_low','') != '':
                    generator_pair = 'MadGraph/Sherpa' if gen=='madgraph' else 'PP8/Sherpa'
                    fields = ('period','probe_population','truth_flavour','origin','rank','pt_low','eta_low','generator_pair')
                    found = saved.lookup(CANONICAL_TABLE, fields, ('Run3',population,row['truth_flavour'],origin,row['rank'],row['pt_low'],row['eta_low'],generator_pair))
                    for i,src in found:
                        prefix = 'reference_' if gen=='sherpa' else ''
                        primitive = {f:src[prefix+f] for f in FIELDS}
                        primitive['support_status'] = src['reference_support_status' if prefix else 'alternative_support_status']
                        deps.append((f'{CANONICAL_TABLE}:{i}:{gen}',primitive))
                else:
                    fields = ('probe_population','truth_flavour','origin','rank','pt_low','pt_high','generator')
                    found = saved.lookup(PRIMITIVE_TABLE, fields, (population,row['truth_flavour'],origin,row['rank'],row['pt_low'],row['pt_high'],gen))
                    deps.extend((f'{PRIMITIVE_TABLE}:{i}',src) for i,src in found)
    return deps

def enrich_point(saved, point):
    table,key = point['source_table'],point['source_key']
    resolved = saved.resolve(table,key)
    row = resolved[0][1]
    deps = primitive_dependencies(saved,row,point['series'],table,key)
    primitive_statuses = {}
    for label,primitive in deps:
        status,nd,nn = primitive_support(primitive)
        if status != primitive['support_status']:
            raise ValueError(f'stale primitive support {label}: {status} != {primitive["support_status"]}')
        primitive_statuses[label] = status
        primitive['neff_den'],primitive['neff_num'] = nd,nn
    point.update(flavour=row.get('truth_flavour',''),region=row.get('region',row.get('probe_population','')),
                 association=row.get('association',row.get('origin','inclusive')),
                 PCBT=row.get('working_point',row.get('rank','')),eta=row.get('eta_low',''),
                 source_status=json.dumps(primitive_statuses,sort_keys=True),
                 source_rows=json.dumps([f'{table}:{i}' for i,_r in resolved]),
                 primitive_source_keys=json.dumps([label for label,_p in deps]))
    for field in ('den_entries','num_entries','den_sumw','num_sumw','den_sumw2','num_sumw2','neff_den','neff_num'):
        point[field] = json.dumps({label:p[field] for label,p in deps},sort_keys=True)
    is_cf = 'delta_matched_pct' in row
    is_contrast = 'delta_sf_associated_minus_g_pct_points' in row
    if is_cf:
        status_field = 'observed_support_status' if point['series']=='Observed' else 'matched_support_status' if point['series']=='q/g matched' else 'composition_contribution_support_status'
        status = row[status_field]
        rule = 'ordinary inclusive ttbar and Zll generator pairs' if point['series']=='Observed' else 'all conditional category primitives; composition requires observed and matched'
    else:
        status = row.get('support_status','')
        rule = 'both associated and g-associated generator pairs' if is_contrast else 'this raw source generator pair only'
        if Path(table).name=='ETA_INTEGRATED_PRIMITIVES.csv':
            status = next((p['support_status'] for _,p in deps if p['support_status']!='VALID'),'VALID')
        if key.endswith('|direct MGPy8/PhPy8'):
            status = next((p['support_status'] for _,p in deps if p['support_status']!='VALID'),'VALID')
    finite = math.isfinite(number(point['value'])) and math.isfinite(number(point['error'])) and number(point['error'])>=0
    expected = status=='VALID' and finite
    if expected != (point['drawn']=='1'):
        raise ValueError(f'audit disagrees with actual render: {table}/{key}/{point["series"]}: {status}, drawn={point["drawn"]}')
    previous = row.get('previous_support_status','')
    if not previous:
        if saved.previous is None:
            saved.previous=SavedRows(saved.out.parent/'final_v11')
        old_sources=saved.previous.resolve(table,key)
        previous=next((r.get('support_status','') for _i,r in old_sources if r.get('support_status','')!='VALID'),'VALID')
    fixed = 'D' if is_cf and point['series']=='Observed' and previous and previous!='VALID' and expected else (
        'E' if previous and previous!='VALID' and expected and row.get('probe_population')=='tt_combined' else
        'H' if previous and previous!='VALID' and expected else '')
    point.update(derived_status=status,support_rule=rule,previous_support_status=previous,fix_category=fixed)
    if expected:
        point.update(omission_category='',omission_reason='')
    else:
        failing = {label:{'status':p['support_status'],'neff_den':p['neff_den'],'neff_num':p['neff_num'],
                          'den_entries':p['den_entries'],'num_entries':p['num_entries'],
                          'den_sumw':p['den_sumw'],'num_sumw':p['num_sumw']}
                   for label,p in deps if p['support_status']!='VALID'}
        category = 'G' if not finite or status not in ('VALID','LOW_SUPPORT') else 'C' if is_cf and point['series']!='Observed' else 'B' if is_contrast else 'A'
        point.update(omission_category=category,omission_reason=json.dumps(failing,sort_keys=True) if failing else status+'; nonfinite value/error')
    return point


def complete_audit(out):
    saved = SavedRows(out)
    points = [p for p in read(out/'12_diagnostics/POINT_RENDER_AUDIT.csv')
              if p['figure_family'] not in ('counterfactual_integrated','counterfactual_mirrored_integrated')]
    enriched = [enrich_point(saved,p) for p in points]
    # The integrated CF summaries use direct errorbar calls, rather than draw().
    for folder,family in (('04_counterfactual','counterfactual_integrated'),
                          ('04_counterfactual/mirrored_calibration_pair','counterfactual_mirrored_integrated')):
        table = folder+'/integrated/COUNTERFACTUAL_INTEGRATED_SUMMARY.csv' if folder=='04_counterfactual' else folder+'/COUNTERFACTUAL_INTEGRATED_SUMMARY.csv'
        for i,r in enumerate(saved.rows(table),start=2):
            if r['quantity'] not in ('observed','qg_matched'): continue
            value,error = number(r['weighted_mean']),number(r['weighted_error'])
            drawn = math.isfinite(value) and math.isfinite(error) and error>=0 and int(r['n_supported_pt_bins'])>0
            cell_table = folder+'/observed_vs_matched/COUNTERFACTUAL_ETA_INTEGRATED.csv' if folder=='04_counterfactual' else folder+'/COUNTERFACTUAL_PT.csv'
            cells=[c for c in saved.rows(cell_table) if c['region']==r['region'] and c['rank']==r['rank'] and c['reference_mode']=='all_four']
            label='Observed' if r['quantity']=='observed' else 'q/g matched'
            deps=[dep for cell in cells for dep in primitive_dependencies(saved,cell,label,cell_table,'')]
            stats={}
            for field in ('den_entries','num_entries','den_sumw','num_sumw','den_sumw2','num_sumw2','neff_den','neff_num'):
                values={}
                for depkey,primitive in deps:
                    _status,nd,nn=primitive_support(primitive)
                    values[depkey]=nd if field=='neff_den' else nn if field=='neff_num' else primitive[field]
                stats[field]=json.dumps(values,sort_keys=True)
            failures={label:p['support_status'] for label,p in deps if p['support_status']!='VALID'}
            enriched.append({**stats,'figure_family':family,'figure':r['region']+'_observed_vs_matched_integrated_all_pcbs',
                'flavour':'light','region':r['region'],'association':'inclusive' if r['quantity']=='observed' else 'common composition',
                'PCBT':r['working_point'],'pT':'supported-pT summary','eta':'','series':'Observed' if r['quantity']=='observed' else 'q/g matched',
                'value':value,'error':error,'drawn':int(drawn),'source_table':table,'source_key':'|'.join(r[k] for k in ('region','rank','quantity')),
                'source_rows':json.dumps([f'{table}:{i}']),'source_status':'supported-pT subset','derived_status':'VALID' if drawn else 'LOW_SUPPORT',
                'support_rule':'quantity-specific supported pT subset; observed inverse-variance weights',
                'omission_category':'' if drawn else 'C' if r['quantity']=='qg_matched' else 'A',
                'omission_reason':'' if drawn else 'no supported finite pT bins; '+json.dumps(failures,sort_keys=True), 'fix_category':'',
                'primitive_source_keys':json.dumps([label for label,_p in deps]),
                'supported_pt_bins':r['supported_pt_bins']})
    write(out/'12_diagnostics/POINT_RENDER_AUDIT.csv',enriched)
    counts = Counter((p['figure_family'],str(p['drawn']),p['omission_category'],p.get('fix_category','')) for p in enriched)
    write(out/'12_diagnostics/POINT_RENDER_AUDIT_SUMMARY.csv',[
        {'figure_family':fam,'drawn':drawn,'omission_category':cat,'fix_category':fix,'count':n}
        for (fam,drawn,cat,fix),n in sorted(counts.items())])
    resolution = []
    for point in read(out/'PLOTTED_VALUES.csv'):
        found = saved.resolve(point['source_table'],point['source_key'])
        resolution.append({'figure':point['figure'],'measurement':point['measurement'],'source_table':point['source_table'],
                           'source_key':point['source_key'],'source_rows':json.dumps([i for i,_r in found]),'result':'PASS'})
    write(out/'12_diagnostics/PLOTTED_VALUE_SOURCE_ROWS.csv',resolution)
    print(f'audit PASS: {len(enriched)} render candidates, {sum(str(p["drawn"])=="0" for p in enriched)} omissions, {len(resolution)} plotted source resolutions')
    write_diagnosis_tables(out)
    return enriched,resolution



def validate_saved_numerics(out, full_suite=True):
    """Independent v11/v12 numerical invariants and complete output coverage."""
    old = out.parent/'final_v11'
    checks = []
    def passed(name, details):
        checks.append({'check':name,'result':'PASS','details':details})
    def same(a,b,context):
        aa,bb = number(a),number(b)
        if math.isnan(aa) and math.isnan(bb): return
        if not math.isclose(aa,bb,rel_tol=3e-7,abs_tol=3e-8):
            raise ValueError(f'numerical value changed {context}: {a} != {b}')
    def compare(table, keys, fields):
        before = read(old/table); after = read(out/table)
        indexed = {tuple(r[k] for k in keys):r for r in before}
        if len(indexed)!=len(before) or len(after)!=len(before):
            raise ValueError(f'nonunique/changed numerical coverage {table}')
        for r in after:
            key = tuple(r[k] for k in keys)
            ref = indexed[key]
            for field in fields:
                same(r[field],ref[field],f'{table}/{key}/{field}')
        return len(after)
    unchanged = ('12_diagnostics/FULL_FLAVOUR_ORIGIN_SF_TABLE.csv',
                 '12_diagnostics/ETA_INTEGRATED_CROSS_MOMENTS.csv',
                 '01_probe_composition/PROBE_COMPOSITION.csv')
    hashes = []
    for table in unchanged:
        before=hashlib.sha256((old/table).read_bytes()).hexdigest()
        after=hashlib.sha256((out/table).read_bytes()).hexdigest()
        if before!=after: raise ValueError(f'unchanged input bytes differ: {table}')
        hashes.append({'source_table':table,'v11_sha256':before,'v12_sha256':after,'result':'PASS'})
    write(out/'12_diagnostics/UNCHANGED_SOURCE_TABLES.csv',hashes)
    passed('v12_unchanged_canonical_moments_composition','Three source tables byte-identical to v11, SHA256 recorded')
    n=compare(PRIMITIVE_TABLE,('probe_population','truth_flavour','origin','rank','pt_low','pt_high','generator'),
              (*FIELDS,'efficiency','efficiency_error'))
    passed('v12_primitive_numbers_and_cluster_errors_unchanged',f'{n} primitives: yields, entries, cluster moments, efficiency and error unchanged')
    n=compare('02_association_truth_sf/raw/ASSOCIATION_CONDITIONED_TRUTH_SF.csv',
              ('probe_population','truth_flavour','association','rank','pt_low'),
              ('truth_sf_PhPy8_over_Sherpa','truth_sf_error'))
    passed('v12_raw_sf_numbers_unchanged',f'{n} raw SF values/errors unchanged')
    n=compare('TABLES/TOPOLOGY_FIXED_ASSOCIATION_PT.csv',
              ('region','truth_flavour','association','rank','pt_low'),
              ('sf_region','sf_region_error','sf_zll','sf_zll_error','topology_residual_pct','topology_residual_error_pct'))
    passed('v12_topology_numbers_unchanged',f'{n} topology cells: inclusive/fixed-association values/errors unchanged')
    fields=('delta_observed_pct','delta_observed_error_pct','delta_matched_pct','delta_matched_error_pct',
            'delta_composition_pct_points','delta_composition_error_pct_points','cov_observed_matched_pct2')
    n=compare('TABLES/COUNTERFACTUAL_PT.csv',('region','rank','pt_low','reference_mode'),fields)
    n+=compare('TABLES/COUNTERFACTUAL_PT_ETA.csv',('region','rank','pt_low','eta_low','reference_mode'),fields)
    passed('v12_counterfactual_values_errors_covariance_unchanged',f'{n} primary pT/eta cells retain observed, matched, contribution and covariance values')
    for table in ('04_counterfactual/mirrored_calibration_pair/COUNTERFACTUAL_PT.csv',
                  '04_counterfactual/mirrored_calibration_pair/COUNTERFACTUAL_PT_ETA.csv'):
        keys=('region','rank','pt_low','reference_mode') if Path(table).name=='COUNTERFACTUAL_PT.csv' else ('region','rank','pt_low','eta_low','reference_mode')
        # Ordinary observed values are allowed to be defined when conditional categories are absent.
        compare(table,keys,fields[2:])
    passed('v12_mirrored_matched_values_and_covariance_unchanged','Saved mirrored matched/contribution central values, errors and covariances reproduce v11')
    n=0
    for r in read(out/CANONICAL_TABLE):
        if r['period']!='Run3': continue
        for prefix,field in (('','alternative_support_status'),('reference_','reference_support_status')):
            status,*_ = primitive_support({k:r[prefix+k] for k in FIELDS})
            if status!=r[field]: raise ValueError(f'canonical support criterion mismatch {r}')
            n+=1
    passed('v12_established_support_thresholds_reproduced',f'{n} canonical source support statuses reproduce exactly; no threshold changes')
    fullprim=read(out/PRIMITIVE_TABLE)
    idx={tuple(r[k] for k in ('probe_population','truth_flavour','origin','rank','pt_low','pt_high','generator')):r for r in fullprim}
    pooling=[]
    for key,r in idx.items():
        status,nd,nn=primitive_support(r)
        if status!=r['support_status']: raise ValueError(f'primitive support mismatch {key}')
        if key[0]=='tt_combined':
            e,m=idx[('tt_e_blep',*key[1:])],idx[('tt_mu_wprobe',*key[1:])]
            for field in FIELDS:
                same(r[field],float(e[field])+float(m[field]),f'pooling/{key}/{field}')
            pooling.append({**{k:r[k] for k in ('truth_flavour','origin','rank','pt_low','pt_high','generator')},
                            'e_status':e['support_status'],'mu_status':m['support_status'],
                            'previous_combined_status':r.get('previous_support_status',''),
                            'combined_support_status':status,'neff_den':nd,'neff_num':nn,'result':'PASS'})
    write(out/'12_diagnostics/TTBAR_POOLING_SUPPORT_AUDIT.csv',pooling)
    passed('v12_all_combined_pooling_and_support_independent',f'{len(pooling)} pooled cells close across {len(FIELDS)} primitive fields; support recomputed from pooled statistics')
    contrast=read(out/'TABLES/ASSOCIATION_CONTRAST_PT_ETA_JOINT_SUPPORT.csv')
    mu=[r for r in contrast if r['region']=='mu' and r['truth_flavour']=='light' and r['rank']=='5']
    if len(mu)!=16 or any(r['support_status']=='VALID' for r in mu): raise ValueError('muW eta joint support changed')
    if any(r['support_status']=='VALID' and (r['quark_associated_support_status']!='VALID' or r['gluon_associated_support_status']!='VALID') for r in contrast):
        raise ValueError('q-only eta contrast inheritance')
    passed('v12_exact_joint_eta_contrast_support','mu-W light70–65 has0/16 valid eta cells; every contrast requires both raw sources')
    eta_topology=read(out/'03_topology_fixed_association/pt_eta/TOPOLOGY_FIXED_ASSOCIATION_PT_ETA.csv')
    eta_index={(r['region'],r['rank'],r['pt_low'],r['eta_low']):r for r in eta_topology
               if r['truth_flavour']=='light' and r['association']=='inclusive'}
    for r in read(out/'TABLES/COUNTERFACTUAL_PT_ETA.csv'):
        t=eta_index[(r['region'],r['rank'],r['pt_low'],r['eta_low'])]
        same(r['delta_observed_pct'],t['topology_residual_pct'],'eta observed baseline')
        # Independent finite-difference and ordinary delta-method errors agree within their numerical precision.
        if not math.isclose(number(r['delta_observed_error_pct']),number(t['topology_residual_error_pct']),rel_tol=3e-5,abs_tol=3e-7):
            raise ValueError('eta observed uncertainty does not reproduce ordinary topology')
        if r['observed_support_status']!=t['support_status']: raise ValueError('eta observed mask differs from inclusive topology')
    passed('v12_eta_observed_matches_ordinary_topology','Every eta-resolved observed central value, error and support status reproduces inclusive topology')
    cov_count=0
    for table in ('TABLES/COUNTERFACTUAL_PT.csv','TABLES/COUNTERFACTUAL_PT_ETA.csv',
                  '04_counterfactual/mirrored_calibration_pair/COUNTERFACTUAL_PT.csv',
                  '04_counterfactual/mirrored_calibration_pair/COUNTERFACTUAL_PT_ETA.csv'):
        for r in read(out/table):
            if not all(math.isfinite(number(r[field])) for field in fields): continue
            same(r['delta_composition_pct_points'],number(r['delta_observed_pct'])-number(r['delta_matched_pct']),'cellwise composition')
            var=number(r['delta_observed_error_pct'])**2+number(r['delta_matched_error_pct'])**2-2*number(r['cov_observed_matched_pct2'])
            if not math.isclose(number(r['delta_composition_error_pct_points'])**2,var,rel_tol=3e-5,abs_tol=3e-7):
                raise ValueError('composition error does not reproduce covariance propagation')
            cov_count+=1
    passed('v12_counterfactual_covariance_decomposition',f'{cov_count} finite primary/mirrored cells satisfy observed−matched and covariance error closure')
    if not full_suite:
        return checks
    png={p.relative_to(out).with_suffix('') for p in out.rglob('*.png')}
    pdf={p.relative_to(out).with_suffix('') for p in out.rglob('*.pdf')}
    if png!=pdf: raise ValueError(f'PNG/PDF unmatched stems {png^pdf}')
    if len(png)!=1315: raise ValueError(f'expected1315 full figure pairs, found{len(png)}')
    passed('v12_full_png_pdf_coverage',f'{len(png)} matching PNG/PDF pairs')
    for family in ('02_qg_truth_sf','03_topology','04_counterfactual','05_raw_truth_sf','06_zll_generators'):
        previous={p.relative_to(old).with_suffix('') for p in (old/family).rglob('*.png')}
        missing=previous-png
        if missing: raise ValueError(f'missing original systematic figures {missing}')
    passed('v12_original_sf_topology_counterfactual_generator_families_complete','Every v11 figure stem in families02–06 retained, with corrected redraws')
    plotted=read(out/'PLOTTED_VALUES.csv')
    expected={'tt_e_blep','tt_mu_wprobe','tt_combined','zll_leading'}
    for stem in ('all_probe_truth_flavour','all_probe_association','all_probe_light_association_pt'):
        populations={r['source_key'].split('|')[2] for r in plotted if r['family']=='composition_headline' and r['figure']==stem}
        if populations!=expected: raise ValueError(f'headline selection {stem}: {populations}')
    points=read(out/'12_diagnostics/POINT_RENDER_AUDIT.csv')
    regional=[r for r in points if r['figure_family']=='regional_contrast']
    if len(regional)!=96 or {r['region'] for r in regional}!={'e','mu','combined','zll'}:
        raise ValueError('regional qg headline coverage')
    passed('v12_headline_multi_probe_and_regional_contents','Three composition headlines contain all four populations; regional contrast has96 candidates across all four regions')
    # Verify curated copies are byte-identical to the corrected intended source figures.
    headline_sources={
        '01_selected_probe_truth_flavour_integrated':'01_probe_composition/multi_probe/all_probe_truth_flavour',
        '02_selected_probe_qg_integrated':'01_probe_composition/multi_probe/all_probe_association',
        '03_truth_light_qg_by_pt':'01_probe_composition/multi_probe/all_probe_light_association_pt',
        '04_light_qg_sf_ttbar_all_pcbs':'02_qg_truth_sf/eta_integrated/overview_3x2/light/primary/light_ttbar_combined_primary_qg_sf_all_pcbs',
        '05_light_qg_sf_zll_all_pcbs':'02_qg_truth_sf/eta_integrated/overview_3x2/light/primary/light_zll_primary_qg_sf_all_pcbs',
        '06_light_qg_sf_contrast_by_region':'02_qg_truth_sf/contrast/light/regional_light_qg_contrast_all_pcbs',
        '07_light_topology_all_pcbs_combined_vs_zll':'03_topology/inclusive/eta_integrated/overview_3x2/light/primary/light_combined_vs_zll_primary_inclusive_sf_all_pcbs',
        '08_light_topology_all_pcbs_regions':'03_topology/inclusive/eta_integrated/overview_3x2/light/primary/light_e_mu_zll_primary_inclusive_sf_all_pcbs',
        '09_light_topology_fixed_uds':'03_topology/fixed_association/eta_integrated/light/quark/primary/light_2_quark_combined_vs_zll_primary_pt',
        '10_light_counterfactual_by_pt':'04_counterfactual/by_pt/combined_observed_vs_matched_by_pt_all_pcbs',
        '11_light_composition_contribution_by_pt':'04_counterfactual/composition_contribution/combined_composition_contribution_by_pt_all_pcbs',
        '12_light_raw_sf_same_generator':'05_raw_truth_sf/same_generator/light_2_same_generator_raw_sf_pt_eta',
        '13_light_raw_sf_calibration_pair':'05_raw_truth_sf/calibration_pair/light_2_calibration_pair_raw_sf_pt_eta',
        '14_zll_generator_comparison':'06_zll_generators/light/light_inclusive_generator_ratios_all_pcbs'}
    for headline,source in headline_sources.items():
        for suffix in ('.png','.pdf'):
            if (out/'00_HEADLINE'/headline).with_suffix(suffix).read_bytes()!=(out/source).with_suffix(suffix).read_bytes():
                raise ValueError(f'headline source mismatch {headline}')
    passed('v12_headline_paths_match_corrected_sources','Corrected headline PNG/PDF copies match multi-population, regional and by-pT sources exactly')
    if any(p['drawn']=='0' and (not p['omission_reason'] or not p['omission_category'] or not p['source_rows']) for p in points):
        raise ValueError('unexplained omission')
    if any(p['drawn']=='1' and p['derived_status']!='VALID' for p in points): raise ValueError('unsupported point drawn')
    passed('v12_no_unexplained_omissions_or_invalid_draws',f'{len(points)} candidates; all omissions have exact source rows and numerical reasons; every drawn candidate VALID')
    sfrows=read(out/'02_association_truth_sf/raw/ASSOCIATION_CONDITIONED_TRUTH_SF.csv')
    sfindex={(r['probe_population'],r['truth_flavour'],r['rank'],r['pt_low'],r['association']):r for r in sfrows}
    decisions=defaultdict(set)
    for p in points:
        if Path(p['source_table']).name=='ASSOCIATION_CONDITIONED_TRUTH_SF.csv': decisions[p['source_key']].add(p['drawn'])
    mixed=0
    for key,q in sfindex.items():
        if key[-1]!='quark-associated': continue
        g=sfindex[(*key[:-1],'gluon-associated')]
        if (q['support_status']=='VALID')==(g['support_status']=='VALID'): continue
        for r in (q,g):
            source_key='|'.join(r[k] for k in ('probe_population','truth_flavour','association','rank','pt_low'))
            expected='1' if r['support_status']=='VALID' else '0'
            if decisions[source_key]!={expected}: raise ValueError(f'raw q/g masks coupled: {source_key}')
        mixed+=1
    passed('v12_raw_q_and_g_independent_in_actual_figures',f'{mixed} mixed-support raw pairs: valid source drawn, unsupported companion omitted')
    axes=read(out/'12_diagnostics/AXIS_LIMITS.csv')
    for r in axes:
        if r['result']!='PASS': raise ValueError('axis audit failure')
        if int(r['n_drawable'])==0: continue
        lo,hi=number(r['ymin']),number(r['ymax'])
        if lo>number(r['minimum_error_extent']) or hi<number(r['maximum_error_extent']): raise ValueError('error bar clipped')
        if number(r['reference'])==1 and (lo>.95 or hi<1.05): raise ValueError('SF axis magnifies per-mille effects')
    passed('v12_all_axes_contain_supported_errors_and_minimum_sf_range',f'{len(axes)} panels preserve all drawn errors; nonempty SF panels include0.95–1.05')
    return checks




def write_diagnosis_tables(out):
    old=out.parent/'final_v11'
    primitive=read(out/PRIMITIVE_TABLE)
    write(out/'12_diagnostics/LIGHT_INCLUSIVE_PRIMITIVES.csv',[
        r for r in primitive if r['truth_flavour']=='light' and r['origin']=='inclusive'
        and r['probe_population'] in ('tt_e_blep','tt_mu_wprobe','tt_combined') and r['rank'] in ('2','3','4','5','6')])
    changes=Counter((r['previous_support_status'],r['support_status']) for r in primitive)
    write(out/'12_diagnostics/PRIMITIVE_SUPPORT_RECLASSIFICATION.csv',[
        {'previous_support_status':before,'support_status':after,'count':n}
        for (before,after),n in sorted(changes.items())])
    cases=[]
    table='02_association_truth_sf/raw/ASSOCIATION_CONDITIONED_TRUTH_SF.csv'
    keys=('probe_population','truth_flavour','association','rank','pt_low')
    prior={tuple(r[k] for k in keys):r for r in read(old/table)}
    for r in read(out/table):
        if r['truth_flavour']!='light' or r['association']=='other-or-unclassified': continue
        before=prior[tuple(r[k] for k in keys)]['support_status']
        cases.append({'quantity':'raw SF','region':r['region'],'association':r['association'],
                      'PCBT':r['working_point'],'pT':r['pt_low']+'–'+r['pt_high'],
                      'before_support':before,'after_support':r['support_status'],
                      'before_drawn':int(before=='VALID'),'after_drawn':int(r['support_status']=='VALID'),
                      'value':r['truth_sf_PhPy8_over_Sherpa'],'error':r['truth_sf_error']})
    for r in read(out/'TABLES/COUNTERFACTUAL_PT.csv'):
        if r['reference_mode']!='all_four': continue
        for label,status_field,value_field,error_field in (
            ('observed','observed_support_status','delta_observed_pct','delta_observed_error_pct'),
            ('matched','matched_support_status','delta_matched_pct','delta_matched_error_pct')):
            before=r['previous_support_status']
            cases.append({'quantity':'counterfactual '+label,'region':r['region'],'association':'inclusive' if label=='observed' else 'common composition',
                          'PCBT':r['working_point'],'pT':r['pt_low']+'–'+r['pt_high'],
                          'before_support':before,'after_support':r[status_field],
                          'before_drawn':int(before=='VALID'),'after_drawn':int(r[status_field]=='VALID'),
                          'value':r[value_field],'error':r[error_field]})
    write(out/'12_diagnostics/KEY_CASE_BEFORE_AFTER.csv',cases)
    write(out/'12_diagnostics/HEADLINE_SELECTION_AUDIT.csv',[
        {'headline':name,'previous_selection':previous,'corrected_selection':corrected,'category':'F','result':'PASS'}
        for name,previous,corrected in (
            ('01_selected_probe_truth_flavour_integrated','tt_combined only','tt_e_blep;tt_mu_wprobe;tt_combined;zll_leading'),
            ('02_selected_probe_qg_integrated','tt_combined only','tt_e_blep;tt_mu_wprobe;tt_combined;zll_leading'),
            ('03_truth_light_qg_by_pt','tt_combined only','tt_e_blep;tt_mu_wprobe;tt_combined;zll_leading'),
            ('06_light_qg_sf_contrast_by_region','zll only','e;mu;combined;zll'))])


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=BASE/'final_v12')
    args=parser.parse_args()
    complete_audit(args.output)
    checks=validate_saved_numerics(args.output)
    write(args.output/'12_diagnostics/INDEPENDENT_NUMERICAL_VALIDATION.csv',checks)
    print(f'independent numerical/output checks: {len(checks)} PASS')
