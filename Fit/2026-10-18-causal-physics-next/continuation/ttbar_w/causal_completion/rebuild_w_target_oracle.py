#!/usr/bin/env python3
"""Rebuild the cheap direct-M source-shape oracle from the retained target table."""
import csv
import math
from pathlib import Path

HERE=Path(__file__).resolve().parent
TARGET=HERE/'W_DIRECT_M_FITVISIBLE_SV_TARGETS.csv'
OUTPUT=HERE/'W_DIRECT_M_FITVISIBLE_SV_ORACLE.csv'
GENERATORS=('PythiaSL','HerwigSL','SherpaSL')
STATES=('2W','1W','0W','unknown')
SV_STATES=('no_valid_SV','both_valid','one_valid_SV')
ORIGINS=('hard_W_c_daughter','other_truth_c_jet','unknown_hard_W_c_role')

def add(a,b):
    return {k:a[k]+b[k] for k in ('events','sumw','sumw2')}

def combine(items):
    result={'events':0,'sumw':0.0,'sumw2':0.0}
    for item in items:
        result=add(result,item)
    return result

def main():
    rows=list(csv.DictReader(TARGET.open(encoding='utf-8',newline='')))
    if len(rows)!=576:
        raise RuntimeError(f'{TARGET}: expected 576 rows, found {len(rows)}')
    cells={}
    for r in rows:
        key=(r['generator'],int(r['c_leg_WP']),r['ordered_fit_flavour_pair'],r['direct_hard_W_state'],r['fit_pair_SV_state'],r['selected_c_origin'])
        d={'events':int(r['events']),'sumw':float(r['sumw']),'sumw2':float(r['sumw2'])}
        cells[key]=d
    def cell(g,wp,pair,state,sv):
        return combine(cells.get((g,wp,pair,state,sv,origin),{'events':0,'sumw':0.0,'sumw2':0.0}) for origin in ORIGINS)
    def total(g,wp,pair,state):
        return combine(cell(g,wp,pair,state,sv) for sv in SV_STATES)
    out=[]
    for alt in ('HerwigSL','SherpaSL'):
        for wp in (85,90):
            for pair in ('lc','cl'):
                nom={(s,sv):cell('PythiaSL',wp,pair,s,sv) for s in STATES for sv in SV_STATES}
                other={(s,sv):cell(alt,wp,pair,s,sv) for s in STATES for sv in SV_STATES}
                ns={s:total('PythiaSL',wp,pair,s) for s in STATES}
                aa={s:total(alt,wp,pair,s) for s in STATES}
                nk=ns['2W']['sumw']+ns['1W']['sumw']+ns['0W']['sumw']
                ak=aa['2W']['sumw']+aa['1W']['sumw']+aa['0W']['sumw']
                nt=nk+ns['unknown']['sumw']; at=ak+aa['unknown']['sumw']
                base={'generator':alt,'c_leg_pt_GeV':'20_40','c_leg_WP':wp,'partner_rank':1,'ordered_fit_flavour_pair':pair,
                      'P2W_known_Pythia':ns['2W']['sumw']/nk if nk else '',
                      'P2W_known_alternative':aa['2W']['sumw']/ak if ak else '',
                      'alternative_unknown_sumw':aa['unknown']['sumw'],
                      'source_events_Pythia':sum(ns[s]['events'] for s in STATES),
                      'source_events_alternative':sum(aa[s]['events'] for s in STATES),
                      'status':'PASS total-preserving known-only 2W vs (0W+1W); unknown untouched; 3-bin diagonal Sumw2 shape diagnostic'}
                valid=(nk>0 and ak>0 and nt>0 and at>0 and 0<=ns['2W']['sumw']/nk<=1 and aa['2W']['sumw']>0 and aa['1W']['sumw']+aa['0W']['sumw']>0)
                if not valid:
                    out.append({**base,'status':'insufficient or nonpositive signed-weight support'})
                    continue
                target=ns['2W']['sumw']/nk
                f2=target*ak/aa['2W']['sumw']
                fnon=(1-target)*ak/(aa['1W']['sumw']+aa['0W']['sumw'])
                scale=at/nt
                rawchi=fixchi=0.0
                for sv in SV_STATES:
                    n=sum(nom[s,sv]['sumw'] for s in STATES)
                    nv=sum(nom[s,sv]['sumw2'] for s in STATES)
                    a2=other['2W',sv]['sumw']; a2v=other['2W',sv]['sumw2']
                    an=other['1W',sv]['sumw']+other['0W',sv]['sumw']
                    anv=other['1W',sv]['sumw2']+other['0W',sv]['sumw2']
                    au=other['unknown',sv]['sumw']; auv=other['unknown',sv]['sumw2']
                    raw=a2+an+au; rawv=a2v+anv+auv
                    fixed=a2*f2+an*fnon+au
                    fixedv=a2v*f2*f2+anv*fnon*fnon+auv
                    d=rawv+scale*scale*nv; df=fixedv+scale*scale*nv
                    if d>0: rawchi+=(raw-scale*n)**2/d
                    if df>0: fixchi+=(fixed-scale*n)**2/df
                after=(aa['2W']['sumw']*f2+(aa['1W']['sumw']+aa['0W']['sumw'])*fnon)+aa['unknown']['sumw']
                if not math.isclose(after,at,rel_tol=1e-10,abs_tol=1e-7):
                    raise RuntimeError(f'{alt} WP{wp} {pair}: total preservation failed')
                out.append({**base,'delta_P2W_known_pp':100*(aa['2W']['sumw']/ak-target),
                    'M_factor_2W':f2,'M_factor_known_0or1W':fnon,'unknown_factor':1.0,
                    'Pythia_to_alternative_total_scale_for_shape_comparison':scale,
                    'raw_shape_chi2':rawchi,'known_only_M_shape_chi2':fixchi,
                    'shape_chi2_fraction_reduction':(rawchi-fixchi)/rawchi if rawchi>0 else '',
                    'alternative_total_before':at,'alternative_total_after':after})
    import io
    buf=io.StringIO(newline='')
    w=csv.DictWriter(buf,fieldnames=list(out[0]));w.writeheader();w.writerows(out)
    content=buf.getvalue()
    if OUTPUT.exists() and OUTPUT.read_text(encoding='utf-8')!=content:
        raise FileExistsError(f'{OUTPUT}: existing result differs; refusing to overwrite')
    OUTPUT.write_text(content,encoding='utf-8') if not OUTPUT.exists() else None
    print(f'wrote/reused {OUTPUT} ({len(out)} rows)')

if __name__=='__main__': main()
