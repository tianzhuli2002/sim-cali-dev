"""Audit two separate lb/bl rate scopes using established 1_10 parent extraction."""
from pathlib import Path
import csv, math

ROOT = Path(__file__).resolve().parents[4]
OUT = Path(__file__).resolve().parent
SOURCE = ROOT / 'Postprocess/diagnostics/wprobe_fullstat_1_10/generator_transfer'
PAIRS = ('lb','bl','cb','bc','bb')
GENERATORS = ('Sherpa','Powheg+Pythia','Powheg+Herwig')
ORIENTATIONS = (('Sherpa_to_PP',GENERATORS[0],GENERATORS[1]),('PP_to_PH',GENERATORS[1],GENERATORS[2]))


def read(name):
    with (SOURCE/name).open() as handle:
        return list(csv.DictReader(handle))


def write(name, rows):
    with (OUT/name).open('w', newline='') as handle:
        writer = csv.DictWriter(handle,fieldnames=list(rows[0]))
        writer.writeheader();writer.writerows(rows)


def ratio(n, a, vn, va):
    if n <= 0 or a <= 0:
        return '', '', 'FAIL_NONPOSITIVE_SIGNED_COMPONENT'
    value = a/n
    return value, math.sqrt(va/n**2+a*a*vn/n**4), 'WARN_LOW_EFFECTIVE_STATS' if min(n*n/vn if vn else 0,a*a/va if va else 0)<10 else 'PASS'


def bpt(pair, cell):
    leading, subleading = cell.split('x')
    # lb/cb carry bottom in W2; bl/bc carry bottom in W1. bb has both.
    return subleading if pair in ('lb','cb') else leading if pair in ('bl','bc') else leading+';'+subleading


def main():
    fine=read('r1c_by_pt_pcbt.csv');native=read('r1c_by_pt.csv');inclusive=read('r1c_inclusive.csv')
    # Validate authoritative extracted rank cells close to the native and inclusive tables.
    checks=[]
    for gen in GENERATORS:
        for pair in PAIRS:
            for row in [r for r in native if r['generator']==gen]:
                selected=[r for r in fine if r['generator']==gen and r['pt_cell']==row['pt_cell']]
                assert len(selected)==36, (gen,pair,row['pt_cell'],len(selected))
                for field in ('N_'+pair,'V_'+pair):
                    summed=sum(float(r[field]) for r in selected)
                    expected=float(row[field])
                    assert math.isclose(summed,expected,rel_tol=1e-10,abs_tol=1e-8),(gen,row['pt_cell'],field,summed,expected)
                    checks.append(dict(generator=gen,pair=pair,ordered_pt_cell=row['pt_cell'],quantity=field,sum_rank_cells=summed,parent=expected,status='PASS'))
            parent=next(r for r in inclusive if r['generator']==gen)
            for field in ('N_'+pair,'V_'+pair):
                total=sum(float(r[field]) for r in native if r['generator']==gen)
                assert math.isclose(total,float(parent[field]),rel_tol=1e-10,abs_tol=1e-8)
    write('EXTRACTION_CLOSURE.csv',checks)
    indexed={(r['generator'],r['pt_cell'],r['pcbt_cell']):r for r in fine}
    transfers=[]
    for label,nom,alt in ORIENTATIONS:
        for n in [r for r in fine if r['generator']==nom]:
            a=indexed[(alt,n['pt_cell'],n['pcbt_cell'])]
            for pair in PAIRS:
                nw,aw=float(n['N_'+pair]),float(a['N_'+pair]);nv,av=float(n['V_'+pair]),float(a['V_'+pair])
                t,error,status=ratio(nw,aw,nv,av)
                transfers.append(dict(orientation=label,pair=pair,ordered_pt_cell=n['pt_cell'],pcbt_cell=n['pcbt_cell'],bottom_pt=bpt(pair,n['pt_cell']),nominal_sumW=nw,nominal_sumW2=nv,alternative_sumW=aw,alternative_sumW2=av,nominal_Neff=nw*nw/nv if nv else '',alternative_Neff=aw*aw/av if av else '',transfer=t,sigma_transfer=error,support=status,source_file=str(SOURCE/'r1c_by_pt_pcbt.csv')))
    write('ORDERED_PT_PCBT_TRANSFERS.csv',transfers)
    # Two reduced proposals only; neither merges lb with bl.
    residuals=[];scopes=[]
    for label,nom,alt in ORIENTATIONS:
        for pair in ('lb','bl'):
            cells=[r for r in native if r['generator']==nom]
            alternatives={r['pt_cell']:r for r in native if r['generator']==alt}
            for model in ('separate_inclusive','separate_bottom_pt'):
                groups={}
                for n in cells:
                    scope='all' if model=='separate_inclusive' else bpt(pair,n['pt_cell'])
                    groups.setdefault(scope,[]).append(n)
                for scope,group in groups.items():
                    nw=sum(float(n['N_'+pair]) for n in group);nv=sum(float(n['V_'+pair]) for n in group)
                    aw=sum(float(alternatives[n['pt_cell']]['N_'+pair]) for n in group);av=sum(float(alternatives[n['pt_cell']]['V_'+pair]) for n in group)
                    t,error,status=ratio(nw,aw,nv,av)
                    scopes.append(dict(orientation=label,model=model,pair=pair,scope=scope,native_cells=len(group),nominal_sumW=nw,nominal_sumW2=nv,alternative_sumW=aw,alternative_sumW2=av,transfer=t,sigma_transfer=error,support=status))
                    for n in group:
                        a=alternatives[n['pt_cell']];nwi=float(n['N_'+pair]);awi=float(a['N_'+pair]);nvi=float(n['V_'+pair]);avi=float(a['V_'+pair])
                        q=nwi/nw;delta=awi-t*nwi
                        # Correlation with the group transfer includes this same native cell.
                        variance=(1-2*q)*avi+q*q*av+t*t*((1-2*q)*nvi+q*q*nv)
                        if variance < -1e-8:raise ValueError((label,model,pair,scope,variance))
                        sigma=math.sqrt(max(variance,0))
                        residuals.append(dict(orientation=label,model=model,pair=pair,scope=scope,ordered_pt_cell=n['pt_cell'],observed_alt=awi,predicted_alt=t*nwi,delta=delta,sigma_delta_correlated=sigma,residual_pull=delta/sigma if sigma else '',relative_residual=delta/awi if awi else '',support=status))
    write('REDUCED_SCOPE_TRANSFERS.csv',scopes);write('REDUCED_SCOPE_RESIDUALS.csv',residuals)
    summary=[]
    for label,_,_ in ORIENTATIONS:
        for model in ('separate_inclusive','separate_bottom_pt'):
            for pair in ('lb','bl'):
                selected=[r for r in residuals if r['orientation']==label and r['model']==model and r['pair']==pair]
                pulls=[abs(r['residual_pull']) for r in selected if isinstance(r['residual_pull'],float)]
                summary.append(dict(orientation=label,model=model,pair=pair,native_cells=len(selected),parameters_per_pair=1 if model=='separate_inclusive' else 4,max_abs_correlated_pull=max(pulls),cells_over_3sigma=sum(x>3 for x in pulls),max_abs_relative_residual=max(abs(r['relative_residual']) for r in selected)))
    write('REDUCED_SCOPE_SUMMARY.csv',summary)
    for row in summary: print(row)


if __name__=='__main__':main()
