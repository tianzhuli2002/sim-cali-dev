#!/usr/bin/env python3
"""Test common charm-pT composition laws in exact ordered source marginals.

Each native cell supplies lc/ll and cl/ll odds transfers with correlated
uncertainties from the same ll denominator. Independent native cells and
independent generators are assumed; no PCBT response or fit ownership changes.
"""
from pathlib import Path
import csv
import math
import numpy as np

SOURCE=Path(__file__).resolve().parents[2]/'wprobe_fullstat_1_10/generator_transfer/r1c_by_pt.csv'
OUTPUT=Path(__file__).resolve().parent
GROUPS={'global':(20,400),'two_low40':(20,40,400),'two_low140':(20,140,400),'three':(20,40,140,400)}


def estimate(nominal,alternative):
    values=[];variances=[]
    for pair in ('lc','cl'):
        ln,la=float(nominal['N_ll']),float(alternative['N_ll'])
        cn,ca=float(nominal['N_'+pair]),float(alternative['N_'+pair])
        if min(ln,la,cn,ca)<=0:raise ValueError(f'unsupported source cell {nominal["pt_cell"]}:{pair}')
        t=ca*ln/(cn*la)
        v=t*t*(float(alternative['V_'+pair])/ca**2+float(nominal['V_'+pair])/cn**2+float(alternative['V_ll'])/la**2+float(nominal['V_ll'])/ln**2)
        values.append(t);variances.append(v)
    common=float(alternative['V_ll'])/float(alternative['N_ll'])**2+float(nominal['V_ll'])/float(nominal['N_ll'])**2
    covariance=values[0]*values[1]*common
    return np.array(values),np.array([[variances[0],covariance],[covariance,variances[1]]])


def main():
    with SOURCE.open() as stream:source=list(csv.DictReader(stream))
    pools={(r['generator'],r['pt_cell']):r for r in source}
    cells=tuple(dict.fromkeys(r['pt_cell'] for r in source))
    if len(cells)!=10 or len(pools)!=30:raise ValueError('expected exactly10 native cells for3 generators')
    rows=[];summaries=[]
    for orientation,nom,alt in [('Sherpa_to_PP','Sherpa','Powheg+Pythia'),('PP_to_PH','Powheg+Pythia','Powheg+Herwig')]:
        observations=[]
        for cell in cells:
            parts=[tuple(map(int,p.split('-'))) for p in cell.split('x')]
            y,cov=estimate(pools[nom,cell],pools[alt,cell])
            if not np.all(np.isfinite(cov)) or np.linalg.eigvalsh(cov)[0]<=0:raise ValueError(f'{orientation}:{cell}: covariance invalid')
            observations.append((cell,parts,y,cov))
        for model,edges in GROUPS.items():
            size=len(edges)-1
            normal=np.zeros((size,size));rhs=np.zeros(size);designs=[]
            for cell,parts,y,cov in observations:
                design=np.zeros((2,size))
                # lc charm is W2; cl charm is W1.
                for index,charm in enumerate((parts[1],parts[0])):
                    candidates=[j for j,(low,high) in enumerate(zip(edges,edges[1:])) if low<=charm[0] and charm[1]<=high]
                    if len(candidates)!=1:raise ValueError(f'{model}:{cell}: charm interval crosses groups')
                    design[index,candidates[0]]=1.
                inv=np.linalg.inv(cov);normal+=design.T@inv@design;rhs+=design.T@inv@y;designs.append(design)
            parameter_cov=np.linalg.inv(normal);fitted=parameter_cov@rhs
            chi2=0.;pulls=[]
            for (cell,parts,y,cov),design in zip(observations,designs):
                residual=y-design@fitted;chi2+=float(residual@np.linalg.solve(cov,residual))
                # Fitted-law and source residual covariance subtract the leverage.
                residual_cov=cov-design@parameter_cov@design.T
                for index,pair in enumerate(('lc','cl')):
                    variance=float(residual_cov[index,index])
                    if variance < 0.: raise ValueError(f'{orientation}:{model}:{cell}:{pair}: negative residual variance {variance}')
                    sigma=math.sqrt(variance)
                    pull=float(residual[index])/sigma if sigma else 0.
                    pulls.append(abs(pull))
                    charm=parts[1] if pair=='lc' else parts[0]
                    rows.append(dict(generator_orientation=orientation,model=model,ordered_pT_cell=cell,truth_pair=pair,charm_role='W2' if pair=='lc' else 'W1',charm_pT_low=charm[0],charm_pT_high=charm[1],odds_transfer=float(y[index]),source_error=math.sqrt(float(cov[index,index])),paired_covariance=float(cov[0,1]),law_prediction=float((design@fitted)[index]),residual=float(residual[index]),residual_error=sigma,residual_pull=pull))
            summaries.append(dict(generator_orientation=orientation,model=model,charm_pt_edges=';'.join(map(str,edges)),parameters=';'.join(f'{v:.10g}' for v in fitted),parameter_errors=';'.join(f'{math.sqrt(v):.10g}' for v in parameter_cov.diagonal()),chi2=chi2,ndof=20-size,max_residual_pull=max(pulls),coordinates_gt3=sum(p>3 for p in pulls)))
    for filename,data in [('R1C_PARAMETERISATION_SOURCE.csv',rows),('R1C_SOURCE_LAW_SUMMARY.csv',summaries)]:
        with (OUTPUT/filename).open('w',newline='') as stream:
            writer=csv.DictWriter(stream,fieldnames=list(data[0]));writer.writeheader();writer.writerows(data)
    for row in summaries:print(row)

if __name__=='__main__':main()
