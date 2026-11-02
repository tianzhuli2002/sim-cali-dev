"""Correlated global/muon truth comparison, leaving maintained references unchanged."""
import argparse
import csv
import math
from pathlib import Path
from audit_truth_reference import direct_points
from config_tools import arguments_utils,effmc_utils,truth_reference
from config_tools.trex_model import build_model


def bilinear(a,b,matrix):
    vp,vf,cov=matrix
    return a[0]*b[0]*vp+a[1]*b[1]*vf+(a[0]*b[1]+a[1]*b[0])*cov


def ratio_point(nominal,alternative,populations,points):
    totals=[]
    for sources in (nominal,alternative):
        p=sum(points[source,pop][0] for source in sources for pop in populations)
        f=sum(points[source,pop][1] for source in sources for pop in populations)
        if p+f<=0:raise ValueError(f'Nonpositive population total {sources}/{populations}: {p}/{f}')
        totals.append((p,f,p/(p+f)))
    pn,fn,en=totals[0];pa,fa,ea=totals[1]
    if en<=0:raise ValueError(f'Nonpositive nominal efficiency {populations}: {en}')
    gradients={}
    for sources,factor,(p,f,e) in ((nominal,-ea/en**2,totals[0]),(alternative,1/en,totals[1])):
        gradient=(factor*f/(p+f)**2,-factor*p/(p+f)**2)
        for source in sources:
            for pop in populations:
                key=source,pop;old=gradients.get(key,(0.,0.))
                gradients[key]=tuple(x+y for x,y in zip(old,gradient))
    return ea/en,gradients


def ratio_covariance(first,second,points):
    return sum(bilinear(first[key],second[key],points[key][2:]) for key in first.keys()&second.keys())


def comparison(global_point,muon_point,points):
    g,gg=global_point;m,mg=muon_point
    vg=ratio_covariance(gg,gg,points);vm=ratio_covariance(mg,mg,points)
    covariance=ratio_covariance(gg,mg,points)
    # Differenced gradients avoid cancellation in Vg+Vm-2Cov near identical scopes.
    difference_gradient={key:tuple(x-y for x,y in zip(gg.get(key,(0.,0.)),mg.get(key,(0.,0.)))) for key in gg.keys()|mg.keys()}
    vd=ratio_covariance(difference_gradient,difference_gradient,points)
    if min(vg,vm,vd)<0 or not all(math.isfinite(v) for v in (vg,vm,vd,covariance)):
        raise ValueError(f'Invalid comparison covariance {vg}/{vm}/{vd}/{covariance}')
    return dict(global_event_sigma=math.sqrt(vg),muon_event_sigma=math.sqrt(vm),global_muon_covariance=covariance,
                global_minus_muon=g-m,sigma_difference=math.sqrt(vd),
                difference_over_sigma=(g-m)/math.sqrt(vd) if vd>0 else (0. if g==m else ''),
                difference_variance=vd)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--settings',type=Path,required=True)
    p.add_argument('--merged-root',type=Path,required=True)
    p.add_argument('--comparison',type=Path,default=Path(__file__).parent/'MUON_DIRECT_TRUTH_COMPARISON.csv')
    a=p.parse_args()
    parser=arguments_utils.parser_arguments();args=arguments_utils.args_from_config(parser.parse_args(['--settings',str(a.settings)]),parser)
    model=build_model(args)
    nom=truth_reference.source_samples(args,'ttbar_sl','nominal');alt=truth_reference.source_samples(args,'ttbar_sl','alt')
    muon={source:direct_points(a.merged_root/(source+'.root')) for source in dict.fromkeys(nom+alt)}
    rows=list(csv.DictReader(a.comparison.open()))
    for row in rows:
        flavour,lo,hi,wp=row['flavour'],int(row['pt_low']),int(row['pt_high']),row['exclusive_pcbt']
        key=flavour,lo,hi,wp;points={}
        for source in muon:
            m=muon[source][key]
            points[source,'muon']=(m['pass_sumw'],m['fail_sumw'],m['event_pass_sumw2'],m['event_fail_sumw2'],m['event_pass_fail_covariance'])
            ep,ef,evp,evf=effmc_utils._ttbar_scope_pass_fail_point(flavour,args,wp,lo,hi,source,args.reco_alg,scope='electron_blep',sample_blocks=model.samples)
            points[source,'electron']=(ep,ef,evp,evf,0.)
        global_point=ratio_point(nom,alt,('electron','muon'),points)
        muon_point=ratio_point(nom,alt,('muon',),points)
        electron_point=ratio_point(nom,alt,('electron',),points)
        signal_point=ratio_point(nom[:1],alt[:1],('muon',),points)
        if not math.isclose(global_point[0],float(row['global_ttbar_sf']),rel_tol=1e-10,abs_tol=1e-10):raise ValueError(f'Global source population mismatch {key}')
        if not math.isclose(muon_point[0],float(row['direct_pooled_muon_sf']),rel_tol=1e-10,abs_tol=1e-10):raise ValueError(f'Muon source population mismatch {key}')
        row.update(comparison(global_point,muon_point,points))
        row['electron_event_sigma']=math.sqrt(ratio_covariance(electron_point[1],electron_point[1],points))
        row['electron_muon_covariance']=ratio_covariance(electron_point[1],muon_point[1],points)
        signal_comparison=comparison(global_point,signal_point,points)
        row.update({'global_signal_muon_'+name:value for name,value in signal_comparison.items()})
        row['significance_policy']='POINTWISE_DELTA_METHOD_EXCLUSIVE_E_MU_CHANNELS'
    with a.comparison.open('w',newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
    write_summary(rows,a.settings,a.comparison.parent/'TRUTH_REFERENCE_SUMMARY.md')
    print(a.comparison,len(rows),'correlated coordinates')


def write_summary(rows,settings,path):
    largest=sorted(rows,key=lambda r:abs(float(r['difference_over_sigma'])),reverse=True)
    lines=['# Truth-reference statistical comparison','',f"Exact resolved settings: `{settings}`. Signal orientation: {rows[0]['alternative_source']} / {rows[0]['nominal_source']}. All 72 exclusive-PCBT/flavour/pT coordinates are compared without replacing any fit reference.",'',
      'The primary comparison is the maintained global central value against the selected muon population with the **same nominal background pool**. `global_event_sigma` and `muon_event_sigma` are covariance-aware MC statistical errors; the original `global_ttbar_error` and `muon_wprobe_error` remain unchanged in the CSV. The difference uncertainty includes shared muon events and shared background histograms across nominal/alternative pools. Pure-signal muon comparisons are also explicit (`global_signal_muon_*`); they include both channel and background-definition differences.','',
      'The calculation treats each source/channel pass/fail sum as a primitive. Muon pass/fail covariance includes both probes from the same event; electron A90 has one assigned bLep probe. Ratio gradients include each common background file once with its summed nominal/alternative derivative. Difference gradients yield the variance directly. Electron and muon channel samples are assumed mutually exclusive under the upstream `pass_ejets`/`pass_mujets` single-lepton routing. Their mutual-exclusion definition is upstream of this repository; these summaries are conditional on that explicit physics assumption. No channel-overlap covariance can be recovered from separate histogram parents.','',
      '## Compatibility and largest differences','',
      f"Pointwise |difference/sigma|: maximum {abs(float(largest[0]['difference_over_sigma'])):.3f}; {sum(abs(float(r['difference_over_sigma']))>=2 for r in rows)}/72 coordinates exceed 2; {sum(abs(float(r['difference_over_sigma']))>=3 for r in rows)}/72 exceed 3. These correlated, multiple-coordinate diagnostics are not a global chi-square or a trials-corrected discovery significance.", '',
      '| Flavour | pT [GeV] | Exclusive PCBT | Global | Pooled muon | Difference | sigma difference | z |','|---|---|---|---:|---:|---:|---:|---:|']
    for row in largest[:12]:lines.append(table_row(row))
    physical=[row for row in rows if row['exclusive_pcbt']!='100']
    strongest=max(physical,key=lambda r:abs(float(r['difference_over_sigma'])))
    lines+=['', 'The two populations are **not statistically interchangeable across all coordinates** under the stated channel-exclusivity assumption.' if abs(float(largest[0]['difference_over_sigma']))>3 else 'Compatibility is assessed pointwise under the stated channel-exclusivity assumption.',
            f"The largest tagged-interval discrepancy is {strongest['flavour']} PCBT{strongest['exclusive_pcbt']} at [{strongest['pt_low']},{strongest['pt_high']}) GeV: {abs(float(strongest['difference_over_sigma'])):.3f} sigma. PCBT100 entries are untagged response/AntiSF-denominator diagnostics, not independently fitted tagged SFs.", '',
            'Largest absolute shifts by flavour:']
    for flavour in ('b','c','l'):
        row=max((r for r in rows if r['flavour']==flavour),key=lambda r:abs(float(r['global_minus_muon'])))
        lines.append(f"- {flavour} PCBT{row['exclusive_pcbt']} at [{row['pt_low']},{row['pt_high']}) GeV: {float(row['global_minus_muon']):+.5f} ±{float(row['sigma_difference']):.5f} ({float(row['difference_over_sigma']):+.3f} sigma).")
    lines+=['','## Historically problematic charm coordinates','', '| Flavour | pT [GeV] | Exclusive PCBT | Global | Pooled muon | Difference | sigma difference | z |','|---|---|---|---:|---:|---:|---:|---:|']
    for row in rows:
        if row['flavour']=='c' and row['exclusive_pcbt'] in ('77','65'):lines.append(table_row(row))
    charm=[row for row in rows if row['flavour']=='c' and row['exclusive_pcbt'] in ('77','65')]
    lines+=['',f"Among the eight C77/C65 coordinates, {sum(abs(float(row['difference_over_sigma']))>=2 for row in charm)} exceed 2 sigma in the matched pooled comparison. The maximum C65 |z| is {max(abs(float(row['difference_over_sigma'])) for row in charm if row['exclusive_pcbt']=='65'):.3f}."]
    for row in charm:
        if row['pt_low']=='20':
            lines.append(f"Global versus **signal-only** muon at PCBT{row['exclusive_pcbt']} low pT: {float(row['global_signal_muon_global_minus_muon']):+.5f} ±{float(row['global_signal_muon_sigma_difference']):.5f} ({float(row['global_signal_muon_difference_over_sigma']):+.3f} sigma).")
    lines+=['', 'For this orientation, a modest C77 low-pT residual can plausibly contain a reference-definition contribution of about 0.03–0.04; this audit gives no evidence that a large C65 failure is primarily explained by reference mismatch. Matched fit residuals are needed to decide dominance.']
    lines+=['','A reference-definition difference is a real conditional response difference when statistically resolved. It does not establish likelihood bias. Whether a historical fitted residual was dominated by that mismatch requires the matched historical fitted value/error and the historical population definition; this source audit alone cannot attribute such a failure. Compare the residual magnitude and sign with the listed reference shift before calling a likelihood model failure.','',
      '## Reference to use in subsequent comparisons','',
      '- Maintained combined ttbar closure, matched baseline/complement and model-trial comparisons: retain the declared `global_ttbar` reference and unchanged canonical policy, ensuring both trials use exactly the same reference. Report conditional channel residuals alongside it.',
      '- Muon-only W-probe response or tag-side selection source comparisons: use the direct selected **signal-only** muon ratio with event covariance. For the actual fitted muon population including backgrounds, use the explicit pooled-muon ratio instead. Recompute for each selection; do not substitute the current85/77 response for a tighter selection.',
      '- Electron bLep channel diagnostics: use `electron_blep` with the actual declared A90 tagging-reference category and background pool. X90 must be treated as a separate conditional population when testing response compatibility.',
      '- Nominal injection/recovery: use the known injected physical SF values rather than generator-transfer truth ratios.',
      '', 'No maintained truth reference or uncertainty was changed. The covariance-aware errors are diagnostic additions, not a silent fit-policy replacement.']
    path.write_text('\n'.join(lines)+'\n')


def table_row(row):
    return f"| {row['flavour']} | [{row['pt_low']},{row['pt_high']}) | {row['exclusive_pcbt']} | {float(row['global_ttbar_sf']):.5f} | {float(row['direct_pooled_muon_sf']):.5f} | {float(row['global_minus_muon']):+.5f} | {float(row['sigma_difference']):.5f} | {float(row['difference_over_sigma']):+.3f} |"

if __name__=='__main__':main()
