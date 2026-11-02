#!/usr/bin/env python3
"""Summarize direct M -> selected W-pair flavour transfer from the source pass."""
import argparse, csv, math
from collections import defaultdict
from pathlib import Path

HERE=Path(__file__).resolve().parent
INPUT=HERE/'W_ALL_PAIR_M_AND_QUALITY_UPROOT.csv'
STATES=('2W','1W','0W','unknown')
PAIRS=('ll','lc','lb','cl','cc','cb','bl','bc','bb','unknown_pair')
GENERATORS=('PythiaSL','HerwigSL','SherpaSL')
SCOREBOARD=Path('/home/leet/FF/sim_cali_test/Fit/2026-10-18-causal-physics-next/results/TTBAR_COORDINATE_SCOREBOARD.csv')
FREE1C_FIT=Path('/data/leet/FF/campaign_outputs/sim_cali_fit_16_10/ttbar_herwig_pythia_alt_1c/trex/SIM_CAL_GN2v01_PCBT_HyPER_ttbar_herwig_pythia_alt_1c/Fits/SIM_CAL_GN2v01_PCBT_HyPER_ttbar_herwig_pythia_alt_1c.txt')
CHARM_PT_FACTORS={'20_40':1.09418,'40_60':1.08661,'60_140':1.067,'140_400':1.089}

def read_rows(path):
    with path.open() as f:
        return list(csv.DictReader(f))

def ratio_error(num,num2,den,den2):
    if den == 0: return '', ''
    p=num/den
    var=((1-p)**2*num2+p*p*(den2-num2))/(den*den)
    return p,math.sqrt(max(var,0.0))

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--input',type=Path,default=INPUT)
    ap.add_argument('--output-prefix',default='W')
    args=ap.parse_args()
    if not args.input.exists(): raise SystemExit(f'missing source table: {args.input}')
    rows=read_rows(args.input); src=defaultdict(lambda:[0,0.,0.]); quality=defaultdict(dict)
    for r in rows:
        n,sw,sw2=int(r['events']),float(r['sumw']),float(r['sumw2'])
        key=(r['generator'],r['stage'],r['category'],r['conditioning'])
        a=src[key];a[0]+=n;a[1]+=sw;a[2]+=sw2
    cells=sorted({(cond.split('_W2recoPt_')[0],cond.split('_W2recoPt_')[1])
                  for g,st,c,cond in src if st=='selected_pair_flavour_by_direct_M'})
    out=[]; alpha=[]; charm_fraction=[]; within_state=[]
    for c1,c2 in cells:
        cond=c1+'_W2recoPt_'+c2
        # Each generator's 2W, 1W, 0W, and unknown pair distributions.
        v={}
        for g in GENERATORS:
            for state in STATES:
                for pair in PAIRS:
                    n,sw,sw2=src[(g,'selected_pair_flavour_by_direct_M',f'{state}|{pair}',cond)]
                    v[(g,state,pair)]=(n,sw,sw2)
        def sums(g,states,pair=None):
            cells0=[v[(g,s,p)] for s in states for p in (PAIRS if pair is None else (pair,))]
            return tuple(sum(x[i] for x in cells0) for i in range(3))
        # Keep the full reconstructed pair composition conditional on each
        # direct-M state. This exposes within-M generator response differences
        # that an M-fraction-only counterfactual cannot explain.
        for state in STATES:
            py_state=sums('PythiaSL',(state,))
            for g in ('HerwigSL','SherpaSL'):
                alt_state=sums(g,(state,))
                for pair in PAIRS:
                    py_pair=v[('PythiaSL',state,pair)]
                    alt_pair=v[(g,state,pair)]
                    py_fraction,py_fraction_error=ratio_error(py_pair[1],py_pair[2],py_state[1],py_state[2])
                    alt_fraction,alt_fraction_error=ratio_error(alt_pair[1],alt_pair[2],alt_state[1],alt_state[2])
                    within_state.append({'generator':g,'direct_M_state':state,
                                         'W1_pt':c1.replace('W1recoPt_',''),'W2_pt':c2.replace('W2recoPt_',''),
                                         'pair':pair,'pythia_fraction_conditional_M':py_fraction,
                                         'pythia_error_approx':py_fraction_error,
                                         'alt_fraction_conditional_M':alt_fraction,
                                         'alt_error_approx':alt_fraction_error,
                                         'alt_minus_pythia':alt_fraction-py_fraction if alt_fraction!='' and py_fraction!='' else '',
                                         'pythia_M_sumw':py_state[1],'pythia_M_sumw2':py_state[2],
                                         'pythia_M_neff':py_state[1]**2/py_state[2] if py_state[2]>0 else '',
                                         'alt_M_events':alt_state[0],'alt_M_sumw':alt_state[1],
                                         'alt_M_sumw2':alt_state[2],
                                         'alt_M_neff':alt_state[1]**2/alt_state[2] if alt_state[2]>0 else '',
                                         'unknown_pair_category':pair=='unknown_pair',
                                         'uncertainty_convention':'diagonal weighted-binomial Sumw2 approximation; cross-pair covariance omitted'})
        py_known=sums('PythiaSL',('2W','1W','0W'))
        py2=sums('PythiaSL',('2W',))
        py_non=sums('PythiaSL',('1W','0W'))
        p2,ep2=ratio_error(py2[1],py2[2],py_known[1],py_known[2])
        a={};b={}
        for pair in PAIRS:
            q2=v[('PythiaSL','2W',pair)];qn=v[('PythiaSL','1W',pair)];q0=v[('PythiaSL','0W',pair)]
            a[pair]=ratio_error(q2[1],q2[2],py2[1],py2[2])
            b[pair]=ratio_error(qn[1]+q0[1],qn[2]+q0[2],py_non[1],py_non[2])
        for g in ('HerwigSL','SherpaSL'):
            gknown=sums(g,('2W','1W','0W')); g2=sums(g,('2W',))
            gnon=sums(g,('1W','0W')); gu=sums(g,('unknown',))
            pg,eg=ratio_error(g2[1],g2[2],gknown[1],gknown[2])
            # Logit shift uses the known-M composition only. Unknown is preserved separately.
            if p2 not in ('',0,1) and pg not in ('',0,1):
                alpha.append({'generator':g,'W1_pt':c1.replace('W1recoPt_',''),'W2_pt':c2.replace('W2recoPt_',''),
                              'p2w_pythia_known':p2,'p2w_alt_known':pg,'alpha_logit':math.log(pg/(1-pg))-math.log(p2/(1-p2)),
                              'p2w_py_error':ep2,'p2w_alt_error':eg,'py_known_neff':py_known[1]**2/py_known[2] if py_known[2]>0 else '',
                              'alt_known_neff':gknown[1]**2/gknown[2] if gknown[2]>0 else '',
                              'alt_unknown_events':gu[0],'alt_unknown_sumw':gu[1],'alt_unknown_sumw2':gu[2],
                              'alt_unknown_neff':gu[1]**2/gu[2] if gu[2]>0 else ''})
            for pair in PAIRS:
                actual=sums(g,('2W','1W','0W'),pair); pyactual=sums('PythiaSL',('2W','1W','0W'),pair)
                aa,ea=a[pair];bb,eb=b[pair]
                pred=(pg*aa+(1-pg)*bb) if pg!='' and aa!='' and bb!='' else ''
                # Include uncertainty of the source mixture and nominal conditional templates.
                pred_err=(math.sqrt((pg*ea)**2+((1-pg)*eb)**2+((aa-bb)*eg)**2)
                          if pred!='' and all(x!='' for x in (ea,eb,eg)) else '')
                act,acterr=ratio_error(actual[1],actual[2],gknown[1],gknown[2])
                pyact,pyerr=ratio_error(pyactual[1],pyactual[2],py_known[1],py_known[2])
                out.append({'generator':g,'W1_pt':c1.replace('W1recoPt_',''),'W2_pt':c2.replace('W2recoPt_',''),'pair':pair,
                            'pythia_actual_fraction':pyact,'pythia_actual_error':pyerr,'alt_actual_fraction_knownM':act,
                            'alt_actual_error':acterr,'alt_M_only_prediction':pred,'prediction_error_approx':pred_err,
                            'actual_minus_pythia':act-pyact if act!='' and pyact!='' else '',
                            'Mpred_minus_pythia':pred-pyact if pred!='' and pyact!='' else '',
                            'py_a_2W':aa,'py_a_error':ea,'py_b_01W':bb,'py_b_error':eb,
                            'py_pair_sumw_known':pyactual[1],'py_pair_sumw2_known':pyactual[2],
                            'alt_pair_events_known':actual[0],'alt_pair_sumw_known':actual[1],
                            'alt_pair_sumw2_known':actual[2],
                            'alt_pair_neff_known':actual[1]**2/actual[2] if actual[2]>0 else '',
                            'Mpred_pair_sumw_known':gknown[1]*pred if pred!='' else '',
                            'Mpred_pair_sumw2_approx':(gknown[2]*pred*pred+gknown[1]**2*pred_err**2)
                                if pred!='' and pred_err!='' else '',
                            'py_known_sumw':py_known[1],'py_known_sumw2':py_known[2],
                            'Mpred_pair_neff_approx':(gknown[1]*pred)**2/(gknown[2]*pred*pred+gknown[1]**2*pred_err**2)
                                if pred!='' and pred_err!='' and (gknown[2]*pred*pred+gknown[1]**2*pred_err**2)>0 else '',
                            'actual_sumw_known':gknown[1],'actual_sumw2_known':gknown[2],
                            'actual_neff_known':gknown[1]**2/gknown[2] if gknown[2]>0 else '',
                            'unknown_M_sumw_separate':gu[1],'unknown_pair_included':pair=='unknown_pair'})
            # Inclusive selected one-charm fraction among known M states, with
            # unknown M retained as a separate source component.
            def fraction_from_pairs(gen, states):
                vals=[v[(gen,state,pair)] for state in states for pair in ('lc','cl')]
                num=(sum(z[0] for z in vals),sum(z[1] for z in vals),sum(z[2] for z in vals))
                return num
            py1=fraction_from_pairs('PythiaSL',('2W','1W','0W'))
            a1=fraction_from_pairs(g,('2W','1W','0W'))
            pyfrac,pyfracerr=ratio_error(py1[1],py1[2],py_known[1],py_known[2])
            actfrac,actfracerr=ratio_error(a1[1],a1[2],gknown[1],gknown[2])
            pred_num=pred_num2=0.
            for pair in ('lc','cl'):
                rec0=next((r for r in out if r['generator']==g and r['W1_pt']==c1.replace('W1recoPt_','') and r['W2_pt']==c2.replace('W2recoPt_','') and r['pair']==pair),None)
                if rec0:
                    pred_num+=float(rec0['Mpred_pair_sumw_known'] or 0)
                    pred_num2+=float(rec0['Mpred_pair_sumw2_approx'] or 0)
            predfrac,predfracerr=ratio_error(pred_num,pred_num2,gknown[1],gknown[2])
            unkfrac,unkfracerr=ratio_error(gu[1],gu[2],gknown[1]+gu[1],gknown[2]+gu[2])
            charm_fraction.append({'generator':g,'W1_pt':c1.replace('W1recoPt_',''),'W2_pt':c2.replace('W2recoPt_',''),
                                   'pythia_lc_plus_cl_fraction_knownM':pyfrac,'pythia_error_approx':pyfracerr,
                                   'alt_actual_lc_plus_cl_fraction_knownM':actfrac,'alt_actual_error_approx':actfracerr,
                                   'alt_M_only_predicted_lc_plus_cl_fraction_knownM':predfrac,'M_only_error_approx':predfracerr,
                                   'actual_minus_pythia':actfrac-pyfrac if actfrac!='' and pyfrac!='' else '',
                                   'Mpred_minus_pythia':predfrac-pyfrac if predfrac!='' and pyfrac!='' else '',
                                   'unknown_M_sumw':gu[1],'unknown_M_sumw2':gu[2],
                                   'unknown_M_neff':gu[1]**2/gu[2] if gu[2]>0 else '',
                                   'unknown_M_fraction_all_states':unkfrac,'unknown_M_fraction_error_approx':unkfracerr,
                                   'known_M_sumw':gknown[1],'known_M_sumw2':gknown[2],
                                   'known_M_neff':gknown[1]**2/gknown[2] if gknown[2]>0 else ''})
    with (HERE/f'{args.output_prefix}_M_PAIR_COUNTERFACTUAL.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(out[0]));w.writeheader();w.writerows(out)
    with (HERE/f'{args.output_prefix}_M_CELL_LOGIT_AMPLITUDES.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(alpha[0]));w.writeheader();w.writerows(alpha)
    with (HERE/f'{args.output_prefix}_M_ONECHARM_FRACTION_BY_CELL.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(charm_fraction[0]));w.writeheader();w.writerows(charm_fraction)
    with (HERE/f'{args.output_prefix}_M_WITHIN_STATE_PAIR_FRACTIONS.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(within_state[0]));w.writeheader();w.writerows(within_state)
    # Quality purities: all four direct-M states remain separate.
    for r in rows:
        if r['stage'] not in ('2W_purity_by_mjj','2W_purity_by_max_HyPER_score'): continue
        quality[(r['generator'],r['stage'],r['conditioning'])][r['category']]=[int(r['events']),float(r['sumw']),float(r['sumw2'])]
    qout=[]
    for (g,stage,cond),d in quality.items():
        den=tuple(sum(d.get(s,[0,0.,0.])[i] for s in STATES) for i in range(3))
        n,sw,sw2=d.get('2W',[0,0.,0.]);p,e=ratio_error(sw,sw2,den[1],den[2])
        unknown=d.get('unknown',[0,0.,0.])
        qout.append({'generator':g,'observable':stage,'bin':cond,'p2w':p,'p2w_error':e,'sumw_all':den[1],
                     'sumw2_all':den[2],'neff_all':den[1]**2/den[2] if den[2]>0 else '',
                     'unknown_events':unknown[0],'unknown_sumw':unknown[1],'unknown_sumw2':unknown[2],
                     'unknown_neff':unknown[1]**2/unknown[2] if unknown[2]>0 else ''})
    with (HERE/f'{args.output_prefix}_QUALITY_PURITIES.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(qout[0]));w.writeheader();w.writerows(qout)
    # Compare the M-only source response with the finite total-preserving free1c
    # direction. This is a shape alignment in the ll/lc/cl subspace, not an SF fit.
    fit_factors={};fit_factor_errors={}
    import re
    if FREE1C_FIT.exists():
        for line in FREE1C_FIT.read_text().splitlines():
            m=re.match(r'Ratio_W_1c_c(\d+)_(\d+)\s+([0-9.eE+-]+)\s+\+([0-9.eE+-]+)',line)
            if m:
                key=f'{m.group(1)}_{m.group(2)}';fit_factors[key]=float(m.group(3));fit_factor_errors[key]=float(m.group(4))
    align=[]
    lookup={(r['generator'],r['W1_pt'],r['W2_pt'],r['pair']):r for r in out}
    for g in ('HerwigSL','SherpaSL'):
        dx=[];dy=[];weights=[];details=[]
        for c1,c2 in cells:
            pt1=c1.replace('W1recoPt_','');pt2=c2.replace('W2recoPt_','')
            if pt1 not in CHARM_PT_FACTORS or pt2 not in CHARM_PT_FACTORS: continue
            rec={k:lookup[(g,pt1,pt2,k)] for k in PAIRS}
            py={k:float(rec[k]['pythia_actual_fraction']) for k in PAIRS}
            pred={k:float(rec[k]['alt_M_only_prediction']) for k in PAIRS}
            py_lcl=sum(py[k] for k in ('ll','lc','cl')); pred_lcl=sum(pred[k] for k in ('ll','lc','cl'))
            if py_lcl<=0 or pred_lcl<=0: continue
            p={k:py[k]/py_lcl for k in ('ll','lc','cl')}
            q={k:pred[k]/pred_lcl for k in ('ll','lc','cl')}
            rlc=fit_factors.get(pt2,1.0);rcl=fit_factors.get(pt1,1.0)
            den=p['ll']+rlc*p['lc']+rcl*p['cl']
            pfit={'ll':p['ll']/den,'lc':rlc*p['lc']/den,'cl':rcl*p['cl']/den}
            for k in ('ll','lc','cl'):
                diff=q[k]-p[k];direction=pfit[k]-p[k]
                se2=float(rec[k]['prediction_error_approx'] or 0)**2+float(rec[k]['pythia_actual_error'] or 0)**2
                # Fraction errors are only approximate and ignore cross-category covariance.
                var=max(se2,1e-12)
                dx.append(diff);dy.append(direction);weights.append(1/var)
                details.append({'generator':g,'W1_pt':pt1,'W2_pt':pt2,'pair':k,'pythia_lcl_conditional':p[k],
                                'Mpred_lcl_conditional':q[k],'source_delta':diff,'free1c_fit_direction_delta':direction,
                                'free1c_factor_lc':rlc,'free1c_factor_cl':rcl,'diag_stat_weight':1/var,
                                'pythia_lcl_fraction_of_all_known':py_lcl,'Mpred_lcl_fraction_of_all_known':pred_lcl})
        if dx:
            xx=sum(w*x*x for x,w in zip(dx,weights)); yy=sum(w*y*y for y,w in zip(dy,weights)); xy=sum(w*x*y for x,y,w in zip(dx,dy,weights))
            beta=xy/yy if yy else 0.; residual=sum(w*(x-beta*y)**2 for x,y,w in zip(dx,dy,weights))
            cosine=xy/math.sqrt(xx*yy) if xx>0 and yy>0 else ''
            align.append({'generator':g,'n_cells':len(dx)//3,'cosine_source_vs_free1c_template':cosine,
                          'cosine_counteracting_template_correction_vs_free1c':-cosine if cosine!='' else '',
                          'source_projection_scale_on_free1c_template':beta,
                          'counteracting_correction_scale_on_free1c_template':-beta,
                          'weighted_residual_fraction_after_projection':math.sqrt(residual/xx) if xx>0 else '',
                          'source_weighted_norm':math.sqrt(xx),'free1c_direction_weighted_norm':math.sqrt(yy),
                          'free1c_fit_source':str(FREE1C_FIT),'free1c_factor_values':str(fit_factors),
                          'covariance_treatment':'diagonal approximate fraction errors; cross-pair covariance unavailable',
                          'source_vector':'M-only predicted minus Pythia, normalized conditional on ll/lc/cl subtotal',
                          'sign_convention':'source vector is M-only alternative minus Pythia; Ratio_W_1c>1 directly multiplies lc/cl sample yields, so it is the upward template direction; inverse-source correction is separately sign-reversed'})
            with (HERE/f'{args.output_prefix}_{g}_M_FREE1C_ALIGNMENT_DETAIL.csv').open('w',newline='') as f:
                w=csv.DictWriter(f,fieldnames=list(details[0]));w.writeheader();w.writerows(details)
    if align:
        with (HERE/f'{args.output_prefix}_M_FREE1C_ALIGNMENT.csv').open('w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=list(align[0]));w.writeheader();w.writerows(align)
    # Aggregate relative 1c/light source transfer by reconstructed charm-leg pT.
    # The ll denominator is repeated once per ordered lc/cl attachment, matching
    # the per-leg grouping used to define Ratio_W_1c children.
    factors=[]
    for g in ('HerwigSL','SherpaSL'):
        for charm_pt in ('20_40','40_60','60_140','140_400'):
            accum={k:[0.,0.] for k in ('py_1c','alt_1c','pred_1c','py_ll','alt_ll','pred_ll')}
            for pt1,pt2 in cells:
                p1=pt1.replace('W1recoPt_','');p2=pt2.replace('W2recoPt_','')
                for one,pgroup in (('lc',p2),('cl',p1)):
                    if pgroup!=charm_pt: continue
                    ro=lookup[(g,p1,p2,one)]; rl=lookup[(g,p1,p2,'ll')]
                    for mode in ('py','alt','pred'):
                        one_key={'py':'py_pair_sumw_known','alt':'alt_pair_sumw_known','pred':'Mpred_pair_sumw_known'}[mode]
                        ll_key=one_key
                        accum[f'{mode}_1c'][0]+=float(ro[one_key] or 0)
                        accum[f'{mode}_1c'][1]+=float(ro[{'py':'py_pair_sumw2_known','alt':'alt_pair_sumw2_known','pred':'Mpred_pair_sumw2_approx'}[mode]] or 0)
                        accum[f'{mode}_ll'][0]+=float(rl[ll_key] or 0)
                        accum[f'{mode}_ll'][1]+=float(rl[{'py':'py_pair_sumw2_known','alt':'alt_pair_sumw2_known','pred':'Mpred_pair_sumw2_approx'}[mode]] or 0)
            def factor_from(prefix):
                one,one2=accum[f'{prefix}_1c'];ll,ll2=accum[f'{prefix}_ll']
                return (one/ll if ll else '',math.sqrt(one2/one**2+ll2/ll**2) if one and ll else '')
            py_ratio,py_relerr=factor_from('py');alt_ratio,alt_relerr=factor_from('alt');pred_ratio,pred_relerr=factor_from('pred')
            source_actual=alt_ratio/py_ratio if alt_ratio!='' and py_ratio else ''
            source_pred=pred_ratio/py_ratio if pred_ratio!='' and py_ratio else ''
            fit_r=fit_factors.get(charm_pt,'')
            factors.append({'generator':g,'charm_leg_reco_pt':charm_pt,'pythia_onecharm_to_ll':py_ratio,
                            'actual_alt_over_pythia_1c_to_ll_response':source_actual,
                            'M_only_alt_over_pythia_1c_to_ll_response':source_pred,
                            'actual_counteracting_template_factor':1/source_actual if source_actual else '',
                            'M_only_counteracting_template_factor':1/source_pred if source_pred else '',
                            'exact_Herwig_free1c_fit_factor':fit_r,
                            'exact_fit_factor_uncertainty':fit_factor_errors.get(charm_pt,''),
                            'actual_response_relative_error_approx':math.sqrt(alt_relerr**2+py_relerr**2) if alt_relerr!='' and py_relerr!='' else '',
                            'M_pred_response_relative_error_approx':math.sqrt(pred_relerr**2+py_relerr**2) if pred_relerr!='' and py_relerr!='' else '',
                            'denominator_convention':'ll SumW repeated per ordered lc/cl attachment whose charm-leg reco-pT is in this group',
                            'uncertainty_convention':'diagonal Sumw2; M-prediction variance approximated; cross-cell and shared-mixture covariance omitted'})
    if factors:
        with (HERE/f'{args.output_prefix}_M_FREE1C_SOURCE_FACTORS.csv').open('w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=list(factors[0]));w.writeheader();w.writerows(factors)
    # Explicitly approximate, finite-response-scaled SF proxy. The physical
    # source response estimates a bias to remove from the baseline SF pull;
    # the inverse source response is the corresponding fit correction.
    if SCOREBOARD.exists():
        with SCOREBOARD.open() as f: board=list(csv.DictReader(f))
        free={r['coordinate']:r for r in board if r['generator']=='Herwig' and r['mode']=='free1c' and r['flavour']=='c'}
        sv={r['coordinate']:r for r in board if r['generator']=='Herwig' and r['mode']=='conditional_W_mSV_exact_fit' and r['flavour']=='c'}
        source={r['charm_leg_reco_pt']:float(r['M_only_alt_over_pythia_1c_to_ll_response']) for r in factors if r['generator']=='HerwigSL' and r['M_only_alt_over_pythia_1c_to_ll_response'] not in ('','0')}
        ffit=fit_factors; proxy=[]
        for coord,fr in free.items():
            low=int(float(fr['pt_low_GeV']));high=int(float(fr['pt_high_GeV']));pt=f'{low}_{high}'
            if coord not in sv or pt not in source or pt not in ffit or source[pt]<=0 or ffit[pt]<=0: continue
            source_scale=math.log(source[pt])/math.log(ffit[pt]) if ffit[pt]!=1 else 0.
            d_free=float(fr['candidate_value'])-float(fr['baseline_value'])
            d_source=source_scale*d_free
            d_correction=-d_source
            d_sv=float(sv[coord]['candidate_value'])-float(sv[coord]['baseline_value'])
            base_err=float(fr['baseline_error']);base_pull=float(fr['baseline_pull_fit_error_only'])
            proxy.append({'coordinate':coord,'working_point':fr['working_point'],'pt_low_GeV':low,'pt_high_GeV':high,
                          'baseline_SFc':fr['baseline_value'],'baseline_error':base_err,'baseline_pull':base_pull,
                          'M_only_alt_over_pythia_1c_to_ll_response':source[pt],
                          'M_only_counteracting_template_factor':1/source[pt],
                          'exact_free1c_fit_factor':ffit[pt],
                          'physical_source_log_amplitude_scale':source_scale,
                          'exact_free1c_delta_SFc':d_free,
                          'M_physical_source_linearized_proxy_delta_SFc':d_source,
                          'source_bias_adjusted_residual_pull':base_pull-d_source/base_err,
                          'inverse_template_correction_linearized_delta_SFc':d_correction,
                          'inverse_correction_residual_pull':base_pull+d_correction/base_err,
                          'source_correction_proxy_SFc':float(fr['baseline_value'])+d_correction,
                          'conditional_SV_exact_delta_SFc':d_sv,
                          'source_correction_proxy_minus_conditional_SV_delta_SFc':d_correction-d_sv,
                          'proxy_method':'source bias is log(M-only alternative/Pythia response)/log(exact fitted Herwig free1c multiplier) times exact free1c SFc displacement; subtract this bias from the baseline; inverse correction is the SF correction',
                          'limitations':'local finite-response proxy only; no exact source-to-SF Jacobian/Fisher map; diagonal source/fit errors, no cross-cell or fit covariance'})
        if proxy:
            with (HERE/f'{args.output_prefix}_M_SFC_LINEARIZED_PROXY.csv').open('w',newline='') as f:
                w=csv.DictWriter(f,fieldnames=list(proxy[0]));w.writeheader();w.writerows(proxy)
            ww=[1/float(r['baseline_error'])**2 for r in proxy]
            x=[float(r['inverse_template_correction_linearized_delta_SFc']) for r in proxy]
            y=[float(r['conditional_SV_exact_delta_SFc']) for r in proxy]
            xx=sum(w0*a*a for w0,a in zip(ww,x));yy=sum(w0*b*b for w0,b in zip(ww,y));xy=sum(w0*a*b for w0,a,b in zip(ww,x,y))
            align_proxy={'generator':'HerwigSL','n_coordinates':len(proxy),
                         'weighted_cosine_source_correction_proxy_vs_conditional_SV':xy/math.sqrt(xx*yy) if xx>0 and yy>0 else '',
                         'source_correction_projection_scale_on_conditional_SV':xy/yy if yy>0 else '',
                         'weighted_residual_fraction_after_projection':math.sqrt(max(xx-xy*xy/yy,0)/xx) if xx>0 and yy>0 else '',
                         'weight':'inverse baseline fit SFc error squared (diagonal only)',
                         'interpretation':'inverse-source SF correction proxy aligned to conditional-SV fit displacement; proxy-only, exact covariance/Jacobian unavailable'}
            with (HERE/f'{args.output_prefix}_M_SFC_PROXY_CONDITIONAL_SV_ALIGNMENT.csv').open('w',newline='') as f:
                w=csv.DictWriter(f,fieldnames=list(align_proxy));w.writeheader();w.writerow(align_proxy)
    print(f'Wrote {len(out)} pair rows, {len(within_state)} within-M pair rows, {len(alpha)} logit rows, {len(charm_fraction)} one-charm fraction rows, {len(qout)} quality rows, {len(align)} alignment rows, {len(factors)} free1c factor rows')

if __name__=='__main__': main()
