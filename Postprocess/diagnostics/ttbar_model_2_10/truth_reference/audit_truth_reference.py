"""Read-only selected-muon truth audit; run from Fit after source setup.sh."""
import argparse
import csv
from array import array
import math
from pathlib import Path
from config_tools import arguments_utils, effmc_utils, truth_reference
from config_tools.trex_model import build_model
from projection_core import _read_parent, _matching_edge_bin
from ttbar_projection import PCBT_RANK

VARIABLES = ('average_SV_mass_Wjets_HyPER', 'jet_W1_HyPER_pt', 'jet_W2_HyPER_pt',
             'jet_W1_HyPER_PCBT_rank', 'jet_W2_HyPER_PCBT_rank', 'jet_W_HyPER_ordered_fit_flavour')
PTS = ((20,40),(40,60),(60,140),(140,400))


FIELDS = ('pass_sumw','fail_sumw','pass_sumw2','fail_sumw2',
          'event_pass_sumw2','event_fail_sumw2','event_pass_fail_covariance')


def point_from_sums(values):
    passed,failed,vp_m,vf_m,vp,vf,cov=values
    efficiency,marginal_error=effmc_utils.weighted_efficiency(passed,failed,vp_m,vf_m)
    if not all(math.isfinite(v) for v in (vp,vf,cov)) or min(vp,vf,cov)<0 or cov**2>vp*vf+1e-12*max(vp*vf,1.):
        raise ValueError(f'Invalid event covariance inputs: {values}')
    total=passed+failed
    variance=(failed**2*vp+passed**2*vf-2*passed*failed*cov)/total**4
    scale=(failed**2*vp+passed**2*vf+2*abs(passed*failed*cov))/total**4
    if variance < 0 and abs(variance)<=1e-12*scale:variance=0.
    if not math.isfinite(variance) or variance<0:raise ValueError(f'Invalid covariance efficiency variance: {values}/{variance}')
    total_variance=vp+vf+2*cov
    return dict(zip(FIELDS,values),efficiency=efficiency,efficiency_error=math.sqrt(variance),
                marginal_efficiency_error=marginal_error,event_efficiency_variance=variance,
                denominator_neff=total**2/total_variance if total_variance else 0.,
                marginal_denominator_neff=total**2/(vp_m+vf_m) if vp_m+vf_m else 0.)


def direct_points(filename):
    """One sparse-cell pass retains the event covariance of the two probe roles."""
    import ROOT
    source=ROOT.TFile.Open(str(filename),'READ')
    if not source or source.IsZombie():raise OSError(f'Cannot open {filename}')
    parent=_read_parent(source,'MuonCalibrationTruthParent',VARIABLES)
    if not parent.GetCalculateErrors():raise ValueError(f'No Sumw2: {filename}')
    print(filename,'axes:',[(parent.GetAxis(i).GetTitle(),parent.GetAxis(i).GetNbins()) for i in range(6)])
    for i in (1,2):
        for edge in (20,40,60,140,400):_matching_edge_bin(parent.GetAxis(i),edge,upper=edge==400)
    sums={(f,lo,hi,wp):[0.]*7 for f in ('l','c','b') for lo,hi in PTS for wp in PCBT_RANK}
    rank_wp={rank:wp for wp,rank in PCBT_RANK.items()}
    # Cache categorical/physical coordinates: avoid repeated PyROOT axis calls per cell.
    centers=[[parent.GetAxis(i).GetBinCenter(j) for j in range(parent.GetAxis(i).GetNbins()+2)] for i in range(6)]
    sv_last=parent.GetAxis(0).GetNbins()
    coords=array('i',[0]*6)
    for cell in range(parent.GetNbins()):
        weight=float(parent.GetBinContent(cell,coords));variance=float(parent.GetBinError2(cell))
        if not math.isfinite(weight) or not math.isfinite(variance) or variance<0:raise ValueError(f'Invalid {filename}/cell{cell}')
        if not (weight or variance) or coords[0]>sv_last:continue
        pts=[centers[i][coords[i]] for i in (1,2)]
        if not all(20<=pt<400 for pt in pts):continue
        ranks=[int(round(centers[i][coords[i]])) for i in (3,4)]
        if any(rank not in rank_wp for rank in ranks):continue
        pair=int(round(centers[5][coords[5]]))
        if pair not in range(9):raise ValueError(f'Invalid ordered flavour {filename}/cell{cell}: {pair}')
        flavour_codes=(pair//3,pair%3);groups={}
        for role in (0,1):
            flavour=('l','c','b')[flavour_codes[role]]
            interval=next((lo,hi) for lo,hi in PTS if lo<=pts[role]<hi)
            groups.setdefault((flavour,*interval),[]).append(rank_wp[ranks[role]])
        for coordinate,role_wps in groups.items():
            multiplicity=len(role_wps)
            for wp in PCBT_RANK:
                mp=role_wps.count(wp);mf=multiplicity-mp
                additions=(mp*weight,mf*weight,mp*variance,mf*variance,
                           mp*mp*variance,mf*mf*variance,mp*mf*variance)
                sums[(*coordinate,wp)]=[v+d for v,d in zip(sums[(*coordinate,wp)],additions)]
    parent.Delete();source.Close()
    result={}
    for key,values in sums.items():
        try:result[key]=point_from_sums(values)
        except (RuntimeError,ValueError) as exc:raise RuntimeError(f'Direct truth invalid file={filename}, flavour/pT/PCBT={key}: {exc}') from exc
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--merged-root', type=Path, required=True)
    parser.add_argument('--settings', type=Path)
    parser.add_argument('--output', type=Path, default=Path(__file__).parent/'MUON_DIRECT_TRUTH_COMPARISON.csv')
    options = parser.parse_args()
    args = model = None
    nominal_stem, alt_stem = 'ttbar_nonallhad_Sherpa_run3','ttbar_nonallhad_run3'
    if options.settings:
        fit_parser = arguments_utils.parser_arguments()
        args = arguments_utils.args_from_config(fit_parser.parse_args(['--settings',str(options.settings)]),fit_parser)
        model = build_model(args)
        nominal_sources = truth_reference.source_samples(args,'ttbar_sl','nominal')
        alt_sources = truth_reference.source_samples(args,'ttbar_sl','alt')
        nominal_stem,alt_stem = nominal_sources[0],alt_sources[0]
    nominal = direct_points(options.merged_root/(nominal_stem+'.root'))
    alternative = direct_points(options.merged_root/(alt_stem+'.root'))
    pooled_nominal = pooled_alternative = None
    if model is not None:
        source_points={}
        def pool(sources):
            pooled={}
            for stem in sources:
                if stem not in source_points:source_points[stem]=direct_points(options.merged_root/(stem+'.root'))
                for coordinate,point in source_points[stem].items():
                    sums=pooled.setdefault(coordinate,[0.]*7)
                    for i,field in enumerate(FIELDS):sums[i]+=point[field]
            result={}
            for key,values in pooled.items():
                try:result[key]=point_from_sums(values)
                except (RuntimeError,ValueError) as exc:raise RuntimeError(f'Direct truth invalid pooled sources={sources}, flavour/pT/PCBT={key}: {exc}') from exc
            return result
        pooled_nominal,pooled_alternative=pool(nominal_sources),pool(alt_sources)
    rows=[]
    for key,n in nominal.items():
        flavour,low,high,wp=key
        a=alternative[key]
        if n['efficiency'] <= 0:
            raise ValueError(f'Nonpositive nominal efficiency {key}')
        ratio=a['efficiency']/n['efficiency']
        error=math.hypot(a['efficiency_error']/n['efficiency'], a['efficiency']*n['efficiency_error']/n['efficiency']**2)
        row=dict(flavour=flavour,pt_low=low,pt_high=high,exclusive_pcbt=wp,nominal_source=nominal_stem,
                 alternative_source=alt_stem,direct_muon_sf=ratio,direct_muon_sf_error=error,
                 direct_marginal_muon_sf_error=math.hypot(a['marginal_efficiency_error']/n['efficiency'],a['efficiency']*n['marginal_efficiency_error']/n['efficiency']**2),
                 reference_status='BASELINE_MODEL_NOT_SUPPLIED')
        row['direct_pooled_muon_sf'] = ''
        row['direct_pooled_muon_sf_error'] = ''
        row['direct_pooled_marginal_muon_sf_error'] = ''
        row['pooled_efficiency_cross_covariance'] = ''
        row['pooled_sf_variance'] = ''
        if model is not None:
            pn,pa=pooled_nominal[key],pooled_alternative[key]
            en,ea=pn['efficiency'],pa['efficiency']
            row['direct_pooled_muon_sf']=ea/en
            row['direct_pooled_marginal_muon_sf_error']=math.hypot(pa['marginal_efficiency_error']/en,ea*pn['marginal_efficiency_error']/en**2)
            tn=pn['pass_sumw']+pn['fail_sumw'];ta=pa['pass_sumw']+pa['fail_sumw']
            dn=(pn['fail_sumw']/tn**2,-pn['pass_sumw']/tn**2)
            da=(pa['fail_sumw']/ta**2,-pa['pass_sumw']/ta**2)
            cross=0.
            # The exact same background histogram occurs in both pools.
            for stem in set(nominal_sources)&set(alt_sources):
                bg=source_points[stem][key]
                cross+=dn[0]*da[0]*bg['event_pass_sumw2']+dn[1]*da[1]*bg['event_fail_sumw2']+(dn[0]*da[1]+dn[1]*da[0])*bg['event_pass_fail_covariance']
            variance=pa['event_efficiency_variance']/en**2+ea**2*pn['event_efficiency_variance']/en**4-2*ea*cross/en**3
            if variance<0:raise ValueError(f'Invalid pooled ratio variance {key}/{variance}')
            row['pooled_efficiency_cross_covariance']=cross
            row['pooled_sf_variance']=variance
            row['direct_pooled_muon_sf_error']=math.sqrt(variance)
        row.update({'nominal_'+k:v for k,v in n.items()})
        row.update({'alternative_'+k:v for k,v in a.items()})
        for scope in ('global_ttbar','electron_blep','muon_wprobe'):
            for field in ('sf','error','difference_from_direct'): row[scope+'_'+field]=''
            if model is not None:
                point=truth_reference.ttbar_truth_sf_point(args,flavour,wp,low,high,scope=scope,sample_blocks=model.samples)
                row[scope+'_sf']=point['truth_sf']
                row[scope+'_error']=point['truth_sf_uncertainty']
                row[scope+'_difference_from_direct']=point['truth_sf']-row['direct_pooled_muon_sf']
        if model is not None: row['reference_status']='ACTUAL_RESOLVED_MODEL'
        rows.append(row)
    with options.output.open('w',newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=list(rows[0]))
        writer.writeheader();writer.writerows(rows)
    print(options.output, len(rows), 'finite coordinates')

if __name__ == '__main__': main()
