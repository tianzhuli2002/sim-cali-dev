#!/usr/bin/env python3
"""Export channel/scoped generator-truth SFs from the maintained Fit yield
contracts for an existing combined alt-MC fit. Run from the repository root
with PYTHONPATH=Fit/src:Postprocess:. and the exact original fit INI.
"""
import argparse
import csv
import math
from pathlib import Path


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--settings',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True)
    ns=p.parse_args()
    from config_tools import arguments_utils,truth_reference,effmc_utils,fit_yield_contract
    parser=arguments_utils.parser_arguments()
    cli=parser.parse_args(['--settings_file',str(ns.settings)])
    args=arguments_utils.args_from_config(cli,parser)
    if args.calibration_profile != 'combined' or args.fit_target!='alt_mc':
        raise SystemExit(f'Wrong INI: profile={args.calibration_profile} target={args.fit_target}')
    blocks=fit_yield_contract.generated_sample_blocks(args)
    rows=[]
    def points(regime,scope,source_kind,flavour,wp,lo,hi):
        stems=truth_reference.source_samples(args,regime,source_kind)
        if not stems: raise ValueError(f'No samples: {regime} {source_kind}')
        accum=[0.0,0.0,0.0,0.0]
        for s in stems:
            if regime=='ttbar_sl':
                result=effmc_utils._ttbar_scope_pass_fail_point(
                    flavour,args,wp,lo,hi,s,args.reco_alg,scope=scope,sample_blocks=blocks)
            elif regime=='zll':
                result=effmc_utils._zll_truth_interval_pass_fail_point(args,s,flavour,wp,lo,hi)
            else:raise ValueError(regime)
            accum=[v+a for v,a in zip(accum,result)]
        return accum
    configurations=[('ttbar_sl','electron_blep'),('ttbar_sl','muon_wprobe'),
                    ('ttbar_sl','global_ttbar'),('zll','zll'),('combined','global_ttbar')]
    targets=[('c','65',140,400),('c','65',60,140)]
    for flavour,wp,lo,hi in targets:
        for regime,scope in configurations:
            def get(kind):
                if regime=='combined':
                    t=points('ttbar_sl','global_ttbar',kind,flavour,wp,lo,hi)
                    z=points('zll','zll',kind,flavour,wp,lo,hi)
                    return [a+b for a,b in zip(t,z)]
                return points(regime,scope,kind,flavour,wp,lo,hi)
            nom=get('nominal');alt=get('alt')
            en,den=effmc_utils.weighted_efficiency(*nom)
            ea,dea=effmc_utils.weighted_efficiency(*alt)
            truth=ea/en
            u=math.hypot(dea/en,ea*den/en**2)
            rows.append(dict(flavour=flavour,pcbt_interval=wp,pt_low=lo,pt_high=hi,
               population=f'{regime}/{scope}',nominal_pass_sumw=nom[0],nominal_fail_sumw=nom[1],
               nominal_pass_sumw2=nom[2],nominal_fail_sumw2=nom[3],
               alternative_pass_sumw=alt[0],alternative_fail_sumw=alt[1],
               alternative_pass_sumw2=alt[2],alternative_fail_sumw2=alt[3],
               nominal_efficiency=en,nominal_efficiency_error=den,
               alternative_efficiency=ea,alternative_efficiency_error=dea,
               truth_sf=truth,truth_sf_error=u))
            print(f'{lo}-{hi} {regime}/{scope}: nominal {en:.6g}, alternative {ea:.6g}, truth SF {truth:.6g} +/- {u:.3g}',flush=True)
    ns.output.parent.mkdir(parents=True,exist_ok=True)
    with ns.output.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader();w.writerows(rows)
    print(f'Output: {ns.output}')

if __name__=='__main__':main()
