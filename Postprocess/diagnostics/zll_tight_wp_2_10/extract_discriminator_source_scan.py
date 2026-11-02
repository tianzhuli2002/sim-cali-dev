#!/usr/bin/env python3
"""Compare exact stored CvsLight and raw-GN2 source partitions for Zll tight bins."""
from __future__ import annotations
import argparse
import csv
import ctypes
import math
from pathlib import Path
import sys

REPO=Path(__file__).resolve().parents[3]
FIT=REPO/'Fit'
for path in (REPO,REPO/'Postprocess',FIT/'src'):
    if str(path) not in sys.path: sys.path.insert(0,str(path))

import ROOT
from config_tools import arguments_utils, fit_paths, samples_utils
from diagnostics.schemas import ZLL_SHARED_TRUTH
from selection_catalogue import ZLL_PCBT_BY_LABEL, zll_diagnostic_selection
from zll_projection import RAW_ZLL_TRUTH_PARENT, RAW_ZLL_TRUTH_VARIABLES

PT_BINS=((20,50),(50,100),(100,150),(150,300))
FLAVOURS=((0,'light'),(1,'charm'),(2,'bottom'))
SCORE_CANDIDATES=(
    {'score':'c_vs_light','threshold':0.90,'regions':('70-65','65-0')},
    {'score':'raw_gn2_b','threshold':3.5,'regions':('65-0',)},
)


def primary_sample(args,kind):
    all_samples=samples_utils.resolve_yield_source_samples(args,'zll',source_kind=kind,with_run_tag=True)
    if not all_samples: raise RuntimeError(f'No resolved Zll {kind} source')
    model=args.fit_model.zll
    expected=(model.nominal_source if kind=='nominal' else model.alternative_source)
    if not all_samples[0].startswith(expected+'_'):
        raise RuntimeError(f'Resolved {kind} primary {all_samples[0]} disagrees with {expected}')
    return all_samples[0]


def sparse(root_file,key,expected_dimensions):
    obj=root_file.Get(key)
    if not obj or not obj.InheritsFrom('THnBase'):
        raise RuntimeError(f'Missing exact Zll source parent {root_file.GetName()}:{key}')
    if int(obj.GetNdimensions())!=expected_dimensions:
        raise RuntimeError(f'{key}: expected {expected_dimensions} axes, got {obj.GetNdimensions()}')
    return obj


def set_values(parent,axis_index,values):
    axis=parent.GetAxis(axis_index)
    bins=[axis.FindBin(float(v)) for v in values]
    parent.GetAxis(axis_index).SetRange(min(bins),max(bins))


def set_half_open(parent,axis_index,low,high):
    axis=parent.GetAxis(axis_index)
    tolerance=max(1e-9,abs(high-low)*1e-9)
    first=axis.FindBin(low+tolerance);last=axis.FindBin(high-tolerance)
    if first>last: raise ValueError(f'Empty interval [{low},{high}) on {axis.GetName()}')
    if not math.isclose(float(axis.GetBinLowEdge(first)),low,rel_tol=0,abs_tol=1e-8):
        raise ValueError(f'Low edge {low} is not exact on {axis.GetName()}')
    if not math.isclose(float(axis.GetBinUpEdge(last)),high,rel_tol=0,abs_tol=1e-8):
        raise ValueError(f'High edge {high} is not exact on {axis.GetName()}')
    parent.GetAxis(axis_index).SetRange(first,last)


def yield_point(parent,roles,*,interval,pt_bin,flavour,score_kind,score_category):
    for index in range(int(parent.GetNdimensions())): parent.GetAxis(index).SetRange(0,0)
    ranks=zll_diagnostic_selection(interval).ranks
    set_values(parent,roles['pcbt'],ranks)
    set_half_open(parent,roles['pt'],*pt_bin)
    set_values(parent,roles['flavour'],(flavour,))
    if score_category=='INVALID':
        set_values(parent,roles['status'],(1,2,3,4,5))
    else:
        set_values(parent,roles['status'],(0,))
        threshold=SCORE_CANDIDATES[0]['threshold'] if score_kind=='c_vs_light' else SCORE_CANDIDATES[1]['threshold']
        axis_index=roles['score']
        axis=parent.GetAxis(axis_index)
        if score_category=='LOW': set_half_open(parent,axis_index,float(axis.GetXmin()),threshold)
        elif score_category=='HIGH': set_half_open(parent,axis_index,threshold,float(axis.GetXmax()))
        else: raise ValueError(score_category)
    hist=parent.Projection(roles['sv'])
    hist.SetDirectory(0)
    error=ctypes.c_double(0.0)
    value=float(hist.IntegralAndError(0,int(hist.GetNbinsX())+1,error))
    variance=float(error.value) ** 2
    hist.Delete()
    for index in range(int(parent.GetNdimensions())): parent.GetAxis(index).SetRange(0,0)
    if not math.isfinite(value) or not math.isfinite(variance) or value<0 or variance<0:
        raise RuntimeError(f'Invalid projected yield {value}, SumW2={variance}')
    return value,variance


def parent_total(parent,roles,*,interval,pt_bin,flavour):
    for index in range(int(parent.GetNdimensions())): parent.GetAxis(index).SetRange(0,0)
    set_values(parent,roles['pcbt'],zll_diagnostic_selection(interval).ranks)
    set_half_open(parent,roles['pt'],*pt_bin)
    set_values(parent,roles['flavour'],(flavour,))
    hist=parent.Projection(roles['sv']);hist.SetDirectory(0)
    error=ctypes.c_double(0.0);value=float(hist.IntegralAndError(0,int(hist.GetNbinsX())+1,error));variance=float(error.value) ** 2
    hist.Delete()
    for index in range(int(parent.GetNdimensions())): parent.GetAxis(index).SetRange(0,0)
    return value,variance


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--settings',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    cli=parser.parse_args()
    p=arguments_utils.parser_arguments();parsed=p.parse_args(['--settings',str(cli.settings)])
    args=arguments_utils.args_from_config(parsed,p)
    if args.fit_target!='alt_mc' or args.fit_model.zll is None: raise ValueError('Requires Zll alt_mc settings')
    args.zll_parent_tagger='GN2v01'
    sample_names={'nominal':primary_sample(args,'nominal'),'alternative':primary_sample(args,'alt')}
    input_dir=Path(fit_paths.input_dir_for_args(args))
    ROOT.gROOT.SetBatch(True)
    ROOT.TH1.AddDirectory(False)
    handles={role:ROOT.TFile.Open(str(input_dir/(sample+'.root')),'READ') for role,sample in sample_names.items()}
    for role,handle in handles.items():
        if not handle or handle.IsZombie(): raise RuntimeError(f'Cannot open {role} source {input_dir/(sample_names[role]+".root")}')
    shared_schema=ZLL_SHARED_TRUTH['GN2v01']
    shared_parents={role:sparse(handle,shared_schema.root_key(),shared_schema.ndim) for role,handle in handles.items()}
    raw_key=f'NOSYS/{RAW_ZLL_TRUTH_PARENT}/hist_nd_'+'_vs_'.join(RAW_ZLL_TRUTH_VARIABLES)+f'_{RAW_ZLL_TRUTH_PARENT}'
    raw_parents={role:sparse(handle,raw_key,len(RAW_ZLL_TRUTH_VARIABLES)) for role,handle in handles.items()}
    shared_roles={
        'sv':shared_schema.axis_index('sv_mass'),
        'pt':shared_schema.axis_index('pt'),
        'pcbt':shared_schema.axis_index('pcbt'),
        'score':shared_schema.axis_index('score'),
        'status':shared_schema.axis_index('status'),
        'flavour':shared_schema.axis_index('truth_flavour'),
    }
    # Exact stored axes of ZllCalibrationTaggerRawTruth, inspected in both ROOT files.
    raw_roles={'sv':0,'pt':1,'pcbt':3,'score':4,'status':5,'flavour':6}
    rows=[]
    try:
      for candidate in SCORE_CANDIDATES:
        score=candidate['score'];category_names=('LOW','HIGH','INVALID')
        for interval in candidate['regions']:
          for pt_bin in PT_BINS:
            values={}
            for role in ('nominal','alternative'):
              parent=shared_parents[role] if score=='c_vs_light' else raw_parents[role]
              roles=shared_roles if score=='c_vs_light' else raw_roles
              for flavour_code,flavour_name in FLAVOURS:
                total=parent_total(parent,roles,interval=interval,pt_bin=pt_bin,flavour=flavour_code)
                pieces={name:yield_point(parent,roles,interval=interval,pt_bin=pt_bin,flavour=flavour_code,score_kind=score,score_category=name) for name in category_names}
                summed=(sum(x[0] for x in pieces.values()),sum(x[1] for x in pieces.values()))
                for value,summed_value,label in ((total[0],summed[0],'SumW'),(total[1],summed[1],'SumW2')):
                    if not math.isclose(value,summed_value,rel_tol=1e-9,abs_tol=1e-9):
                        raise RuntimeError(f'{role}/{score}/{interval}/{pt_bin}/{flavour_name}: {label} partition does not close: {value} vs {summed_value}')
                values[(role,flavour_name,'total')]=total
                for category,pair in pieces.items(): values[(role,flavour_name,category)]=pair
            for category in category_names:
                row={'score':score,'threshold':candidate['threshold'],'score_category':category,'PCBT_interval':interval,'pT_low':pt_bin[0],'pT_high':pt_bin[1],'pT_convention':'[low, high)','threshold_source':'exact stored axis edge; existing 0.90 CvsLight and 3.5 raw-GN2 settings'}
                totals={}
                for role in ('nominal','alternative'):
                    for _,flavour_name in FLAVOURS:
                        value,variance=values[(role,flavour_name,category)]
                        row[f'N_{flavour_name}_{role}']=value;row[f'SumW2_{flavour_name}_{role}']=variance
                        row[f'N_eff_{flavour_name}_{role}']=value*value/variance if variance>0 else 0
                    denom=sum(values[(role,name,'total')][0] for _,name in FLAVOURS)
                    category_total=sum(values[(role,name,category)][0] for _,name in FLAVOURS)
                    row[f'category_fraction_{role}']=category_total/denom if denom>0 else ''
                    light=values[(role,'light',category)][0];charm=values[(role,'charm',category)][0];bottom=values[(role,'bottom',category)][0]
                    row[f'f_l_{role}']=light/category_total if category_total>0 else ''
                    row[f'f_c_{role}']=charm/category_total if category_total>0 else ''
                    row[f'f_b_{role}']=bottom/category_total if category_total>0 else ''
                    row[f'C_over_L_{role}']=charm/light if light>0 else ''
                    row[f'B_over_L_{role}']=bottom/light if light>0 else ''
                for ratio in ('C_over_L','B_over_L'):
                    n=row[f'{ratio}_nominal'];a=row[f'{ratio}_alternative']
                    row[f'{ratio}_transfer']=float(a)/float(n) if n not in ('',0,'0') and a not in ('',0,'0') else ''
                rows.append(row)
    finally:
      for parent in (*shared_parents.values(),*raw_parents.values()): parent.Delete()
      for handle in handles.values(): handle.Close()
    cli.output.parent.mkdir(parents=True,exist_ok=True)
    with cli.output.open('w',newline='') as stream:
      writer=csv.DictWriter(stream,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
    print(f'Wrote {len(rows)} exact discriminator source rows; all low/high/invalid SumW and SumW2 partitions close.')

if __name__=='__main__': main()
