"""Tiny W candidate transport fits with inherited physical attachments.

One count bin per declared child/pT cell integrates SV including flows. Zero
components are retained. Observations are deterministic nominal MC expectations;
this proves transport only, and measures no calibration or generator closure.
"""
import argparse,fnmatch,json,math,csv
from dataclasses import replace
from pathlib import Path
from array import array
from config_tools import arguments_utils,config_audit
from config_tools.trex_model import build_model
from config_tools.generate_config import write_out_config
from config_tools.wprobe_observation import apply_observation
from wprobe_candidate_catalogue import WObservation
from ttbar_projection import _ttbar_pt_cells


def prepare(campaign,only_case=None):
    import ROOT
    args=arguments_utils.args_from_config(argparse.Namespace(settings_file='Fit/settings/fullstat_run3/experimental/ttbar_sherpa_blep_b1_process_owned.ini',mode='development',dry_run=True,postprocess_root_override=None))
    base=build_model(args);source=ROOT.TFile.Open(str(campaign/'postprocess/splitByPt/ttbar_nonallhad_run3.root'))
    cases=[('baseline',None,('100','100')),('mjj',WObservation('mjj',('100x100',),(60,100)),('100','100')),('mult3',WObservation('mult3',('90x100',),(.5,)),('90','100')),('pcbt100_sv',WObservation('pcbt100_sv',('65x100',)),('65','100')),('sv_state',WObservation('sv_state',('100x90',)),('100','90')),('ordered_cvslight',None,('100','90'))]
    # Existing raw/score replacements conflict with these technical candidates;
    # resolve the unchanged physical model with those observation controls off.
    from config_tools.region_renderer import build_regions
    from config_tools.sample_renderer import build_samples
    from config_tools.normfactor_renderer import build_norm_factors
    plainargs=replace(args,wprobe_gn2_pairs=(),wprobe_score_split=None,omitted_regions=())
    plain=replace(base,regions=build_regions(plainargs),samples=build_samples(plainargs))
    # NFs of the standard physical plain model; source-yield convention remains
    # the existing full-stat reference. Never estimate it from sparse smoke data.
    plain=replace(plain,norm_factors=build_norm_factors(plainargs,sample_blocks=plain.samples))
    ledgers=[]
    for case,spec,pair in cases:
        if only_case is not None and case!=only_case:continue
        # Declared technical population: low native cell for the baseline and
        # score/quality transports; native 60-140 x 20-40 for tagged-side SV.
        # This is never promoted as a production support selection.
        pt_cells=((60,140,20,40),) if case=='pcbt100_sv' else ((20,40,20,40),)
        model=apply_observation(replace(plainargs,wprobe_observation=spec),plain) if spec else plain
        out=campaign/'fit_smoke'/case;out.mkdir(parents=True,exist_ok=True);target=ROOT.TFile.Open(str(out/'inputs.root'),'RECREATE')
        samples=[];regions=[];yield_by_sample={};total_by_region={};routes=[];attachment_source={}
        for pt in pt_cells:
            lo1,hi1,lo2,hi2=pt
            if case=='ordered_cvslight':
                from selection_catalogue import score_category_tokens,wprobe_score_label
                cats=score_category_tokens(wprobe_score_label('ordered_c_vs_light'),'ordered',(.7,))
            else:cats=spec.categories if spec else ('inclusive',)
            for cat in cats:
                region=f'W_{pair[0]}x{pair[1]}_{lo1:g}_{hi1:g}_{lo2:g}_{hi2:g}_{cat}'
                regions.append(dict(Region=region,Type='CONTROL',HistoName=region,Binning='0,1',VariableTitle='Technical count (SV integrated, flows retained)'))
                total=0.
                for flavour in ('ll','lc','cl','cc','lb','bl','cb','bc','bb'):
                    if case=='ordered_cvslight':
                        from config_tools import region_splits
                        # Exact maintained score source routing.
                        label=f'Muon_basic_final_HyPER_B_PCBTWP{pair[0]}_PCBTWP{pair[1]}_{cat}_{flavour}'
                        variable='average_SV_mass_Wjets_HyPER'
                    elif spec:label=spec.label('x'.join(pair),cat,flavour);variable='PCBT100_side_SV_mass' if case=='pcbt100_sv' else 'average_SV_mass_Wjets_HyPER'
                    else:label=f'Muon_basic_final_HyPER_B_2bTWP90_PCBTWP{pair[0]}_PCBTWP{pair[1]}_{flavour}';variable='average_SV_mass_Wjets_HyPER'
                    key=f'pTSplits/{label}/{variable}_ptW1_{lo1:g}to{hi1:g}_ptW2_{lo2:g}to{hi2:g}_{label}'
                    if case=='ordered_cvslight':
                        from config_tools.region_splits import wprobe_score_histoname
                        key=wprobe_score_histoname('HyPER',pair[0],pair[1],cat,flavour,(lo1,hi1),(lo2,hi2))
                    # Ordinary baseline's maintained ABI differs from aux ABI.
                    if not spec and case!='ordered_cvslight':
                        original=f'clenh_PCBT{pair[0]}_PCBT{pair[1]}_{flavour}_{lo1:g}{hi1:g}_{lo2:g}{hi2:g}'
                        block=next(s for s in plain.samples if s['Sample']==original);key=block['HistoNames']
                    elif spec:
                        original=f'clenh_PCBT{pair[0]}_PCBT{pair[1]}_Obs-{spec.family.replace("_","-")}-{cat}_{flavour}_{lo1:g}{hi1:g}_{lo2:g}{hi2:g}'
                    else:original=f'clenh_PCBT{pair[0]}_PCBT{pair[1]}_{flavour}_{lo1:g}{hi1:g}_{lo2:g}{hi2:g}'
                    h=source.Get(key)
                    if not h or h.GetDimension()!=1:raise ValueError(f'Missing candidate histogram {source.GetName()}::{key}')
                    value=h.Integral(0,h.GetNbinsX()+1);variance=sum(h.GetBinError(i)**2 for i in range(h.GetNbinsX()+2))
                    if value<0 or not math.isfinite(value+variance):raise ValueError(f'Unsupported signed component {key}: {value}')
                    name=original+'_'+cat if case=='ordered_cvslight' else original
                    histname=name;hist=ROOT.TH1D(histname,'',1,0,1);hist.Sumw2();hist.SetBinContent(1,value);hist.SetBinError(1,math.sqrt(variance));target.cd();hist.Write();hist.Delete()
                    samples.append(dict(Sample=name,Type='BACKGROUND',HistoFiles='inputs',HistoNames=histname,Regions=region));attachment_source[name]=original
                    yield_by_sample[name]=value;total+=value;routes.append(dict(case=case,histogram=key,sumw=value,sumw2=variance,flow_policy='integrate all bins incl flows',active=value!=0))
                total_by_region[region]=total
                h=ROOT.TH1D(region,'',1,0,1);h.Sumw2();h.SetBinContent(1,total);h.SetBinError(1,math.sqrt(total));target.cd();h.Write();h.Delete()
                samples.append(dict(Sample='observed_'+region,Type='DATA',HistoFiles='inputs',HistoNames=region,Regions=region))
        # Retain one disjoint ordinary PCBT population so each physical rate
        # genuinely spans tagging categories, as required by the model audit.
        reference=('90','100') if pair==('100','100') else ('100','100')
        for lo1,hi1,lo2,hi2 in pt_cells:
            region=f'Reference_{reference[0]}x{reference[1]}_{lo1:g}_{hi1:g}_{lo2:g}_{hi2:g}'
            regions.append(dict(Region=region,Type='CONTROL',HistoName=region,Binning='0,1',VariableTitle='Technical count'))
            total=0.
            for flavour in ('ll','lc','cl','cc','lb','bl','cb','bc','bb'):
                name=f'clenh_PCBT{reference[0]}_PCBT{reference[1]}_{flavour}_{lo1:g}{hi1:g}_{lo2:g}{hi2:g}'
                original=next(s for s in plain.samples if s['Sample']==name);key=original['HistoNames'];h=source.Get(key)
                if not h:raise ValueError(f'Missing reference {key}')
                value=h.Integral(0,h.GetNbinsX()+1);variance=sum(h.GetBinError(i)**2 for i in range(h.GetNbinsX()+2))
                if value<0:raise ValueError(f'Signed reference component {key}')
                hist=ROOT.TH1D(name,'',1,0,1);hist.Sumw2();hist.SetBinContent(1,value);hist.SetBinError(1,math.sqrt(variance));target.cd();hist.Write();hist.Delete()
                samples.append(dict(Sample=name,Type='BACKGROUND',HistoFiles='inputs',HistoNames=name,Regions=region));attachment_source[name]=name;yield_by_sample[name]=value;total+=value
                routes.append(dict(case=case,histogram=key,sumw=value,sumw2=variance,flow_policy='integrate all bins incl flows',active=value!=0))
            h=ROOT.TH1D(region,'',1,0,1);h.Sumw2();h.SetBinContent(1,total);h.SetBinError(1,math.sqrt(total));target.cd();h.Write();h.Delete()
            samples.append(dict(Sample='observed_'+region,Type='DATA',HistoFiles='inputs',HistoNames=region,Regions=region))
        target.Close()
        nfs=[];free=None
        for nf in model.norm_factors:
            patterns=[p.strip() for p in nf.get('Samples','').split(',') if p.strip()]
            names=[name for name,old in attachment_source.items() if any(fnmatch.fnmatchcase(old,p) for p in patterns)]
            # Keep SF definitions required by AntiSF expressions even when no
            # tagged sample occurs in the chosen exclusive PCBT population.
            if not names and not nf['NormFactor'].startswith(('SFb_','SFc_','SFl_')):continue
            q={**nf,'Samples':', '.join(names),'Nominal':1,'Constant':True};q.pop('Tau',None)
            if 'Regions' in q:q.pop('Regions')
            if free is None and nf['NormFactor'].startswith('Norm_W_recoPair') and sum(yield_by_sample[n] for n in names)>0:free=nf['NormFactor'];q['Constant']=False
            if not names:q.pop('Samples')
            nfs.append(q)
        if free is None:raise ValueError(f'No populated physical W parent NF for {case}')
        name='ttbar_preflight_'+case
        job=dict(Job=name,POI=free,ReadFrom='HIST',HistoPath=str(out.resolve()),OutputDir=str((out/'fit').resolve()),UseFolderStructure=False,HistoChecks='NOCRASH',MCstatConstraint='GAUSSIAN',MCstatThreshold=0.02,WorkspaceCreationType='FORFIT')
        fit=dict(Fit='TECHNICAL',FitType='SPLUSB',FitRegion='CRSR',NumCPU=1)
        path=out/(name+'.config');write_out_config(path,job,fit,regions,samples,nfs);config_audit.audit_config_file(path);config_audit.audit_all_histogram_references(path)
        with (out/'routes.csv').open('w',newline='') as stream:
            w=csv.DictWriter(stream,fieldnames=list(routes[0]));w.writeheader();w.writerows(routes)
        ledgers.append(dict(family=case,config=str(path),channels=len(regions),samples=len(samples),free_parent_nf=free,normfactor_count=len(nfs),native_pT_cells=pt_cells,observations='deterministic nominal expectation from tiny PP; no closure interpretation',inactive_components=sum(r['sumw']==0 for r in routes),SF_attachment='inherited',NF_attachment='inherited; no child rates'))
    source.Close();(campaign/'fit_smoke_inventory.json').write_text(json.dumps(ledgers,indent=2));print(json.dumps(ledgers,indent=2))

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--campaign',type=Path,required=True);p.add_argument('--case');a=p.parse_args();prepare(a.campaign,a.case)
