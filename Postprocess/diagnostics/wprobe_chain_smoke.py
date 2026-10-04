"""Small real-data transport smoke using the maintained TREx block writer.

This deliberately measures a single technical yield, not flavour SFs. The two
disjoint PCBT populations exercise average-SV and the new W-mass projection;
tiny samples cannot determine the full calibration model's efficiencies.
"""
import argparse
import configparser
import csv
import json
import math
from array import array
from pathlib import Path

from config_tools.generate_config import write_out_config
from config_tools import config_audit
from ttbar_projection import _ttbar_pt_cells

NTUPLE_BRANCHES = [
    'jet_W1_HyPER_SV_mass_NOSYS', 'jet_W2_HyPER_SV_mass_NOSYS',
    'W_HyPER_mjj_NOSYS', 'W_HyPER_abs_mjj_minus_mW_NOSYS',
    'TopHad_HyPER_mbjj_NOSYS', 'TopHad_HyPER_abs_mbjj_minus_mt_NOSYS',
    'ljets_SV_Mass_average_HyPER_NOSYS', 'W_HyPER_sv_state_NOSYS',
    'hyper_TtbarLJets_WHad_Score_NOSYS', 'hyper_TtbarLJets_TopHad_Score_NOSYS',
    'hyper_TtbarLJets_TopLep_Score_NOSYS', 'hyper_TtbarLJets_mult3_Score_NOSYS',
    'jet_W1_HyPER_pt_NOSYS', 'jet_W2_HyPER_pt_NOSYS',
    'jet_W1_HyPER_PCBT_rank_NOSYS', 'jet_W2_HyPER_PCBT_rank_NOSYS',
]


def ntuple_config(settings):
    import yaml
    c=configparser.ConfigParser(interpolation=None);c.read(settings)
    source=Path(c['paths']['fastframes_config'])
    config=yaml.safe_load(source.read_text())
    config['ntuples']={'selection':'true','branches':NTUPLE_BRANCHES}
    target=Path(c['paths']['output_root'])/'fastframes_smoke_ntuple.yml'
    target.write_text(yaml.safe_dump(config,sort_keys=False));print(target)


def prepare(settings):
    import ROOT
    config = configparser.ConfigParser(interpolation=None)
    if not config.read(settings):raise FileNotFoundError(settings)
    root = Path(config['paths']['postprocess_root'])
    output = Path(config['paths']['output_root']);output.mkdir(parents=True, exist_ok=True)
    name = config['fit']['name']
    sources = {'MC': root/'splitByPt/ttbar_nonallhad_run3.root',
               'DATA': root/'splitByPt/data_run3.root'}
    definitions = [('W_100x100_SV', '100', '100', 'average_SV_mass_Wjets_HyPER', [-1001.,0.,30000.]),
                   ('W_65x100_mjj', '65', '100', 'W_HyPER_mjj', [-1.5,1000.])]
    routes, integrals = [], {}
    for source, path in sources.items():
        handle = ROOT.TFile.Open(str(path), 'READ')
        if not handle or handle.IsZombie():raise OSError(path)
        target = ROOT.TFile.Open(str(output/(source+'.root')), 'RECREATE')
        try:
            for region, wp1, wp2, variable, edges in definitions:
                h = ROOT.TH1D(region, region, len(edges)-1, array('d', edges));h.Sumw2();h.SetDirectory(0)
                label = f'Muon_basic_final_HyPER_B_PCBTWP{wp1}_PCBTWP{wp2}_WMass'
                original = 0.
                for lo1, hi1, lo2, hi2 in _ttbar_pt_cells((20,40,60,140,400)):
                    histname = f'{variable}_ptW1_{lo1:g}to{hi1:g}_ptW2_{lo2:g}to{hi2:g}_{label}'
                    key = 'pTSplits/'+label+'/'+histname
                    hist = handle.Get(key)
                    if not hist or hist.GetDimension() != 1:raise ValueError(f'Missing TH1 {path}::{key}')
                    original += hist.Integral(0, hist.GetNbinsX()+1)
                    for i in range(hist.GetNbinsX()+2):
                        value, error = hist.GetBinContent(i), hist.GetBinError(i)
                        if not math.isfinite(value) or not math.isfinite(error):raise ValueError(f'Nonfinite {path}::{key}')
                        # Explicit diagnostic flow folding: sentinel stays in
                        # the no-SV first bin; high flow enters the last bin.
                        j = max(1, min(h.GetNbinsX(), h.FindFixBin(hist.GetBinCenter(i))))
                        h.SetBinContent(j,h.GetBinContent(j)+value)
                        h.SetBinError(j,math.hypot(h.GetBinError(j),error))
                    routes.append(dict(source=source, file=str(path), histogram=key, region=region))
                if abs(h.Integral()-original) > 1e-9:raise ValueError(f'Flow/yield loss {region}')
                integrals[(source,region)] = [h.GetBinContent(i) for i in range(1,h.GetNbinsX()+1)]
                target.cd();h.Write();h.Delete()
        finally:target.Close();handle.Close()
    for region,*_ in definitions:
        if any(m <= 0 and d > 0 for m,d in zip(integrals['MC',region],integrals['DATA',region])):
            raise ValueError(f'Unsupported real-data bin {region}: {integrals["MC",region]}, {integrals["DATA",region]}')
    job = dict(Job=name, POI='TechnicalYield', ReadFrom='HIST', HistoPath=str(output),
               OutputDir=str(output/'fit'), UseFolderStructure=False, MCstatConstraint='GAUSSIAN',
               MCstatThreshold=0.02, HistoChecks='NOCRASH', WorkspaceCreationType='FORFIT')
    fit = dict(Fit='SMOKE', FitType='SPLUSB', FitRegion='CRSR', NumCPU=1)
    regions = [dict(Region=n, Type='CONTROL', HistoName=n, VariableTitle=v,
                    Binning=','.join(str(x) for x in e)) for n,a,b,v,e in definitions]
    samples = [dict(Sample=s+'_'+r, Type='DATA' if s=='DATA' else 'BACKGROUND',
                    HistoFiles=s, HistoNames=r, Regions=r) for s in sources for r,*_ in definitions]
    factors = [dict(NormFactor='TechnicalYield', Nominal=1, Min=0.001, Max=1000,
                    Samples=', '.join(s['Sample'] for s in samples if s['Type']=='BACKGROUND'))]
    path=output/(name+'.config');write_out_config(path,job,fit,regions,samples,factors)
    config_audit.audit_config_file(path)
    config_audit.audit_all_histogram_references(path)
    with (output/'histogram_route_validation.csv').open('w',newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=list(routes[0]));writer.writeheader();writer.writerows(routes)
    (output/'smoke_input_counts.json').write_text(json.dumps({str(k):v for k,v in integrals.items()},indent=2)+'\n')
    print(path)


def health(settings):
    import ROOT
    c=configparser.ConfigParser(interpolation=None);c.read(settings)
    output=Path(c['paths']['output_root']);name=c['fit']['name']
    path=output/'fit'/name/'Fits'/(name+'.root')
    handle=ROOT.TFile.Open(str(path),'READ')
    if not handle or handle.IsZombie():raise OSError(path)
    fit=handle.Get('RooEvaluatorWrapper')
    if not fit or not fit.InheritsFrom('RooFitResult'):raise ValueError(f'Missing real fit result {path}')
    report=dict(status=fit.status(),covQual=fit.covQual(),EDM=fit.edm(),NLL=fit.minNll(),
                fit_root=str(path), purpose='technical real-data transport, no calibration interpretation',
                result='PASS' if math.isfinite(fit.minNll()) else 'FAIL')
    (output/'tiny_fit_health.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2));handle.Close()


def schema(settings):
    import ROOT
    import numpy as np
    c=configparser.ConfigParser(interpolation=None);c.read(settings)
    output=Path(c['paths']['output_root']);reports={}
    for label,name in (('MC','ttbar_nonallhad_2023_601229_mc23d_fullsim.root'),
                       ('DATA','data_2022_0_2022_data.root')):
        path=output/'ntuples'/name
        handle=ROOT.TFile.Open(str(path),'READ')
        if not handle or handle.IsZombie():raise OSError(path)
        tree=handle.Get('reco')
        if not tree or tree.GetEntries()!=1000:raise ValueError(f'Expected 1000 processed events: {path}')
        names=[b.GetName() for b in tree.GetListOfBranches()]
        if set(names) != set(NTUPLE_BRANCHES):raise ValueError(f'Missing/extra requested branches {path}: {set(NTUPLE_BRANCHES)-set(names)}')
        arrays=ROOT.RDataFrame(tree).AsNumpy(names)
        if any(not np.isfinite(v).all() for v in arrays.values()):raise ValueError(f'Nonfinite derived variables {path}')
        def get(n):
            exact = 'ljets_SV_Mass_average_HyPER_NOSYS' if n == 'average_SV_mass_Wjets_HyPER' else (
                'hyper_TtbarLJets_'+n.removeprefix('hyper_')+'_Score_NOSYS' if n.startswith('hyper_') else n+'_NOSYS')
            return arrays[exact]
        for mass,distance,reference in (('W_HyPER_mjj','W_HyPER_abs_mjj_minus_mW',80.379),
                                         ('TopHad_HyPER_mbjj','TopHad_HyPER_abs_mbjj_minus_mt',172.5)):
            m,d=get(mass),get(distance)
            expected=np.where(m>=0,np.abs(m-reference),-1.)
            if not np.allclose(d,expected,rtol=1e-6,atol=3e-5):raise ValueError(f'Wrong mass units/reference {path}:{mass}')
        a,b=get('jet_W1_HyPER_SV_mass'),get('jet_W2_HyPER_SV_mass')
        av,bv=a>=0,b>=0
        state=np.where(av,np.where(bv,0,1),np.where(bv,2,3))
        avg=np.where(av & bv,np.minimum((a+b)*.5,9900),
                     np.where(av,np.minimum(10000+a,19900),np.where(bv,np.minimum(20000+b,29900),-1000)))
        if not np.array_equal(state,get('W_HyPER_sv_state')) or not np.allclose(avg,get('average_SV_mass_Wjets_HyPER'),atol=.001):
            raise ValueError(f'Existing SV state/encoding changed {path}')
        if not np.allclose(get('hyper_mult3'),get('hyper_WHad')*get('hyper_TopHad')*get('hyper_TopLep'),rtol=2e-6,atol=1e-7):
            raise ValueError(f'Confidence product mismatch {path}')
        reports[label]=dict(file=str(path),events_processed=int(tree.GetEntries()),branches=names,
                            finite=True,units_and_mass_references=True,SV_encoding_unchanged=True,
                            confidence_product=True,SV_states={str(s):int(sum(state==s)) for s in range(4)})
        reports[label]['W_mass_range_GeV']=[float(get('W_HyPER_mjj')[get('W_HyPER_mjj')>=0].min()),float(get('W_HyPER_mjj').max())]
        reports[label]['invalid_W_mass_fraction']=float(np.mean(get('W_HyPER_mjj')<0))
        reports[label]['confidence_ranges']={n:[float(get(n).min()),float(get(n).max())] for n in ('hyper_WHad','hyper_TopHad','hyper_TopLep','hyper_mult3')}
        handle.Close()
        from projection_core import _read_parent
        from wprobe_auxiliary import BASE_AXES,TRUTH_AXES,AUXILIARY_AXES
        raw=ROOT.TFile.Open(str(output/'fastframes'/('ttbar_nonallhad_2023.root' if label=='MC' else 'data_2022.root')))
        if not raw or raw.IsZombie():raise OSError('FastFrames output missing')
        parent=_read_parent(raw,'MuonCalibrationParent',BASE_AXES)
        reports[label]['muon_parent_entries']=int(parent.GetEntries());parent.Delete()
        if reports[label]['muon_parent_entries']<=0:raise ValueError('Empty W calibration parent')
        if label=='DATA':
            for family in AUXILIARY_AXES:
                if raw.GetDirectory('NOSYS/MuonCalibration'+family+'TruthParent'):raise ValueError('Truth parent present on data node')
            if raw.GetDirectory('NOSYS/MuonCalibrationD1cDiagnosticsReco'):raise ValueError('Truth-match diagnostic present on data node')
            reports[label]['truth_histograms_absent']=True
        else:
            parent=_read_parent(raw,'MuonCalibrationWMassTruthParent',BASE_AXES+TRUTH_AXES+AUXILIARY_AXES['WMass'])
            coords=array('i',[0]*parent.GetNdimensions());matches={}
            for i in range(parent.GetNbins()):
                value=parent.GetBinContent(i,coords);m=round(parent.GetAxis(6).GetBinCenter(coords[6]))
                matches[str(m)]=matches.get(str(m),0.)+value
            reports[label]['truth_match_sumw']=matches;parent.Delete()
        raw.Close()
    (output/'schema_validation.json').write_text(json.dumps(reports,indent=2)+'\n');print(json.dumps(reports,indent=2))


def compare_baseline(settings):
    """Exact unaffected ROOT histogram comparison with saved previous build.

    Uses the existing test-side comparator. New parents and the explicitly
    MC-only D1c diagnostic are excluded from this before/after comparison.
    """
    import ROOT
    import sys
    sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'tests'))
    from root_tree_comparator import _walk,_histogram_signature
    c=configparser.ConfigParser(interpolation=None);c.read(settings)
    output=Path(c['paths']['output_root']);report={}
    for name in ('ttbar_nonallhad_2023.root','data_2022.root'):
        left=ROOT.TFile.Open(str(output/'fastframes_before'/name));right=ROOT.TFile.Open(str(output/'fastframes'/name))
        if any(not f or f.IsZombie() for f in (left,right)):raise OSError(name)
        count,cells=0,0
        try:
            for path,_,obj in _walk(left):
                if not (obj.InheritsFrom('TH1') or obj.InheritsFrom('THnBase')):continue
                if name=='data_2022.root' and 'MuonCalibrationD1cDiagnosticsReco/' in path:continue
                other=right.Get(path)
                if not other:raise ValueError(f'Missing unchanged histogram {name}:{path}')
                a,b=_histogram_signature(obj,path),_histogram_signature(other,path)
                if a!=b:raise ValueError(f'Unchanged histogram differs {name}:{path}')
                count+=1;cells+=len(a.get('cells',()))
        finally:left.Close();right.Close()
        report[name]=dict(histograms=count,numeric_cells=cells,maximum_absolute_difference=0.,
                          contents_sumw2_axes_flows='EXACTLY_EQUAL')
    (output/'baseline_before_after.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))


if __name__ == '__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('step',choices=('prepare','health','schema','ntuple-config','compare-baseline'));p.add_argument('--settings',type=Path,required=True)
    args=p.parse_args();{'prepare':prepare,'health':health,'schema':schema,'ntuple-config':ntuple_config,'compare-baseline':compare_baseline}[args.step](args.settings)
