#!/usr/bin/env python3
"""Prepare and audit the paired tagged-mLB pilot without rebuilding W/Zll inputs.

Copies only the six changed ttbar split files into a private overlay. All other
inputs retain exact source routing. No support repair or likelihood substitution
is performed. Run with PYTHONPATH=Postprocess:Fit/src from the repository root.
"""
import argparse
import fnmatch
import json
from pathlib import Path
import shutil
import subprocess
import time
import numpy as np
from diagnostics.c77_bias_attribution import atomic_json, file_hash, REPO
from tagged_mlb import project_tagged_mlb

SAMPLES = ('ttbar_nonallhad_Sherpa', 'ttbar_nonallhad', 'W_jets_Sherpa',
           'Z_jets_Sherpa', 'single_top', 'diboson')
PARTITION = {'parents': ['85', '77', '70', '65'], 'pt_bins': [[20, 40]]}
OUTPUT = REPO / 'Postprocess/diagnostics_output/tagged_mlb_lowpt'
SETTINGS = REPO / 'Fit/settings/fullstat_run3/experimental'
SOURCE = Path('/data/leet/FFTutorial/sim_cali_postprocess_5_9')


def matching(block, sample):
    return any(fnmatch.fnmatchcase(sample, x.strip()) for x in str(block['Samples']).split(','))


def prepare():
    import ROOT
    ROOT.gROOT.SetBatch(True)
    started = time.monotonic()
    OUTPUT.mkdir(parents=True, exist_ok=True)
    paths = [SOURCE / layer / (s + '_run3.root') for s in SAMPLES for layer in ('all', 'splitByPt')]
    manifest = {'commit': subprocess.check_output(['git', 'rev-parse', 'HEAD'], cwd=REPO, text=True).strip(),
                'worktree': subprocess.check_output(['git', 'status', '--porcelain'], cwd=REPO, text=True),
                'source': str(SOURCE), 'partition': PARTITION, 'tagger': 'GN2v01',
                'root': ROOT.gROOT.GetVersion(), 'inputs': {str(p): file_hash(p) for p in paths},
                'settings': {n: file_hash(SETTINGS / ('tagged_mlb_' + n + '.ini')) for n in ('baseline', 'candidate')},
                'planned_optimiser_calls': 12, 'scope': 'paired direct-GN2v01 full-population pilot',
                'constraints': 'unchanged normalisation priors, AntiSF, and nominal MC-stat conventions',
                'generators': 'nominal Sherpa ttbar/Zll, alternative nominal ttbar/MadGraph Zll, identical backgrounds'}
    atomic_json(OUTPUT / 'run_manifest.json', manifest)
    overlay = OUTPUT / 'inputs'
    overlay.mkdir(exist_ok=True)
    if not (overlay / 'all').exists():
        (overlay / 'all').symlink_to(SOURCE / 'all', target_is_directory=True)
    split = overlay / 'splitByPt'
    split.mkdir(exist_ok=True)
    changed = {s + '_run3.root' for s in SAMPLES}
    for path in sorted((SOURCE / 'splitByPt').glob('*.root')):
        destination = split / path.name
        if path.name not in changed:
            if not destination.exists():
                destination.symlink_to(path)
            continue
        temporary = destination.with_suffix('.root.tmp')
        shutil.copyfile(path, temporary)
        source = ROOT.TFile.Open(str(SOURCE / 'all' / path.name), 'READ')
        output = ROOT.TFile.Open(str(temporary), 'UPDATE')
        if not source or source.IsZombie() or not output or output.IsZombie():
            raise RuntimeError(f'Cannot open required tagged-mLB input/output: {path}')
        try:
            accounting = project_tagged_mlb(source, output, False, ('WAnti90',), PARTITION, write=True)
            # The consumed unsplit template must match the compact parent exactly.
            from projection_core import _assert_equal, _snapshot, _sum_snapshots
            for wp in PARTITION['parents']:
                for flavour in (None, 'l', 'c', 'b'):
                    region = f'Electron_basic_final_HyPER_B_WAnti90_passPCBTWP{wp}' + ('' if flavour is None else '_'+flavour)
                    stem = 'jet_bLep_SV_mass_pt20to40'
                    baseline = output.Get(f'pTSplits/{region}/{stem}_{region}')
                    if not baseline:
                        raise RuntimeError(f'Missing consumed parent {path}:{region}')
                    children = [output.Get(f'pTSplits/{region}/{stem}_mLB_{label}_{region}')
                                for label in ('0to60','60to100','100to150','150toinf')]
                    _assert_equal(_snapshot(baseline), _sum_snapshots([_snapshot(x) for x in children]),
                                  f'Consumed parent vs mLB children {path}:{region}')
            atomic_json(OUTPUT / (path.stem + '_accounting.json'), accounting)
        finally:
            output.Close()
            source.Close()
        temporary.replace(destination)
        print('Validated', destination.name, flush=True)
    from config_tools.arguments_utils import args_from_config
    from config_tools.generate_config import build_config
    from config_tools.trex_model import build_model
    from types import SimpleNamespace
    models = {}
    configs = {}
    for label in ('baseline', 'candidate'):
        args = args_from_config(SimpleNamespace(settings_file=str(SETTINGS / ('tagged_mlb_' + label + '.ini'))))
        model = build_model(args)
        models[label] = model
        configs[label] = str(build_config(args))
        atomic_json(OUTPUT / (label + '_model.json'), {'regions': model.regions, 'samples': model.samples,
                                                     'norm_factors': model.norm_factors})
    baseline, candidate = models['baseline'], models['candidate']
    if {x['NormFactor'] for x in baseline.norm_factors} != {x['NormFactor'] for x in candidate.norm_factors}:
        raise RuntimeError('Partition changed physical parameter inventory')
    children = [s for s in candidate.samples if '_mLB_' in s['Sample'] and '_pass_pcbt' in s['Sample']]
    attachment_rows = []
    support = []
    for child in children:
        factors = [b['NormFactor'] for b in candidate.norm_factors if matching(b, child['Sample'])]
        if child['Type'] != 'DATA':
            flavour = 'l' if child['Sample'].startswith('light_') else child['Sample'][0]
            wp = child['Sample'].split('pcbt')[1].split('_')[0]
            expected = f'SF{flavour}_pcbt{wp}_20_40'
            rates = [f for f in factors if f.startswith('Norm_bLep_')]
            if expected not in factors or len(rates) != 1:
                raise RuntimeError(f'Wrong inherited factors {child["Sample"]}: {factors}')
        elif factors:
            raise RuntimeError(f'Data received factors {child["Sample"]}: {factors}')
        attachment_rows.append({'sample':child['Sample'],'factors':factors})
        if child['Type'] == 'DATA':
            continue
        values = np.zeros(3); variances = np.zeros(3)
        for sample in child['HistoFiles'].split(','):
            file = ROOT.TFile.Open(str(split / (sample.strip()+'.root')))
            h = file.Get(child['HistoNames'])
            if not h: raise RuntimeError(f'Missing {file.GetName()}:{child["HistoNames"]}')
            # Exact fit edges; include physical no-SV interval, exclude SV overflow.
            edges = (-1000.,0.,2000.,6000.)
            for i,(lo,hi) in enumerate(zip(edges,edges[1:])):
                bins = range(h.GetXaxis().FindFixBin(lo),h.GetXaxis().FindFixBin(np.nextafter(hi,-np.inf))+1)
                values[i] += sum(h.GetBinContent(b) for b in bins)
                variances[i] += sum(h.GetBinError(b)**2 for b in bins)
            file.Close()
        support.append({'sample':child['Sample'],'values':values.tolist(),'sumw2':variances.tolist(),
                        'neff':(np.divide(values**2,variances,out=np.zeros(3),where=variances>0)).tolist(),
                        'negative_bins':int((values<0).sum()),'zero_bins':int((values==0).sum())})
    atomic_json(OUTPUT/'attachments.json',attachment_rows)
    atomic_json(OUTPUT/'support.json',support)
    result = {'status':'INPUTS_AND_MODELS_VALIDATED', 'baseline_channels':len(baseline.regions),
              'candidate_channels':len(candidate.regions),'additional_physical_parameters':0,
              'tagged_children':len(children),'configs':configs,'optimiser_calls':0,
              'negative_component_bins':sum(r['negative_bins'] for r in support),
              'zero_component_bins':sum(r['zero_bins'] for r in support),
              'elapsed_seconds':time.monotonic()-started,
              'runtime':'Fit/setup.sh pinned nightly unavailable; Fit/trex-fit.sh uses /data/leet/build/TRExFitter_build_cb/bin/trex-fitter and its separate ROOT runtime. Fits pending.'}
    atomic_json(OUTPUT/'comparison.json',result)
    manifest['elapsed_seconds']=result['elapsed_seconds'];manifest['configs']={n:file_hash(Path(p)) for n,p in configs.items()}
    atomic_json(OUTPUT/'run_manifest.json',manifest)
    print(json.dumps(result,indent=2))




def fit_pair():
    """Use the established C77 RooFit runner on each immutable new workspace."""
    import ROOT
    from diagnostics.c77_bias_attribution import Study, SF_RE, TARGET, snapshot, restore, fingerprint, load_audit, read_csv
    ROOT.gROOT.SetBatch(True)
    ROOT.RooMsgService.instance().setGlobalKillBelow(ROOT.RooFit.FATAL)

    class Pilot(Study):
        def __init__(self,label):
            self.R=ROOT;self.audit=load_audit();self.out=OUTPUT/'fits';self.out.mkdir(exist_ok=True)
            self.extra={};self.keep=[];self.results=[]
            self.ledger_path=self.out/'optimizer_calls.json'
            self.ledger=json.loads(self.ledger_path.read_text()) if self.ledger_path.exists() else []
            tag='SIM_CAL_GN2v01_PCBT_HyPER_tagged_mlb_'+label
            path=OUTPUT/('tagged_mlb_'+label)/tag/'RooStats'/f'{tag}_combined_{tag}_model.root'
            if not path.is_file():raise FileNotFoundError(f'Required pilot workspace: {path}; run Fit/trex-fit.sh CONFIG hw')
            self.file=ROOT.TFile.Open(str(path));self.w=self.file.Get('combined')
            if not self.w:raise RuntimeError(f'Missing workspace combined in {path}')
            self.pdf=self.w.obj('ModelConfig').GetPdf()
            if not self.pdf.InheritsFrom('RooSimultaneous'):raise RuntimeError('Pilot PDF is not RooSimultaneous')
            self.channels=sorted(str(x.first) for x in self.w.cat('channelCat'))
            self.rows=[]
            for ch in self.channels:
                obs=self.w.var('obs_x_'+ch);bins=obs.getBinning()
                self.rows.extend({'channel':ch,'bin_index':i,'observable':bins.binCenter(i)} for i in range(bins.numBins()))
            self.variables=list(self.w.allVars());self.base=snapshot(self.variables)
            self.truth={v.GetName():1. for v in self.variables if SF_RE.fullmatch(v.GetName())}
            if len(self.truth)!=60:raise RuntimeError(f'Expected 60 universal SF coordinates; got {len(self.truth)}')
            identity_inputs={'workspace':file_hash(path),'runner':file_hash(Path(__file__)),
                                       'inherited_runner':file_hash(REPO/'Postprocess/diagnostics/c77_bias_attribution.py'),
                                       'root':ROOT.gROOT.GetVersion(),'rows':self.rows}
            self.identity=fingerprint(identity_inputs)

        def dataset(self,w,weights,label):
            schema=ROOT.RooArgSet(w.cat('channelCat'))
            for ch in self.channels:schema.add(w.var('obs_x_'+ch))
            weight=w.data('obsData').weightVar();schema.add(weight)
            data=ROOT.RooDataSet(label,label,schema,ROOT.RooFit.WeightVar(weight))
            for row,value in zip(self.rows,weights,strict=True):
                if not np.isfinite(value) or value<0:raise RuntimeError(f'Invalid pilot observation: {row}={value}')
                w.cat('channelCat').setLabel(row['channel']);w.var('obs_x_'+row['channel']).setVal(row['observable']);data.add(schema,float(value),0.)
            if data.numEntries()!=len(self.rows) or not np.isclose(data.sumEntries(),sum(weights),rtol=1e-12):raise RuntimeError('Pilot dataset accounting failed')
            return data

        def nll(self,w,pdf,data,historical=False):
            globals_used=w.obj('ModelConfig').GetGlobalObservables()
            external=w.set('myConstraints') or ROOT.RooArgSet()
            self.keep.extend([globals_used,external])
            return pdf.createNLL(data,ROOT.RooFit.Extended(True),ROOT.RooFit.Offset(False),ROOT.RooFit.GlobalObservables(globals_used),ROOT.RooFit.ExternalConstraints(external))

    reports=[]
    for label in ('baseline','candidate'):
        pilot=Pilot(label);w=pilot.w;pdf=pilot.pdf
        unity={n:1. for n in pilot.truth}
        injection={**unity,TARGET:1.08,'SFb_pcbt90_20_40':.96,'SFb_pcbt77_20_40':.97,'SFl_pcbt90_20_40':1.05}
        for name,truth in (('unity',unity),('nonunity',injection)):
            restore(pilot.variables,pilot.base)
            for n in unity:w.var(n).setVal(truth[n])
            for v in pilot.variables:
                if v.GetName().startswith(('Norm_','Ratio_','gamma_')) and not v.isConstant():v.setVal(1.)
            negative=[f.GetName() for f in w.allFunctions() if 'AntiSF' in f.GetName() and (not np.isfinite(f.getVal()) or f.getVal()<=0)]
            if negative:raise RuntimeError(f'Infeasible pilot injection: {negative}')
            generating=snapshot(pilot.variables);weights=pilot.predictions(w,pdf)
            atomic_json(pilot.out/(label+'_'+name+'_observations.json'),{'truth':truth,'generating_state':generating,'rows':pilot.rows,'observations':weights,'fingerprint':fingerprint(weights)})
            answer=pilot.fit(w,pdf,pilot.variables,pilot.base,set(),weights,truth,label+'_'+name)
            answer['max_absolute_pull']=max(abs((r['value']-r['truth'])/r['error']) for r in answer['physical_sf'].values() if r['error']>0)
            atomic_json(pilot.out/(label+'_'+name+'.json'),answer);reports.append(answer)
        restore(pilot.variables,pilot.base)
        observed=w.data('obsData')
        weights={}
        for i in range(observed.numEntries()):
            row=observed.get(i);ch=row.find('channelCat').getLabel();obs=row.find('obs_x_'+ch);bi=w.var('obs_x_'+ch).getBinning().binNumber(obs.getVal());weights[(ch,bi)]=float(observed.weight())
        ordered=[weights[(r['channel'],r['bin_index'])] for r in pilot.rows]
        truth={r['parameter']:float(r['ttbar_truth_sf']) for r in read_csv(REPO/'Fit/20-9-Presentation/diagnostics/sherpa_nominal_promoted_fullfit_campaign_28_9/combined/C0_sf_closure.csv')}
        case_label=label+'_alternative'
        failure_path=pilot.out/(case_label+'_failure.json')
        case_key=fingerprint(dict(identity=pilot.identity,release=[],observations=ordered,truth=truth,label=case_label))
        if failure_path.exists() and json.loads(failure_path.read_text()).get('fingerprint')==case_key:
            # A failed branch is a saved blocker, never a valid q=0 fit.
            reports.append(json.loads(failure_path.read_text()))
            continue
        try:
            answer=pilot.fit(w,pdf,pilot.variables,pilot.base,set(),ordered,truth,case_label)
        except RuntimeError as error:
            answer={'label':case_label,'fingerprint':case_key,'quality_pass':False,
                    'failure':str(error),'q':None,'physical_sf':None,
                    'attempts':[r for r in pilot.ledger if r['label'].startswith(case_label)],
                    'observations':fingerprint(ordered),'truth':truth}
            atomic_json(failure_path,answer)
        reports.append(answer)
    atomic_json(OUTPUT/'fit_comparison.json',reports)
    if any(not r['quality_pass'] for r in reports):
        raise RuntimeError('Paired alternative closure is blocked; see fit_comparison.json and saved failure. No failed q is interpreted.')


if __name__ == '__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--fit',action='store_true',help='Fit existing paired workspaces using the established C77 runner')
    args=parser.parse_args()
    fit_pair() if args.fit else prepare()
