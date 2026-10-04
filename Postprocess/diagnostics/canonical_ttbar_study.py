"""Targeted current ttbar campaign checks; saved reference artifacts are read-only."""
from __future__ import annotations

import argparse
import csv
import fnmatch
import math
import json
import re
from pathlib import Path

from config_tools import blep_model, fit_yield_contract

REPO = Path(__file__).resolve().parents[2]
CAMPAIGN = REPO / 'Fit/20-9-Presentation/diagnostics/canonical_ttbar_muon_campaign_30_9'
STAGE_C = REPO / 'Fit/20-9-Presentation/diagnostics/sherpa_closure_mechanism_campaign_28_9/10_nominal_model_completion/stageC_blep'


def historical_background_effect(output):
    """Isolate the historical migration action at fitted r, other factors at unity.

    This is pre-tag process accounting, not a counterfactual refit. In particular
    fitted SFs, parent NFs and gamma adjustments are not folded into raw yields.
    """
    import ROOT
    reference = STAGE_C / 'shared_parent_transfer/T3_shared_parent_transfer_WAnti90.config'
    blocks = fit_yield_contract._parse_config_blocks(reference.read_text())
    job = next(b for b in blocks if b['_kind'] == 'Job')
    samples = {b['Sample']: b for b in blocks if b['_kind'] == 'Sample'}
    factors = {b['NormFactor']: b for b in blocks if b['_kind'] == 'NormFactor'}
    with (STAGE_C / 'shared_parent_transfer/fit_products/migration_factors.csv').open() as stream:
        fitted = list(csv.DictReader(stream))
    handles = {}

    def integral(source, sample):
        path = Path(job['HistoPath']) / (source + '.root')
        if path not in handles:
            handle = ROOT.TFile.Open(str(path), 'READ')
            if not handle or handle.IsZombie():
                raise OSError(f'Cannot open historical input {path}')
            handles[path] = handle
        hist = handles[path].Get(sample['HistoNames'])
        if not hist or hist.GetDimension() != 1:
            raise ValueError(f'Missing TH1 {path}::{sample["HistoNames"]}')
        point = fit_yield_contract._integral_observable(hist)
        if not all(math.isfinite(v) for v in point):
            raise ValueError(f'Nonfinite source {path}::{sample["HistoNames"]}')
        return point[0]

    electron = [s for s in samples.values() if s['Type'].upper() != 'DATA'
                and ('B_ENHANCED' in s['Regions'])]
    total = sum(integral(source.strip(), sample) for sample in electron
                for source in sample['HistoFiles'].split(','))
    if total <= 0:
        raise ValueError(f'Nonpositive electron prediction {total}')
    rows = []
    for fit in fitted:
        name = fit['parameter']
        r = float(fit['fit_value'])
        corrections = [b for n, b in factors.items()
                       if n.startswith('WAntiMigrationCorr_A_')
                       and b['Expression'].split(':')[-1].strip() == name]
        if not corrections:
            raise ValueError(f'No correction cells for {name}')
        for correction in corrections:
            suffix = correction['NormFactor'].removeprefix('WAntiMigrationCorr_A_')
            xcorrection = factors['WAntiMigrationCorr_X_' + suffix]
            groups = []
            for block in (correction, xcorrection):
                patterns = [p.strip() for p in block['Samples'].split(',')]
                groups.append([s for n, s in samples.items()
                               if any(fnmatch.fnmatchcase(n, p) for p in patterns)])
            denominator_weight = float(eval(correction['Expression'].split(':')[0],
                                            {'__builtins__': {}}, {name: r}))
            source_names = sorted({source.strip().removeprefix('X90_') for group in groups for s in group
                                   for source in s['HistoFiles'].split(',')})
            for source in source_names:
                a, x = (sum(integral(actual.strip(), s) for s in group
                            for actual in s['HistoFiles'].split(',')
                            if actual.strip().removeprefix('X90_') == source)
                        for group in groups)
                af, xf = a*r*denominator_weight, x*denominator_weight
                rows.append(dict(parameter=name, fit_value=r, fit_error=float(fit['fit_error']),
                                 source_reference=float(fit['source_reference_odds_ratio']),
                                 source_reference_error=float(fit['source_reference_error']),
                                 flavour_pt=suffix, process=source, A_nominal=a, X_nominal=x,
                                 A_fitted=af, X_fitted=xf,
                                 parent_fractional_shift=(af+xf)/(a+x)-1 if a+x else 0,
                                 fraction_of_total_electron_prediction=(af+xf-a-x)/total,
                                 accounting='raw pre-tag; other factors unity'))
    output.mkdir(parents=True, exist_ok=True)
    path = output / 'historical_t3_background_migration_effect.csv'
    with path.open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    for handle in handles.values():
        handle.Close()
    print(f'{path}: {len(rows)} process/cell rows; electron sumw={total:.12g}')
    print('Migration-only electron fractional shift:', sum(row['fraction_of_total_electron_prediction'] for row in rows))


def region_inventory(output):
    """Reaudit every current region absent from historical T3 on exact sources."""
    import ROOT
    from config_tools import arguments_utils
    from config_tools.trex_model import build_model
    settings = REPO / 'Fit/settings/fullstat_run3/experimental/ttbar_sherpa_blep_complement_validation.ini'
    parser = arguments_utils.parser_arguments()
    args = arguments_utils.args_from_config(parser.parse_args(['--settings', str(settings)]), parser)
    model = build_model(args)
    reference = STAGE_C / 'shared_parent_transfer/T3_shared_parent_transfer_WAnti90.config'
    old = {b['Region'] for b in fit_yield_contract._parse_config_blocks(reference.read_text())
           if b['_kind'] == 'Region'}
    handles = {}

    def historical_name(name):
        if name.endswith('_WMax2_lt_WP90'):
            return name.removesuffix('_WMax2_lt_WP90')
        if name.endswith('_WMax2_ge_WP90'):
            return 'X90_' + name.removesuffix('_WMax2_ge_WP90')
        return name

    rows = []
    for region in model.regions:
        name = region['Region']
        if historical_name(name) in old:
            continue
        edges = [float(v) for v in region['Binning'].split(',')]
        nominal, observed = [0.]*(len(edges)-1), [0.]*(len(edges)-1)
        all_zero = True
        for sample in model.samples:
            if sample['Regions'] != name:
                continue
            for source in sample['HistoFiles'].split(','):
                path = Path(args.split_dir) / (source.strip() + '.root')
                if path not in handles:
                    handle = ROOT.TFile.Open(str(path), 'READ')
                    if not handle or handle.IsZombie():
                        raise OSError(f'Cannot open {path}')
                    handles[path] = handle
                h = handles[path].Get(sample['HistoNames'])
                if not h or h.GetDimension() != 1:
                    raise ValueError(f'Missing TH1 {path}::{sample["HistoNames"]}')
                all_zero &= all(h.GetBinContent(i) == 0 and h.GetBinError(i) == 0
                                for i in range(h.GetNbinsX()+2))
                target = observed if sample['Type'].upper() == 'DATA' else nominal
                for index, (low, high) in enumerate(zip(edges[:-1], edges[1:])):
                    lo = 0 if index == 0 else h.GetXaxis().FindFixBin(low)
                    hi = h.GetXaxis().FindFixBin(high)-1
                    value = h.Integral(lo, hi)
                    if not math.isfinite(value):
                        raise ValueError(f'Nonfinite {path}::{sample["HistoNames"]}')
                    target[index] += value
        support = all(n > 0 or (n == 0 and y == 0) for n, y in zip(nominal, observed))
        classification = 'HISTORICAL_CAMPAIGN_WORKAROUND' if all_zero else ('CURRENT_VALID' if support else 'CURRENT_INVALID_SUPPORT')
        rows.append(dict(region=name, historical_region=historical_name(name),
                         topology='electron' if name.startswith('B_ENHANCED') else 'muon',
                         nominal_prediction=sum(nominal), alternative_observation=sum(observed),
                         minimum_nominal_bin=min(nominal), support_valid=support,
                         every_source_content_and_sumw2_zero=all_zero,
                         classification=classification,
                         historical_reason='empty invalid category' if all_zero else 'audited negative W support' if not support else 'requires historical support audit',
                         decision='OMIT_EXACT_ZERO' if all_zero else 'OMIT_PROMOTED_NEGATIVE_SUPPORT' if not support else 'RETAIN'))
    for handle in handles.values():
        handle.Close()
    output.mkdir(parents=True, exist_ok=True)
    with (output / 'blep_region_inventory_decision.csv').open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print(f'Audited {len(rows)} differing regions:')
    for row in rows:
        print(row['region'], row['nominal_prediction'], row['alternative_observation'], row['decision'])


def fit_summary(settings, output):
    """Export the real RooFit result, exact source references and channel yields."""
    import ROOT
    from config_tools import arguments_utils, fit_paths, truth_reference, normfactor_policy
    from config_tools.trex_model import build_model
    parser = arguments_utils.parser_arguments()
    args = arguments_utils.args_from_config(parser.parse_args(['--settings', str(settings)]), parser)
    model = build_model(args)
    tag = model.job['Job']
    directory = Path(model.job['OutputDir']) / tag
    fit_path = directory / 'Fits' / (tag + '.root')
    workspace_path = directory / 'RooStats' / f'{tag}_combined_{tag}_model.root'
    handles = [ROOT.TFile.Open(str(p), 'READ') for p in (fit_path, workspace_path)]
    if any(not f or f.IsZombie() for f in handles):
        raise OSError(f'Cannot open required fit/workspace: {fit_path}, {workspace_path}')
    fit, workspace = handles[0].Get('RooEvaluatorWrapper'), handles[1].Get('combined')
    if not fit or not fit.InheritsFrom('RooFitResult') or not workspace:
        raise ValueError('Missing RooEvaluatorWrapper/combined')
    floats = {p.GetName(): p for p in fit.floatParsFinal()}
    output.mkdir(parents=True, exist_ok=True)
    import numpy as np
    names = sorted(n for n in floats if n.startswith(('SFc_', 'Ratio_W_', 'Norm_W_', 'Norm_bLep_', 'WAntiMigration_')))
    matrix = np.array([[fit.correlation(a,b) for b in names] for a in names])
    eigenvalues, eigenvectors = np.linalg.eigh(matrix)
    eigenrows = []
    for index in range(max(0,len(names)-3),len(names)):
        for component in np.argsort(np.abs(eigenvectors[:,index]))[-8:][::-1]:
            eigenrows.append(dict(mode=index, correlation_eigenvalue=eigenvalues[index],
                                  parameter=names[component], loading=eigenvectors[component,index],
                                  interpretation='largest variance standardized marginal correlation modes; not full Hessian null modes'))
    with (output / f'{args.fit_name}_covariance_modes.csv').open('w',newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=list(eigenrows[0]));writer.writeheader();writer.writerows(eigenrows)
    for p in list(fit.floatParsFinal()) + list(fit.constPars()):
        var = workspace.var(p.GetName())
        if not var:
            raise ValueError(f'Missing workspace fit parameter {p.GetName()}')
        var.setVal(p.getVal())
        var.setConstant(p.GetName() not in floats)
    output.mkdir(parents=True, exist_ok=True)
    label = args.fit_name
    rows, parameter_rows = [], []
    for name, p in floats.items():
        correlations = sorted(((abs(float(fit.correlation(name, other))), other,
                                float(fit.correlation(name, other)))
                               for other in floats if other != name), reverse=True)
        row = dict(fit=label, parameter=name, value=p.getVal(), error=p.getError(),
                   lower_bound_distance=p.getVal()-p.getMin(), upper_bound_distance=p.getMax()-p.getVal(),
                   largest_correlated_parameter=correlations[0][1], largest_correlation=correlations[0][2])
        for family, prefixes in (('R1c',('Ratio_W_1c_',)),('W_rate',('Norm_W_',)),
                                 ('bLep_rate',('Norm_bLep_',)),('gamma',('gamma_',))):
            matches = [(abs(float(fit.correlation(name,n))),n,float(fit.correlation(name,n)))
                       for n in floats if n != name and n.startswith(prefixes)]
            row[family+'_parameter'] = max(matches)[1] if matches else ''
            row[family+'_correlation'] = max(matches)[2] if matches else ''
        parameter_rows.append(row)
        match = re.fullmatch(r'SF([bc])_pcbt(90|85|77|70|65)_(20|40|60|140)_(40|60|140|400)', name)
        if not match:
            continue
        flavour, wp, low, high = match.groups()
        point = truth_reference.ttbar_truth_sf_point(args, flavour, wp, int(low), int(high), sample_blocks=model.samples)
        truth = point['truth_sf']
        rows.append(dict(**row, flavour=flavour, PCBT=wp, pT=f'[{low},{high})', truth=truth,
                         truth_error=point['truth_sf_uncertainty'], bias=p.getVal()-truth,
                         Gaussian_pull=(p.getVal()-truth)/p.getError(),
                         pull_convention='fit Hessian error only', q_truth='NOT_PROFILED'))
    if len(rows) != 40:
        raise ValueError(f'Expected 40 floated physical b/c SFs, found {len(rows)}')
    for suffix, values in (('sf_scorecard', rows), ('parameters', parameter_rows)):
        with (output / f'{label}_{suffix}.csv').open('w', newline='') as stream:
            writer = csv.DictWriter(stream, fieldnames=list(values[0]));writer.writeheader();writer.writerows(values)
    observed = {}
    data = workspace.data('obsData')
    for i in range(data.numEntries()):
        ch = data.get(i).find('channelCat').getLabel()
        observed[ch] = observed.get(ch, 0.) + data.weight()
    residuals, groups = [], {}
    pdf = workspace.obj('ModelConfig').GetPdf()
    for state in pdf.indexCat():
        channel = str(state.first)
        expectation = pdf.getPdf(channel).expectedEvents(ROOT.RooArgSet(workspace.var('obs_x_'+channel)))
        if not math.isfinite(expectation) or expectation <= 0:
            raise ValueError(f'Invalid fitted expectation {channel}: {expectation}')
        group = 'A90' if channel.endswith('_WMax2_lt_WP90') else 'X90' if channel.endswith('_WMax2_ge_WP90') else 'W'
        values = groups.setdefault(group, [0., 0.]);values[0] += observed[channel];values[1] += expectation
        residuals.append(dict(channel=channel, group=group, observed=observed[channel], expectation=expectation,
                              fractional_residual=(observed[channel]-expectation)/expectation))
    with (output / f'{label}_region_residuals.csv').open('w', newline='') as stream:
        writer=csv.DictWriter(stream, fieldnames=list(residuals[0]));writer.writeheader();writer.writerows(residuals)
    health = dict(status=fit.status(), covQual=fit.covQual(), EDM=fit.edm(), NLL=fit.minNll(),
                  channels=pdf.indexCat().numTypes(), fit_root=str(fit_path), workspace=str(workspace_path),
                  group_fractional_residuals={n:(a-b)/b for n,(a,b) in groups.items()},
                  over_two_sigma={f:sum(abs(r['Gaussian_pull'])>2 for r in rows if r['flavour']==f) for f in 'bc'})
    (output / f'{label}_health.json').write_text(json.dumps(health, indent=2)+'\n')
    print(json.dumps(health, indent=2))
    for handle in handles:handle.Close()


def complement_workspace_invariants(output):
    import ROOT
    from diagnostics.c77_bias_attribution import snapshot, restore
    handles, workspaces = [], []
    for label in ('B0', 'B1'):
        tag = 'SIM_CAL_GN2v01_PCBT_HyPER_ttbar_sherpa_blep_'+label.lower()+'_process_owned'
        path = output / label / tag / 'RooStats' / f'{tag}_combined_{tag}_model.root'
        handle = ROOT.TFile.Open(str(path), 'READ')
        if not handle or handle.IsZombie() or not handle.Get('combined'):
            raise OSError(f'Missing workspace {path}')
        handles.append(handle);workspaces.append(handle.Get('combined'))
    w0, w1 = workspaces
    states = [snapshot(list(w.allVars())) for w in workspaces]
    pdf0, pdf1 = (w.obj('ModelConfig').GetPdf() for w in workspaces)
    channels0, channels1 = ({str(s.first) for s in pdf.indexCat()} for pdf in (pdf0, pdf1))
    if channels0 != channels1:raise ValueError('B0/B1 channel inventory differs')
    differences = []
    for channel in sorted(channels0):
        predictions = []
        for w, pdf in ((w0, pdf0), (w1, pdf1)):
            obs = w.var('obs_x_'+channel);bins = obs.getBinning();piece = pdf.getPdf(channel)
            norm = ROOT.RooArgSet(obs);expected = piece.expectedEvents(norm)
            values = []
            for i in range(bins.numBins()):
                obs.setVal(bins.binCenter(i));values.append(piece.getVal(norm)*bins.binWidth(i)*expected)
            predictions.append(values)
        if len(predictions[0]) != len(predictions[1]):raise ValueError('B0/B1 bin inventory differs')
        differences.extend(abs(a-b) for a,b in zip(*predictions))
    migration = [v for v in w1.allVars() if v.GetName().startswith('WAntiMigration_')]
    if len(migration) != 6:raise ValueError('Expected six migration coordinates')
    background = [f for f in w1.allFunctions() if f.GetName().startswith(blep_model.BACKGROUND_PREFIX)]
    if not background:raise ValueError('No resolved background functions')
    dependencies = [(f.GetName(),v.GetName()) for f in background for v in migration if f.dependsOn(v)]
    if dependencies:raise ValueError(f'Background depends on migration: {dependencies[:4]}')
    restore(list(w1.allVars()), states[1])
    before = [f.getVal() for f in background]
    max_background_difference = 0.
    for v in migration:
        for r in (.3,.77,1.,1.9,3.):
            v.setVal(r)
            max_background_difference=max(max_background_difference,max(abs(f.getVal()-value) for f,value in zip(background,before)))
        restore(list(w1.allVars()), states[1])
    for w,state in zip(workspaces,states):restore(list(w.allVars()),state)
    report=dict(channels=len(channels0), bins=len(differences), maximum_nominal_absolute_difference=max(differences),
                background_functions=len(background), migration_coordinates=len(migration),
                background_migration_dependencies=len(dependencies), maximum_offnominal_background_function_difference=max_background_difference,
                immutable_state_restored=True)
    if report['maximum_nominal_absolute_difference'] > 1e-9 or max_background_difference != 0:
        raise ValueError(f'Workspace invariant fails: {report}')
    (output / 'complement_workspace_invariants.json').write_text(json.dumps(report,indent=2)+'\n')
    for handle in handles:handle.Close()
    print(json.dumps(report,indent=2))


def truth_profiles(settings, output):
    """Restore immutable best-fit state for each profile in the same NLL.

    Reuse the existing campaign minimizer/constraint convention, including its
    bounded optimizer ledger. Saved TREx NLLs are not subtracted from this NLL.
    """
    import ROOT
    from diagnostics.c77_bias_attribution import Study, snapshot, restore, read_csv
    from config_tools import arguments_utils
    from config_tools.trex_model import build_model
    p=arguments_utils.parser_arguments();args=arguments_utils.args_from_config(p.parse_args(['--settings',str(settings)]),p)
    model=build_model(args);tag=model.job['Job'];directory=Path(model.job['OutputDir'])/tag
    handles=[ROOT.TFile.Open(str(directory/'Fits'/(tag+'.root'))),
             ROOT.TFile.Open(str(directory/'RooStats'/f'{tag}_combined_{tag}_model.root'))]
    if any(not h or h.IsZombie() for h in handles):raise OSError(directory)
    fit=handles[0].Get('RooEvaluatorWrapper');w=handles[1].Get('combined')
    for p in list(fit.floatParsFinal())+list(fit.constPars()):
        v=w.var(p.GetName())
        if not v:raise ValueError(p.GetName())
        v.setVal(p.getVal());v.setConstant(bool(fit.constPars().find(p.GetName())))
    state=snapshot(list(w.allVars()))
    runner=object.__new__(Study);runner.R=ROOT;runner.keep=[]
    runner.ledger_path=output/(args.fit_name+'_profile_optimizer_ledger.json')
    runner.ledger=json.loads(runner.ledger_path.read_text()) if runner.ledger_path.exists() else []
    pdf=w.obj('ModelConfig').GetPdf();nll=runner.nll(w,pdf,w.data('obsData'),historical=True)
    result,entry=runner.minimize(nll,args.fit_name+'_profile_best',strategy=1)
    if not runner.healthy(result,entry):raise RuntimeError(f'Profile baseline unhealthy: {entry}')
    baseline=nll.getVal();best=snapshot(list(w.allVars()));rows=[]
    sf=read_csv(output/(args.fit_name+'_sf_scorecard.csv'))
    for name in ('SFc_pcbt77_20_40','SFc_pcbt65_20_40','SFc_pcbt65_60_140'):
        restore(list(w.allVars()),best)
        truth=float(next(r['truth'] for r in sf if r['parameter']==name))
        v=w.var(name);v.setVal(truth);v.setConstant(True)
        result,entry=runner.minimize(nll,args.fit_name+'_'+name+'_truth',strategy=1)
        healthy=runner.healthy(result,entry);raw=2*(nll.getVal()-baseline)
        rows.append(dict(fit=args.fit_name,parameter=name,truth=truth,best_NLL=baseline,
                         fixed_truth_NLL=nll.getVal(),q_raw=raw,q=raw if healthy and raw>=0 else '',
                         status=entry['status'],covQual=entry['covQual'],EDM=entry['EDM'],healthy=healthy,
                         seconds=entry['seconds']))
    restore(list(w.allVars()),state)
    with (output/(args.fit_name+'_truth_profiles.csv')).open('w',newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
    print(rows)
    for h in handles:h.Close()


def recovery_controls(settings,output):
    """Deterministic expected observations in the corrected current workspace.

    Fixed SFl retain the declared source policy values in generation and fit;
    unity/nonunity refers to the floated universal b/c SFs. Nuisances and all
    auxiliaries use the immutable workspace nominal state, not the alt-MC fit.
    """
    import ROOT
    from diagnostics.c77_bias_attribution import Study,snapshot,restore
    from config_tools import arguments_utils
    from config_tools.trex_model import build_model
    p=arguments_utils.parser_arguments();args=arguments_utils.args_from_config(p.parse_args(['--settings',str(settings)]),p)
    model=build_model(args);tag=model.job['Job']
    path=Path(model.job['OutputDir'])/tag/'RooStats'/f'{tag}_combined_{tag}_model.root'
    handle=ROOT.TFile.Open(str(path),'READ')
    if not handle or handle.IsZombie():raise OSError(path)
    w=handle.Get('combined');pdf=w.obj('ModelConfig').GetPdf();original=w.data('obsData')
    variables=list(w.allVars());base=snapshot(variables)
    names=[v.GetName() for v in variables if re.fullmatch(r'SF[bc]_pcbt\d+_\d+_\d+',v.GetName())]
    if len(names)!=40:raise ValueError(f'Physical SF inventory {names}')
    runner=object.__new__(Study);runner.R=ROOT;runner.keep=[];runner.ledger=[]
    runner.ledger_path=output/'recovery_optimizer_ledger.json';results=[]
    for label,injection in (('unity',{}),('nonunity',{'SFc_pcbt77_20_40':1.08,'SFb_pcbt77_20_40':.97,'SFb_pcbt90_20_40':.96})):
        restore(variables,base);truth={n:injection.get(n,1.) for n in names}
        for n,value in truth.items():w.var(n).setVal(value)
        data=original.emptyClone('expected_'+label)
        for i in range(original.numEntries()):
            row=original.get(i);channel=row.find('channelCat').getLabel();obs=w.var('obs_x_'+channel)
            obs.setVal(row.getRealValue(obs.GetName()));piece=pdf.getPdf(channel)
            norm=ROOT.RooArgSet(obs);b=obs.getBinning();index=b.binNumber(obs.getVal())
            expectation=piece.getVal(norm)*b.binWidth(index)*piece.expectedEvents(norm)
            if not math.isfinite(expectation) or expectation<=0:raise ValueError(f'Invalid injected expectation {channel}:{index}: {expectation}')
            data.add(row,expectation,0.)
        restore(variables,base)
        for n in names:w.var(n).setVal(1.01);w.var(n).setConstant(False)
        nll=runner.nll(w,pdf,data,historical=True)
        result,entry=runner.minimize(nll,args.fit_name+'_'+label+'_recovery',strategy=1)
        healthy=runner.healthy(result,entry)
        for n,value in truth.items():
            v=w.var(n);results.append(dict(control=label,parameter=n,injected=value,value=v.getVal(),error=v.getError(),
                                          pull=(v.getVal()-value)/v.getError(),healthy=healthy,status=entry['status'],
                                          covQual=entry['covQual'],EDM=entry['EDM'],fixed_light_policy='source truth, same generation and fit'))
        runner.keep.extend([data,nll,result])
    restore(variables,base)
    with (output/'corrected_blep_recovery_controls.csv').open('w',newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=list(results[0]));writer.writeheader();writer.writerows(results)
    print('Maximum recovery pull:',max(abs(r['pull']) for r in results),'health:',all(r['healthy'] for r in results))
    handle.Close()


def reconstruction_decomposition(output):
    """Ordered source composition, with exact truth match and PCBT origin audit.

    These are selected pre-tag source diagnostics, not SF-fit oracles. The 10D
    match parent has no individual PCBT axes; the separate 8D parent supplies
    PCBT plus primary origin. Equivalence of origin=0 and match=2 is checked
    before that proxy is used.
    """
    from diagnostics.wprobe_origin_diagnostics import read_cells, read_sv_state_cells, read_matrix_cells, _flavour
    from diagnostics.schemas import W_AMBIGUITY_REASONS
    base = Path('/data/leet/FFTutorial/sim_cali_postprocess_5_9/all')
    sources = {'Sherpa': 'ttbar_nonallhad_Sherpa_run3', 'PowhegPythia': 'ttbar_nonallhad_run3',
               'PowhegHerwig': 'ttbar_nonallhad_Herwig_run3'}
    rows, summary = [], {}
    for label, source in sources.items():
        cells = read_cells(base / (source+'.root'))
        mismatches = sum(abs(w) for v, lo, hi, w, var in cells
                         if (round(v[4]) == 2) != (round(v[5]) == 0))
        totals = {}
        for v, lo, hi, w, var in cells:
            if not (20 <= lo[0] < hi[0] <= 400 and 20 <= lo[1] < hi[1] <= 400):
                continue
            pair = _flavour(v[2])+_flavour(v[3])
            classification = ('matched' if round(v[4]) == 2 else
                              'truth_unavailable_or_ambiguous' if round(v[4]) < 0 else 'unmatched')
            for group in ('inclusive', classification):
                key = (pair, *lo, *hi, group)
                entry = totals.setdefault(key, [0., 0.]);entry[0] += w;entry[1] += var
        for key, (w, var) in totals.items():
            pair, lo1, lo2, hi1, hi2, group = key
            rows.append(dict(source=label, parent='exact_match', pair=pair, ptW1=f'[{lo1:g},{hi1:g})',
                             ptW2=f'[{lo2:g},{hi2:g})', PCBT='inclusive', group=group, sumw=w, sumw2=var,
                             neff=w*w/var if var else 0.))
        for v, lo, hi, w, var in read_sv_state_cells(base / (source+'.root')):
            if not (20 <= lo[0] < hi[0] <= 400 and 20 <= lo[1] < hi[1] <= 400):continue
            rows.append(dict(source=label, parent='PCBT_origin_SV', pair=_flavour(v[2])+_flavour(v[3]),
                             ptW1=f'[{lo[0]:g},{hi[0]:g})', ptW2=f'[{lo[1]:g},{hi[1]:g})',
                             PCBT=f'{round(v[4])}x{round(v[5])}',
                             group=f'origin{round(v[6])}_SV{round(v[7])}', sumw=w, sumw2=var,
                             neff=w*w/var if var else 0.))
        summary[label] = {'origin0_match2_disagreement_absolute_sumw': mismatches}
        reasons={}
        for v,lo,hi,w,var in read_matrix_cells(base/(source+'.root')):
            reason=W_AMBIGUITY_REASONS[round(v[6])];reasons[reason]=reasons.get(reason,0.)+w
        summary[label]['ambiguity_reason_sumw']=reasons
        for group in ('inclusive', 'matched', 'unmatched','truth_unavailable_or_ambiguous'):
            y = {p: sum(w for (pair, *_, g), (w, var) in totals.items() if pair == p and g == group)
                 for p in ('ll', 'lc', 'cl','cc','lb','bl','cb','bc','bb')}
            total=sum(y.values())
            summary[label][group] = dict(**y, total=total,
                fractions={p:value/total for p,value in y.items()} if total else {},
                b_containing_fraction=sum(y[p] for p in ('lb','bl','cb','bc','bb'))/total if total else None,
                one_charm_over_ll=(y['lc']+y['cl'])/y['ll'] if y['ll'] else None)
    with (output/'w_truth_reconstruction_decomposition.csv').open('w', newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
    (output/'w_truth_reconstruction_summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(summary,indent=2))


def score_source_transfer(settings, output):
    """Exact current binary score low/high odds; no change of discriminator."""
    from config_tools import arguments_utils, d1c_migration, normfactor_policy, sample_renderer
    from config_tools.trex_model import build_model
    from config_tools.yield_io import FittedSampleYieldReader
    p=arguments_utils.parser_arguments();args=arguments_utils.args_from_config(p.parse_args(['--settings',str(settings)]),p)
    samples=sample_renderer.build_samples(args);rows=[]
    sources=[normfactor_policy.ttbar_source_samples_for_norm(args, role)[0] for role in ('nominal','alt')]
    with FittedSampleYieldReader(args.split_dir) as reader:
        for cell in d1c_migration.fitted_cells(args,samples):
            points={role:{side:reader({**cell[side],'HistoFiles':source},cell['edges']) for side in ('low','high')}
                    for role,source in zip(('nominal','alternative'),sources)}
            row=dict(parent=cell['parent'],flavour=cell['flavour'],ptW1=str(cell['w1_pt']),ptW2=str(cell['w2_pt']),
                     discriminator=args.wprobe_score_split.score,
                     threshold=str(args.wprobe_score_split.edges),support='SUPPORTED',transfer='',error='',significance='')
            for role,children in points.items():
                for side,(value,var) in children.items():
                    row[f'{role}_{side}_sumw']=value;row[f'{role}_{side}_sumw2']=var
                    if value<=0 or var<=0 or not math.isfinite(value+var):row['support']='NONPOSITIVE_COMPONENT_INTEGRAL_OR_VARIANCE'
            if row['support']=='SUPPORTED':
                nl,nv=points['nominal']['low'];nh,nhv=points['nominal']['high']
                al,av=points['alternative']['low'];ah,ahv=points['alternative']['high']
                ratio=(ah/al)/(nh/nl);relative=math.sqrt(nv/nl**2+nhv/nh**2+av/al**2+ahv/ah**2)
                row.update(transfer=ratio,error=ratio*relative,significance=abs(math.log(ratio))/relative)
            rows.append(row)
    filename='pp_ph_d1c_source_transfer.csv' if sources[0] == 'ttbar_nonallhad_run3' else 'd1c_source_transfer.csv'
    with (output/filename).open('w',newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
    print('Exact current score:',args.wprobe_score_split.score,'; source rows:',len(rows))
    print('Meaningful supported transfers:',sum(r['significance']!='' and r['significance']>2 for r in rows))


def ph_support(settings, output):
    """Audit raw PP/Herwig W bins before any PH fit, plus exact R1c truth.

    Missing complement routes are reported separately from signed total bins.
    No historical Sherpa omissions are applied automatically to this pair.
    """
    import ROOT
    from config_tools import arguments_utils, sample_renderer, region_renderer, normfactor_policy
    p=arguments_utils.parser_arguments();args=arguments_utils.args_from_config(p.parse_args(['--settings',str(settings)]),p)
    samples=sample_renderer.build_samples(args);regions=region_renderer.build_regions(args)
    handles={};rows=[];missing=[]
    for r in regions:
        edges=list(map(float,r['Binning'].split(',')));nom=[0.]*(len(edges)-1);obs=nom.copy()
        for s in samples:
            if s['Regions']!=r['Region']:continue
            for file in s['HistoFiles'].split(','):
                path=Path(args.split_dir)/(file.strip()+'.root')
                if path not in handles:
                    h=ROOT.TFile.Open(str(path),'READ')
                    if not h or h.IsZombie():raise OSError(path)
                    handles[path]=h
                h=handles[path].Get(s['HistoNames'])
                if not h:
                    missing.append(dict(region=r['Region'],source=str(path),histogram=s['HistoNames']));continue
                values=obs if s['Type']=='DATA' else nom
                for i,(lo,hi) in enumerate(zip(edges[:-1],edges[1:])):
                    first=0 if i==0 else h.GetXaxis().FindFixBin(lo)
                    last=h.GetXaxis().FindFixBin(hi)-1
                    value=h.Integral(first,last)
                    if not math.isfinite(value):raise ValueError(f'Nonfinite {path}::{s["HistoNames"]}')
                    values[i]+=value
        if r['Region'].startswith('CL_ENHANCED'):
            for i,(n,y) in enumerate(zip(nom,obs)):
                rows.append(dict(region=r['Region'],bin=i,nominal=n,observation=y,
                                 supported=n>0 and y>=0,exact_zero=n==y==0))
    for suffix,values in (('raw_support',rows),('missing_routes',missing)):
        if values:
            with (output/f'pp_ph_{suffix}.csv').open('w',newline='') as stream:
                writer=csv.DictWriter(stream,fieldnames=list(values[0]));writer.writeheader();writer.writerows(values)
    points=normfactor_policy.factorised_wprobe_truth_points(args,sample_blocks=samples)
    source=[]
    for name,point in points['parameters'].items():
        if name.startswith('Ratio_W_1c_'):
            source.append(dict(parameter=name,truth=point.get('ratio',point.get('truth_value')),
                               error=point.get('ratio_error',point.get('truth_error')),details=json.dumps(point)))
    with (output/'pp_ph_source_one_charm.csv').open('w',newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=list(source[0]));writer.writeheader();writer.writerows(source)
    invalid=[r for r in rows if not r['supported'] and not r['exact_zero']]
    report=dict(W_bins=len(rows),invalid_nonzero_W_bins=len(invalid),missing_routes=len(missing),
                decision='BLOCKED' if invalid or missing else 'SUPPORTED',
                first_invalid=invalid[:5],first_missing=missing[:2])
    (output/'w_model_comparison_pp_ph.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))
    for h in handles.values():h.Close()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('check', choices=('historical-background', 'region-inventory', 'fit-summary', 'model-invariants', 'reconstruction', 'profiles', 'score-source', 'ph-support', 'recovery'))
    parser.add_argument('--output', type=Path, default=CAMPAIGN)
    parser.add_argument('--settings', type=Path)
    args = parser.parse_args()
    if args.check == 'historical-background':
        historical_background_effect(args.output)
    elif args.check == 'region-inventory':
        region_inventory(args.output)
    elif args.check == 'model-invariants':
        complement_workspace_invariants(args.output)
    elif args.check == 'reconstruction':
        reconstruction_decomposition(args.output)
    else:
        if not args.settings:
            parser.error('fit-summary requires --settings')
        {'profiles':truth_profiles,'score-source':score_source_transfer,'ph-support':ph_support,'recovery':recovery_controls}.get(args.check,fit_summary)(args.settings,args.output)


if __name__ == '__main__':
    main()
