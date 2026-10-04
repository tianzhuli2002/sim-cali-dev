#!/usr/bin/env python3
"""Bounded C77 policy diagnostic on the saved full-C0 common likelihood.

Run from the repository root. Historical builders are explicit read-only inputs;
no TREx generation or production settings are changed. Results are atomic and
resumable only under the same input, software, observation and policy hashes.
"""
from __future__ import annotations
import argparse
import csv
import hashlib
import importlib.util
import json
import math
import os
from pathlib import Path
import re
import subprocess
import sys
import time
import numpy as np

REPO = Path(__file__).resolve().parents[2]
CAM = REPO / 'Fit/20-9-Presentation/diagnostics/sherpa_closure_mechanism_campaign_28_9'
BASE = CAM / '17_causal_physics_diagnosis/c77_baseline'
SAVED = BASE / 'matched_stageA_common'
TARGET = 'SFc_pcbt77_20_40'
SF_RE = re.compile(r'SF([bcl])_pcbt(90|85|77|70|65)_(20_40|40_60|60_140|140_400)$')
Q_TOL = 0.02  # numerical negative-q tolerance, raw q always retained


def read_csv(path):
    with Path(path).open() as stream:
        return list(csv.DictReader(stream))


def fingerprint(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, allow_nan=False).encode()).hexdigest()


def file_hash(path):
    digest = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b''):
            digest.update(chunk)
    return digest.hexdigest()


def atomic_json(path, value):
    temp = path.with_suffix(path.suffix + '.tmp')
    with temp.open('w') as stream:
        json.dump(value, stream, indent=2, sort_keys=True, allow_nan=False)
        stream.write('\n')
    os.replace(temp, path)


def snapshot(variables):
    return {v.GetName(): (v.getVal(), v.getMin(), v.getMax(), v.isConstant())
            for v in variables if v.InheritsFrom('RooRealVar')}


def restore(variables, state):
    for v in variables:
        if v.GetName() in state:
            value, low, high, constant = state[v.GetName()]
            v.setRange(low, high)
            v.setVal(value)
            v.setConstant(constant)
    if snapshot(variables) != state:
        raise RuntimeError('Immutable fit-state restoration failed')


def substitute(nominal, alternative, injected, rate_ratio, mode):
    """One exhaustive physical PCBT component vector (children concatenated).

    The rate ratio belongs to the complete pre-tag parent, never this child.
    Alternative SumW2 does not alter the fitted nominal MC-stat model.
    """
    n, a, y = (np.asarray(x, dtype=float) for x in (nominal, alternative, injected))
    if n.shape != a.shape or n.shape != y.shape or n.ndim != 1:
        raise ValueError('Unmatched component vector shapes')
    if (not all(np.isfinite(x).all() for x in (n, a, y)) or
            any((x < 0).any() or x.sum() <= 0 for x in (n, a, y)) or
            not math.isfinite(rate_ratio) or rate_ratio <= 0):
        raise ValueError('Non-finite/negative source or non-positive component/parent integral')
    if ((n == 0) & (a > 0)).any():
        raise ValueError('Alternative bins outside nominal support')
    if mode not in ('RATE_ONLY', 'SHAPE_ONLY', 'RATE_PLUS_SHAPE'):
        raise ValueError(mode)
    result = a / a.sum() * y.sum() if mode != 'RATE_ONLY' else y.copy()
    return result * rate_ratio if mode != 'SHAPE_ONLY' else result


def load_audit():
    spec = importlib.util.spec_from_file_location('c77_saved_audit', BASE / 'compare_c77_components.py')
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


class Study:
    def __init__(self, output):
        import ROOT
        self.R = ROOT
        ROOT.gROOT.SetBatch(True)
        ROOT.RooMsgService.instance().setGlobalKillBelow(ROOT.RooFit.FATAL)
        self.audit = load_audit()
        self.out = output
        output.mkdir(parents=True, exist_ok=True)
        self.policy = read_csv(SAVED / 'matched_parameter_policy.csv')
        self.truth = {r['parameter']: float(r['ttbar_truth_sf']) for r in read_csv(
            REPO / 'Fit/20-9-Presentation/diagnostics/sherpa_nominal_promoted_fullfit_campaign_28_9/combined/C0_sf_closure.csv')}
        if len(self.truth) != 60 or any(not SF_RE.fullmatch(n) for n in self.truth):
            raise RuntimeError('Physical SF catalogue is not the expected exact 60-coordinate grid')
        self.extra = {r['parameter']: float(r['phase9_value']) for r in self.policy
                      if r['fixed_in_full_c0_control'] == '1'}
        if len(self.extra) != 39:
            raise RuntimeError(f'Expected 39 additional physical SFs, found {len(self.extra)}')
        self.rows = read_csv(SAVED / 'matched_stageA_input_bins.csv')
        self.channels = sorted({r['channel'] for r in self.rows})
        if len(self.rows) != 376 or len(self.channels) != 192:
            raise RuntimeError('Matched observation support changed')
        inputs = [self.audit.FULL_C0_WORKSPACE, self.audit.FULL_C0_CONFIG,
                  SAVED / 'matched_parameter_policy.csv', SAVED / 'matched_stageA_input_bins.csv',
                  BASE / 'run_matched_c77_fits.C', BASE / 'compare_c77_components.py',
                  Path(__file__).resolve()]
        inputs += list(CAM.glob('10_nominal_model_completion/stageA_full_r1c/*.C'))
        inputs += list(CAM.glob('09_c77_r1c_identifiability/*.C'))
        inputs += list(SAVED.glob('*fit.root'))
        inputs += [CAM / '09_c77_r1c_identifiability/SIM_C77_CURRENT_workspace.root',
                   CAM / '10_nominal_model_completion/stageA_full_r1c/full_r1c_parameter_ownership.csv']
        inputs += [CAM / '07_c77_composition/source_truth_transfer.csv',
                   REPO / 'Fit/20-9-Presentation/diagnostics/sherpa_nominal_promoted_fullfit_campaign_28_9/combined/C0_sf_closure.csv',
                   self.audit.FULL_C0_WORKSPACE.parent.parent / 'Fits/SIM_CAL_GN2Flip_PCBT_HyPER_sherpa_nominal_promoted_fullfit_combined_C0.root']
        # Local quoted includes are part of the executable model builder.
        pending = [p for p in inputs if p.suffix == '.C']
        while pending:
            parent = pending.pop()
            for include in re.findall(r'^#include "([^"]+)"', parent.read_text(), re.M):
                dependency = (parent.parent / include).resolve()
                if dependency.is_file() and dependency not in inputs:
                    inputs.append(dependency)
                    pending.append(dependency)
        # Source identities must also survive resume, including alternatives.
        source_root = Path('/data/leet/FFTutorial/sim_cali_postprocess_5_9/splitByPt')
        samples, _ = self.audit.parse_trex_samples(self.audit.FULL_C0_CONFIG)
        source_names = {n for s in samples.values() if s.get('Type') != 'DATA'
                        for n in s.get('HistoFiles', '').split(',') if n}
        source_names.update(('ttbar_nonallhad_run3', 'Zll_Z_jets_MadGraph_run3'))
        source_hashes = {str(source_root / (n+'.root')): file_hash(source_root / (n+'.root'))
                         for n in sorted(source_names)}
        self.manifest = dict(commit=subprocess.check_output(['git','rev-parse','HEAD'], text=True).strip(),
            worktree=subprocess.check_output(['git','status','--short'], text=True),
            inputs={str(p.relative_to(REPO)): file_hash(p) for p in sorted(set(inputs))},
            source_inputs=source_hashes,
            root=ROOT.gROOT.GetVersion(), python=sys.version, executable=sys.executable,
            observations=fingerprint(self.rows), extra_sf=self.extra, target=TARGET,
            constraints='historical endpoint replay, then common-PDF external constraints and globals only',
            offset='createNLL Offset(false), minimizer offsetting true',
            gamma='saved nominal Gaussian MC-stat constraints; no alternative SumW2 model',
            budget=48, planned_calls='0 saved endpoint replay; 12 family; <=8 subdivisions; 6 controls; <=6 substitutions; retries within 48',
            population='156 CL + 36 Zll channels; no electron/bLep; historical Zll GN2Flip',
            setup_failure='pinned StatAnalysis nightly 2026-08-27T2301 unavailable; standalone ROOT diagnostic')
        # Worktree/commit are provenance, not mutable fit identity.
        self.identity = fingerprint({k:v for k,v in self.manifest.items() if k not in ('worktree','commit')})
        self.manifest['identity'] = self.identity
        atomic_json(output / 'run_manifest.json', self.manifest)
        self.ledger_path = output / 'optimizer_calls.json'
        self.ledger = json.loads(self.ledger_path.read_text()) if self.ledger_path.exists() else []
        ROOT.gInterpreter.Declare('#include "' + str(BASE / 'run_matched_c77_fits.C') + '"')
        self.results = []
        self.keep = []

    def open_model(self, r1c):
        R = self.R
        fitpath = self.audit.FULL_C0_WORKSPACE.parent.parent / 'Fits' / (
            'SIM_CAL_GN2Flip_PCBT_HyPER_sherpa_nominal_promoted_fullfit_combined_C0.root')
        full = R.fullr1c.openFull(str(self.audit.FULL_C0_WORKSPACE), str(fitpath))
        w = full.workspace
        R.fullr1c.restoreFitState(w, full.fit)
        source = full.sim
        keep = [full]
        if r1c:
            blocks = R.c77zll.readR1cBlocks()
            params = R.c77zll.addR1cParameters(w, blocks)
            targets = R.fullr1c.readTargetChannels(str(CAM / '10_nominal_model_completion/stageA_full_r1c/full_r1c_parameter_ownership.csv'))
            custom = R.std.vector('RooCustomizer*')()
            pdfs = R.std.vector('RooAbsPdf*')()
            formulas = R.std.vector('RooFormulaVar*')()
            source = R.fullr1c.makeFullCandidate(full, blocks, params, targets, custom, pdfs, formulas)
            keep += [blocks, params, targets, custom, pdfs, formulas, source]
        pdf = R.RooSimultaneous('common_' + str(r1c), 'matched full-C0 common', w.cat('channelCat'))
        for ch in self.channels:
            pdf.addPdf(source.getPdf(ch), ch)
        variables = list(w.allVars())
        self.keep += keep + [pdf]
        return w, pdf, variables, snapshot(variables)

    def dataset(self, w, weights, label):
        R = self.R
        schema = R.RooArgSet(w.cat('channelCat'))
        for ch in self.channels:
            schema.add(w.var('obs_x_' + ch))
        weight = w.data('obsData').weightVar()
        schema.add(weight)
        data = R.RooDataSet(label, label, schema, R.RooFit.WeightVar(weight))
        for row, value in zip(self.rows, weights, strict=True):
            obs = w.var('obs_x_' + row['channel'])
            binning = obs.getBinning()
            if abs(binning.binCenter(int(row['bin_index'])) - float(row['observable'])) > 1e-8:
                raise RuntimeError('Observation bin alignment changed: ' + row['channel'])
            if not math.isfinite(value) or value <= 0:
                raise RuntimeError('Invalid expectation/observation: ' + row['channel'])
            w.cat('channelCat').setLabel(row['channel'])
            obs.setVal(float(row['observable']))
            data.add(schema, value, 0.)
        if data.numEntries() != 376 or not math.isclose(data.sumEntries(), sum(weights), rel_tol=1e-12):
            raise RuntimeError('Dataset accounting failed')
        return data

    def nll(self, w, pdf, data, historical=False):
        R = self.R
        globals_all = w.obj('ModelConfig').GetGlobalObservables()
        constraints = R.RooArgSet()
        globals_used = R.RooArgSet()
        variables = pdf.getVariables()
        for c in w.set('myConstraints'):
            if historical or any(variables.find(v.GetName()) for v in c.getVariables()):
                constraints.add(c)
                for v in c.getVariables():
                    g = globals_all.find(v.GetName())
                    if g:
                        globals_used.add(g, True)
        if historical:
            globals_used.add(globals_all, True)
        else:
            globals_used.add(pdf.getObservables(globals_all), True)
        self.keep += [constraints, globals_used]
        return pdf.createNLL(data, R.RooFit.Extended(True), R.RooFit.Offset(False),
                             R.RooFit.GlobalObservables(globals_used), R.RooFit.ExternalConstraints(constraints))

    def predictions(self, w, pdf):
        by_channel = {}
        for ch in self.channels:
            obs = w.var('obs_x_' + ch)
            edges, bins = self.audit.binning(obs)
            by_channel[ch] = self.audit.expected_channel_bins(pdf.getPdf(ch), obs, bins, 'expected')[0]
        values = [by_channel[r['channel']][int(r['bin_index'])] for r in self.rows]
        if not all(math.isfinite(v) and v > 0 for v in values):
            raise RuntimeError('Non-positive expected count')
        return values

    def minimize(self, nll, label, strategy=0):
        if len(self.ledger) >= 48:
            raise RuntimeError('Optimiser budget reached')
        entry = dict(label=label, strategy=strategy, started=time.time(), complete=False)
        self.ledger.append(entry)
        atomic_json(self.ledger_path, self.ledger)
        m = self.R.RooMinimizer(nll)
        m.setPrintLevel(-1)
        m.setMaxFunctionCalls(5000000)
        m.setMaxIterations(500000)
        m.setStrategy(strategy)
        m.setOffsetting(True)
        migrad, hesse = m.migrad(), m.hesse()
        result = m.save(label, label)
        entry.update(complete=True, seconds=time.time()-entry['started'], migrad=migrad,
                     hesse=hesse, status=result.status(), covQual=result.covQual(), EDM=result.edm())
        atomic_json(self.ledger_path, self.ledger)
        print(label, entry, flush=True)
        return result, entry

    @staticmethod
    def healthy(result, entry):
        return (entry['migrad'] == 0 and entry['hesse'] == 0 and result.status() == 0 and
                result.covQual() == 3 and math.isfinite(result.edm()) and result.edm() < 0.02)

    def fit(self, w, pdf, variables, base, release, weights, truth, label):
        key = fingerprint(dict(identity=self.identity, release=sorted(release), observations=weights, truth=truth, label=label))
        path = self.out / (label + '.json')
        if path.exists():
            saved = json.loads(path.read_text())
            if saved['fingerprint'] == key and saved['quality_pass']:
                self.results.append(saved)
                return saved
        restore(variables, base)
        for name, value in self.extra.items():
            if name not in release:
                w.var(name).setVal(value)
                w.var(name).setConstant(True)
        start = snapshot(variables)
        # A named RooFit snapshot plus explicit range/flag restoration: RooFit
        # snapshots alone do not constitute a bounds-restoration contract.
        w.saveSnapshot('C77_IMMUTABLE_' + label, w.allVars(), True)
        data = self.dataset(w, weights, label + '_data')
        nll = self.nll(w, pdf, data)
        fit, entry = self.minimize(nll, label + '_best')
        if not self.healthy(fit, entry):
            restore(variables, start)
            fit, entry = self.minimize(nll, label + '_best_retry', 2)
        if not self.healthy(fit, entry):
            raise RuntimeError(label + ' best fit failed health gate')
        best_state = snapshot(variables)
        best_nll = float(nll.getVal())
        expected = self.predictions(w, pdf)
        fitted = {}
        for name in self.truth:
            v = w.var(name)
            fitted[name] = dict(value=v.getVal(), error=v.getError() if not v.isConstant() else 0.,
                                truth=truth[name], fixed=v.isConstant(), bounds=[v.getMin(),v.getMax()])
        floats = list(fit.floatParsFinal())
        corr = sorted([dict(parameter=v.GetName(), correlation=fit.correlation(TARGET,v.GetName()))
                       for v in floats if v.GetName() != TARGET], key=lambda r:abs(r['correlation']), reverse=True)[:20]
        restore(variables, start)
        # Start profiling at the best solution, with immutable bounds/flags.
        for name, state in best_state.items():
            w.var(name).setVal(state[0])
        target = w.var(TARGET)
        target.setVal(truth[TARGET])
        target.setConstant(True)
        profile_start = snapshot(variables)
        profile, pe = self.minimize(nll, label + '_truth')
        if not self.healthy(profile, pe):
            restore(variables, profile_start)
            profile, pe = self.minimize(nll, label + '_truth_retry', 2)
        if not self.healthy(profile, pe):
            raise RuntimeError(label + ' truth profile failed health gate')
        fixed_nll = float(nll.getVal())
        raw_q = 2*(fixed_nll-best_nll)
        if raw_q < -Q_TOL:
            raise RuntimeError(label + f' negative q={raw_q}; optimisation unresolved')
        boundaries = [v.GetName() for v in floats if min(v.getVal()-v.getMin(),v.getMax()-v.getVal()) <= 1e-6*max(1.,v.getMax()-v.getMin())]
        answer = dict(label=label, fingerprint=key, quality_pass=True, best=entry, profile=pe,
                      best_nll=best_nll, truth_fixed_nll=fixed_nll, q_raw=raw_q, q=max(0.,raw_q),
                      q_tolerance=Q_TOL, physical_sf=fitted, correlations=corr, at_bound=boundaries,
                      floated=[v.GetName() for v in floats], fixed=[n for n,s in start.items() if s[3]],
                      policy_fingerprint=fingerprint({n:s for n,s in start.items() if n in self.truth}),
                      r1c={v.GetName():v.getVal() for v in floats if v.GetName().startswith('R1c')},
                      residuals=[dict(channel=r['channel'], bin=int(r['bin_index']), observation=y, expected=e,
                                      residual=y-e) for r,y,e in zip(self.rows,weights,expected,strict=True)])
        f = self.R.TFile(str(path.with_suffix('.root.tmp')), 'RECREATE')
        fit.Write('RooEvaluatorWrapper')
        profile.Write('RooEvaluatorWrapper_source_profile')
        f.Close()
        os.replace(path.with_suffix('.root.tmp'), path.with_suffix('.root'))
        atomic_json(path, answer)
        self.results.append(answer)
        restore(variables, base)
        return answer

    def replay(self, w, pdf, variables, base, r1c):
        weights = [float(r['weight']) for r in self.rows]
        data = self.dataset(w, weights, 'replay')
        for restricted in (False, True):
            label = 'FULL_C0_COMMON_' + ('R1C' if r1c else 'CURRENT') + ('_P9_SF_POLICY' if restricted else '')
            file = self.R.TFile.Open(str(SAVED / (label + '_fit.root')))
            if not file or file.IsZombie():
                raise RuntimeError('Missing saved endpoint ' + label)
            restore(variables, base)
            fit = file.Get('RooEvaluatorWrapper')
            profile = file.Get('RooEvaluatorWrapper_source_profile')
            self.R.fullr1c.restoreFitState(w, fit)
            nll = self.nll(w, pdf, data, historical=not restricted)
            best = nll.getVal()
            self.R.fullr1c.restoreFitState(w, profile)
            fixed = nll.getVal()
            row = next(r for r in read_csv(SAVED/'matched_fit_summary.csv') if r['endpoint']==label)
            q = 2*(fixed-best)
            passed = (fit.status()==profile.status()==0 and fit.covQual()==profile.covQual()==3 and
                      abs(q-float(row['q_source_truth'])) < 0.05 and abs(best-float(row['raw_min_nll'])) < 0.01)
            audit = dict(endpoint=label, reproduced_best_nll=best, reproduced_truth_nll=fixed, reproduced_q=q,
                         saved_q=float(row['q_source_truth']), passed=passed,
                         target=float(row['target_fit']), error=float(row['target_error']))
            atomic_json(self.out / (label+'_replay.json'), audit)
            file.Close()
            if not passed:
                raise RuntimeError('Saved endpoint likelihood reproduction failed: '+label)
        restore(variables, base)

    def run(self):
        weights = [float(r['weight']) for r in self.rows]
        groups = {f:{n for n in self.extra if SF_RE.fullmatch(n).group(1)==f} for f in ('l','c','b')}
        atomic_json(self.out/'additional_sf.json', {f:sorted(names) for f,names in groups.items()})
        for r1c in (False, True):
            w,pdf,variables,base = self.open_model(r1c)
            self.replay(w,pdf,variables,base,r1c)
            for family, release in groups.items():
                if not release:  # Phase-9 already floats every light SF.
                    continue
                self.fit(w,pdf,variables,base,release,weights,self.truth,
                         'release_'+family+'_'+('R1C' if r1c else 'CURRENT'))
            # Single-family evidence identifies bottom as the larger mediator,
            # but misses the signed full transition. Test its two physical pT
            # groups with charm released; no subset optimisation is performed.
            for low_pt in (True, False):
                bottom = {n for n in groups['b'] if n.endswith('_20_40') == low_pt}
                self.fit(w,pdf,variables,base,groups['c'] | bottom,weights,self.truth,
                         'charm_bottom_'+('20_40' if low_pt else 'above40')+'_'+('R1C' if r1c else 'CURRENT'))
        atomic_json(self.out/'fit_summary.json', self.results)
        w,pdf,variables,base = self.open_model(False)
        generating = dict(base)
        # Auxiliaries/global observables remain at their nominal saved values.
        # All physical rate/composition factors and gammas generate at unity.
        for n,s in generating.items():
            if n.startswith(('Norm_', 'Ratio_', 'gamma_stat_')) or n in self.truth:
                generating[n] = (1., *s[1:])
        injections = {'unity': {n:1. for n in self.truth},
                      'nonunity': {n:1. for n in self.truth}}
        injections['nonunity'].update({TARGET:1.08, 'SFl_pcbt90_20_40':1.05,
                                      'SFb_pcbt90_20_40':0.96})
        controls = []
        for label in ('unity','unity_repeat','nonunity'):
            injection = injections['unity' if label.startswith('unity') else 'nonunity']
            state = dict(generating)
            for n,value in injection.items():
                state[n] = (value, *state[n][1:])
            restore(variables, state)
            antisf = {f.GetName(): f.getVal() for f in w.allFunctions()
                      if f.GetName().startswith('AntiSF')}
            if not all(math.isfinite(v) and v > 0 for v in antisf.values()):
                raise RuntimeError('Injection has invalid AntiSF response')
            synthetic = self.predictions(w,pdf)
            if synthetic != self.predictions(w,pdf):
                raise RuntimeError('Expected observation generation is not repeatable')
            atomic_json(self.out/(label+'_injection.json'), dict(vector=injection,
                        observations=synthetic, observation_fingerprint=fingerprint(synthetic),
                        generating_state=state, antisf=antisf,
                        auxiliaries='nominal saved global observables; gamma=1; physical NF=1'))
            # Start at the historical solution to test recovery, not at truth.
            result = self.fit(w,pdf,variables,base,set(self.extra),synthetic,injection,'control_'+label)
            controls.append(result)
        atomic_json(self.out/'fit_summary.json', self.results)
        self.source_inventory(w,pdf,variables,generating)

    def source_inventory(self, w, pdf, variables, generating):
        """Exhaustive enabled-source preflight; signed source bins are not repaired.

        An unconstructible conditional vector stops all substitution fits. A
        support-repaired workspace is still valid for the policy/Asimov studies.
        """
        restore(variables, generating)
        samples, _ = self.audit.parse_trex_samples(self.audit.FULL_C0_CONFIG)
        source_root = Path('/data/leet/FFTutorial/sim_cali_postprocess_5_9/splitByPt')
        replacements = {'ttbar_nonallhad_Sherpa_run3':'ttbar_nonallhad_run3',
                        'Zll_Z_jets_Sherpa_run3':'Zll_Z_jets_MadGraph_run3'}
        files, records = {}, []
        for ch in self.channels:
            obs = w.var('obs_x_'+ch)
            edges, bins = self.audit.binning(obs)
            terms = self.audit.component_terms(w,ch,obs,bins,'inventory')
            for term in terms:
                sample = term['sample_name']
                s = samples[sample]
                key = s['HistoNames']
                context = dict(channel=ch,sample=sample,histogram=key,
                               nominal_files=s['HistoFiles'], edges=edges,
                               rate_owners=term['W_parent_rate_factors'],
                               sf_attachments=term['physical_SF_factors'])
                vectors = []
                issue = []
                for alternative in (False,True):
                    vector = np.zeros(len(edges)-1)
                    sumw2 = np.zeros(len(edges)-1)
                    for name in s['HistoFiles'].split(','):
                        name = replacements.get(name,name) if alternative else name
                        path = source_root/(name+'.root')
                        if path not in files:
                            if not path.is_file():
                                issue.append('missing file: '+str(path))
                                continue
                            f = self.R.TFile.Open(str(path))
                            if not f or f.IsZombie():
                                issue.append('invalid ROOT file: '+str(path))
                                continue
                            files[path] = f
                        h = files[path].Get(key)
                        if not h or not h.InheritsFrom('TH1') or h.GetDimension()!=1:
                            issue.append('missing/wrong histogram: '+str(path)+':'+key)
                            continue
                        axis = h.GetXaxis()
                        source_edges = [axis.GetBinLowEdge(i) for i in range(1,h.GetNbinsX()+2)]
                        # The fitted no-SV bin may start below the source underflow.
                        # That bin owns the source underflow; fitted overflow is
                        # excluded exactly as in the saved observable support.
                        if any(not any(abs(e-x)<1e-8 for x in source_edges) for e in edges[1:]):
                            issue.append('unmatched fitted edges: '+str(path)+':'+key)
                            continue
                        for i in range(h.GetNbinsX()+1):
                            low = axis.GetBinLowEdge(i) if i else edges[0]
                            high = axis.GetBinUpEdge(i) if i else axis.GetBinLowEdge(1)
                            owners = [j for j,(a,b) in enumerate(zip(edges[:-1],edges[1:]))
                                      if low>=a-1e-8 and high<=b+1e-8]
                            if not owners:
                                continue
                            if len(owners)!=1:
                                issue.append('ambiguous source-bin ownership')
                                continue
                            j = owners[0]
                            vector[j] += h.GetBinContent(i)
                            sumw2[j] += h.GetBinError(i)**2
                    vectors.append(vector)
                    context['alternative' if alternative else 'nominal'] = vector.tolist()
                    context['alternative_sumw2' if alternative else 'nominal_sumw2'] = sumw2.tolist()
                if not issue:
                    try:
                        substitute(*vectors, vectors[0], 1., 'SHAPE_ONLY')
                    except ValueError as error:
                        issue.append(str(error))
                context.update(status='BLOCKED' if issue else 'SUPPORTED_COMPONENT', issues=issue)
                records.append(context)
        atomic_json(self.out/'substitution_support.json', records)
        atomic_json(self.out/'source_fingerprints.json', {str(p):file_hash(p) for p in files})
        for f in files.values():
            f.Close()
        blocked = [r for r in records if r['issues']]
        if blocked:
            atomic_json(self.out/'substitution_outcome.json', dict(status='BLOCKED',
                enabled_components=len(records), blocked_components=len(blocked),
                reason='Signed/missing/unmatched conditional source vectors; no clipping, nominal filling, rebinning or partial-inventory experiment performed',
                variants={'RATE_ONLY':'REQUIRES_COMPLETE_PARENT_CHECK',
                          'SHAPE_ONLY':'UNCONSTRUCTIBLE', 'RATE_PLUS_SHAPE':'UNCONSTRUCTIBLE'}))
        else:
            raise RuntimeError('Sources pass conditional support; complete pre-tag parent extraction still required before substitution')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=REPO/'Postprocess/diagnostics_output/c77_full_freedom')
    parser.add_argument('--inventory-only', action='store_true')
    args = parser.parse_args()
    study = Study(args.output.resolve())
    print('Manifest:', args.output/'run_manifest.json', flush=True)
    if not args.inventory_only:
        try:
            study.run()
        except Exception as error:
            atomic_json(study.out/'blocker.json', dict(error=str(error), optimizer_calls=len(study.ledger)))
            raise

if __name__ == '__main__':
    main()
