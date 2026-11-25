#!/usr/bin/env python3
"""Native RooFit/Minuit2 refit of a saved TREx workspace, reproducing TREx FittingTool::FitPDF exactly
(Offset, NumCPU(n, Hybrid), Optimize, the TREx tau constraints as one RooMultiVarGaussian, optimizeConst(2),
strategy 1 -> 2 -> 3 retries, acceptance status<=1 and EDM<=1e-4) with two controlled changes:
the NLL offset mode and the CPU count.

Usage: native_refit.py WS.root CONFIG OFFSET NCPU OUT_PREFIX [START.npz]
  OFFSET  initial (TREx default) | bin (per-bin saturated offset, ROOT >= 6.30)
  START   optional npz with names/theta (e.g. the clone optimum); default = TREx initial values
Writes OUT_PREFIX.root (RooFitResult per try) and OUT_PREFIX.json."""
import sys, json, time
from pathlib import Path

from native_fit.clone_fit import fit_parameters
import numpy as np
import ROOT
ROOT.gROOT.SetBatch(True)
ws_path, config, offset, ncpu, out = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), sys.argv[5]
start = sys.argv[6] if len(sys.argv) > 6 else None
if offset not in ('initial', 'bin'):
    raise SystemExit(f'unknown offset {offset}')
wf = ROOT.TFile.Open(ws_path)
ws = wf.Get('combined'); mc = ws.obj('ModelConfig'); pdf, data = mc.GetPdf(), ws.data('obsData')
ws.loadSnapshot('InitialStateModelGlob'); ws.loadSnapshot('InitialStateModelNuis')
params = pdf.getParameters(data)
# TREx tau constraints (FitUtils::ApplyExternalConstraints, type 0)
_, taus = fit_parameters(Path(config))
lst = ROOT.RooArgList(); nom = ROOT.TVectorD(len(taus)); cov = ROOT.TMatrixDSym(len(taus))
for i, (n, t) in enumerate(taus.items()):
    v = ws.var(n)
    if not v:
        raise SystemExit(f'tau parameter {n} not in workspace')
    lst.add(v); nom[i] = 1.; cov[i][i] = 1. / t**2
reg = ROOT.RooMultiVarGaussian('regularization', 'regularization', lst, nom, cov)
cons = ROOT.RooArgSet(reg)
if start:
    z = np.load(start); skipped = []
    for n, v in zip(z['names'], z['theta']):
        q = params.find(str(n))
        if not q:
            raise SystemExit(f'start parameter {n} not in workspace')
        if q.isConstant():
            # a start vector from a clone with a different MC-stat gamma set: only gammas may differ
            if not str(n).startswith('gamma_stat_'):
                raise SystemExit(f'start parameter {n} is constant in workspace')
            skipped.append(str(n)); continue
        q.setVal(float(v))
    print(f'start: {len(skipped)} gammas constant in this workspace were not set: {skipped}', flush=True)
nll = pdf.createNLL(data, ROOT.RooFit.GlobalObservables(mc.GetGlobalObservables()), ROOT.RooFit.Offset(offset),
                    ROOT.RooFit.NumCPU(ncpu, ROOT.RooFit.Hybrid), ROOT.RooFit.Optimize(True), ROOT.RooFit.ExternalConstraints(cons))
floating = [p for p in params if not p.isConstant()]
npar = len(floating)
print(f'floating {npar}, tau constraints {len(taus)}, offset {offset}, ncpu {ncpu}, start {start}, NLL(start) {nll.getVal():.6f}', flush=True)
ROOT.Math.MinimizerOptions.SetDefaultMinimizer('Minuit2')
tol = ROOT.Math.MinimizerOptions.DefaultTolerance()
m = ROOT.RooMinimizer(nll)
m.optimizeConst(2); m.setPrintLevel(-1); m.setEps(tol); m.setErrorLevel(0.5)
m.setMaxFunctionCalls(5 * npar * npar)
fo = ROOT.TFile(out + '.root', 'RECREATE')
tries = []; t0 = time.time()
for strat in (1, 2, 3):
    m.setStrategy(strat)
    s = int(m.minimize('Minuit2', 'Migrad'))
    r0 = m.save(f'migrad_s{strat}'); edm_migrad = r0.edm()
    if s <= 1:
        m.hesse()
    r = m.save(f'fit_s{strat}')
    fo.cd(); r.Write(f'fit_s{strat}')
    tries.append(dict(strategy=strat, migrad_status=s, edm_after_migrad=edm_migrad, status=r.status(), covQual=r.covQual(),
                      edm=r.edm(), minNll=r.minNll(), seconds=time.time() - t0))
    print(tries[-1], flush=True)
    if r.status() <= 1 and r.edm() <= 1e-4:
        break
ok = r.status() <= 1 and r.edm() <= 1e-4
pars = {p.GetName(): [p.getVal(), p.getError()] for p in r.floatParsFinal()}
json.dump(dict(workspace=ws_path, offset=offset, ncpu=ncpu, start=start, n_float=npar, accepted_by_trex_rule=ok, tries=tries,
               parameters=pars), open(out + '.json', 'w'), indent=1)
fo.Close()
print('ACCEPTED' if ok else 'REJECTED', flush=True)
