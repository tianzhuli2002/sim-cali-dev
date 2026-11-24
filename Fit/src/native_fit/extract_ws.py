#!/usr/bin/env python3
"""Dump a saved TREx/HistFactory workspace and its fit result to plain arrays, read-only.

Usage: extract_ws.py WORKSPACE.root FIT.root OUT.pkl
Records every sample's bin contents, its scalar factors, the MC-stat gamma of each bin, the
Gaussian/other constraints, formula expressions, observed counts, and a RooFit reference
evaluation at the saved optimum and at reproducible random points (for the clone's closure).
"""
import pickle, sys, time, random
import numpy as np
import ROOT
ROOT.gROOT.SetBatch(True)
ROOT.RooMsgService.instance().setGlobalKillBelow(ROOT.RooFit.ERROR)
ws_path, fit_path, out = sys.argv[1:4]
wf, rf = ROOT.TFile.Open(ws_path), ROOT.TFile.Open(fit_path)
ws = wf.Get('combined')
fr = [rf.Get(k.GetName()) for k in rf.GetListOfKeys() if k.GetClassName() == 'RooFitResult'][0]
mc = ws.obj('ModelConfig'); pdf, data = mc.GetPdf(), ws.data('obsData')
cats = [str(n) for n, _ in pdf.indexCat()]
t0 = time.time()
params = pdf.getParameters(data)
pinfo = {}
for p in params:
    pinfo[p.GetName()] = dict(val=p.getVal(), lo=p.getMin(), hi=p.getMax(), const=bool(p.isConstant()))
floating = [p.GetName() for p in fr.floatParsFinal()]
fit = dict(names=floating, val=[p.getVal() for p in fr.floatParsFinal()], err=[p.getError() for p in fr.floatParsFinal()],
           init=[p.getVal() for p in fr.floatParsInit()], status=fr.status(), covqual=fr.covQual(), edm=fr.edm(), minnll=fr.minNll())
n = len(floating)
C = np.zeros((n, n)); cov = fr.covarianceMatrix()
for i in range(n):
    for j in range(n):
        C[i, j] = cov(i, j)
fit['cov'] = C
fit['const'] = {p.GetName(): p.getVal() for p in fr.constPars()}

channels, formulas = [], {}
def scalar(a):
    c = a.ClassName()
    if c == 'RooRealVar':
        return ('v', a.GetName())
    if c == 'RooConstVar':
        return ('c', a.getVal())
    if c == 'RooFormulaVar':
        if a.GetName() not in formulas:
            deps = [d.GetName() for d in a.dependents()]
            formulas[a.GetName()] = dict(expr=a.expression(), deps=deps, title=a.GetTitle())
        return ('f', a.GetName())
    raise RuntimeError(f'Unhandled scale factor {c} {a.GetName()}')
constraints = {}
for ch in cats:
    prod = pdf.getPdf(ch)
    summed = None
    for comp in prod.pdfList():
        c = comp.ClassName()
        if c == 'RooRealSumPdf':
            summed = comp
        elif c == 'RooGaussian':
            g = {s.GetName(): s for s in comp.servers()}
            nm = comp.GetName().replace('_constraint', '')
            if nm not in g:
                raise RuntimeError(f'Bad gaussian {nm}')
            sig = next(s for k, s in g.items() if k.endswith('_sigma'))
            nomv = next(s for k, s in g.items() if k.startswith('nom_'))
            constraints[nm] = dict(sigma=sig.getVal(), nom=nomv.getVal(), nom_lo=nomv.getMin(), nom_hi=nomv.getMax())
        else:
            raise RuntimeError(f'Unhandled constraint {c} {comp.GetName()}')
    obs = prod.getObservables(mc.GetObservables()); x = next(iter(obs))
    edges = np.array([x.getBinning().binLow(i) for i in range(x.getBins())] + [x.getBinning().binHigh(x.getBins() - 1)])
    samples = []
    funcs, coefs = summed.funcList(), summed.coefList()
    gamma_names = None
    for f, cf in zip(funcs, coefs):
        if f.ClassName() != 'RooProduct' or cf.ClassName() != 'RooProduct':
            raise RuntimeError(f'Unexpected classes {f.ClassName()} {cf.ClassName()}')
        hist, phf, bw = None, None, None
        for s in f.components():
            k = s.ClassName()
            if k == 'RooHistFunc':
                hist = s
            elif k == 'ParamHistFunc':
                phf = s
            elif k == 'RooBinWidthFunction':
                bw = s
            else:
                raise RuntimeError(f'Unexpected shape component {k} {s.GetName()}')
        dh = hist.dataHist()
        T = np.array([dh.weight(i) for i in range(dh.numEntries())])
        if len(T) != x.getBins():
            raise RuntimeError('bin mismatch')
        if phf is None:
            raise RuntimeError(f'No gamma for {f.GetName()}')
        g = [v.GetName() for v in phf.paramList()]
        if gamma_names is None:
            gamma_names = g
        elif g != gamma_names:
            raise RuntimeError('channel gammas differ between samples')
        name = hist.GetName().split(f'_{ch}_Hist_alpha')[0]
        samples.append(dict(name=name, T=T, factors=[scalar(s) for s in cf.components()], bw=bw is not None))
    channels.append(dict(name=ch, edges=edges, gammas=gamma_names, samples=samples))
print('walked', time.time() - t0, flush=True)

# observed counts, in channel/bin order
cat = pdf.indexCat()
obsd = {c['name']: np.full(len(c['edges']) - 1, np.nan) for c in channels}
for i in range(data.numEntries()):
    row = data.get(i); lab = row.find(cat.GetName()).getLabel()
    prod = pdf.getPdf(lab); ob = prod.getObservables(mc.GetObservables()); x = next(iter(ob))
    ob.assignValueOnly(row)
    w = data.weight()
    obsd[lab][x.getBin()] = w
for c in channels:
    c['obs'] = obsd[c['name']]
    if not np.isfinite(c['obs']).all():
        raise RuntimeError(f'Observed bin missing {c["name"]}')

def set_fit():
    for nm, v in zip(fit['names'], fit['val']):
        params.find(nm).setVal(v)
    for nm, v in fit['const'].items():
        q = params.find(nm)
        if q:
            q.setVal(v)
def evaluate():
    res = {}
    for c in channels:
        prod = pdf.getPdf(c['name']); ob = prod.getObservables(mc.GetObservables()); x = next(iter(ob))
        ee = prod.expectedEvents(ob); vals = []
        for i in range(len(c['edges']) - 1):
            x.setBin(i)
            vals.append(prod.getVal(ob) * (c['edges'][i + 1] - c['edges'][i]) * ee)
        res[c['name']] = vals
    return res
# the constraint value must be stripped: use the RooRealSumPdf directly
def evaluate_sum():
    res = {}
    for c in channels:
        prod = pdf.getPdf(c['name']); ob = prod.getObservables(mc.GetObservables()); x = next(iter(ob))
        s = next(p for p in prod.pdfList() if p.ClassName() == 'RooRealSumPdf')
        ee = s.expectedEvents(ob); vals = []
        for i in range(len(c['edges']) - 1):
            x.setBin(i)
            vals.append(s.getVal(ob) * (c['edges'][i + 1] - c['edges'][i]) * ee)
        res[c['name']] = np.array(vals)
    return res
set_fit()
refs = [dict(tag='optimum', theta=dict(zip(fit['names'], fit['val'])), nu=evaluate_sum())]
rng = random.Random(20261105)
for k in range(2):
    set_fit(); th = {}
    for nm, v, e in zip(fit['names'], fit['val'], fit['err']):
        nv = v + rng.gauss(0, 1) * e * 1.5
        q = params.find(nm)
        nv = min(max(nv, q.getMin()), q.getMax())
        q.setVal(nv); th[nm] = nv
    refs.append(dict(tag=f'random{k}', theta=th, nu=evaluate_sum()))
set_fit()
nll = pdf.createNLL(data, ROOT.RooFit.Constrain(mc.GetNuisanceParameters()), ROOT.RooFit.GlobalObservables(mc.GetGlobalObservables()))
nllval = nll.getVal()
print('RooFit nll at optimum', nllval, 'saved', fit['minnll'], flush=True)
pickle.dump(dict(channels=channels, formulas=formulas, constraints=constraints, params=pinfo, fit=fit, refs=refs, roo_nll=nllval,
                 ws=ws_path, fitfile=fit_path), open(out, 'wb'), protocol=4)
print('done', len(channels), sum(len(c['samples']) for c in channels), sum(len(c['edges']) - 1 for c in channels), 'bins', time.time() - t0, flush=True)
