"""Prefit and postfit predictions of a fitted TREx/HistFactory workspace.

The calibration likelihood has only NormFactors (some through formulas) and MC-stat gammas, so every bin expectation is
    nu_b = gamma_b * sum_s T_sb * prod_k f_ks(theta).
`dump` reads this structure, the observed counts and the fit result from the workspace with RooFit; `WorkspaceModel`
evaluates nu and its Jacobian with numpy, and `check_against_roofit` requires agreement with the RooFit expectations
at the fit result and at two shifted points before any prediction is used.

Dump (subprocess, ROOT): python -m root_tools.workspace_model WORKSPACE.root FIT.root OUT.pkl
"""
from __future__ import annotations

import pickle
import random
import sys

import numpy as np

ROOFIT_TOLERANCE = 1e-6  # largest relative difference between model and RooFit bin expectations


class WorkspaceModel:
    """Bin expectations and their parameter derivatives of a dumped workspace (bins in channel order)."""

    def __init__(self, path_or_dump):
        d = pickle.load(open(path_or_dump, 'rb')) if isinstance(path_or_dump, str) else path_or_dump
        self.d = d
        self.fit = d['fit']
        self.names = list(d['fit']['names'])
        self.pidx = {n: i for i, n in enumerate(self.names)}
        self.ng = np.where([not n.startswith('gamma_stat') for n in self.names])[0]          # non-gamma parameter indices
        self.ngpos = -np.ones(len(self.names), int); self.ngpos[self.ng] = np.arange(len(self.ng))
        self.theta_fit = np.array(d['fit']['val'], float)
        self.constvals = {k: v for k, v in d['fit']['const'].items()}
        # bins
        self.chan_names, self.chan_of_bin, self.bin_of_bin, gam, self.obs = [], [], [], [], []
        self.chan_slices = {}
        k = 0
        for c in d['channels']:
            nb = len(c['edges']) - 1
            self.chan_slices[c['name']] = (k, k + nb); k += nb
            self.chan_names.append(c['name'])
            self.chan_of_bin += [c['name']] * nb
            self.bin_of_bin += list(range(nb))
            gam += c['gammas']
            self.obs += list(c['obs'])
        self.nb = k
        self.obs = np.array(self.obs, float)
        self.gamma_names = gam
        self.g_param = np.array([self.pidx.get(g, -1) for g in gam])    # -1: gamma held constant
        self.g_const = np.array([self.constvals.get(g, 1.) if self.pidx.get(g, -1) < 0 else 1. for g in gam])
        self.sigma = np.array([d['constraints'][g]['sigma'] for g in gam])
        # factors
        fkeys, fidx = [], {}
        def key(t):
            if t not in fidx:
                fidx[t] = len(fkeys); fkeys.append(t)
            return fidx[t]
        self.s_name, self.s_chan = [], []
        ent_s, ent_b, ent_T, flat, offs = [], [], [], [], []
        k = 0; ns = 0
        for c in d['channels']:
            b0 = self.chan_slices[c['name']][0]
            for s in c['samples']:
                eps = 1.
                offs.append(len(flat))
                for typ, v in s['factors']:
                    if typ == 'c':
                        eps *= v
                    else:
                        flat.append(key((typ, v)))
                for i, t in enumerate(s['T']):
                    if t != 0.:
                        ent_s.append(ns); ent_b.append(b0 + i); ent_T.append(t * eps)
                self.s_name.append(s['name']); self.s_chan.append(c['name'])
                ns += 1
        self.ns = ns
        self.flat = np.array(flat); self.offs = np.array(offs)
        self.ent_s, self.ent_b, self.ent_T = np.array(ent_s), np.array(ent_b), np.array(ent_T, float)
        self.fkeys = fkeys
        # variables and formulas
        self.nf = len(fkeys)
        self.f_var = np.array([self.pidx.get(v, -1) if t == 'v' else -1 for t, v in fkeys])
        self.f_const = np.array([self.constvals.get(v, np.nan) if t == 'v' and self.pidx.get(v, -1) < 0 else 1. for t, v in fkeys])
        if np.isnan(self.f_const).any():
            raise RuntimeError('Unresolved constant variable')
        self.formulas = []
        for k, (t, v) in enumerate(fkeys):
            if t != 'f':
                continue
            f = d['formulas'][v]
            ex = f['expr'].replace('^', '**')
            deps = f['deps']
            code = compile(ex, v, 'eval')
            def fun(*a, _c=code, _d=tuple(deps)):
                return eval(_c, {'__builtins__': {}}, dict(zip(_d, a)))
            def dfun(*a, _f=fun):
                # complex-step derivative: exact to machine precision for these rational formulas
                out = []
                for i in range(len(a)):
                    b = [complex(x) for x in a]; b[i] += 1e-30j
                    out.append(_f(*b).imag / 1e-30)
                return out
            cvals = [self.constvals.get(x, np.nan) for x in deps]
            if any(self.pidx.get(x, -1) < 0 and not np.isfinite(c) for x, c in zip(deps, cvals)):
                raise RuntimeError(f"formula {v}: unresolved constant dependency")
            self.formulas.append((k, np.array([self.pidx.get(x, -1) for x in deps]), np.array(cvals), fun, dfun))
        # sample <-> factor sparse map
        fac_s = np.repeat(np.arange(ns), np.diff(np.append(self.offs, len(self.flat))))
        self.fac_s = fac_s
        # non-gamma parameter dependency of each factor, filled on evaluation


    def factors(self, th):
        v = self.f_const.copy()
        m = self.f_var >= 0
        v[m] = th[self.f_var[m]]
        for k, idx, cv, fun, _ in self.formulas:
            a = np.where(idx >= 0, th[np.maximum(idx, 0)], cv)
            v[k] = fun(*a)
        return v
    def sample_prod(self, fv):
        return np.multiply.reduceat(fv[self.flat], self.offs)
    def gammas(self, th):
        return np.where(self.g_param >= 0, th[np.maximum(self.g_param, 0)], self.g_const)
    def nu_tilde(self, th):
        """Expected counts without gamma, and the per-entry yields."""
        p = self.sample_prod(self.factors(th))
        w = self.ent_T * p[self.ent_s]
        return np.bincount(self.ent_b, weights=w, minlength=self.nb), w
    def nu(self, th):
        return self.nu_tilde(th)[0] * self.gammas(th)

    def _dlogp(self, th, fv):
        """Sparse d log p_s / d theta_j for non-gamma j as (s, j, v) triplets, summed on assembly."""
        S, Jn, V = [], [], []
        # direct variables
        m = (self.f_var[self.flat] >= 0)
        fac = self.flat[m]; s = self.fac_s[m]
        S.append(s); Jn.append(self.ngpos[self.f_var[fac]]); V.append(1. / fv[fac])
        # formulas
        fpos = {k: (idx, cv, dfun) for k, idx, cv, _, dfun in self.formulas}
        for pos in np.where(self.f_var[self.flat] < 0)[0]:
            k = self.flat[pos]
            if k not in fpos:
                continue
            idx, cv, dfun = fpos[k]
            a = np.where(idx >= 0, th[np.maximum(idx, 0)], cv)
            dv = dfun(*a)
            for i, dd in zip(idx, dv):
                if i >= 0:
                    S.append(np.array([self.fac_s[pos]])); Jn.append(np.array([self.ngpos[i]])); V.append(np.array([dd / fv[k]]))
        return np.concatenate(S), np.concatenate(Jn), np.concatenate(V)
    def jac_ng(self, th):
        """d nu_tilde / d theta_ng (gamma excluded) as a dense bins x n_ng matrix."""
        fv = self.factors(th); p = self.sample_prod(fv)
        S, Jn, V = self._dlogp(th, fv)
        import scipy.sparse as sps
        L = sps.csr_matrix((V, (S, Jn)), shape=(self.ns, len(self.ng)))
        Y = sps.csr_matrix((self.ent_T * p[self.ent_s], (self.ent_b, self.ent_s)), shape=(self.nb, self.ns))
        return (Y @ L).toarray()


def check_against_roofit(model: WorkspaceModel) -> float:
    """Largest relative difference between model and RooFit bin expectations at the dump's reference points."""
    worst = 0.0
    for ref in model.d["refs"]:
        theta = model.theta_fit.copy()
        for name, value in ref["theta"].items():
            theta[model.pidx[name]] = value
        roofit = np.concatenate([np.asarray(ref["nu"][c]) for c in model.chan_names])
        difference = np.abs(model.nu(theta) - roofit) / np.maximum(np.abs(roofit), 1e-9)
        if not np.isfinite(difference).all():
            raise SystemExit("workspace model or RooFit expectation is not finite at a reference point")
        worst = max(worst, float(difference.max()))
    if worst > ROOFIT_TOLERANCE:
        raise SystemExit(f"workspace model differs from RooFit by {worst:.2e} (relative) at a reference point")
    return worst

def dump(ws_path: str, fit_path: str, out: str) -> None:
    """Write the workspace structure, observed counts, fit result and RooFit reference expectations to `out`."""
    import ROOT
    ROOT.gROOT.SetBatch(True)
    ROOT.RooMsgService.instance().setGlobalKillBelow(ROOT.RooFit.ERROR)
    wf, rf = ROOT.TFile.Open(ws_path), ROOT.TFile.Open(fit_path)
    ws = wf.Get('combined')
    fr = [rf.Get(k.GetName()) for k in rf.GetListOfKeys() if k.GetClassName() == 'RooFitResult'][0]
    mc = ws.obj('ModelConfig'); pdf, data = mc.GetPdf(), ws.data('obsData')
    cats = [str(n) for n, _ in pdf.indexCat()]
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
    rng = random.Random(12345)
    for k in range(2):
        set_fit(); th = {}
        for nm, v, e in zip(fit['names'], fit['val'], fit['err']):
            nv = v + rng.gauss(0, 1) * e * 1.5
            q = params.find(nm)
            nv = min(max(nv, q.getMin()), q.getMax())
            q.setVal(nv); th[nm] = nv
        refs.append(dict(tag=f'random{k}', theta=th, nu=evaluate_sum()))
    set_fit()
    pickle.dump(dict(channels=channels, formulas=formulas, constraints=constraints, params=pinfo, fit=fit, refs=refs),
                open(out, 'wb'), protocol=4)
    print('dumped', len(channels), 'channels', sum(len(c['edges']) - 1 for c in channels), 'bins', flush=True)


if __name__ == "__main__":
    if len(sys.argv) != 4:
        raise SystemExit(__doc__)
    dump(*sys.argv[1:4])
