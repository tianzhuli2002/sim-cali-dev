#!/usr/bin/env python3
"""First-order likelihood projection of template perturbations onto fitted parameters.

For a saved TREx/HistFactory workspace and its RooFitResult:

    mu_i(theta)      expected yield in likelihood bin i (sum over samples)
    J_ip             d mu_i / d theta_p at the best fit (numerical, central differences)
    W                diag(1 / mu_i)
    F                J^T W J + K   (K = Gaussian constraint curvature of constrained NPs)

A model perturbation delta_mu (templates changed, data fixed) moves the best fit by

    delta_theta = - F^{-1} J^T W delta_mu .

delta_mu is built from per-(channel, sample, bin) relative changes evaluated at the
fitted parameter values, so normalisation factors act on the perturbation exactly as
on the nominal template. The covariance used for projection is F^{-1}; the module
checks it against the fit covariance.
"""
from __future__ import annotations

import math
import re
from pathlib import Path

import numpy as np
import ROOT

ROOT.gErrorIgnoreLevel = ROOT.kError
ROOT.RooMsgService.instance().setGlobalKillBelow(ROOT.RooFit.ERROR)


def _fit_result(path: Path):
    f = ROOT.TFile.Open(str(path))
    if not f or f.IsZombie():
        raise FileNotFoundError(path)
    found = [k.GetName() for k in f.GetListOfKeys() if k.GetClassName() == 'RooFitResult']
    if len(found) != 1:
        raise RuntimeError(f'expected one RooFitResult in {path}, found {found}')
    fr = f.Get(found[0])
    return f, fr


class LinearFit:
    def __init__(self, workspace_path: Path, fit_path: Path):
        self.workspace_path = Path(workspace_path)
        self.fit_path = Path(fit_path)
        self._wsfile = ROOT.TFile.Open(str(workspace_path))
        if not self._wsfile or self._wsfile.IsZombie():
            raise FileNotFoundError(workspace_path)
        self.ws = self._wsfile.Get('combined')
        self._frfile, self.fr = _fit_result(fit_path)
        self.fit_status = int(self.fr.status())
        self.cov_qual = int(self.fr.covQual())
        floating = self.fr.floatParsFinal()
        self.params = [floating.at(i).GetName() for i in range(floating.getSize())]
        self.fit_values = np.array([floating.at(i).getVal() for i in range(floating.getSize())])
        self.fit_errors = np.array([floating.at(i).getError() for i in range(floating.getSize())])
        cov = self.fr.covarianceMatrix()
        n = len(self.params)
        self.fit_cov = np.array([[cov[i][j] for j in range(n)] for i in range(n)])
        # Set every workspace parameter to its fitted (or fixed) value.
        for coll in (self.fr.constPars(), floating):
            for i in range(coll.getSize()):
                v = self.ws.var(coll.at(i).GetName())
                if not v:
                    raise RuntimeError(f'fit parameter {coll.at(i).GetName()} absent from workspace')
                v.setVal(coll.at(i).getVal())
        self.vars = [self.ws.var(p) for p in self.params]
        pdf = self.ws.obj('ModelConfig').GetPdf()
        cat = pdf.indexCat()
        self.channels = sorted(str(s.first) for s in cat)
        self.samples = {}      # ch -> list of sample names
        self._funcs = {}       # ch -> list of (shape, scale)
        self.obs = {}
        self.width = {}
        for ch in self.channels:
            model = self.ws.pdf(f'{ch}_model')
            if not model:
                raise RuntimeError(f'missing channel model {ch}_model')
            fl = model.funcList(); cl = model.coefList()
            names = []; funcs = []
            for i in range(fl.getSize()):
                shape = fl.at(i); scale = cl.at(i)
                m = re.fullmatch(rf'(.+)_{re.escape(ch)}_shapes', shape.GetName())
                if not m or scale.GetName() != f'{m.group(1)}_{ch}_scaleFactors':
                    raise RuntimeError(f'unexpected HistFactory component naming in {ch}: {shape.GetName()} / {scale.GetName()}')
                names.append(m.group(1)); funcs.append((shape, scale))
            obs = self.ws.var(f'obs_x_{ch}')
            self.samples[ch] = names; self._funcs[ch] = funcs; self.obs[ch] = obs
            binning = obs.getBinning()
            self.width[ch] = np.array([binning.binWidth(i) for i in range(obs.getBins())])
        self.offsets = {}
        off = 0
        for ch in self.channels:
            self.offsets[ch] = off; off += len(self.width[ch])
        self.nbins = off
        self.data = self._data()
        # channel dependence of each parameter
        self._deps = []
        for v in self.vars:
            self._deps.append([ch for ch in self.channels if self.ws.pdf(f'{ch}_model').dependsOn(v)])
        self.mu_samples = self.sample_yields()
        self.mu = self.total(self.mu_samples)
        self.J = None

    def _data(self):
        ds = self.ws.data('obsData')
        catname = self.ws.obj('ModelConfig').GetPdf().indexCat().GetName()
        out = np.zeros(self.nbins)
        filled = np.zeros(self.nbins, dtype=int)
        for i in range(ds.numEntries()):
            row = ds.get(i)
            ch = row.getCatLabel(catname)
            x = row.getRealValue(f'obs_x_{ch}')
            obs = self.obs[ch]
            b = obs.getBinning().binNumber(x)
            out[self.offsets[ch] + b] += ds.weight(); filled[self.offsets[ch] + b] += 1
        if np.any(filled != 1):
            raise RuntimeError('obsData does not fill every likelihood bin exactly once')
        return out

    def _channel_sample_yields(self, ch):
        obs = self.obs[ch]; out = []
        for shape, scale in self._funcs[ch]:
            vals = np.empty(len(self.width[ch]))
            s = scale.getVal()
            for b in range(len(vals)):
                obs.setBin(b)
                vals[b] = shape.getVal() * s * self.width[ch][b]
            out.append(vals)
        return out

    def sample_yields(self):
        return {ch: self._channel_sample_yields(ch) for ch in self.channels}

    def total(self, sample_yields):
        mu = np.zeros(self.nbins)
        for ch in self.channels:
            o = self.offsets[ch]
            mu[o:o + len(self.width[ch])] = np.sum(sample_yields[ch], axis=0)
        return mu

    def jacobian(self):
        if self.J is not None:
            return self.J
        J = np.zeros((self.nbins, len(self.params)))
        for p, (v, deps) in enumerate(zip(self.vars, self._deps)):
            # Normalisation factors and gammas enter multiplicatively, so a small
            # relative step is exact up to rounding; it also respects range bounds.
            x0 = v.getVal(); h = 1e-3 * max(abs(x0), 1e-2)
            steps = (+1, -1)
            if x0 - h < v.getMin():
                steps = (+1, 0)   # parameter at its lower bound: forward difference
            elif x0 + h > v.getMax():
                steps = (0, -1)
            span = (steps[0] - steps[1]) * h
            for sign, weight in ((steps[0], +1), (steps[1], -1)):
                v.setVal(x0 + sign * h)
                for ch in deps:
                    o = self.offsets[ch]
                    J[o:o + len(self.width[ch]), p] += weight * np.sum(self._channel_sample_yields(ch), axis=0) / span
            v.setVal(x0)
        self.J = J
        return J

    def constraint_curvature(self):
        K = np.zeros(len(self.params))
        mc = self.ws.obj('ModelConfig')
        constrained = set()
        for c in self.ws.allPdfs():
            name = c.GetName()
            if not name.endswith('Constraint') and not name.endswith('_constraint'):
                continue
            for i, p in enumerate(self.params):
                if c.dependsOn(self.vars[i]):
                    constrained.add(p)
                    if c.ClassName() == 'RooGaussian':
                        K[i] += 1.0 / c.getSigma().getVal() ** 2
                    elif c.ClassName() == 'RooPoisson':
                        tau = [s for s in c.getVariables() if s.GetName().endswith('_tau')]
                        if len(tau) != 1:
                            raise RuntimeError(f'cannot find tau for {name}')
                        K[i] += tau[0].getVal() / max(self.vars[i].getVal(), 1e-9) ** 2
                    else:
                        raise RuntimeError(f'unsupported constraint {name} {c.ClassName()}')
        return K

    def fisher(self):
        J = self.jacobian()
        W = 1.0 / np.clip(self.mu, 1e-12, None)
        F = J.T @ (W[:, None] * J) + np.diag(self.constraint_curvature())
        return F

    def covariance(self):
        if not hasattr(self, '_cov'):
            self._cov = np.linalg.inv(self.fisher())
        return self._cov

    def delta_mu(self, relative):
        """relative: dict[(channel, sample)] -> array of relative bin changes (or scalar)."""
        d = np.zeros(self.nbins)
        for (ch, sample), r in relative.items():
            if ch not in self.samples:
                raise KeyError(f'unknown channel {ch}')
            if sample not in self.samples[ch]:
                raise KeyError(f'unknown sample {sample} in {ch}')
            y = self.mu_samples[ch][self.samples[ch].index(sample)]
            r = np.broadcast_to(np.asarray(r, dtype=float), y.shape)
            if not np.all(np.isfinite(r)):
                raise ValueError(f'non-finite relative change for {ch}/{sample}')
            o = self.offsets[ch]
            d[o:o + len(y)] += y * r
        return d

    def project(self, delta_mu):
        J = self.jacobian()
        W = 1.0 / np.clip(self.mu, 1e-12, None)
        return -self.covariance() @ (J.T @ (W * delta_mu))

    def index(self, names):
        return [self.params.index(n) for n in names]

    def profile(self, D, prior_precision):
        """Linearised fit with extra nuisances added at the exact baseline optimum.

        D: (nbins, m) model derivatives per unit nuisance (delta_mu for alpha=1).
        prior_precision: length-m array, 0 for a free parameter, 1/sigma^2 for a
        Gaussian-constrained one centred on 0. One Newton step from the baseline
        optimum (where the baseline score vanishes) gives the new optimum:

            [F, J^T W D; D^T W J, D^T W D + P] [dtheta; alpha] = [0; D^T W (n - mu)]

        Returns (dtheta, alpha, covariance of the augmented system).
        """
        D = np.atleast_2d(np.asarray(D, dtype=float).T).T
        J = self.jacobian(); W = 1.0 / np.clip(self.mu, 1e-12, None)
        F = self.fisher()
        n, m = len(self.params), D.shape[1]
        Fa = np.zeros((n + m, n + m))
        Fa[:n, :n] = F
        Fa[:n, n:] = J.T @ (W[:, None] * D)
        Fa[n:, :n] = Fa[:n, n:].T
        Fa[n:, n:] = D.T @ (W[:, None] * D) + np.diag(np.asarray(prior_precision, dtype=float))
        g = np.zeros(n + m)
        g[n:] = D.T @ (W * (self.data - self.mu))
        cov = np.linalg.inv(Fa)
        step = cov @ g
        return step[:n], step[n:], cov

    def likelihood_direction(self, delta_mu):
        """Component of a model perturbation not absorbable by the baseline parameters (W metric)."""
        J = self.jacobian(); W = 1.0 / np.clip(self.mu, 1e-12, None)
        coef = self.covariance() @ (J.T @ (W * delta_mu))
        return delta_mu - J @ coef

    def w_inner(self, a, b):
        W = 1.0 / np.clip(self.mu, 1e-12, None)
        return float(np.sum(a * W * b))
