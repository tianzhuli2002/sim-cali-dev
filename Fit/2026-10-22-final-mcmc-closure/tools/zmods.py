"""Exact RooFit implementations of the final Zll model additions.

bCV65  `Zll_BottomCV65_PowhegLogit`: one N(0,1) coefficient beta that moves the
       Sherpa Z+jets truth-b child x SV distribution inside each b x pT x 65-0
       (HIER3) parent to the Powheg+Pythia8 shape, preserving the parent total.
       Implemented as  shapes -> shapes * (1 + beta * r_bin)  with
       r_bin = (Ns p_src - Ns p_sh)_bin / (Sherpa + common backgrounds)_bin,
       i.e. piecewise-linear (code-0) interpolation, matching the rate-linear
       treatment of the existing charm C×V mode.
SFl65 log-Gaussian: log SFl_pcbt65_<pt> ~ N(0, width) for each pT bin.
"""
from __future__ import annotations

import math

import numpy as np
import ROOT

import zcommon as zc

BETA_B65 = 'alpha_Zll_BottomCV65_PowhegLogit'


def bcv65_relative(T, B, src='Powheg'):
    """{(channel, sample): r[3]} for the b HIER3 children, parent-preserving at gamma=1."""
    rel = {}
    for low, high in zc.PT_BINS:
        vs = np.concatenate([T[('Sherpa', 'b', low, high, r)][0] for r in zc.HIER3])
        vp = np.concatenate([T[(src, 'b', low, high, r)][0] for r in zc.HIER3])
        if vs.sum() <= 0 or vp.sum() <= 0:
            raise RuntimeError(f'non-positive b HIER3 parent {low}-{high}')
        delta = vs.sum() * vp / vp.sum() - vs
        if abs(delta.sum()) > 1e-9 * vs.sum():
            raise RuntimeError('parent not preserved')
        for i, r in enumerate(zc.HIER3):
            nom = T[('Sherpa', 'b', low, high, r)][0] + B[('b', low, high, r)][0]
            d = delta[i * 3:(i + 1) * 3]
            if np.any(nom <= 0):
                raise RuntimeError(f'non-positive b HIER3 nominal {r.child} {low}-{high}: {nom}')
            rel[(zc.channel(r, low, high), zc.cva.sample_name(r, 'b', low, high))] = d / nom
    return rel


def apply_bcv65(ws, pdf, rel, beta_range=3.0):
    """Return (customized pdf, beta, keepalive). Fails if a target node is missing."""
    beta = ROOT.RooRealVar(BETA_B65, BETA_B65, 0.0, -beta_range, beta_range)
    cust = ROOT.RooCustomizer(pdf, 'bcv65')
    keep = [beta, cust]
    for (ch, sample), r in rel.items():
        if np.min(1.0 - beta_range * np.abs(r)) <= 0:
            raise RuntimeError(f'{ch}/{sample}: beta range would produce negative yields')
        node = ws.function(f'{sample}_{ch}_shapes')
        obs = ws.var(f'obs_x_{ch}')
        if not node or not obs:
            raise RuntimeError(f'missing shapes/obs for {ch}/{sample}')
        nb = obs.getBins()
        if nb != len(r):
            raise RuntimeError(f'{ch}: {nb} bins vs {len(r)}')
        edges = [obs.getBinning().binLow(i) for i in range(nb)] + [obs.getMax()]
        h = ROOT.TH1D(f'r_{sample}', '', nb, np.array(edges, dtype='d'))
        h.SetDirectory(0)
        for i in range(nb):
            h.SetBinContent(i + 1, float(r[i]))
        dh = ROOT.RooDataHist(f'r_dh_{sample}', '', ROOT.RooArgList(obs), h)
        hf = ROOT.RooHistFunc(f'r_hf_{sample}', '', ROOT.RooArgSet(obs), dh, 0)
        fac = ROOT.RooFormulaVar(f'fac_{sample}', '1+@0*@1', ROOT.RooArgList(beta, hf))
        prod = ROOT.RooProduct(f'{node.GetName()}_bcv65', '', ROOT.RooArgList(node, fac))
        cust.replaceArg(node, prod)
        keep += [h, dh, hf, fac, prod]
    new = cust.build()
    if not new or not new.dependsOn(beta):
        raise RuntimeError('bCV65 customization failed')
    mean = ROOT.RooConstVar(f'{BETA_B65}_mean', '', 0.0)
    sigma = ROOT.RooConstVar(f'{BETA_B65}_sigma', '', 1.0)
    cons = ROOT.RooGaussian(f'{BETA_B65}Constraint', 'unit Gaussian on Powheg-derived b HIER3 C×V', beta, mean, sigma)
    keep += [mean, sigma, cons, new]
    return new, beta, cons, keep


def sfl65_log_constraints(sf_by_name, width):
    """Gaussian constraints on log SFl_pcbt65_<pt> with the given width; returns (constraints, keepalive)."""
    cons, keep = [], []
    for low, high in zc.PT_BINS:
        name = f'SFl_pcbt65_{low}_{high}'
        v = sf_by_name[name]
        lg = ROOT.RooFormulaVar(f'log_{name}', 'log(@0)', ROOT.RooArgList(v))
        mean = ROOT.RooConstVar(f'{name}_logmean', '', 0.0)
        sig = ROOT.RooConstVar(f'{name}_logsigma', '', float(width))
        g = ROOT.RooGaussian(f'{name}_logConstraint', f'log SFl65 ~ N(0,{width})', lg, mean, sig)
        cons.append(g); keep += [lg, mean, sig, g]
    return cons, keep


def audit_bcv65(ws, pdf, beta, rel, T, B, src='Powheg'):
    """Exact parent preservation and endpoint checks on the customized, serialized model.

    Evaluates each b HIER3 sample (shapes*scaleFactors*binwidth summed over bins)
    at beta in {-1,-0.5,0,0.5,1} with the current (gamma, SF) values.
    """
    rows = []
    comps = pdf.getComponents()
    for low, high in zc.PT_BINS:
        totals = {}
        for bval in (-1.0, -0.5, 0.0, 0.5, 1.0):
            beta.setVal(bval)
            tot = 0.0
            per = []
            for r in zc.HIER3:
                ch = zc.channel(r, low, high)
                sample = zc.cva.sample_name(r, 'b', low, high)
                node = comps.find(f'{sample}_{ch}_shapes_bcv65')
                sc = ws.function(f'{sample}_{ch}_scaleFactors')
                obs = ws.var(f'obs_x_{ch}')
                if not node:
                    raise RuntimeError(f'customized node missing for {sample}')
                y = []
                for b in range(obs.getBins()):
                    obs.setBin(b)
                    y.append(node.getVal() * sc.getVal() * obs.getBinning().binWidth(b))
                per.append(np.array(y)); tot += sum(y)
            totals[bval] = (tot, np.concatenate(per))
        beta.setVal(0.0)
        t0 = totals[0.0][0]
        for bval, (t, cells) in totals.items():
            rows.append({'pt': f'{low}_{high}', 'beta': bval, 'parent_sum': t,
                         'rel_dev_from_nominal': (t - t0) / t0, 'min_cell': float(cells.min())})
        # endpoint shape check at beta=1 (gamma/SF factors common within a sample)
        vs = np.concatenate([T[('Sherpa', 'b', low, high, r)][0] + B[('b', low, high, r)][0] for r in zc.HIER3])
        vp = np.concatenate([T[(src, 'b', low, high, r)][0] for r in zc.HIER3])
        vsh = np.concatenate([T[('Sherpa', 'b', low, high, r)][0] for r in zc.HIER3])
        target = vs + (vsh.sum() * vp / vp.sum() - vsh)
        ratio_model = totals[1.0][1] / totals[0.0][1]
        ratio_target = target / vs
        rows[-1]['max_endpoint_ratio_mismatch'] = float(np.max(np.abs(ratio_model - ratio_target)))
    return rows
