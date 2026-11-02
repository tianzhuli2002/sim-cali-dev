#!/usr/bin/env python3
"""Exact ttbar standalone closure fits for the physical W-response mode survivors.

The mode is applied in RooFit to the serialized BNF3 workspace: every affected
W-probe sample's scaleFactors node is multiplied by (1 + theta * r_sample), with
r_sample the same total-preserving relative change used by the projector
(ttbar/w_residual_space.py). theta is a free parameter (no prior), as screened.
The floating set is copied from the TREx RooFitResult; data = workspace obsData.

Usage: python exact/ttbar_mode_exact.py --generator herwig --mode B
       (mode M0 = regression check without any new parameter)
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import ROOT

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'ttbar'))
sys.path.insert(0, str(HERE.parents[1] / '2026-10-20-causal-integration/combined'))
import w_residual_space as wr  # noqa: E402
import roo_joint_exact_stress as rj  # noqa: E402

OUT = HERE / 'ttbar_modes'


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--generator', choices=('herwig', 'sherpa'), required=True)
    ap.add_argument('--mode', choices=('M0', 'A', 'B'), required=True)
    a = ap.parse_args()
    ROOT.gErrorIgnoreLevel = ROOT.kWarning
    ROOT.RooMsgService.instance().setGlobalKillBelow(ROOT.RooFit.WARNING)
    L = wr.baselines()[a.generator]
    ws = L.ws
    mc = ws.obj('ModelConfig')
    pdf = mc.GetPdf()
    keep = []
    theta = None
    rel = {}
    if a.mode == 'A':
        rel, _ = wr.mode_A_relative(L)
    elif a.mode == 'B':
        src = wr.source_table({'herwig': 'Herwig', 'sherpa': 'Sherpa'}[a.generator])
        rel, _ = wr.mode_B_relative(L, src, 'pair')
    if rel:
        # Largest symmetric range keeping every scaled sample positive (factor >= 0.1).
        rmax = max(abs(float(r)) for r in rel.values())
        span = 0.9 / rmax
        theta = ROOT.RooRealVar(f'theta_W_{a.mode}', '', 0.0, -span, span)
        print(f'theta range +-{span:.3f} (max |r| = {rmax:.3f})', flush=True)
        cust = ROOT.RooCustomizer(pdf, f'mode{a.mode}')
        keep += [theta, cust]
        for (ch, s), r in rel.items():
            node = ws.function(f'{s}_{ch}_scaleFactors')
            if not node:
                raise RuntimeError(f'missing scaleFactors for {ch}/{s}')
            r = float(r)
            if not np.isfinite(r):
                raise RuntimeError(f'{ch}/{s}: invalid relative change {r}')
            fac = ROOT.RooFormulaVar(f'fac_{s}_{ch}', f'1+@0*({r:.17g})', ROOT.RooArgList(theta))
            prod = ROOT.RooProduct(f'{node.GetName()}_mode', '', ROOT.RooArgList(node, fac))
            cust.replaceArg(node, prod)
            keep += [fac, prod]
        pdf = cust.build()
        if not pdf or not pdf.dependsOn(theta):
            raise RuntimeError('customization failed')
        keep.append(pdf)
    # Same floating set as the TREx fit; start at the TREx optimum (theta = 0).
    floating = set(L.params)
    obs = set(rj.vars_by_name(mc.GetObservables()))
    globs = set(rj.vars_by_name(mc.GetGlobalObservables()))
    for v in ws.allVars():
        n = v.GetName()
        if n not in obs and n not in globs:
            v.setConstant(n not in floating)
    model = {'label': f'tt_{a.generator}', 'ws': ws, 'mc': mc, 'pdf': mc.GetPdf(), 'joint_pdf': pdf}
    rj.build_constraints(model)
    nll = rj.make_nll(model, ws.data('obsData'))
    m = ROOT.RooMinimizer(nll)
    m.setPrintLevel(-1); m.setStrategy(1); m.setMaxFunctionCalls(1000000); m.optimizeConst(2)
    status = int(m.minimize('Minuit2', 'migrad'))
    hesse = int(m.hesse())
    fr = m.save(f'tt_{a.generator}_{a.mode}', '')
    outdir = OUT / f'{a.generator}_{a.mode}'
    outdir.mkdir(parents=True, exist_ok=True)
    f = ROOT.TFile.Open(str(outdir / 'RooFitResult.root'), 'RECREATE'); fr.Write('RooFitResult'); f.Close()
    ps = fr.floatParsFinal()
    truth = wr.load_tt()[a.generator]
    rows = []
    for n in wr.SF:
        p = ps.find(n)
        t, te = truth[n]
        rows.append({'parameter': n, 'value': p.getVal(), 'error': p.getError(), 'truth': t, 'truth_error': te,
                     'pull_fit': (p.getVal() - t) / p.getError(),
                     'pull_indep': (p.getVal() - t) / np.hypot(p.getError(), te),
                     'trex_value': L.fit_values[L.params.index(n)], 'trex_error': L.fit_errors[L.params.index(n)]})
    d = pd.DataFrame(rows)
    d.to_csv(outdir / 'SF_COORDINATES.csv', index=False)
    rms = lambda x: float(np.sqrt(np.mean(np.square(x))))  # noqa: E731
    b = d[d.parameter.str.startswith('SFb')]; c = d[d.parameter.str.startswith('SFc')]
    at_limit = [ps.at(i).GetName() for i in range(ps.getSize())
                if not ps.at(i).GetName().startswith('gamma')
                and min(abs(ps.at(i).getVal() - ps.at(i).getMin()), abs(ps.at(i).getVal() - ps.at(i).getMax())) < 1e-3]
    summ = {'generator': a.generator, 'mode': a.mode, 'status': status, 'hesse': hesse, 'covQual': fr.covQual(),
            'edm': fr.edm(), 'sfb_rms_fit': rms(b.pull_fit), 'sfc_rms_fit': rms(c.pull_fit),
            'sfb_rms_indep': rms(b.pull_indep), 'sfc_rms_indep': rms(c.pull_indep),
            'worst_pull_fit': d.pull_fit.iloc[d.pull_fit.abs().argmax()], 'worst_parameter': d.parameter.iloc[d.pull_fit.abs().argmax()],
            'median_err_ratio': float(np.median(d.error / d.trex_error)), 'max_err_ratio': float((d.error / d.trex_error).max()),
            'max_abs_sf_minus_trex_M0': float((d.value - d.trex_value).abs().max()) if a.mode == 'M0' else np.nan,
            'n_at_limit': len(at_limit), 'at_limit': ';'.join(at_limit)}
    if theta is not None:
        p = ps.find(theta.GetName())
        summ['theta'] = p.getVal(); summ['theta_error'] = p.getError(); summ['theta_range'] = theta.getMax()
        corr = [(abs(fr.correlation(theta.GetName(), n)), n) for n in wr.SF]
        summ['max_abs_corr_sf'], summ['max_corr_parameter'] = max(corr)
    pd.DataFrame([summ]).to_csv(outdir / 'SUMMARY.csv', index=False)
    print(summ, flush=True)


if __name__ == '__main__':
    main()
