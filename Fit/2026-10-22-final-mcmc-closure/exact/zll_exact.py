#!/usr/bin/env python3
"""Exact standalone Zll MC->MC closure fits for the final-model candidates.

Uses the serialized exact TREx workspaces (Sherpa model + existing charm C×V,
SFb/SFc fixed at the generator truth, i.e. oracle-conditioned like the TREx
references). The floating-parameter set is copied from the TREx RooFitResult.

Variants:
  M0        existing model (regression check against the TREx fit)
  B         + bCV65 (Zll_BottomCV65_PowhegLogit, N(0,1))
  BG<w>     + bCV65 + log SFl65 ~ N(0, w)
  BF        + bCV65 with SFl65 fixed at 1 (diagnostic extreme)

Usage: python exact/zll_exact.py --generators Powheg,MadGraph --variants M0,B,BG0.2
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import ROOT

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'tools'))
sys.path.insert(0, str(HERE.parents[1] / '2026-10-20-causal-integration/combined'))
import zcommon as zc  # noqa: E402
import zmods  # noqa: E402
import roo_joint_exact_stress as rj  # noqa: E402

OUT = HERE / 'zll_standalone'
SFL = [f'SFl_pcbt{wp}_{lo}_{hi}' for wp in zc.WPS for lo, hi in zc.PT_BINS]


def eff_and_error(T, B, gen, flav, low, high, regions):
    num = den = num2 = den2 = 0.0
    sel = {id(r) for r in regions}
    for r in zc.oracle.REGIONS:
        v = T[(gen, flav, low, high, r)][0].sum() + B[(flav, low, high, r)][0].sum()
        w2 = T[(gen, flav, low, high, r)][1].sum() + B[(flav, low, high, r)][1].sum()
        den += v; den2 += w2
        if id(r) in sel:
            num += v; num2 += w2
    e = num / den
    var = ((1 - e) ** 2 * num2 + e ** 2 * (den2 - num2)) / den ** 2
    return e, np.sqrt(max(var, 0.0))


def truth_with_error(T, B, gen, name):
    f, rest = name[2], name.split('_pcbt')[1]
    wp, lo, hi = rest.split('_')
    regs = zc.interval_regions(wp)
    eg, sg = eff_and_error(T, B, gen, f, int(lo), int(hi), regs)
    es, ss = eff_and_error(T, B, 'Sherpa', f, int(lo), int(hi), regs)
    sf = eg / es
    return sf, sf * np.hypot(sg / eg, ss / es)


def run(gen, variant, T, B, strategy):
    ws_path, fr_path = zc.exact_paths(gen)
    model = rj.open_model(f'zll_{gen}', ws_path)
    frf = ROOT.TFile.Open(str(fr_path))
    trex = [k.ReadObj() for k in frf.GetListOfKeys() if k.GetClassName() == 'RooFitResult'][0]
    ws = model['ws']
    floating = {trex.floatParsFinal().at(i).GetName() for i in range(trex.floatParsFinal().getSize())}
    # Start from the TREx reference start point: all fit parameters at their initial values.
    for coll in (trex.floatParsInit(), trex.constPars()):
        for i in range(coll.getSize()):
            p = coll.at(i)
            v = ws.var(p.GetName())
            if not v:
                raise RuntimeError(f'{p.GetName()} missing from workspace')
            v.setVal(p.getVal())
    obs = rj.observable_names(model)
    globs = set(rj.vars_by_name(model['mc'].GetGlobalObservables()))
    for v in ws.allVars():
        n = v.GetName()
        if n in obs or n in globs:
            continue
        v.setConstant(n not in floating)
    keep = []
    pdf = model['pdf']
    extra_cons = []
    beta = None
    audit = []
    if variant != 'M0':
        rel = zmods.bcv65_relative(T, B, 'Powheg')
        pdf, beta, cons, k = zmods.apply_bcv65(ws, pdf, rel)
        keep += k; extra_cons.append(cons)
        audit = zmods.audit_bcv65(ws, pdf, beta, rel, T, B, 'Powheg')
        worst = max(abs(r['rel_dev_from_nominal']) for r in audit)
        mism = max(r.get('max_endpoint_ratio_mismatch', 0) for r in audit)
        if worst > 1e-12 or mism > 1e-12 or min(r['min_cell'] for r in audit) <= 0:
            raise RuntimeError(f'bCV65 audit failed: parent {worst}, endpoint {mism}')
        beta.setVal(0.0)
    if variant.startswith('BG'):
        width = float(variant[2:])
        cons, k = zmods.sfl65_log_constraints({n: ws.var(n) for n in SFL}, width)
        keep += k; extra_cons += cons
    if variant == 'BF':
        for lo, hi in zc.PT_BINS:
            v = ws.var(f'SFl_pcbt65_{lo}_{hi}'); v.setVal(1.0); v.setConstant(True)
    model['joint_pdf'] = pdf
    constraints, _ = rj.build_constraints(model)
    for c in extra_cons:
        constraints.add(c)
    nll = rj.make_nll(model, model['obsdata'])
    m = ROOT.RooMinimizer(nll)
    m.setPrintLevel(-1); m.setStrategy(strategy); m.setMaxFunctionCalls(500000); m.optimizeConst(2)
    status = int(m.minimize('Minuit2', 'migrad'))
    hesse = int(m.hesse())
    fr = m.save(f'zll_{gen}_{variant}', '')
    outdir = OUT / f'{gen}_{variant}'
    outdir.mkdir(parents=True, exist_ok=True)
    rf = ROOT.TFile.Open(str(outdir / 'RooFitResult.root'), 'RECREATE'); fr.Write('RooFitResult'); rf.Close()
    if audit:
        pd.DataFrame(audit).to_csv(outdir / 'BCV65_WORKSPACE_AUDIT.csv', index=False)
    fp = fr.floatParsFinal()
    names = [fp.at(i).GetName() for i in range(fp.getSize())]
    at_limit = [n for n in names if abs(fp.find(n).getVal() - fp.find(n).getMin()) < 1e-3 * (1 + abs(fp.find(n).getMin()))
                or abs(fp.find(n).getVal() - fp.find(n).getMax()) < 1e-3 * (1 + abs(fp.find(n).getMax()))]
    rows = []
    for n in SFL:
        t, te = truth_with_error(T, B, gen, n)
        p = fp.find(n)
        if p:
            v, e = p.getVal(), p.getError()
        else:
            v, e = ws.var(n).getVal(), 0.0
        ref = trex.floatParsFinal().find(n)
        rows.append({'generator': gen, 'variant': variant, 'parameter': n, 'value': v, 'error': e,
                     'truth': t, 'truth_error': te,
                     'pull_fit': (v - t) / e if e > 0 else np.nan,
                     'pull_independent': (v - t) / np.hypot(e, te),
                     'abs_dev_if_fixed': (v - t) if e == 0 else np.nan,
                     'trex_value': ref.getVal() if ref else np.nan, 'trex_error': ref.getError() if ref else np.nan})
    df = pd.DataFrame(rows)
    df.to_csv(outdir / 'SFL_COORDINATES.csv', index=False)
    nuis = {}
    for n in ('alpha_Zll_CharmCV_PowhegLogit', zmods.BETA_B65):
        p = fp.find(n)
        if p:
            nuis[n] = (p.getVal(), p.getError())
            idx = names.index(n)
            corr = [abs(fr.correlation(n, s)) for s in SFL if fp.find(s)]
            nuis[n + '_maxcorrSFl'] = max(corr)
    sfl_rows = df[df.error > 0]
    rms = lambda x: float(np.sqrt(np.mean(np.square(x))))  # noqa: E731
    normal = sfl_rows[~sfl_rows.parameter.str.startswith('SFl_pcbt65')]
    l65 = sfl_rows[sfl_rows.parameter.str.startswith('SFl_pcbt65')]
    summary = {'generator': gen, 'variant': variant, 'status': status, 'hesse': hesse, 'covQual': fr.covQual(),
               'edm': fr.edm(), 'minNll': fr.minNll(), 'n_at_limit': len(at_limit), 'at_limit': ';'.join(at_limit),
               'rms_l_normal16_fit': rms(normal.pull_fit), 'rms_l_normal16_indep': rms(normal.pull_independent),
               'rms_l65_fit': rms(l65.pull_fit) if len(l65) else np.nan,
               'rms_l65_indep': rms(l65.pull_independent) if len(l65) else np.nan,
               'worst_l_fit': sfl_rows.pull_fit.iloc[sfl_rows.pull_fit.abs().argmax()],
               'worst_l_param': sfl_rows.parameter.iloc[sfl_rows.pull_fit.abs().argmax()],
               'max_abs_trex_diff_M0': float(np.nanmax(np.abs(df.value - df.trex_value))) if variant == 'M0' else np.nan}
    for k, v in nuis.items():
        summary[k] = f'{v[0]:+.4f}±{v[1]:.4f}' if isinstance(v, tuple) else v
    pd.DataFrame([summary]).to_csv(outdir / 'SUMMARY.csv', index=False)
    print(summary, flush=True)
    model['file'].Close(); frf.Close()
    return summary


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--generators', default='Powheg,MadGraph')
    ap.add_argument('--variants', default='M0,B,BG0.2')
    ap.add_argument('--strategy', type=int, default=1)
    a = ap.parse_args()
    ROOT.gErrorIgnoreLevel = ROOT.kWarning
    ROOT.RooMsgService.instance().setGlobalKillBelow(ROOT.RooFit.WARNING)
    T, B = zc.load_templates()
    for gen in a.generators.split(','):
        for var in a.variants.split(','):
            run(gen, var, T, B, a.strategy)


if __name__ == '__main__':
    main()
