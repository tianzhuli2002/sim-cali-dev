#!/usr/bin/env python3
"""Pre-fit RooFitResult of a TREx workspace (floating parameters at their initial values), so that extract_ws.py can
dump a workspace that has no TREx fit yet. Usage: mk_ref.py WS.root OUT.root"""
import sys
import ROOT
ROOT.gROOT.SetBatch(True)
wf = ROOT.TFile.Open(sys.argv[1]); ws = wf.Get('combined'); mc = ws.obj('ModelConfig')
ws.loadSnapshot('InitialStateModelGlob'); ws.loadSnapshot('InitialStateModelNuis')
pars = mc.GetPdf().getParameters(ws.data('obsData'))
fl = ROOT.RooArgList()
for p in pars:
    if not p.isConstant():
        if p.getError() <= 0:
            p.setError(0.05)
        fl.add(p)
r = ROOT.RooFitResult.prefitResult(fl)
fo = ROOT.TFile(sys.argv[2], 'RECREATE'); r.Write('prefit'); fo.Close()
print('floating', fl.getSize())
