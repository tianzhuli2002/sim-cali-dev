"""Evaluate actual preserved TREx RooFit NLL, including workspace constraints.

This historical ttbar workspace is not the final combined oracle. A fixed
parameter scan validates direct access to its full likelihood without replacing
it with a quadratic surrogate.
"""
import json
import math
from pathlib import Path
import ROOT
ROOT.RooMsgService.instance().setGlobalKillBelow(ROOT.RooFit.WARNING)
JOB='SIM_CAL_GN2v01_PCBT_HyPER_ttbar_herwig_pythia_alt'
BASE=Path('ttbar/fits/trex')/JOB
path=BASE/'RooStats'/f'{JOB}_combined_{JOB}_model.root'
f=ROOT.TFile.Open(str(path))
if not f or f.IsZombie(): raise RuntimeError(str(path))
w=f.Get('combined')
mc=w.obj('ModelConfig'); pdf=mc.GetPdf(); data=w.data('obsData')
if not pdf or not data: raise RuntimeError('Missing model or obsData')
section=None; loaded={}; missing=[]
for line in (BASE/'Fits'/f'{JOB}.txt').read_text().splitlines():
 s=line.strip()
 if s in ('NUISANCE_PARAMETERS','CORRELATION_MATRIX','NLL'): section=s; continue
 fields=s.split()
 if section=='NUISANCE_PARAMETERS' and len(fields)==4:
  name=fields[0]; v=w.var(name)
  if not v: missing.append(name); continue
  value=float(fields[1])
  if not v.getMin()<=value<=v.getMax(): raise ValueError((name,value,v.getMin(),v.getMax()))
  v.setVal(value); loaded[name]=(value,float(fields[2]))
if missing: raise RuntimeError(f'Fit parameters missing in workspace: {missing}')
nll=pdf.createNLL(data,ROOT.RooFit.Constrain(mc.GetNuisanceParameters()),ROOT.RooFit.GlobalObservables(mc.GetGlobalObservables()),ROOT.RooFit.Offset(True))
reference=float(nll.getVal())
name='SFc_pcbt65_60_140'
if name not in loaded: raise KeyError(name)
v=w.var(name); centre,sigma=loaded[name]
rows=[]
for z in (-2,-1,0,1,2):
 value=centre+z*sigma
 if not v.getMin()<=value<=v.getMax(): raise ValueError((name,value))
 v.setVal(value); delta=2*(float(nll.getVal())-reference)
 if not math.isfinite(delta): raise RuntimeError((z,delta))
 rows.append(dict(shift_sigma=z,value=value,twice_delta_nll=delta))
 print(rows[-1],flush=True)
v.setVal(centre)
result=dict(workspace=str(path),dataset='obsData',loaded_fit_parameters=len(loaded),scan_parameter=name,scan_scope='all other parameters fixed at historical fitted values',scan=rows)
Path('2026-11-03-takeover/results/WORKSPACE_NLL_SCAN.json').write_text(json.dumps(result,indent=2))
