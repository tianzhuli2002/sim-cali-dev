"""Deterministic unity/non-unity recovery in the actual historical workspace."""
import json
from pathlib import Path
import ROOT
ROOT.RooMsgService.instance().setGlobalKillBelow(ROOT.RooFit.WARNING)
JOB='SIM_CAL_GN2v01_PCBT_HyPER_ttbar_herwig_pythia_alt'
path=Path('ttbar/fits/trex')/JOB/'RooStats'/f'{JOB}_combined_{JOB}_model.root'
f=ROOT.TFile.Open(str(path))
if not f or f.IsZombie(): raise RuntimeError(str(path))
w=f.Get('combined'); mc=w.obj('ModelConfig'); pdf=mc.GetPdf()
observables=mc.GetObservables(); globals=mc.GetGlobalObservables()
parameters=pdf.getParameters(observables)
free=[p for p in parameters if p.InheritsFrom('RooRealVar') and not p.isConstant() and not globals.find(p.GetName())]
original={p.GetName():p.getVal() for p in free}
results=[]
for label in ['unity','moderate']:
 for p in free: p.setVal(1.)
 truth={}
 for p in free:
  name=p.GetName()
  if label=='moderate' and name.startswith(('SFb_','SFc_','SFl_')) and not name.startswith('SFl_pcbt65'):
   shift=.03 if name.startswith('SFb') else .05 if name.startswith('SFc') else .02
   p.setVal(1.+shift*(-1 if '_pcbt85_' in name or '_pcbt70_' in name else 1))
  truth[name]=float(p.getVal())
 # MakeAsimovData also constructs matching auxiliary observations.
 generated_globals=ROOT.RooArgSet()
 data=ROOT.RooStats.AsymptoticCalculator.MakeAsimovData(mc,parameters,generated_globals)
 if not data or data.numEntries()==0: raise RuntimeError('Empty Asimov data')
 for v in generated_globals:
  target=w.var(v.GetName())
  if not target: raise KeyError(v.GetName())
  target.setVal(v.getVal())
 generation_parameter_shift={p.GetName():float(p.getVal()-truth[p.GetName()]) for p in free if abs(p.getVal()-truth[p.GetName()])>1e-10}
 for p in free: p.setVal(1.)
 nll=pdf.createNLL(data,ROOT.RooFit.Constrain(mc.GetNuisanceParameters()),ROOT.RooFit.GlobalObservables(globals),ROOT.RooFit.Offset(True))
 for p in free: p.setVal(truth[p.GetName()])
 truth_nll=float(nll.getVal())
 constraints=[]
 for constraint in w.allPdfs():
  if constraint.ClassName()=='RooMultiVarGaussian':
   constraints.append({'name':constraint.GetName(),'variables':[{ 'name':v.GetName(),'value':float(v.getVal()),'constant':bool(v.isConstant())} for v in constraint.getVariables()]})
 scores={}
 for p in free:
  value=p.getVal(); h=1e-4
  p.setVal(value+h); plus=float(nll.getVal())
  p.setVal(value-h); minus=float(nll.getVal())
  p.setVal(value)
  scores[p.GetName()]=(plus-minus)/(2*h)
 for p in free: p.setVal(1.)
 minimizer=ROOT.RooMinimizer(nll); minimizer.setPrintLevel(-1); minimizer.setStrategy(1)
 minimizer.setEps(.001); minimizer.setMaxFunctionCalls(100000)
 status=int(minimizer.minimize('Minuit2','Migrad')); fit=minimizer.save()
 sf={p.GetName():{'truth':truth[p.GetName()],'fit':float(p.getVal()),'error':float(p.getError())} for p in free if p.GetName().startswith(('SFb_','SFc_','SFl_'))}
 maxerr=max(abs(v['fit']-v['truth']) for v in sf.values())
 rec=dict(multivariate_constraints=constraints,all_parameter_scores_at_truth=scores,truth_nll=truth_nll,fitted_minus_truth_nll=float(nll.getVal())-truth_nll,generation_parameter_shift=generation_parameter_shift,sf_score_at_truth=scores,label=label,status=status,covQual=int(fit.covQual()),edm=float(fit.edm()),entries=data.numEntries(),sumw=data.sumEntries(),max_absolute_sf_error=maxerr,sf=sf)
 results.append(rec)
 Path('2026-11-03-takeover/results/WORKSPACE_NUISANCE_DIAGNOSIS.json').write_text(json.dumps(results,indent=2))
 print(label,status,'EDM',rec['edm'],'max SF error',maxerr,flush=True)
 if status!=0 or maxerr>1e-3: raise RuntimeError(f'Injection recovery failed: {label}')
