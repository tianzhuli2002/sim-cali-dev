"""Full RooFit minimisation at preserved TREx fit, then one profile point.

Uses the actual workspace and constraints. Does not define oracle non-SF truth.
"""
import json
import runpy
from pathlib import Path
import ROOT
state=runpy.run_path(str(Path(__file__).with_name('workspace_likelihood.py')))
w=state['w']; nll=state['nll']; loaded=state['loaded']
reference=float(nll.getVal())
# Workspace constant flags remain authoritative. Fit values only initialise.
minimizer=ROOT.RooMinimizer(nll)
minimizer.setPrintLevel(-1); minimizer.setStrategy(1)
minimizer.setEps(.01); minimizer.setMaxFunctionCalls(100000)
status=int(minimizer.minimize('Minuit2','Migrad'))
fit=minimizer.save()
result={'workspace':str(state['path']),'dataset':'obsData','status':status,'edm':float(fit.edm()),'covQual':int(fit.covQual()),'twice_nll_improvement':2*(reference-float(nll.getVal())),'n_floating':fit.floatParsFinal().getSize()}
changes=[]
for name,(value,error) in loaded.items():
 if name.startswith('gamma_stat'): continue
 var=w.var(name)
 changes.append((abs((var.getVal()-value)/error),name,var.getVal(),value))
result['largest_parameter_displacements_sigma']=sorted(changes,reverse=True)[:10]
print(json.dumps(result,indent=2),flush=True)
Path('2026-11-03-takeover/results/WORKSPACE_PROFILE.json').write_text(json.dumps(result,indent=2))
if status!=0: raise RuntimeError(f'Migrad failed: {status}')
# Conditional +1 reported sigma, profiling all other originally floating params.
best=float(nll.getVal())
name=state['name']; centre,error=loaded[name]
var=w.var(name); var.setVal(centre+error); var.setConstant(True)
status=int(minimizer.minimize('Minuit2','Migrad'))
profile=minimizer.save()
result['profile_plus_one_sigma']={'parameter':name,'value':float(var.getVal()),'status':status,'edm':float(profile.edm()),'twice_delta_nll':2*(float(nll.getVal())-best)}
Path('2026-11-03-takeover/results/WORKSPACE_PROFILE.json').write_text(json.dumps(result,indent=2))
print(json.dumps(result['profile_plus_one_sigma']),flush=True)
if not 0 <= result['profile_plus_one_sigma']['twice_delta_nll'] <= 2:
 raise RuntimeError('Profile point failed expected local support/curvature check')
if status!=0: raise RuntimeError(f'Profile Migrad failed: {status}')
