"""Discriminate raw Gaussian score from finite-global-range normalisation."""
import json
from pathlib import Path
import ROOT
ROOT.RooMsgService.instance().setGlobalKillBelow(ROOT.RooFit.WARNING)
JOB='SIM_CAL_GN2v01_PCBT_HyPER_ttbar_herwig_pythia_alt'
p=Path('ttbar/fits/trex')/JOB/'RooStats'/f'{JOB}_combined_{JOB}_model.root'
f=ROOT.TFile.Open(str(p)); w=f.Get('combined'); mc=w.obj('ModelConfig')
old=json.loads(Path('2026-11-03-takeover/results/WORKSPACE_NUISANCE_DIAGNOSIS.json').read_text())[0]
scores=old['all_parameter_scores_at_truth']
names=sorted((n for n in scores if n.startswith('gamma_stat')),key=lambda n:abs(scores[n]),reverse=True)[:10]
rows=[]
for name in names:
 gamma=w.var(name); obs=w.var('nom_'+name); constraint=w.pdf(name+'_constraint')
 if not gamma or not obs or not constraint: raise KeyError(name)
 gamma.setVal(1); obs.setVal(1)
 norm=ROOT.RooArgSet(obs)
 def slope(normalise):
  gamma.setVal(1+1e-4); plus=constraint.getLogVal(norm) if normalise else constraint.getLogVal()
  gamma.setVal(1-1e-4); minus=constraint.getLogVal(norm) if normalise else constraint.getLogVal()
  gamma.setVal(1)
  return float(-(plus-minus)/2e-4)
 rows.append(dict(parameter=name,full_nll_score=scores[name],raw_constraint_score=slope(False),global_normalized_constraint_score=slope(True),global_range=[obs.getMin(),obs.getMax()],gamma_range=[gamma.getMin(),gamma.getMax()]))
 print(rows[-1],flush=True)
Path('2026-11-03-takeover/results/GAMMA_NORMALIZATION.json').write_text(json.dumps(rows,indent=2))
