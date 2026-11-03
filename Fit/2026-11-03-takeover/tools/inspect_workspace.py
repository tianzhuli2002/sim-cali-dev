"""Inspect actual historical workspace constraint semantics without mutations."""
import json
from pathlib import Path
import ROOT
base=Path('ttbar/fits/trex/SIM_CAL_GN2v01_PCBT_HyPER_ttbar_herwig_pythia_alt/RooStats')
paths=list(base.glob('*_model.root'))
if len(paths)!=1: raise RuntimeError(f'Expected one explicit historical workspace, got {paths}')
f=ROOT.TFile.Open(str(paths[0]))
if not f or f.IsZombie(): raise RuntimeError(str(paths[0]))
w=f.Get('combined')
if not w: raise RuntimeError('Missing combined workspace')
mc=w.obj('ModelConfig')
pdfs=list(w.allPdfs())
counts={}
examples={}
for p in pdfs:
 c=p.ClassName(); counts[c]=counts.get(c,0)+1
 if 'gamma_stat' in p.GetName() and c not in examples:
  examples[c]={'name':p.GetName(),'variables':[{ 'name':v.GetName(),'value':v.getVal(),'min':v.getMin(),'max':v.getMax()} for v in p.getVariables()]}
result={'file':str(paths[0]),'pdf_classes':counts,'gamma_examples':examples,'data':[(d.GetName(),d.numEntries(),d.sumEntries()) for d in w.allData()]}
Path('2026-11-03-takeover/results/WORKSPACE_CONSTRAINTS.json').write_text(json.dumps(result,indent=2))
print(json.dumps(result,indent=2))
