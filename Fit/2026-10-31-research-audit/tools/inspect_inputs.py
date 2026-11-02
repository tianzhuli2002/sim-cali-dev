"""Read exact live compact objects; print progress before expensive ROOT reads."""
from pathlib import Path
import json
import time
import ROOT

ROOT.gROOT.SetBatch(True)
out=Path(__file__).resolve().parents[1]/'results'
records=[]
checks=[('/data/leet/FFTutorial/sim_cali_postprocess_1_10/all/ttbar_nonallhad_run3.root',
         'Electron_basic_final_HyPER_BQualityDiagnosticsTruth'),
        ('/data/leet/FFTutorial/sim_cali_postprocess_16_10/all/Zll_W_jets_Sherpa_run3.root',
         'ZllCalibrationGN2Truth')]
for path, region in checks:
 print('OPEN',path,flush=True)
 f=ROOT.TFile.Open(path)
 if not f or f.IsZombie(): raise RuntimeError(path)
 d=f.Get('NOSYS/'+region)
 if not d:
  print('REGION ABSENT',region,flush=True)
  print([k.GetName() for k in f.Get('NOSYS').GetListOfKeys()],flush=True)
  continue
 for k in d.GetListOfKeys():
  if not k.GetClassName().startswith('THn'): continue
  print('READ',k.GetName(),time.time(),flush=True)
  h=k.ReadObj()
  axes=[]
  for i in range(h.GetNdimensions()):
   a=h.GetAxis(i)
   axes.append(dict(title=a.GetTitle(),edges=[a.GetBinLowEdge(j) for j in range(1,a.GetNbins()+2)]))
  record=dict(file=path,region=region,histogram=k.GetName(),axes=axes,filled=h.GetNbins())
  records.append(record)
  print(json.dumps(record),flush=True)
  (out/'LIVE_PARENT_SCHEMA.json').write_text(json.dumps(records,indent=2))
 f.Close()
