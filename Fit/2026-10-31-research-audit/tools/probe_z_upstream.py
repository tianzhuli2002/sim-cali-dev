"""Probe the exact canonical Z W+jets event source without source substitution.

Run with an external timeout: ROOT/XRootD connection attempts may block.
"""
from pathlib import Path
import yaml
import ROOT
repo=Path(__file__).resolve().parents[3]
c=yaml.safe_load((repo/'FastFramesConfig/ZllCalibration.yml').read_text())
s=next(s for s in c['samples'] if s['name']=='Zll_W_jets_Sherpa_2022')
rows=Path(c['general']['input_filelist_path']).read_text().splitlines()
selected=[r.split() for r in rows if r.split()[0] in {str(d) for d in s['dsids']} and r.split()[1] in s['campaigns']]
seen=set()
for row in selected:
    if row[0] in seen: continue
    seen.add(row[0])
    path=row[-1]
    print('Sample',s['name'],'DSID',row[0],'campaign',row[1],flush=True)
    print('Exact upstream',path,flush=True)
    f=ROOT.TFile.Open(path)
    if not f or f.IsZombie():raise RuntimeError(f'Cannot open upstream event input: {path}')
    trees=[(k.GetName(),k.GetClassName()) for k in f.GetListOfKeys() if k.GetClassName() in ('TTree','ROOT::RNTuple')]
    print('Trees',trees,flush=True)
    t=f.Get('reco')
    if t and t.InheritsFrom('TTree'):
        print('Entries',t.GetEntries(),flush=True)
        print('Weight branches',[b.GetName() for b in t.GetListOfBranches() if 'weight' in b.GetName()],flush=True)
    f.Close()
