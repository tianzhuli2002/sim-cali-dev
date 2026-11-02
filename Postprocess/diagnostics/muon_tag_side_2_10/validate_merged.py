"""Exact eight-family merged signal closure against explicit prior Run3 signals."""
import argparse,csv
from pathlib import Path
import ROOT,yaml
from validate_shards import edges
from projection_core import _read_parent

def main():
 p=argparse.ArgumentParser(description=__doc__)
 p.add_argument('--input-root',type=Path,required=True);p.add_argument('--prior-root',type=Path,required=True);p.add_argument('--config',type=Path,required=True);p.add_argument('--output',type=Path,required=True);args=p.parse_args()
 regions={r['name']:r for r in yaml.safe_load(args.config.read_text())['regions']};parents=[r for n,r in regions.items() if n.startswith('MuonCalibrationPreTag')];assert len(parents)==8
 rows=[]
 args.output.parent.mkdir(parents=True,exist_ok=True)
 for sample in ('ttbar_nonallhad_Sherpa_run3','ttbar_nonallhad_run3','ttbar_nonallhad_Herwig_run3'):
  paths=[base/(sample+'.root') for base in (args.input_root,args.prior_root)]
  for path in paths:
   if not path.is_file():raise FileNotFoundError(path)
  f,oldf=[ROOT.TFile.Open(str(path)) for path in paths]
  for file,path in zip((f,oldf),paths):
   if not file or file.IsZombie() or file.TestBit(ROOT.TFile.kRecovered):raise RuntimeError(f'invalid ROOT {path}')
  for region in parents:
   name=region['name'];oldname=name.replace('PreTag','');oldregion=regions[oldname];newvars=tuple(v['name'] for v in region['variables']);oldvars=tuple(v['name'] for v in oldregion['variables'])
   h=_read_parent(f,name,newvars);o=_read_parent(f,oldname,oldvars);prior=_read_parent(oldf,oldname,oldvars)
   for obj in (h,o,prior):ROOT.SetOwnership(obj,True)
   edges(h,region['variables'],str(paths[0])+'/'+name);edges(o,oldregion['variables'],str(paths[0])+'/'+oldname);edges(prior,oldregion['variables'],str(paths[1])+'/'+oldname)
   tag=[newvars.index('jet_'+probe+'_HyPER_PCBT_rank') for probe in ('bLep','bHad')]
   try:current=list(ROOT.tagShardCompare(o,h,*tag));comparison=list(ROOT.tagShardCompare(prior,o,-1,-1))
   except Exception as exc:raise RuntimeError(f'{sample}/{name}: {exc}') from exc
   if current[1]<=0 or o.GetEntries()!=prior.GetEntries():raise RuntimeError(f'{sample}/{name}: empty support or prior entry mismatch')
   rows.append(dict(sample=sample,parent=name,pretag_entries=h.GetEntries(),pretag_occupied_cells=h.GetNbins(),selected_occupied_cells=o.GetNbins(),prior_selected_occupied_cells=prior.GetNbins(),occupied_cell_growth=h.GetNbins()/o.GetNbins(),selected_sumW=current[0],selected_sumW2=current[1],selected_entries=o.GetEntries(),prior_entries=prior.GetEntries(),invalid_tag_cells=current[2],invalid_tag_sumW=current[3],invalid_tag_sumW2=current[4],pretag_vs_selected_max_difference=current[5],selected_vs_prior_max_difference=comparison[5],status='PASS'))
   with args.output.open('w',newline='') as file:
    writer=csv.DictWriter(file,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
   del obj,h,o,prior
   print(sample,name,'PASS',flush=True)
  f.Close();oldf.Close()
 args.output.parent.mkdir(parents=True,exist_ok=True)
 with args.output.open('w',newline='') as file:w=csv.DictWriter(file,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
 print('PASS three merged signals, all24 families, complete sparse cells including flows/pT/PCBT/truth',flush=True)
if __name__=='__main__':main()
