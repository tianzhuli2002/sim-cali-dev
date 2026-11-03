"""Selected ll/lc/cl log-odds from exact rendered split histogram ownership."""
import json
import re
import sys
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(HERE.parent/'2026-11-02-identifiability/tools'))
import trex_like as T
cfg=HERE.parent/'2026-11-02-identifiability/generated_combined/combined_identifiability.config'
spec=T.parse_trex_config(cfg); cache=T.HistCache(spec['job']['HistoPath'])
regions={r['Region']:r for r in spec['regions']}
pattern=re.compile(r'^clenh_PCBT\w+?_PCBT\w+?_(ll|lc|cl)_(\d+_\d+)$')
sources=['ttbar_nonallhad_run3','ttbar_nonallhad_SherpaSL_PPy8DL_run3','ttbar_nonallhad_SherpaSL_run3','ttbar_nonallhad_Sherpa_run3','ttbar_dilep_PPy8_fixed_run3']
yields={f:{} for f in sources}; count=0; closure_max=0.
for sample in spec['samples']:
 match=pattern.match(sample['Sample'])
 if not match: continue
 pair,pt=match.groups(); region=regions[sample['Regions']]
 edges=np.array([float(x) for x in T.split_list(region['Binning'])])
 values_by_source={}
 for source in sources:
  e,v,var=cache.get(source,sample['HistoNames'])
  rebinned,_=T.rebin(e,v,var,edges)
  values_by_source[source]=rebinned
  cell=yields[source].setdefault(pt,{'ll':0.,'lc':0.,'cl':0.})
  cell[pair]+=float(rebinned.sum())
 closure_max=max(closure_max,float(np.max(np.abs(values_by_source[sources[1]]-values_by_source[sources[2]]-values_by_source[sources[4]]))))
 count+=1
nom=yields[sources[0]]; rows=[]
for source in sources[1:4]:
 numer=0.; denom=0.; cells=[]
 for pt,n in nom.items():
  a=yields[source][pt]; no=n['lc']+n['cl']; ao=a['lc']+a['cl']
  if min(n['ll'],no,a['ll'],ao)<=0: raise ValueError((source,pt,n,a))
  delta=float(np.log(ao/a['ll'])-np.log(no/n['ll']))
  weight=n['ll']+no; numer+=weight*delta; denom+=weight
  cells.append(dict(pt_pair=pt,log_odds_shift=delta,nominal=n,alternative=a))
 row=dict(source=source,resolved_file=str((cache.base/(source+'.root')).resolve()),weighted_log_odds_shift=numer/denom,cells=cells)
 rows.append(row); print(source,row['weighted_log_odds_shift'],flush=True)
result=dict(merged_sl_plus_fixed_dl_max_bin_residual=closure_max,config=str(cfg),histogram_blocks=count,definition='rendered-range selected ll vs lc+cl; nominal-lcl weighted log odds',results=rows)
(HERE/'results/SPLIT_THETA_PROVENANCE.json').write_text(json.dumps(result,indent=2))
