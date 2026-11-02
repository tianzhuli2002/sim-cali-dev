"""Compare complete old/new statistical blocks, retaining numeric coefficients."""
import csv,json,contextlib
from dataclasses import asdict
from pathlib import Path
from types import SimpleNamespace
from config_tools.arguments_utils import args_from_config
from config_tools.trex_model import build_model
ROOT=Path(__file__).resolve().parent
before={r['setting']:r for r in json.loads((ROOT/'BEFORE_CAPTURE.json').read_text())}
rows=[]
for row in csv.DictReader((ROOT/'SETTING_MIGRATION.csv').open()):
 name=Path(row['old']).name;ref=before.get(name)
 if not ref or ref['status']!='PASS':rows.append(dict(setting=name,status='INPUT_UNAVAILABLE',reason=ref.get('error','no reference') if ref else 'no reference'));continue
 try:
  args=args_from_config(SimpleNamespace(settings_file=row['new'],postprocess_root_override=ref.get('validation_input_root','/data/leet/FFTutorial/sim_cali_postprocess_16_10')))
  with (ROOT/(name+'.after.log')).open('w') as log,contextlib.redirect_stdout(log):new=asdict(build_model(args))
  old=json.loads((ROOT/'before'/(name+'.model.json')).read_text())
  # The existing corrected-Sherpa reference explicitly postprocessed its generated
  # config with split_corrected_sherpa_config.py. That proven transformation is
  # now a source role in the canonical model, not a separate user command.
  if name=='tt_sh_bnf3.ini':
   samples=[];merged='ttbar_nonallhad_SherpaSL_PPy8DL_run3'
   for sample in old['samples']:
    files=sample['HistoFiles'].split(',')
    if merged not in files or sample['Type']=='DATA':samples.append(sample);continue
    calibrated={**sample,'HistoFiles':', '.join('ttbar_nonallhad_SherpaSL_run3' if s==merged else s for s in files)}
    fixed={**sample,'Sample':'fixed_ppdl__'+sample['Sample'],'Type':'BACKGROUND','HistoFiles':'ttbar_dilep_PPy8_fixed_run3','Title':'PP-DL fixed | '+sample.get('Title',sample['Sample'])}
    samples.extend([calibrated,fixed])
   old['samples']=samples
  differing=[k for k in old if old[k]!=new[k]]
  if differing:
   (ROOT/(name+'.after.model.json')).write_text(json.dumps(new,indent=2,sort_keys=True)+'\n')
   raise AssertionError('different blocks: '+','.join(differing))
  rows.append(dict(setting=name,status='PASS',regions=len(new['regions']),samples=len(new['samples']),norm_factors=len(new['norm_factors']),validation_input_root=args.postprocess_root))
 except Exception as e:rows.append(dict(setting=name,status='FAILED',reason=str(e)))
 print(rows[-1],flush=True)
(ROOT/'MODEL_EQUIVALENCE.json').write_text(json.dumps(rows,indent=2)+'\n')
with (ROOT/'MODEL_EQUIVALENCE.csv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=['setting','status','regions','samples','norm_factors','validation_input_root','reason']);w.writeheader();w.writerows(rows)
if any(r['status']=='FAILED' for r in rows):raise SystemExit(1)
