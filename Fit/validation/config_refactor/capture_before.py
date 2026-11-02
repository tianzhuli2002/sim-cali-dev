"""Capture pre-refactor blocks on one explicit retained real-input directory."""
import json,sys,configparser,contextlib,traceback
from dataclasses import asdict
from pathlib import Path
from types import SimpleNamespace
from config_tools import legacy_settings
from config_tools.trex_model import build_model
ROOT=Path(__file__).resolve().parent
paths=json.loads((ROOT/'before/ORIGINAL_PATHS.json').read_text())
names=['settings_ttbar_sl.ini','settings_zll.ini','settings_combined.ini','settings_ttbar_sl_alt_base.ini','settings_ttbar_sl_alt_charm_factorised.ini','settings_combined_alt.ini','settings_zll_alt.ini','settings_zll_alt_cvslight.ini','settings_zll_factorised.ini','settings_zll_alt_factorised.ini','settings_zll_alt_factorised_cvslight_90.ini','tt_hw_bnf3.ini','tt_sh_bnf3.ini']
selected=set(sys.argv[1:]) if len(sys.argv)>1 else set(names)
prior=json.loads((ROOT/'BEFORE_CAPTURE.json').read_text()) if (ROOT/'BEFORE_CAPTURE.json').exists() else []
rows=[r for r in prior if r['setting'] not in selected]
for name in names:
 if name not in selected:continue
 try:
  c=configparser.ConfigParser(interpolation=None);c.read(ROOT/'before'/name)
  legacy_settings._translate_semantic_settings(c)
  override='/data/leet/FFTutorial/sim_cali_postprocess_16_10' if name in ('settings_ttbar_sl.ini','settings_zll.ini','settings_combined.ini','settings_ttbar_sl_alt_base.ini','settings_zll_factorised.ini','settings_zll_alt_factorised.ini') else None
  cli=SimpleNamespace(mode='production',dry_run=False,postprocess_root_override=override)
  args=legacy_settings._settings_from_config(c,paths[name],cli)
  with (ROOT/'before'/(name+'.log')).open('w') as log,contextlib.redirect_stdout(log):model=build_model(args)
  (ROOT/'before'/(name+'.model.json')).write_text(json.dumps(asdict(model),indent=2,sort_keys=True)+'\n')
  rows.append({'setting':name,'status':'PASS','regions':len(model.regions),'samples':len(model.samples),'norm_factors':len(model.norm_factors),'validation_input_root':args.postprocess_root})
 except Exception as e:
  rows.append({'setting':name,'status':'FAILED','error':str(e)});traceback.print_exc()
 print(rows[-1],flush=True)
(ROOT/'BEFORE_CAPTURE.json').write_text(json.dumps(rows,indent=2)+'\n')
