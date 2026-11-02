"""Cheap real-input parse→model→render→ROOT-reference audit; no fit is needed."""
from pathlib import Path
from types import SimpleNamespace
from dataclasses import replace
import json
from config_tools.arguments_utils import args_from_config
from config_tools.fit_paths import FitPaths,resolve_trex_output_dir,resolve_generated_config
from config_tools.generate_config import build_config
FIT=Path(__file__).resolve().parents[2]
settings=args_from_config(SimpleNamespace(settings_file=str(FIT/'settings_zll_alt.ini')))
output=Path(__file__).resolve().parent/'smoke'
settings=replace(settings,output_root=str(output),fit_dir=str(output),config_dir=str(output/'configs'),fit_paths=FitPaths(Path(settings.input_dir),Path(settings.split_dir),output/'configs',output))
config=build_config(settings);folder=resolve_trex_output_dir(settings)
model=json.loads((folder/'model.json').read_text())
assert (folder/'settings.ini').read_bytes()==Path(settings.settings_file).read_bytes()
assert len(model['statistical_model']['regions'])==24
assert len(model['statistical_model']['samples'])==96
assert len(model['statistical_model']['norm_factors'])==84
assert str(config)==str(resolve_generated_config(settings))
assert any('Expression' in n and n['NormFactor'].startswith('AntiSF') for n in model['statistical_model']['norm_factors'])
print('SMOKE PASS: 24 regions, 96 samples, 84 NormFactors; exact input snapshot and model.json inspected')
