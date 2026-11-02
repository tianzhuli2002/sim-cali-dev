"""Check actual generated expressions against independently read MC populations."""
import json
from pathlib import Path
import numpy as np
from config_tools.antisf_policy import parse_antisf_expression
p=Path(__file__).resolve().parents[1]
m=json.loads((p/'generated_ttbar/SIM_CAL_GN2v01_PCBT_HyPER_ttbar_sl_WAnti90/model.json').read_text())['statistical_model']
refs={(r['population'],r['flavour'],r['low'],r['high']):r for r in json.loads((p/'results/REAL_ANTISF.json').read_text())}
checked=0
largest=0
rng=np.random.default_rng(913)
for b in m['norm_factors']:
    if not b['NormFactor'].startswith('AntiSF'):
        continue
    name=b['NormFactor']
    flavour=name[6]
    _,pop,lo,hi=name.split('_')
    eps=np.array(refs[pop,flavour,int(lo),int(hi)]['probabilities'])
    parsed=parse_antisf_expression(b['Expression'])
    if abs(parsed['denominator']-eps[0])>=1e-15:
        raise RuntimeError(f'{name}: efficiency differs from real input')
    for sf in rng.uniform(.9,1.1,(100,5)):
        values=dict(zip(parsed['variables'],sf))
        anti=eval(b['Expression'].split(':')[0],{'__builtins__':{}},values)
        largest=max(largest,abs(eps[0]*anti+eps[1:]@sf-1))
    checked+=1
if checked!=36 or largest>=1e-14:
    raise RuntimeError((checked,largest))
print('PASS',checked,'real rendered AntiSF expressions; random non-unity conservation max error',largest)
