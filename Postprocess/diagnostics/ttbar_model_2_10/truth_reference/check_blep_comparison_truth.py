"""Numerically prove matched noComp/comp selected tagging truth populations."""
import argparse
import csv
import math
from pathlib import Path
from config_tools import arguments_utils,truth_reference
from config_tools.trex_model import build_model

p=argparse.ArgumentParser(description=__doc__)
p.add_argument('--b00',type=Path,required=True);p.add_argument('--b01',type=Path,required=True)
p.add_argument('--output',type=Path,default=Path(__file__).parent/'BLEP_B00_B01_TRUTH_EQUALITY.csv')
a=p.parse_args();models=[]
for settings in (a.b00,a.b01):
    parser=arguments_utils.parser_arguments();args=arguments_utils.args_from_config(parser.parse_args(['--settings',str(settings)]),parser)
    models.append((args,build_model(args)))
rows=[]
for scope in ('electron_blep','muon_wprobe','global_ttbar'):
    for flavour in ('b','c','l'):
        for lo,hi in ((20,40),(40,60),(60,140),(140,400)):
            for wp in ('100','90','85','77','70','65'):
                points=[truth_reference.ttbar_truth_sf_point(args,flavour,wp,lo,hi,scope=scope,sample_blocks=model.samples) for args,model in models]
                fields=('nominal_pass','nominal_fail','nominal_pass_sumw2','nominal_fail_sumw2',
                        'alternative_pass','alternative_fail','alternative_pass_sumw2','alternative_fail_sumw2','truth_sf','truth_sf_uncertainty')
                for field in fields:
                    if not math.isclose(points[0][field],points[1][field],rel_tol=1e-10,abs_tol=1e-10):raise ValueError(f'{scope}/{flavour}/{lo}-{hi}/{wp}/{field}: {points[0][field]} vs {points[1][field]}')
                rows.append(dict(scope=scope,flavour=flavour,pt_low=lo,pt_high=hi,exclusive_pcbt=wp,
                    b00_truth_sf=points[0]['truth_sf'],b01_truth_sf=points[1]['truth_sf'],difference=points[0]['truth_sf']-points[1]['truth_sf'],status='PASS_EXACT_POPULATION'))
with a.output.open('w',newline='') as stream:
    writer=csv.DictWriter(stream,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
print(a.output,len(rows),'matched source-yield/SumW2/truth coordinates')
