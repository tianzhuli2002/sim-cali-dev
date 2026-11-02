"""Four exact signal/data parent-to-template preflight using maintained projectors."""
import argparse
import csv
import json
import os
import time
from pathlib import Path
import ROOT
from muon_tag_side import project_muon_tag_side

SETTINGS=dict(baseline=dict(blep_min_wp=85,bhad_min_wp=77),
    variants=[dict(name='current_85_77',blep_min_wp=85,bhad_min_wp=77),
              dict(name='both77',blep_min_wp=77,bhad_min_wp=77),
              dict(name='bhad70',blep_min_wp=85,bhad_min_wp=70),
              dict(name='bhad65',blep_min_wp=85,bhad_min_wp=65),
              dict(name='both70',blep_min_wp=70,bhad_min_wp=70),
              dict(name='both65',blep_min_wp=65,bhad_min_wp=65)],
    shells=[dict(name='bhad77to65',side='bhad',tight_wp=65),
            dict(name='blep85to77',side='blep',tight_wp=77)])

p=argparse.ArgumentParser(description=__doc__)
p.add_argument('--input-dir',type=Path,required=True)
p.add_argument('--output-dir',type=Path,required=True)
a=p.parse_args()
a.output_dir.mkdir(parents=True,exist_ok=True)
rows=[]
for filename,is_data in [('ttbar_nonallhad_Sherpa_2022.root',False),('ttbar_nonallhad_2023.root',False),
                         ('ttbar_nonallhad_Herwig_2023.root',False),('data_2022.root',True)]:
    path=a.input_dir/filename;source=ROOT.TFile.Open(str(path),'READ')
    if not source or source.IsZombie():raise OSError(path)
    temporary=a.output_dir/(filename+'.tmp')
    destination=ROOT.TFile.Open(str(temporary),'RECREATE')
    start=time.monotonic()
    try:report=project_muon_tag_side(source,destination,is_data,SETTINGS,(20,40,60,140,400),
                                      raw_pairs=('65x100','100x65'),auxiliary=('Reconstruction','SVPair'))
    finally:destination.Close();source.Close()
    check=ROOT.TFile.Open(str(temporary),'READ')
    if not check or check.IsZombie():raise OSError(f'Cannot reopen {temporary}')
    def support(directory):
        count=nonzero=0
        for key in directory.GetListOfKeys():
            obj=key.ReadObj()
            if obj.InheritsFrom('TDirectory'):
                c,n=support(obj);count+=c;nonzero+=n
            elif obj.InheritsFrom('TH1'):
                count+=1
                nonzero+=any(obj.GetBinContent(i)!=0 for i in range(obj.GetNcells()))
                obj.Delete()
        return count,nonzero
    count,nonzero=support(check)
    check.Close()
    if not count or not nonzero:raise ValueError(f'Empty/zero preflight {temporary}')
    os.replace(temporary,a.output_dir/filename)
    rows.append(dict(histogram_count=count,nonzero_histograms=nonzero,sample=filename,is_data=is_data,seconds=time.monotonic()-start,
                     source_bytes=path.stat().st_size,output_bytes=(a.output_dir/filename).stat().st_size,
                     closure_cells=report['sparse_closure_cells'],status='PASS'))
    (a.output_dir/(filename+'.json')).write_text(json.dumps(report,indent=2)+'\n')
    print(rows[-1],flush=True)
with (a.output_dir/'POSTPROCESS_PREFLIGHT.csv').open('w',newline='') as stream:
    writer=csv.DictWriter(stream,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
