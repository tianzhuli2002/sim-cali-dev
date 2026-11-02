"""Inspect exact selected output trees; do not interpret empty tiny-sample variants."""
import argparse
import csv
import math
import re
from pathlib import Path
import ROOT
p=argparse.ArgumentParser(description=__doc__)
p.add_argument('--input-dir',type=Path,required=True)
p.add_argument('--output',type=Path,required=True)
a=p.parse_args();rows=[]
for filename in ('ttbar_nonallhad_Sherpa_2022.root','ttbar_nonallhad_2023.root','ttbar_nonallhad_Herwig_2023.root','data_2022.root'):
    path=a.input_dir/filename;source=ROOT.TFile.Open(str(path),'READ')
    if not source or source.IsZombie():raise OSError(path)
    root=source.GetDirectory('muonTagSide')
    if not root:raise ValueError(f'{path}: missing muonTagSide')
    for key in root.GetListOfKeys():
        selection=key.GetName();directory=root.GetDirectory(selection+'/pTSplits')
        if not directory:raise ValueError(f'{path}/{selection}: missing pTSplits')
        count=0;sumw=sumw2=0.
        for region_key in directory.GetListOfKeys():
            name=region_key.GetName()
            if not re.fullmatch(r'Muon_basic_final_HyPER_B_PCBTWP\d+_PCBTWP\d+',name):continue
            region=directory.GetDirectory(name)
            for hist_key in region.GetListOfKeys():
                if not hist_key.GetName().startswith("jet_bLep_SV_mass_ptW1_"):continue
                hist=hist_key.ReadObj()
                if not hist.InheritsFrom('TH1') or hist.GetDimension()!=1 or hist.GetSumw2N()<=0:raise ValueError(f'{path}/{selection}/{name}: expected weighted TH1')
                for i in range(hist.GetNcells()):
                    w,v=float(hist.GetBinContent(i)),float(hist.GetBinError(i))**2
                    if not math.isfinite(w) or not math.isfinite(v):raise ValueError(f'Nonfinite {path}/{selection}/{name}/{i}')
                    sumw+=w;sumw2+=v
                count+=1;hist.Delete()
        if count!=360:raise ValueError(f'{path}/{selection}: {count} inclusive core objects, expected360')
        if selection in ('baseline','current_85_77') and (sumw<=0 or sumw2<=0):raise ValueError(f'{path}/{selection}: nonpositive baseline support {sumw}/{sumw2}')
        rows.append(dict(sample=filename,selection=selection,core_objects=count,sumw=sumw,sumw2=sumw2,
                         neff=sumw**2/sumw2 if sumw2 else 0,status='PASS' if sumw2 else 'EMPTY_TINY_VARIANT'))
    source.Close()
with a.output.open('w',newline='') as stream:
    writer=csv.DictWriter(stream,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
print(a.output,len(rows),'finite source/selection rows')
