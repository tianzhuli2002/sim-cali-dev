"""Exact pre-tag/current sparse-cell equivalence on explicitly named pilot files."""
import argparse, csv, math
from array import array
from pathlib import Path
import ROOT
import yaml

OUT=Path(__file__).resolve().parent
ROOTDIR=Path('/data/leet/FFTutorial/output_histograms_sim_cali_ttbarSL_tagSide_2_10/preflight')
CONFIG=Path(__file__).resolve().parents[3]/'FastFramesConfig/TtbarSingleLeptonCalibration.yml'


def objects(d,prefix=''):
    for k in d.GetListOfKeys():
        obj=k.ReadObj();name=prefix+k.GetName()
        if obj.InheritsFrom('TDirectory'):yield from objects(obj,name+'/')
        elif obj.InheritsFrom('THnBase'):yield name,obj


def cells(h,n,tag_axes=None,variance_occupancy=None):
    result={};coords=array('i',[0]*h.GetNdimensions());occupancy={};invalid=0
    for i in range(h.GetNbins()):
        value=h.GetBinContent(i,coords);error2=h.GetBinError2(i)
        assert math.isfinite(value) and math.isfinite(error2) and error2>=0
        if tag_axes:
            ranks=tuple(int(h.GetAxis(a).GetBinCenter(coords[a])) for a in tag_axes)
            if any(r not in (-1,1,2,3,4,5,6) for r in ranks):
                raise ValueError(f'{h.GetName()}: unknown tag-rank encoding {ranks}')
            if -1 in ranks:invalid+=1
            occupancy[ranks]=occupancy.get(ranks,0)+value
            if variance_occupancy is not None:variance_occupancy[ranks]=variance_occupancy.get(ranks,0)+error2
            if ranks[0]<3 or ranks[1]<4:continue
        key=tuple(coords[:n]);v,e=result.get(key,(0,0));result[key]=(v+value,e+error2)
    return result,occupancy,invalid


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source',type=Path);parser.add_argument('--sample')
    parser.add_argument('--config',type=Path,default=CONFIG);parser.add_argument('--output',type=Path,default=OUT)
    args=parser.parse_args()
    if bool(args.source)!=bool(args.sample):parser.error('--source and --sample must be supplied together')
    args.output.mkdir(parents=True,exist_ok=True)
    cfg=yaml.safe_load(args.config.read_text());regions={r['name']:r for r in cfg['regions']};rows=[];stats=[]
    for sample in ((args.sample,) if args.source else ('ttbar_nonallhad_Sherpa_2022','ttbar_nonallhad_2023','ttbar_nonallhad_Herwig_2023','data_2022')):
        path=args.source or ROOTDIR/(sample+'.root');f=ROOT.TFile.Open(str(path));assert f and not f.IsZombie(),path
        assert not f.TestBit(ROOT.TFile.kRecovered),(path,'recovered partial ROOT output')
        objs=dict(objects(f));found=0
        for pretag in (r for r in regions if r.startswith('MuonCalibrationPreTag')):
            truth='Truth' in pretag
            matching=[(p,h) for p,h in objs.items() if '/'+pretag+'/' in p]
            if sample.startswith('data') and truth:
                assert not matching,(sample,pretag,'MC truth in data');continue
            assert len(matching)==1,(sample,pretag,[p for p,h in matching]);p,h=matching[0]
            old=pretag.replace('PreTag','');matches=[(p,o) for p,o in objs.items() if '/'+old+'/' in p];assert len(matches)==1
            oldpath,o=matches[0];n=o.GetNdimensions();axes=regions[pretag]['variables'];assert h.GetNdimensions()==len(axes)
            for j,variable in enumerate(axes):
                binning=variable['binning'];axis=h.GetAxis(j)
                if 'bin_edges' in binning:expected=binning['bin_edges']
                else:
                    nb=binning['number_of_bins'];lo=binning['min'];hi=binning['max'];expected=[lo+(hi-lo)*i/nb for i in range(nb+1)]
                assert axis.GetNbins()==len(expected)-1,(sample,pretag,j,'wrong bin count')
                assert all(math.isclose(axis.GetBinLowEdge(i+1),edge,rel_tol=0,abs_tol=1e-9) for i,edge in enumerate(expected)),(sample,pretag,j,'wrong exact edges')
            for j in range(n):
                a,b=o.GetAxis(j),h.GetAxis(j)
                assert a.GetNbins()==b.GetNbins()
                assert all(a.GetBinLowEdge(i)==b.GetBinLowEdge(i) for i in range(1,a.GetNbins()+2))
            indices=[next(i for i,v in enumerate(axes) if v['name']==f'jet_{probe}_HyPER_PCBT_rank') for probe in ('bLep','bHad')]
            current,_,_=cells(o,n);variance_occupancy={};selected,occ,invalid=cells(h,n,indices,variance_occupancy)
            invalid_sumw=sum(value for ranks,value in occ.items() if -1 in ranks)
            differences=[]
            for k in current.keys()|selected.keys():
                left=current.get(k,(0.,0.));right=selected.get(k,(0.,0.))
                if not all(math.isclose(a,b,rel_tol=1e-10,abs_tol=1e-9) for a,b in zip(left,right)):differences.append((k,left,right))
            assert not differences,(sample,pretag,differences[:5])
            sumw=sum(v[0] for v in current.values());sumw2=sum(v[1] for v in current.values())
            assert sumw2>0,(sample,pretag,'trivial current population')
            rows.append(dict(sample=sample,parent=pretag,legacy_parent=old,dimensions=h.GetNdimensions(),legacy_cells=o.GetNbins(),pretag_cells=h.GetNbins(),selected_cells=len(selected),sumW=sumw,sumW2=sumw2,invalid_tag_cells=invalid,invalid_tag_sumW=invalid_sumw,invalid_tag_sumW2=sum(value for ranks,value in variance_occupancy.items() if -1 in ranks),max_difference=0,status='PASS'))
            stats.append(dict(sample=sample,parent=pretag,legacy_compressed_bytes=o.GetZipBytes() if hasattr(o,'GetZipBytes') else '',pretag_sumW=sum(occ.values()),current_sumW=sumw,acceptance=sumw/sum(occ.values()),occupied_growth=h.GetNbins()/max(o.GetNbins(),1)))
            found+=1
        print(sample,found,'parents PASS, all sparse coordinates/content/SumW2/flows match')
        f.Close()
    for filename,data in [('CURRENT_SELECTION_REPRODUCTION.csv',rows),('PREFLIGHT_PARENT_GROWTH.csv',stats)]:
        with (args.output/filename).open('w',newline='') as out:
            w=csv.DictWriter(out,fieldnames=list(data[0]));w.writeheader();w.writerows(data)

if __name__=='__main__':main()
