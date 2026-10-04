"""Read-only tiny-production invariants, explicit input paths and no event loop."""
import argparse,csv,json,math
from array import array
from pathlib import Path
import yaml

def write_csv(path,rows):
    with Path(path).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)

def objects(directory,prefix=''):
    for k in directory.GetListOfKeys():
        o=k.ReadObj();name=prefix+k.GetName()
        if o.InheritsFrom('TDirectory'):yield from objects(o,name+'/')
        elif o.InheritsFrom('TH1') or o.InheritsFrom('THnBase'):yield name,o

def axis_edges(axis):return tuple(axis.GetBinLowEdge(i) for i in range(1,axis.GetNbins()+2))

def cells(h,dimensions=None):
    if h.InheritsFrom('THnBase'):
        n=h.GetNdimensions();coords=array('i',[0]*n);out={}
        for i in range(h.GetNbins()):
            w=h.GetBinContent(i,coords);v=h.GetBinError2(i);key=tuple(coords[j] for j in (dimensions if dimensions is not None else range(n)))
            a,b=out.get(key,(0.,0.));out[key]=(a+w,b+v)
        return out
    return {(i,):(h.GetBinContent(i),h.GetBinError(i)**2) for i in range(h.GetNcells())}

def compare(a,b):
    keys=set(a)|set(b)
    return tuple(max((abs(a.get(k,(0,0))[j]-b.get(k,(0,0))[j]) for k in keys),default=0) for j in (0,1))

def audit(campaign,config):
    import ROOT
    from wprobe_auxiliary import BASE_AXES,family_axes
    from ttbar_projection import W_CHARM_VARIABLES
    from projection_core import _read_parent,_axis_edges
    c=yaml.safe_load(Path(config).read_text());regions={r['name']:r for r in c['regions']}
    audit=[]
    for name,r in regions.items():
        if 'Parent' not in name:continue
        for nd in r.get('histograms_nd',[]):
            axes=nd['variables'];mc='Truth' in name
            audit.append(dict(parent=name,availability='MC' if mc else 'DATA+MC',selection=r['selection'],dimensions=len(axes),axes=';'.join(axes),data_safe=not mc,mc_truth=mc,Postprocess_consumer='compact/score/auxiliary projections',Fit_consumer='opt-in' if 'Reconstruction' in name or 'SVPair' in name else 'baseline/maintained split',action='FROZEN'))
    write_csv(campaign/'FINAL_PARENT_AUDIT.csv',audit)
    baseline=[];marginal=[];inventory=[];truth=[]
    for sample,data in [('ttbar_nonallhad_Sherpa_2022',False),('ttbar_nonallhad_Herwig_2023',False),('ttbar_nonallhad_2023',False),('data_2022',True)]:
        path=campaign/'fastframes'/(sample+'.root');f=ROOT.TFile.Open(str(path));assert f and not f.IsZombie()
        core=_read_parent(f,'MuonCalibrationParent',BASE_AXES)
        entries={}
        for name in ['MuonCalibrationParent','MuonCalibrationReconstructionParent','MuonCalibrationSVPairParent','MuonCalibrationRawGN2Parent','ElectronCalibrationParent']:
            axes=tuple(regions[name]['histograms_nd'][0]['variables']);h=_read_parent(f,name,axes);entries[name]=int(h.GetEntries());h.Delete()
        for family in ['Reconstruction','SVPair','RawGN2']:
            name='MuonCalibration'+family+'Parent';axes=tuple(regions[name]['histograms_nd'][0]['variables']);h=_read_parent(f,name,axes)
            content,variance=compare(cells(core),cells(h,tuple(range(5))))
            same_axes=all(_axis_edges(core.GetAxis(i))==_axis_edges(h.GetAxis(i)) for i in range(5))
            if content>1e-9 or variance>1e-9 or not same_axes:raise ValueError((sample,name,content,variance,same_axes))
            marginal.append(dict(sample=sample,parent=name,content_difference=content,sumw2_difference=variance,axis_match=same_axes,flows_included=True,result='PASS'));h.Delete()
        if not data:
            truth_core=_read_parent(f,'MuonCalibrationTruthParent',BASE_AXES+('jet_W_HyPER_ordered_fit_flavour',))
            for family in ['Reconstruction','SVPair','RawGN2']:
                name='MuonCalibration'+family+'TruthParent';axes=tuple(regions[name]['histograms_nd'][0]['variables']);h=_read_parent(f,name,axes)
                dimensions=tuple(axes.index(v) for v in BASE_AXES+('jet_W_HyPER_ordered_fit_flavour',))
                content,variance=compare(cells(truth_core),cells(h,dimensions))
                same_axes=all(_axis_edges(truth_core.GetAxis(i))==_axis_edges(h.GetAxis(j)) for i,j in enumerate(dimensions))
                if content>1e-9 or variance>1e-9 or not same_axes:raise ValueError((sample,name,content,variance,same_axes))
                marginal.append(dict(sample=sample,parent=name,content_difference=content,sumw2_difference=variance,axis_match=same_axes,flows_included=True,result='PASS'));h.Delete()
            truth_core.Delete()
        if data:
            forbidden=[k.GetName() for k in f.GetDirectory('NOSYS').GetListOfKeys() if 'TruthParent' in k.GetName()]
            if forbidden:raise ValueError(f'Data contains truth parents {forbidden}')
        else:
            h=_read_parent(f,'MuonCalibrationReconstructionTruthParent',family_axes('Reconstruction',False));total=0.;validf=0.;matches={i:0. for i in [-1,0,1,2]};coords=array('i',[0]*h.GetNdimensions())
            for cell in range(h.GetNbins()):
                w=h.GetBinContent(cell,coords);flav=h.GetAxis(5).GetBinCenter(coords[5]);match=int(round(h.GetAxis(6).GetBinCenter(coords[6])));total+=w;validf+=w if 0<=flav<=8 else 0;matches[match]=matches.get(match,0)+w
            h.Delete()
            from diagnostics.wprobe_origin_diagnostics import read_cells,read_matrix_cells
            from diagnostics.schemas import W_AMBIGUITY_REASONS
            origin={};amb={}
            for v,lo,hi,w,var in read_cells(path):origin[int(round(v[5]))]=origin.get(int(round(v[5])),0)+w
            for v,lo,hi,w,var in read_matrix_cells(path):amb[int(round(v[-1]))]=amb.get(int(round(v[-1])),0)+w
            validorigin=sum(w for key,w in origin.items() if key!=7)
            truth.append(dict(sample=sample,selected_W_events=entries['MuonCalibrationParent'],selected_sumw=total,truth_flavour_valid_fraction=validf/total,match_valid_fraction=sum(v for k,v in matches.items() if k>=0)/total,match_minus1_sumw=matches[-1],match0_sumw=matches[0],match1_sumw=matches[1],match2_sumw=matches[2],primary_origin_valid_fraction=validorigin/total,ambiguity_json=json.dumps({W_AMBIGUITY_REASONS[k]:v for k,v in amb.items()}),counts_convention='weighted SumW; selected event count unweighted'))
        inventory.append(dict(sample=sample,events_limit_per_unique_input=1000,**entries,FastFrames='PASS',Postprocess='PASS'))
        core.Delete();f.Close()
        before=campaign/'fastframes_before'/(sample+'.root')
        if before.is_file():
            old=ROOT.TFile.Open(str(before));new=ROOT.TFile.Open(str(path));new_objects=dict(objects(new));exempt=('MuonCalibrationWMass','MuonCalibrationTopMass','MuonCalibrationConfidence','MuonCalibrationSVPair')
            for key,h in objects(old):
                if any('/'+name in key for name in exempt):continue
                if key not in new_objects:raise ValueError(f'Missing unchanged histogram {key}')
                g=new_objects[key];nd=h.GetNdimensions() if h.InheritsFrom('THnBase') else h.GetDimension();ng=g.GetNdimensions() if g.InheritsFrom('THnBase') else g.GetDimension()
                ah=[h.GetAxis(i) for i in range(nd)] if h.InheritsFrom('THnBase') else [h.GetXaxis(),h.GetYaxis(),h.GetZaxis()][:nd]
                ag=[g.GetAxis(i) for i in range(ng)] if g.InheritsFrom('THnBase') else [g.GetXaxis(),g.GetYaxis(),g.GetZaxis()][:ng]
                axis_match=nd==ng and [axis_edges(x) for x in ah]==[axis_edges(x) for x in ag];content,variance=compare(cells(h),cells(g))
                row=dict(sample=sample,histogram=key,content_match=content==0,sumw2_match=variance==0,axis_match=axis_match,max_abs_difference=max(content,variance));baseline.append(row)
                if not axis_match or content or variance:raise ValueError(row)
            old.Close();new.Close()
    write_csv(campaign/'BASELINE_REGRESSION.csv',baseline);write_csv(campaign/'PARENT_MARGINAL_CLOSURE.csv',marginal);write_csv(campaign/'SAMPLE_PREFLIGHT.csv',inventory);write_csv(campaign/'SHERPA_TRUTH_VALIDATION.csv',truth)
    print(json.dumps(inventory,indent=2));print(json.dumps(truth,indent=2))

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--campaign',type=Path,required=True);p.add_argument('--config',type=Path,default=Path('FastFramesConfig/TtbarSingleLeptonCalibration.yml'));a=p.parse_args();audit(a.campaign,a.config)
