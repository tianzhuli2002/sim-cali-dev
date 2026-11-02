#!/usr/bin/env python3
"""Source-only W information study. No projection production or closure fits."""
from __future__ import annotations
import argparse,csv,json,math,time
from pathlib import Path
import numpy as np
import ROOT
from projection_core import _read_parent
from ttbar_projection import PCBT_RANK,W_FLAVOURS,W_CHARM_VARIABLES
from wprobe_auxiliary import BASE_AXES,family_axes

PRODUCTION=Path('/data/leet/FFTutorial/sim_cali_postprocess_1_10/all')
GENERATORS={'Sherpa':'ttbar_nonallhad_Sherpa_run3.root','Powheg+Pythia':'ttbar_nonallhad_run3.root','Powheg+Herwig':'ttbar_nonallhad_Herwig_run3.root'}
PT_EDGES=(20.,40.,60.,140.,400.)
PT_PAIRS=tuple((a,b) for a in range(4) for b in range(a+1))
PT_LABELS=tuple(f'{PT_EDGES[a]:g}-{PT_EDGES[a+1]:g}x{PT_EDGES[b]:g}-{PT_EDGES[b+1]:g}' for a,b in PT_PAIRS)
PCBT_PAIRS=tuple(f'{a}x{b}' for a in PCBT_RANK for b in PCBT_RANK)
FLAVOUR_INDEX={f:i for i,f in enumerate(W_FLAVOURS)}
GROUPS={'ll':('ll',),'lc':('lc',),'cl':('cl',),'cc':('cc',),'1c':('lc','cl'),'b_containing':('lb','bl','cb','bc','bb')}
MJJ_WINDOWS=((60.,100.),(50.,110.),(70.,90.))
MULT3_THRESHOLDS=(.25,.5,.75)
SCORE_THRESHOLDS={'D1C_MAX':(.5,.7),'EXACT1C':(.3,.5),'EXACT1C_VS_LL':(.5,.625,.8)}
CVSL_THRESHOLDS=(.5,.7,.8)
MSV_THRESHOLDS=((2000.,),(2000.,6000.))


def write_csv(path,rows):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    with path.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]) if rows else ['status']);w.writeheader();w.writerows(rows)


def validate_edges(edges,requested):
    for x in requested:
        if not any(abs(v-x)<1e-9 for v in edges):raise ValueError(f'Required source edge {x} absent in {edges}')


def ratio(n,vn,d,vd):
    if d<=0 or n<0 or vd<0 or vn<0:return None,None,'NONPOSITIVE_OR_INVALID'
    if vd>0 and d*d/vd<=1:return None,None,'PATHOLOGICAL_DENOMINATOR'
    r=n/d;e=math.sqrt(vn/d**2+n*n*vd/d**4)
    return r,e,'WARN_LOW_NEFF' if vd>0 and d*d/vd<25 else 'HEALTHY'


def metrics(values):
    w=values[:,0];v=values[:,1];total=float(w.sum());variance=float(v.sum());neff=total*total/variance if variance>0 else None
    row=dict(sumW=total,sumW2=variance,N_eff=neff,net_positive_cell_sum=float(values[:,2].sum()),net_negative_cell_sum=float(values[:,3].sum()))
    row['net_status']='NEGATIVE_NET' if total<0 else 'ZERO_SUPPORT' if variance==0 else 'WARN_LOW_NEFF' if neff<25 else 'HEALTHY'
    neg=-row['net_negative_cell_sum'];pos=row['net_positive_cell_sum']
    if row['net_status']=='HEALTHY' and pos>0 and neg/pos>.2:row['net_status']='WARN_LARGE_NEGATIVE_CELL_FRACTION'
    for f in W_FLAVOURS:
        i=FLAVOUR_INDEX[f];row[f'N_{f}']=float(w[i]);row[f'V_{f}']=float(v[i]);row[f'f_{f}']=float(w[i]/total) if total>0 else None
    for f,names in GROUPS.items():
        ids=[FLAVOUR_INDEX[n] for n in names];n=float(w[ids].sum());var=float(v[ids].sum())
        row[f'N_{f}']=n;row[f'V_{f}']=var;row[f'f_{f}']=n/total if total>0 else None
    for label,names in [('R_1c',('lc','cl')),('R_lc',('lc',)),('R_cl',('cl',))]:
        ids=[FLAVOUR_INDEX[n] for n in names];r,e,status=ratio(float(w[ids].sum()),float(v[ids].sum()),float(w[0]),float(v[0]));row[label]=r;row['sigma_'+label]=e;row[label+'_status']=status
    one=row['N_1c'];row['A_lc_cl']=(row['N_lc']-row['N_cl'])/one if one>0 else None
    row['sigma_A_lc_cl']=math.sqrt(4*(row['N_cl']**2*row['V_lc']+row['N_lc']**2*row['V_cl'])/one**4) if one>0 else None
    return row


def ordered_score(c1,c2,s1,s2,threshold):
    invalid=(s1!=0)|(s2!=0)|(~np.isfinite(c1+c2))|(c1<0)|(c2<0)|(c1>1)|(c2>1)
    cat=(c1>=threshold).astype(int)*2+(c2>=threshold).astype(int)
    return np.where(invalid,4,cat)


def sv_state(m1,m2):
    # The source's [0,500) bin contains strictly positive masses; exact zero is
    # rejected by the event helper before filling. -1000 sentinel/flows invalid.
    return np.where(m1>=0,np.where(m2>=0,3,1),np.where(m2>=0,2,0))


def scalar_scores(c1,c2):
    p1=(1-c1)*c2+c1*(1-c2);pll=(1-c1)*(1-c2)
    return np.maximum(c1,c2),p1,np.divide(p1,p1+pll,out=np.full_like(p1,-1),where=p1+pll>0)


def extract(parent):
    # Copy filled cells once in compiled code; avoid millions of PyROOT calls.
    if not hasattr(ROOT,'WInfoCells'):
        ROOT.gInterpreter.Declare('''
        #include <THnSparse.h>
        #include <vector>
        struct WInfoCells { std::vector<int> coordinates; std::vector<double> w,v; };
        WInfoCells wInfoRead(THnSparseD* h) {
          WInfoCells out; int n=h->GetNdimensions(); std::vector<int> c(n);
          auto size=h->GetNbins(); out.coordinates.reserve(size*n);out.w.reserve(size);out.v.reserve(size);
          for(Long64_t i=0;i<size;++i){double w=h->GetBinContent(i,c.data());out.w.push_back(w);out.v.push_back(h->GetBinError2(i));out.coordinates.insert(out.coordinates.end(),c.begin(),c.end());}
          return out;
        }
        ''')
    r=ROOT.wInfoRead(parent);coord=np.array(r.coordinates,dtype=np.int32).reshape(-1,parent.GetNdimensions());w=np.array(r.w);v=np.array(r.v)
    if not np.all(np.isfinite(w)) or not np.all(np.isfinite(v)) or np.any(v<0):raise ValueError('Invalid sparse contents/variance')
    edges=[np.array([parent.GetAxis(i).GetBinLowEdge(b) for b in range(1,parent.GetAxis(i).GetNbins()+2)]) for i in range(parent.GetNdimensions())]
    lows=[];centres=[]
    for i,e in enumerate(edges):
        low=np.concatenate(([parent.GetAxis(i).GetBinLowEdge(0)],e));cent=np.array([parent.GetAxis(i).GetBinCenter(b) for b in range(parent.GetAxis(i).GetNbins()+2)])
        lows.append(low[coord[:,i]]);centres.append(cent[coord[:,i]])
    return coord,w,v,edges,lows,centres


def grid(w,v,pt,pc,flav,category,ncat):
    if np.any(category<0) or np.any(category>=ncat):raise ValueError('Invalid category map')
    idx=(((pt*36+pc)*ncat+category)*9+flav).astype(int);size=10*36*ncat*9
    return np.stack([np.bincount(idx,weights=x,minlength=size).reshape(10,36,ncat,9) for x in (w,v,np.maximum(w,0),np.minimum(w,0))],axis=-1)


def views(g):
    yield 'inclusive','all','all',g.sum(axis=(0,1))
    for i,pt in enumerate(PT_LABELS):yield 'pt',pt,'all',g[i].sum(axis=0)
    for j,pc in enumerate(PCBT_PAIRS):yield 'pcbt','all',pc,g[:,j].sum(axis=0)
    for i,pt in enumerate(PT_LABELS):
        for j,pc in enumerate(PCBT_PAIRS):yield 'pt_pcbt',pt,pc,g[i,j]


def table(grids,categories,*,local=True):
    rows=[];transfers=[]
    allviews={gen:{(scope,pt,pc):a for scope,pt,pc,a in views(g) if local or scope=='inclusive'} for gen,g in grids.items()}
    for key in allviews['Sherpa']:
        scope,pt,pc=key
        for cat,c in enumerate(categories):
            ms={gen:metrics(a[key][cat]) for gen,a in allviews.items()}
            transfer=dict(scope=scope,pt_cell=pt,pcbt_cell=pc,child=c)
            for label,num,den in [('T_S_PP','Powheg+Pythia','Sherpa'),('T_PP_PH','Powheg+Herwig','Powheg+Pythia')]:
                for ratio_name in ('R_1c','R_lc','R_cl'):
                    a,b=ms[num],ms[den];r,e,status=ratio(a[ratio_name],a['sigma_'+ratio_name]**2,b[ratio_name],b['sigma_'+ratio_name]**2) if a[ratio_name] is not None and b[ratio_name] is not None else (None,None,'UNAVAILABLE_RATIO')
                    transfer[label+'_'+ratio_name]=r;transfer['sigma_'+label+'_'+ratio_name]=e;transfer[label+'_'+ratio_name+'_status']=status
            transfers.append(transfer)
            for gen,m in ms.items():rows.append(dict(scope=scope,pt_cell=pt,pcbt_cell=pc,child=c,generator=gen,**m,**{k:v for k,v in transfer.items() if k not in {'scope','pt_cell','pcbt_cell','child'}}))
    return rows,transfers


def coarse_current(encoded,pc):
    untagged=np.array(['100' in p.split('x') for p in PCBT_PAIRS])[pc]
    return np.where(~untagged,0,np.where(encoded<0,0,np.where(encoded<10000,1,2)))


def run(source_dir,output):
    output.mkdir(parents=True,exist_ok=True);ROOT.gROOT.SetBatch(True);start=time.time()
    definitions={};contract=[];accounting=[];excluded=[];match_domain=[]
    def save_grid(name,gen,g,categories):
        d=definitions.setdefault(name,dict(categories=categories,grids={}))
        if d['categories']!=categories:raise ValueError('Generator category mismatch')
        d['grids'][gen]=g
    for gen,filename in GENERATORS.items():
        path=source_dir/filename;f=ROOT.TFile.Open(str(path),'READ')
        if not f or f.IsZombie():raise OSError(path)
        print(f'{gen}: {path}',flush=True)
        baseline=None
        families=[('baseline','MuonCalibrationTruthParent',BASE_AXES+('jet_W_HyPER_ordered_fit_flavour',)),('Reconstruction','MuonCalibrationReconstructionTruthParent',family_axes('Reconstruction',False)),('SVPair','MuonCalibrationSVPairTruthParent',family_axes('SVPair',False)),('RawGN2','MuonCalibrationRawGN2TruthParent',W_CHARM_VARIABLES+('jet_W_HyPER_ordered_fit_flavour',))]
        for family,region,variables in families:
            h=_read_parent(f,region,variables);coord,w,v,edges,lows,centres=extract(h)
            for i in (1,2):validate_edges(edges[i],PT_EDGES)
            if family=='Reconstruction':
                mi=variables.index('wprobe_W_daughter_match_count')
                matches=np.rint(centres[mi]).astype(int)
                if np.any(~np.isin(matches[(w!=0)|(v!=0)],(-1,0,1,2))):
                    raise ValueError(f'{path}:{region}: invalid populated match-count domain')
                axis=h.GetAxis(mi)
                for b in range(axis.GetNbins()+2):
                    mask=coord[:,mi]==b
                    match_domain.append(dict(generator=gen,match_count=round(axis.GetBinCenter(b)),sumW=float(w[mask].sum()),sumW2=float(v[mask].sum()),flow='underflow' if b==0 else 'overflow' if b>axis.GetNbins() else 'physical'))
            key='NOSYS/'+region+'/hist_nd_'+'_vs_'.join(variables)+'_'+region
            contract.append(dict(generator=gen,sample=filename,file=str(path),ROOT_key=key,ROOT_class=h.ClassName(),dimensions=h.GetNdimensions(),axis_names=json.dumps(list(variables)),axis_titles=json.dumps([h.GetAxis(i).GetTitle() for i in range(h.GetNdimensions())]),axis_edges=json.dumps([e.tolist() for e in edges]),entries=h.GetEntries(),sumW=float(w.sum()),sumW2=float(v.sum()),truth_axis='jet_W_HyPER_ordered_fit_flavour',validity_axes=';'.join(x for x in variables if 'status' in x or 'match_count' in x),notes='Sherpa match count unavailable' if gen=='Sherpa' and family=='Reconstruction' else ''))
            fi=variables.index('jet_W_HyPER_ordered_fit_flavour');flav=np.rint(centres[fi]).astype(int)
            if np.any((flav<0)|(flav>8)):raise ValueError(f'{path}:{region}: invalid truth category')
            p1=np.searchsorted(PT_EDGES,lows[1],side='right')-1;p2=np.searchsorted(PT_EDGES,lows[2],side='right')-1
            rank1=np.rint(centres[3]).astype(int);rank2=np.rint(centres[4]).astype(int)
            valid=(p1>=0)&(p1<4)&(p2>=0)&(p2<=p1)&(rank1>=1)&(rank1<=6)&(rank2>=1)&(rank2<=6)
            excluded.append(dict(generator=gen,parent=region,excluded_sumW=float(w[~valid].sum()),excluded_sumW2=float(v[~valid].sum()),reason='outside half-open calibration pT / physical PCBT support',included_sumW=float(w[valid].sum())))
            w=w[valid];v=v[valid];flav=flav[valid];lows=[a[valid] for a in lows];centres=[a[valid] for a in centres]
            pt=np.array([PT_PAIRS.index((int(a),int(b))) for a,b in zip(p1[valid],p2[valid])]);pc=(rank1[valid]-1)*6+rank2[valid]-1
            def store(name,cat,labels):save_grid(name,gen,grid(w,v,pt,pc,flav,np.asarray(cat,dtype=int),len(labels)),labels)
            b=grid(w,v,pt,pc,flav,np.zeros(len(w),dtype=int),1)
            if baseline is None:baseline=b;save_grid('baseline',gen,b,['all'])
            delta=np.max(np.abs(b[...,:2]-baseline[...,:2]));scale=max(1.,np.max(np.abs(baseline[...,:2])))
            if delta>1e-9*scale:raise ValueError(f'{gen}:{family}: common support marginal mismatch {delta}')
            accounting.append(dict(generator=gen,family=family,maximum_marginal_difference=float(delta),scaled_tolerance=1e-9*scale,result='PASS'))
            encoded=lows[0];state=np.where(encoded<0,0,np.where(encoded<10000,3,np.where(encoded<20000,1,2)))
            if family=='baseline':
                store('current_sv',coarse_current(encoded,pc),['NONE_or_tagged_COUNT','BOTH','SINGLE_MERGED'])
                store('encoded_source',coord[valid,0],['underflow']+[f'{a:g}-{b:g}' for a,b in zip(edges[0],edges[0][1:])]+['overflow'])
            elif family=='Reconstruction':
                for axis,short in [('W_HyPER_mjj','mjj'),('hyper_mult3','mult3')]:
                    i=variables.index(axis);e=edges[i];cat=np.searchsorted(e,lows[i],side='right');cat=np.where(lows[i]<e[0],0,np.minimum(cat,len(e)))
                    labels=['underflow']+[f'{a:g}-{b:g}' for a,b in zip(e,e[1:])]+['overflow'];store(short+'_source',cat,labels)
                    match=np.rint(centres[variables.index('wprobe_W_daughter_match_count')]).astype(int)
                    if np.any(~np.isin(match,(-1,0,1,2))):
                        raise ValueError(f'{path}:{region}: unsupported W daughter match counts {np.unique(match)}')
                    store(short+'_match',cat*4+match+1,[label+'|match='+str(m) for label in labels for m in (-1,0,1,2)])
                    if short=='mjj':
                        for low,high in MJJ_WINDOWS:
                            validate_edges(e,(low,high));q=lows[i];store(f'mjj_{low:g}_{high:g}',np.where(q<0,2,np.where((q>=low)&(q<high),0,1)),['GOOD','BAD','INVALID'])
                    else:
                        for t in MULT3_THRESHOLDS:
                            validate_edges(e,(t,));q=lows[i];store(f'mult3_{t:g}',np.where(q<0,2,np.where(q>=t,0,1)),['HIGH','LOW','INVALID'])
            elif family=='SVPair':
                m1=lows[variables.index('jet_W1_HyPER_SV_mass')];m2=lows[variables.index('jet_W2_HyPER_SV_mass')];statepair=sv_state(m1,m2)
                if np.any(statepair!=state):raise ValueError('Encoded SV and individual validity disagree')
                store('sv_validity',statepair,['NONE','W1_ONLY','W2_ONLY','BOTH'])
                for axis,short in [('jet_W1_HyPER_SV_mass','mSV1'),('jet_W2_HyPER_SV_mass','mSV2')]:
                    i=variables.index(axis);e=edges[i];cat=np.searchsorted(e,lows[i],side='right');cat=np.where(lows[i]<e[0],0,np.minimum(cat,len(e)));store(short,cat,['underflow']+[f'{a:g}-{b:g}' for a,b in zip(e,e[1:])]+['overflow'])
                for thresholds in MSV_THRESHOLDS:
                    for axis in ('jet_W1_HyPER_SV_mass','jet_W2_HyPER_SV_mass'):validate_edges(edges[variables.index(axis)],thresholds)
                    def masscat(q):return np.where(q<0,0,1+np.searchsorted(thresholds,q,side='right'))
                    n=len(thresholds)+2;labels=['INVALID']+[f'VALID_{i}' for i in range(n-1)]
                    store('msv_'+ '_'.join(f'{t:g}' for t in thresholds),masscat(m1)*n+masscat(m2),[a+'x'+b for a in labels for b in labels])
            elif family=='RawGN2':
                c1=lows[7];c2=lows[8];s1=np.rint(centres[9]).astype(int);s2=np.rint(centres[10]).astype(int);status=np.rint(centres[14]).astype(int)
                invalid=(s1!=0)|(s2!=0)|(c1<0)|(c2<0)|(c1>1)|(c2>1)
                for label,axis in [('D1C_MAX',11),('EXACT1C',12),('EXACT1C_VS_LL',13)]:
                    for t in SCORE_THRESHOLDS[label]:
                        validate_edges(edges[axis],(t,));cat=np.where(invalid|(lows[axis]<0),2,np.where(lows[axis]>=t,1,0))
                        store(f'{label}_{t:g}',cat,['LOW','HIGH','INVALID'])
                    # Full stored scalar distribution includes its invalid sentinel.
                    q=np.searchsorted(edges[axis],lows[axis],side='right');q=np.where(lows[axis]<edges[axis][0],0,np.minimum(q,len(edges[axis])));store(label+'_source',q,['underflow']+[f'{a:g}-{b:g}' for a,b in zip(edges[axis],edges[axis][1:])]+['overflow'])
                for t in CVSL_THRESHOLDS:
                    validate_edges(edges[7],(t,));validate_edges(edges[8],(t,));store(f'ORDERED_CVSLIGHT_{t:g}',ordered_score(c1,c2,s1,s2,t),['LL','LH','HL','HH','INVALID'])
                score=np.where(invalid|(lows[13]<0),2,np.where(lows[13]>=.625,1,0))
                current=coarse_current(encoded,pc)
                store('S0',current,['NONE_or_tagged_COUNT','BOTH','SINGLE_MERGED'])
                store('S1',current*3+score,[a+'|'+b for a in ['NONE_or_tagged_COUNT','BOTH','SINGLE_MERGED'] for b in ['LOW','HIGH','INVALID']])
                store('S2',state,['NONE','W1_ONLY','W2_ONLY','BOTH'])
                store('S3',state*3+score,[a+'|'+b for a in ['NONE','W1_ONLY','W2_ONLY','BOTH'] for b in ['LOW','HIGH','INVALID']])
                store('ORDERED_PLUS_CURRENT',current*5+ordered_score(c1,c2,s1,s2,.7),[a+'|'+b for a in ['NONE_or_tagged_COUNT','BOTH','SINGLE_MERGED'] for b in ['LL','LH','HL','HH','INVALID']])
            print(f'  {family}: {len(w):,} selected sparse cells, marginal delta {delta:g}, {time.time()-start:.1f}s',flush=True)
            h.Delete();del coord,w,v,lows,centres
        # Audit reco counterparts directly, without interpreting them as truth.
        for family,region,variables in families:
            reco=region.replace('TruthParent','Parent');axes=tuple(x for x in variables if x not in ('jet_W_HyPER_ordered_fit_flavour','wprobe_W_daughter_match_count'))
            h=_read_parent(f,reco,axes);_,w,v,e,_,_=extract(h);contract.append(dict(generator=gen,sample=filename,file=str(path),ROOT_key='NOSYS/'+reco+'/hist_nd_'+'_vs_'.join(axes)+'_'+reco,ROOT_class=h.ClassName(),dimensions=h.GetNdimensions(),axis_names=json.dumps(list(axes)),axis_titles=json.dumps([h.GetAxis(i).GetTitle() for i in range(h.GetNdimensions())]),axis_edges=json.dumps([a.tolist() for a in e]),entries=h.GetEntries(),sumW=float(w.sum()),sumW2=float(v.sum()),truth_axis='',validity_axes=';'.join(x for x in axes if 'status' in x),notes='Reconstructed counterpart; data-safe schema, no data read'))
            h.Delete()
        f.Close()
    write_csv(output/'source_contract/SIGNAL_PARENT_CONTRACT.csv',contract);write_csv(output/'source_contract/COMMON_PARENT_ACCOUNTING.csv',accounting);write_csv(output/'source_contract/OUTSIDE_CALIBRATION_SUPPORT.csv',excluded)
    write_csv(output/'source_contract/MATCH_COUNT_DOMAIN.csv',match_domain)
    summary={};support=[]
    for name,d in definitions.items():
        rows,transfers=table(d['grids'],d['categories']);summary[name]=[r for r in rows if r['scope']=='inclusive']
        if name=='baseline':
            for scope,path in [('inclusive','r1c_inclusive'),('pt','r1c_by_pt'),('pcbt','r1c_by_pcbt'),('pt_pcbt','r1c_by_pt_pcbt')]:write_csv(output/'generator_transfer'/f'{path}.csv',[r for r in rows if r['scope']==scope])
            write_csv(output/'generator_transfer/lc_cl_asymmetry.csv',rows)
        elif name.endswith('_source'):
            family='reconstruction' if name.startswith(('mjj','mult3')) else 'sv' if name=='encoded_source' else 'scores'
            path='current_sv_encoding_composition' if name=='encoded_source' else name.replace('_source','')+'_composition'
            write_csv(output/family/(path+'.csv'),rows);write_csv(output/family/(name.replace('_source','')+'_transfer.csv'),transfers)
        elif name in ('mSV1','mSV2'):write_csv(output/'sv'/(name+'_composition.csv'),rows)
        elif name.endswith('_match'):write_csv(output/'reconstruction'/(name+'.csv'),rows)
        elif name=='current_sv':write_csv(output/'sv/current_sv_fit_binning_composition.csv',rows)
        else:
            family='reconstruction' if name.startswith(('mjj_','mult3_')) else 'sv' if name.startswith(('sv_','msv_')) else 'sv_score_interaction' if name in ('S0','S1','S2','S3','ORDERED_PLUS_CURRENT') else 'scores'
            write_csv(output/family/(name+'.csv'),rows)
        if not name.endswith(('_source','_match')) and name not in ('mSV1','mSV2'):
            for gen,g in d['grids'].items():
                for scope,pt,pc,a in views(g):
                    if scope!='pt_pcbt':continue
                    for i,child in enumerate(d['categories']):
                        for truth,flavours in GROUPS.items():
                            if truth=='1c':continue
                            vals=a[i,[FLAVOUR_INDEX[f] for f in flavours]].sum(axis=0);w,v,pos,neg=map(float,vals);neff=w*w/v if v>0 else None
                            status='NEGATIVE_NET' if w<0 else 'ZERO_SUPPORT' if v==0 else 'WARN_LOW_NEFF' if neff<25 else 'WARN_LARGE_NEGATIVE_FRACTION' if pos>0 and -neg/pos>.2 else 'HEALTHY'
                            support.append(dict(family=name.split('_')[0],candidate=name,child=child,generator=gen,pt_cell=pt,pcbt_cell=pc,truth_group=truth,sumW=w,sumW2=v,N_eff=neff,positive_weight_sum='',negative_weight_sum='',net_positive_cell_sum=pos,net_negative_cell_sum=neg,net_status=status,notes='Event-level sign sums unavailable from merged THnSparse; reported net-cell sign sums are lower bounds on cancellation. N_eff<25 flags >20% relative source error.'))
    write_csv(output/'support/SOURCE_SUPPORT_AUDIT.csv',support)
    (output/'source_summary.json').write_text(json.dumps(summary,indent=2,allow_nan=False)+'\n')
    (output/'source_contract/RUN.json').write_text(json.dumps(dict(source=str(source_dir),inputs=[dict(path=str(source_dir/f),bytes=(source_dir/f).stat().st_size,mtime_ns=(source_dir/f).stat().st_mtime_ns) for f in GENERATORS.values()],ROOT=ROOT.gROOT.GetVersion(),seconds=time.time()-start,closure_fits_run=False,postprocess_rebuild=False,low_neff_definition='N_eff<25 => >20% relative source uncertainty'),indent=2)+'\n')
    print(f'Complete: {len(definitions)} representations; {len(support)} support rows; {time.time()-start:.1f}s',flush=True)


def load_rows(path):
    with Path(path).open(newline='') as f:return list(csv.DictReader(f))


def truth_vector(row,group):
    return np.array([sum(float(row['N_'+f]) for f in GROUPS[group]),sum(float(row['V_'+f]) for f in GROUPS[group])])


def shape_contrast(rows,a,b):
    wa=np.array([truth_vector(r,a)[0] for r in rows]);wb=np.array([truth_vector(r,b)[0] for r in rows])
    va=sum(truth_vector(r,a)[1] for r in rows);vb=sum(truth_vector(r,b)[1] for r in rows)
    if np.any(wa<0) or np.any(wb<0):return None,'NEGATIVE_NET_CHILD',float(wa.sum()+wb.sum())
    if wa.sum()<=0 or wb.sum()<=0:return None,'ZERO_TRUTH_SUPPORT',float(wa.sum()+wb.sum())
    if (va>0 and wa.sum()**2/va<25) or (vb>0 and wb.sum()**2/vb<25):return None,'WARN_LOW_NEFF',float(wa.sum()+wb.sum())
    # A bounded template effect size, used only after proving non-negative net
    # distributions. No event-sign probability interpretation or SF Fisher claim.
    return float(.5*np.abs(wa/wa.sum()-wb/wb.sum()).sum()),'NONNEGATIVE_SUPPORTED',float(wa.sum()+wb.sum())


def proxy_mixture_decomposition(rows):
    """Central signed-template reweighting, not a causal assignment estimator.

    Change only nominal proxy-category totals to alternative totals, retaining
    every nominal conditional flavour vector. Source errors use the same delta
    method as the ratio tables, retaining shared-denominator covariance through
    derivatives of the independent flavour/category weighted sums.
    """
    groups={}
    for r in rows:
        groups.setdefault((r['scope'],r['pt_cell'],r['pcbt_cell']),{}).setdefault(r['generator'],{})[r['child']]=r
    out=[]
    for key,bygen in groups.items():
        for nominal,alternative in [('Sherpa','Powheg+Pythia'),('Powheg+Pythia','Powheg+Herwig')]:
            a,b=bygen[nominal],bygen[alternative]
            if set(a)!=set(b):raise ValueError(f'Proxy child mismatch at {key}')
            n=np.zeros(9);alt=np.zeros(9);nv=np.zeros(9);av=np.zeros(9);cf=np.zeros(9);active=[];status='SUPPORTED_TEMPLATE_REWEIGHT'
            for child in a:
                x,y=a[child],b[child];nx=np.array([float(x['N_'+f]) for f in W_FLAVOURS]);ny=np.array([float(y['N_'+f]) for f in W_FLAVOURS]);n+=nx;alt+=ny
                vx=np.array([float(x['V_'+f]) for f in W_FLAVOURS]);vy=np.array([float(y['V_'+f]) for f in W_FLAVOURS]);nv+=vx;av+=vy
                wx,wy=float(x['sumW']),float(y['sumW'])
                if wx==0 and wy==0 and float(x['sumW2'])==0 and float(y['sumW2'])==0:continue
                if wx<=0 or wy<0:status='UNSUPPORTED_PROXY_CHILD';continue
                cf+=nx*(wy/wx)
                active.append((nx,ny,vx,vy,wx,wy))
                if np.any(nx<0):status='SIGNED_CONDITIONAL_TEMPLATE' if status!='UNSUPPORTED_PROXY_CHILD' else status
            def r1(vec):return (vec[1]+vec[3])/vec[0] if vec[0]>0 and vec[1]+vec[3]>=0 else None
            nr,en,sn=ratio(n[1]+n[3],nv[1]+nv[3],n[0],nv[0]);ar,ea,sa=ratio(alt[1]+alt[3],av[1]+av[3],alt[0],av[0]);cr=None if status=='UNSUPPORTED_PROXY_CHILD' else r1(cf)
            share=(cr-nr)/(ar-nr) if None not in (nr,ar,cr) and ar!=nr else None
            if share is not None and (ar-nr)**2<=en**2+ea**2:
                share=None;status='PATHOLOGICAL_SOURCE_RATIO_CHANGE'
            variance=share_variance=den_variance=0.;indicator_ll=np.zeros(9);indicator_ll[0]=1;indicator_one=np.zeros(9);indicator_one[[1,3]]=1
            if cr is not None:
                for nx,ny,vx,vy,wx,wy in active:
                    fraction_ll=nx[0]/wx;fraction_one=(nx[1]+nx[3])/wx
                    grad_nom=wy/(wx*cf[0])*((indicator_one-fraction_one)-cr*(indicator_ll-fraction_ll))
                    grad_alt=(fraction_one-cr*fraction_ll)/cf[0]*np.ones(9)
                    variance+=float((vx*grad_nom**2+vy*grad_alt**2).sum())
                    den_variance+=float((vx*(wy/wx*(indicator_ll-fraction_ll))**2+vy*fraction_ll**2).sum())
                    if share is not None:
                        grad_nom_ratio=(indicator_one-nr*indicator_ll)/n[0];grad_alt_ratio=(indicator_one-ar*indicator_ll)/alt[0]
                        gn=(grad_nom+(share-1)*grad_nom_ratio)/(ar-nr);ga=(grad_alt-share*grad_alt_ratio)/(ar-nr)
                        share_variance+=float((vx*gn**2+vy*ga**2).sum())
                if den_variance>0 and cf[0]**2/den_variance<=1:
                    cr=share=None;status='PATHOLOGICAL_COUNTERFACTUAL_DENOMINATOR'
            out.append(dict(scope=key[0],pt_cell=key[1],pcbt_cell=key[2],nominal=nominal,alternative=alternative,R_1c_nominal=nr,R_1c_alternative=ar,R_1c_proxy_mixture_only=cr,sigma_R_1c_proxy_mixture_only=math.sqrt(variance) if cr is not None else None,fraction_of_R1c_shift_from_visible_proxy_mixture=share,sigma_fraction_of_shift=math.sqrt(share_variance) if share is not None else None,status=status,nominal_ratio_status=sn,alternative_ratio_status=sa,uncertainty='DELTA_METHOD_WITH_SHARED_DENOMINATOR_COVARIANCE',notes='Reweight signed nominal conditional flavour templates by alternative/nominal proxy-child totals; no Sherpa truth-assignment causal claim',**{'counterfactual_N_'+f:float(cf[i]) if cr is not None else None for i,f in enumerate(W_FLAVOURS)}))
    return out


def summarise(output):
    info=[];summary=json.loads((output/'source_summary.json').read_text());paths={'baseline':output/'generator_transfer/r1c_by_pt_pcbt.csv'}
    for family in ['reconstruction','sv','scores','sv_score_interaction']:
        for path in (output/family).glob('*.csv'):
            if path.stem in summary:paths[path.stem]=path
    for name,path in sorted(paths.items()):
        rows=load_rows(path)
        for gen in GENERATORS:
            local={}
            for r in rows:
                if r['generator']==gen and r['scope']=='pt_pcbt':local.setdefault((r['pt_cell'],r['pcbt_cell']),[]).append(r)
            for a,b in [('1c','ll'),('lc','cl'),('1c','cc'),('1c','b_containing')]:
                numerator=denom=eligible=0.;unsupported=0
                for key,block in local.items():
                    effect,status,weight=shape_contrast(block,a,b)
                    if weight>0:denom+=weight
                    if effect is None:unsupported+=1
                    else:numerator+=effect*weight;eligible+=weight
                    info.append(dict(representation=name,generator=gen,scope='pt_pcbt',pt_cell=key[0],pcbt_cell=key[1],contrast=a+'_vs_'+b,template_L1_half_distance=effect,distribution_status=status,pair_sumW=weight,eligible_weight_fraction=None,unsupported_cells=None))
                inc=[r for r in rows if r['generator']==gen and r['scope']=='inclusive'];effect,status,weight=shape_contrast(inc,a,b)
                info.append(dict(representation=name,generator=gen,scope='inclusive',pt_cell='all',pcbt_cell='all',contrast=a+'_vs_'+b,template_L1_half_distance=effect,distribution_status=status,pair_sumW=weight,eligible_weight_fraction=None,unsupported_cells=None))
                info.append(dict(representation=name,generator=gen,scope='conditional_average',pt_cell='all',pcbt_cell='all',contrast=a+'_vs_'+b,template_L1_half_distance=numerator/eligible if eligible else None,distribution_status='SUPPORTED_CELLS_ONLY',pair_sumW=eligible,eligible_weight_fraction=eligible/denom if denom else None,unsupported_cells=unsupported))
    common=[]
    comparison_sets={'factorial':('S0','S1','S2','S3'), 'score':('D1C_MAX_0.7','EXACT1C_0.5','EXACT1C_VS_LL_0.625','ORDERED_CVSLIGHT_0.7'), 'sv':('S2','msv_2000','msv_2000_6000'), 'probe':('S0','S2','S3','ORDERED_CVSLIGHT_0.7')}
    for setname,names in comparison_sets.items():
        for gen in GENERATORS:
            for contrast in ('1c_vs_ll','lc_vs_cl','1c_vs_cc','1c_vs_b_containing'):
                blocks={name:{(r['pt_cell'],r['pcbt_cell']):r for r in info if r['representation']==name and r['generator']==gen and r['scope']=='pt_pcbt' and r['contrast']==contrast} for name in names}
                good=set.intersection(*(set(k for k,r in block.items() if r['distribution_status']=='NONNEGATIVE_SUPPORTED') for block in blocks.values()))
                denominator=sum(max(0.,r['pair_sumW']) for r in blocks[names[0]].values())
                for name,block in blocks.items():
                    weight=sum(block[k]['pair_sumW'] for k in good)
                    common.append(dict(comparison=setname,representation=name,generator=gen,contrast=contrast,common_cells=len(good),common_weight_fraction=weight/denominator if denominator else None,template_L1_half_distance=sum(block[k]['pair_sumW']*block[k]['template_L1_half_distance'] for k in good)/weight if weight else None,notes='Identical supported pT/PCBT cells across representations; no negative net distributions admitted'))
    write_csv(output/'decision/COMMON_SUPPORT_CONTRAST.csv',common)
    write_csv(output/'decision/CONDITIONAL_TEMPLATE_CONTRAST.csv',info)
    write_csv(output/'sv_score_interaction/source_factorial_comparison.csv',[r for r in info if r['representation'] in ('S0','S1','S2','S3','ORDERED_PLUS_CURRENT')])
    # Required compact filenames collect only the explicitly small scans.
    groups={
      'reconstruction/mjj_candidate_scan.csv':[n for n in summary if n.startswith('mjj_') and n not in ('mjj_source','mjj_match')],
      'reconstruction/mult3_candidate_scan.csv':[n for n in summary if n.startswith('mult3_') and n not in ('mult3_source','mult3_match')],
      'sv/msv_candidate_scan.csv':[n for n in summary if n.startswith('msv_')],
      'scores/d1c_max_scan.csv':[n for n in summary if n.startswith('D1C_MAX_') and not n.endswith('_source')],
      'scores/exact1c_scan.csv':[n for n in summary if n.startswith('EXACT1C_') and not n.startswith('EXACT1C_VS') and not n.endswith('_source')],
      'scores/exact1c_vs_ll_scan.csv':[n for n in summary if n.startswith('EXACT1C_VS_LL_') and not n.endswith('_source')],
      'scores/ordered_cvslight_scan.csv':[n for n in summary if n.startswith('ORDERED_CVSLIGHT_')],
    }
    for dest,names in groups.items():
        combined=[]
        for name in names:
            for row in load_rows(paths[name]):combined.append(dict(candidate=name,**row))
        write_csv(output/dest,combined)
    for src,dest in [('sv/sv_validity.csv','sv/ordered_sv_validity.csv'),('sv/msv_2000.csv','sv/ordered_msv_composition.csv')]:
        write_csv(output/dest,load_rows(output/src))
    # Exact calibration coordinate population; union of matching W slots, never
    # double counted. SFc multiplicity remains determined by ordered truth jets.
    coordinates=[]
    for name,path in paths.items():
        if name.endswith('_match'):continue
        for coord,wp,ptbin in [('C77_20_40','77',0),('C65_20_40','65',0),('C65_60_140','65',2)]:
            grouped={}
            for row in load_rows(path):
                if row['scope']!='pt_pcbt':continue
                a,b=PT_PAIRS[PT_LABELS.index(row['pt_cell'])];p,q=row['pcbt_cell'].split('x')
                if not ((a==ptbin and p==wp) or (b==ptbin and q==wp)):continue
                key=(row['generator'],row['child']);g=grouped.setdefault(key,np.zeros((9,4)))
                for i,f in enumerate(W_FLAVOURS):g[i,0]+=float(row['N_'+f]);g[i,1]+=float(row['V_'+f])
            for (gen,child),g in grouped.items():coordinates.append(dict(coordinate=coord,representation=name,generator=gen,child=child,**metrics(g)))
    write_csv(output/'generator_transfer/problem_coordinate_populations.csv',coordinates)
    # Proxy meaning among truth-available events; retain unknown fraction.
    proxy=[]
    for family,candidates in [('mjj',MJJ_WINDOWS),('mult3',MULT3_THRESHOLDS)]:
        rows=load_rows(output/'reconstruction'/(family+'_match.csv'))
        for candidate in candidates:
            aggregate={}
            for r in rows:
                if r['scope']!='inclusive':continue
                label,match=r['child'].split('|match=');match=int(match)
                if label in ('underflow','overflow'):
                    category='INVALID' if label=='underflow' else 'BAD' if family=='mjj' else 'HIGH'
                else:
                    lo=-1. if label.startswith('-') else float(label.split('-')[0])
                    category='INVALID' if lo<0 else ('GOOD' if candidate[0]<=lo<candidate[1] else 'BAD') if family=='mjj' else ('HIGH' if lo>=candidate else 'LOW')
                key=(r['generator'],category);a=aggregate.setdefault(key,{m:[0.,0.] for m in (-1,0,1,2)})
                a[match][0]+=float(r['sumW']);a[match][1]+=float(r['sumW2'])
            for (gen,cat),a in aggregate.items():
                total=sum(v[0] for v in a.values());known=sum(a[m][0] for m in (0,1,2));wrong=a[0][0]+a[1][0]
                correct,e,status=ratio(a[2][0],a[2][1],known,a[0][1]+a[1][1]+a[2][1])
                # Correct subset covariance matters: use disjoint pass/fail formula.
                error=math.sqrt((wrong**2*a[2][1]+a[2][0]**2*(a[0][1]+a[1][1]))/known**4) if known>0 else None
                proxy.append(dict(generator=gen,family=family,candidate=str(candidate),child=cat,unknown_sumW=a[-1][0],match0_sumW=a[0][0],match1_sumW=a[1][0],match2_sumW=a[2][0],available_fraction=known/total if total>0 else None,correct_given_available=correct,sigma_correct_given_available=error,correct_certified_fraction=a[2][0]/total if total>0 else None,status=status,notes='Conditioned on matching availability; unavailable events are not certified mismatches.'))
    write_csv(output/'reconstruction/TRUTH_MATCH_PROXY_VALIDATION.csv',proxy)
    print('Summaries, coordinate slices and signed-safe contrasts written',flush=True)

def report(output):
    """Render the frozen source interpretation from sufficient-statistic tables.

    These decisions concern observation information, not closure or fit precision.
    Reports can be regenerated without rereading ROOT or changing production.
    """
    def document(path, text):
        target=output/path;target.parent.mkdir(parents=True,exist_ok=True)
        target.write_text(text.strip()+'\n')
    def mdtable(rows, columns):
        def fmt(value):
            if value is None or value=='':return 'UNAVAILABLE'
            if isinstance(value,(float,np.floating)):return f'{value:.6g}'
            return str(value)
        return '\n'.join(['| '+' | '.join(c[0] for c in columns)+' |',
                          '| '+' | '.join('---' for _ in columns)+' |']+
                         ['| '+' | '.join(fmt(r.get(c[1])) for c in columns)+' |' for r in rows])
    summary=json.loads((output/'source_summary.json').read_text())
    decomposition=[]
    for candidate in ('mjj_60_100','mult3_0.5'):
        decomposition.extend(dict(candidate=candidate,**r) for r in proxy_mixture_decomposition(load_rows(output/'reconstruction'/(candidate+'.csv'))))
    write_csv(output/'reconstruction/PROXY_MIXTURE_DECOMPOSITION.csv',decomposition)
    mixture_table=mdtable([r for r in decomposition if r['scope']=='inclusive'],[('Candidate','candidate'),('Nominal','nominal'),('Alternative','alternative'),('R nominal','R_1c_nominal'),('R proxy-mixture only','R_1c_proxy_mixture_only'),('sigma','sigma_R_1c_proxy_mixture_only'),('R alternative','R_1c_alternative'),('Fraction of shift','fraction_of_R1c_shift_from_visible_proxy_mixture'),('sigma fraction','sigma_fraction_of_shift')])
    common=load_rows(output/'decision/COMMON_SUPPORT_CONTRAST.csv')
    baseline=summary['baseline']
    def contrast(comparison,rep,kind,gen='Sherpa'):
        r=next(r for r in common if r['comparison']==comparison and r['representation']==rep and r['contrast']==kind and r['generator']==gen)
        return float(r['template_L1_half_distance']),float(r['common_weight_fraction'])
    def inclusive(rep,gen,child):
        return next(r for r in summary[rep] if r['generator']==gen and r['child']==child)
    composition=mdtable(baseline,[('Generator','generator'),('sumW','sumW'),('N_eff','N_eff'),('f_ll','f_ll'),('f_lc','f_lc'),('f_cl','f_cl'),('f_cc','f_cc'),('f_b','f_b_containing'),('R_1c','R_1c'),('sigma(R_1c)','sigma_R_1c')])
    transfers=mdtable([baseline[0]],[('Sherpa→PP','T_S_PP_R_1c'),('sigma','sigma_T_S_PP_R_1c'),('PP→PH','T_PP_PH_R_1c'),('sigma','sigma_T_PP_PH_R_1c')])
    pt=load_rows(output/'generator_transfer/r1c_by_pt.csv')
    pt=[{k:float(v) if k.startswith(('R_','T_')) and not k.endswith('_status') and v else v for k,v in r.items()} for r in pt if r['generator']=='Sherpa']
    pt_table=mdtable(pt,[('Ordered pT cell, GeV','pt_cell'),('Sherpa R_1c','R_1c'),('Sherpa→PP','T_S_PP_R_1c'),('PP→PH','T_PP_PH_R_1c')])
    coordinates=load_rows(output/'generator_transfer/problem_coordinate_populations.csv')
    local=[]
    selected_reps=('mjj_60_100','mult3_0.5','sv_validity','EXACT1C_VS_LL_0.625','ORDERED_CVSLIGHT_0.7')
    lookup={(r['coordinate'],r['representation'],r['child'],r['generator']):r for r in coordinates}
    for r in coordinates:
        if r['representation'] not in selected_reps:continue
        row=dict(r)
        for label,num,den in [('T_S_PP','Powheg+Pythia','Sherpa'),('T_PP_PH','Powheg+Herwig','Powheg+Pythia')]:
            a=lookup[(r['coordinate'],r['representation'],r['child'],num)];b=lookup[(r['coordinate'],r['representation'],r['child'],den)]
            t,e,status=ratio(float(a['R_1c']),float(a['sigma_R_1c'])**2,float(b['R_1c']),float(b['sigma_R_1c'])**2) if a['R_1c'] and b['R_1c'] else (None,None,'UNAVAILABLE_RATIO')
            row[label]=t;row['sigma_'+label]=e;row[label+'_status']=status
        local.append(row)
    write_csv(output/'decision/TARGET_CANDIDATE_COMPARISON.csv',local)
    local_table=mdtable([r for r in local if r['generator']=='Sherpa' and r['representation'] in ('mjj_60_100','mult3_0.5') and r['child']!='INVALID'],[('Coordinate','coordinate'),('Candidate','representation'),('Child','child'),('R_1c','R_1c'),('sigma','sigma_R_1c'),('R status','R_1c_status'),('Sherpa→PP','T_S_PP'),('PP→PH','T_PP_PH')])
    # This integrated sign audit does not certify fit-bin support.
    pilot=('100x77','77x100','100x65','65x100');gates=[]
    for rep,family in [('mjj_60_100','reconstruction'),('mult3_0.5','reconstruction'),('sv_validity','sv'),('EXACT1C_VS_LL_0.625','scores'),('ORDERED_CVSLIGHT_0.7','scores'),('ORDERED_PLUS_CURRENT','sv_score_interaction')]:
        rr=load_rows(output/family/(rep+'.csv'))
        for ptlabel in PT_LABELS:
            for parent in pilot:
                block=[r for r in rr if r['scope']=='pt_pcbt' and r['pt_cell']==ptlabel and r['pcbt_cell']==parent]
                negatives=[(r['generator'],r['child'],f) for r in block for f in W_FLAVOURS if float(r['N_'+f])<0]
                gates.append(dict(candidate=rep,pt_cell=ptlabel,pcbt_cell=parent,negative_components=len(negatives),status='NEGATIVE_NET_COMPONENT' if negatives else 'INTEGRATED_NONNEGATIVE_ONLY',notes='All three generators, nine ordered truth classes; neither component zeros nor sign counts establish total-likelihood failure; audit preprocessing and current-SV/background/expectation support'))
    write_csv(output/'support/SOURCE_COMPONENT_GATE.csv',gates)
    gate_table=mdtable([dict(candidate=name,nonnegative=sum(r['status']=='INTEGRATED_NONNEGATIVE_ONLY' for r in gates if r['candidate']==name),total=sum(r['candidate']==name for r in gates)) for name in dict.fromkeys(r['candidate'] for r in gates)],[('Candidate','candidate'),('Cells with no negative integrated components','nonnegative'),('Pilot cells','total')])
    coordinates=[{k:float(v) if k in ('R_1c','f_b_containing','A_lc_cl') else v for k,v in r.items()} for r in coordinates if r['representation']=='baseline']
    coordinate_table=mdtable(coordinates,[('Coordinate population','coordinate'),('Generator','generator'),('R_1c','R_1c'),('f_b','f_b_containing'),('A_lc_cl','A_lc_cl')])
    contracts=load_rows(output/'source_contract/SIGNAL_PARENT_CONTRACT.csv')
    for r in contracts:r['parent']=r['ROOT_key'].split('/')[1]
    document('source_contract/SIGNAL_PARENT_CONTRACT.md',f'''
# Full-stat signal source contract

Authoritative inputs are the three exact files under `{PRODUCTION}`. The CSV
contains the exact ROOT keys, classes, dimensions, axis names/titles/edges,
entries, SumW and SumW2; no parent substitution or file discovery was used.
`source_contract/RUN.json` records sizes, mtimes, ROOT version and elapsed time.

{mdtable(contracts,[('Sample','generator'),('Parent','parent'),('D','dimensions'),('Entries','entries'),('sumW','sumW'),('sumW2','sumW2')])}

All 24 required signal objects exist. The four truth parents have dimensions
6 (baseline), 9 (reconstruction), 8 (SV pair), 16 (raw/ordered GN2).
Their reco counterparts are data-safe schemas of dimensions 5, 7, 7, 15;
data files were not needed or read for this source study.

All families share the baseline selection and match flavour/pT/PCBT marginals
in contents and SumW2. Maximum absolute difference is 6.781192496e-9; the
existing scaled tolerance is 1e-9 times the maximum baseline content/variance.
The analysis uses half-open [20,40), [40,60), [60,140), [140,400) GeV bins,
ordered W1≥W2 pT cells and all six physical PCBT ranks. Excluded pT/flow
support is explicitly tabulated in OUTSIDE_CALIBRATION_SUPPORT.csv.

Reconstruction has mjj, mult3 and MC match-count jointly with baseline
coordinates. SV pair has individual masses jointly with baseline coordinates.
Raw GN2 has primitive ordered scores, statuses, scalar scores and encoded SV
jointly. No parent contains individual mSV1/mSV2 jointly with charm scores,
or reconstruction proxies jointly with individual masses/charm scores.
Separate marginal parents cannot be joined into an event-level cross-product.

Sherpa has ordered fitted truth flavour but lacks usable upstream W matching:
its match count is unavailable. PP/PH provide partial match-count information.
Unknown matching is not counted as wrong assignment.
''')
    document('source_contract/OBSERVABLE_DEFINITIONS.md','''
# Authoritative observable definitions

Sources: Root/Variables.cc (`averageLightJetsSVMass`, `lightJetsSVState`,
GN2 probability/status and charm-score helpers),
Root/TtbarSingleLeptonCalibrationFrame.cc (column definitions/selection),
FastFramesConfig/TtbarSingleLeptonCalibration.yml (source axes),
Fit/src/config_tools/region_renderer.py (`cl_enhanced_sv_mass_binning`).

W1 is the higher-pT reconstructed HyPER W jet (first index on a pT tie),
W2 is the lower-pT jet (second index on a tie). All pT, PCBT, mass, score and
truth coordinates use that ordering. Fitted flavour is l=0,c=1,b=2; ordered
code = 3*f(W1)+f(W2), hence ll,lc,lb,cl,cc,cb,bl,bc,bb. lc and cl stay distinct.
One-charm = lc+cl; b-containing = lb+bl+cb+bc+bb. No extra truth category exists.

Valid individual SV mass is finite and strictly positive. Invalid/no-SV is
-1000 MeV. The source positive-mass bin beginning at zero therefore contains
positive masses, not physical zero-SV events. Encoded W SV is:

* neither valid / invalid indices: -1000 MeV;
* both valid: min((m1+m2)/2, 9900) MeV;
* W1 only: min(10000+m1,19900) MeV;
* W2 only: min(20000+m2,29900) MeV.

The encoding preserves single-probe identity before likelihood coarsening;
both-valid averaging already loses ordered masses. The event helper's state
IDs are both=0,W1only=1,W2only=2,neither=3. Diagnostic labels NONE,W1_ONLY,
W2_ONLY,BOTH are named categories, not a replacement of that integer ABI.

Current likelihood SV0: if either probe is PCBT100, bin edges are
[-1000,0,10000,26000] MeV: NONE, BOTH, SINGLE_MERGED. W1-only and W2-only
are merged. With neither probe PCBT100, [-1000,26000] gives one count and
discards SV state entirely. Source content AND SumW2 above 26000 are zero
in these three signal files; this observation is not a general flow policy.

C_i = pc_i/(pc_i+pu_i+ptau_i). This is charm versus light, not charm versus b.
Probability statuses: 0 valid; 1 invalid jet index; 2 vector bounds;
3 nonfinite probabilities; 4 outside [0,1]; 5 nonpositive probability sum or
CvsLight denominator. Event status is 0 both valid, 1 invalid W1,
2 invalid W2, 3 both invalid. CvsLight invalid sentinel is -1000;
derived scalar invalid sentinel is -1. Both per-probe statuses must be valid.

PLL=(1-C1)(1-C2); PLC=(1-C1)C2; PCL=C1(1-C2); PCC=C1*C2.
D1C_MAX=max(C1,C2). EXACT1C=PLC+PCL.
EXACT1C_VS_LL=(PLC+PCL)/(PLL+PLC+PCL), undefined denominator → -1.
PCC is explicitly omitted from the last denominator. Thus C1=C2=0.9 gives
EXACT1C=0.18 and EXACT1C_VS_LL≈0.947 despite PCC=0.81.
Stored scalar axes are read directly; scalars are not recomputed from coarse
primitive source bins for scans.

mjj is the invariant mass of the two reconstructed W jet four-vectors in GeV.
mult3 is HyPER TopHad*TopLep*WHad confidence. Individual mSV uses MeV.
Candidate thresholds must coincide with exact stored axis edges.

PCBT labels name exclusive intervals: 100→100–90, 90→90–85, 85→85–77,
77→77–70, 70→70–65, 65→65–0. C77 is rank4, C65 rank6. Problem-coordinate
population tables take the union of either matching W slot without double
counting; they are population diagnostics, not fitted SF biases.
''')
    score_rows=[]
    for rep,threshold,categories,ordered,meaning in [
        ('D1C_MAX',.7,3,False,'max retains either charm-like probe; ordering and cc rejection are weak'),
        ('EXACT1C',.5,3,False,'suppresses double-high more directly, still symmetric in probes'),
        ('EXACT1C_VS_LL',.625,3,False,'good 1c/ll contrast; symmetric and omits cc from denominator'),
        ('ORDERED_CVSLIGHT',.7,5,True,'LH and HL resolve lc/cl; HH exposes cc/b contamination')]:
        name=f'{rep}_{threshold:g}';rows=summary[name]
        def eff(kind):return contrast('score',name,kind)[0]
        inv=next(r for r in rows if r['generator']=='Sherpa' and r['child']=='INVALID')
        total=sum(r['sumW'] for r in rows if r['generator']=='Sherpa')
        transfer=[r['T_S_PP_R_1c'] for r in rows if r['generator']=='Sherpa' and r['child']!='INVALID']
        score_rows.append(dict(representation=rep,threshold=threshold,categories=categories,preserves_order=ordered,
            conditional_1c_ll_contrast=eff('1c_vs_ll'),conditional_lc_cl_contrast=eff('lc_vs_cl'),
            conditional_1c_cc_contrast=eff('1c_vs_cc'),conditional_1c_b_contrast=eff('1c_vs_b_containing'),
            invalid_fraction=inv['sumW']/total,minimum_active_child_N_eff=min(r['N_eff'] for r in rows if r['generator']=='Sherpa' and r['child']!='INVALID'),
            T_S_PP_min=min(x for x in transfer if x is not None),T_S_PP_max=max(x for x in transfer if x is not None),
            pt_stability='cell-dependent; see scan and common-support tables',pcbt_stability='contrast computed conditionally on fixed pT/PCBT',
            uncertainty='source SumW2; not fit precision',physical_interpretation=meaning))
    write_csv(output/'scores/score_comparison.csv',score_rows)
    score_table=mdtable(score_rows,[('Representation','representation'),('Categories incl. invalid','categories'),('Ordered','preserves_order'),('1c/ll contrast','conditional_1c_ll_contrast'),('lc/cl contrast','conditional_lc_cl_contrast'),('1c/cc contrast','conditional_1c_cc_contrast'),('1c/b contrast','conditional_1c_b_contrast')])
    frozen=[]
    for trial,parent,axes,edges,cats,observation in [
        ('W10_mjj','Reconstruction',('W_HyPER_mjj',),(60.,100.),('GOOD','BAD','INVALID'),'current_sv'),
        ('W11_mult3','Reconstruction',('hyper_mult3',),(.5,),('HIGH','LOW','INVALID'),'current_sv'),
        ('W20_svState','SVPair',('jet_W1_HyPER_SV_mass','jet_W2_HyPER_SV_mass'),(),('NONE','W1_ONLY','W2_ONLY','BOTH'),'counts'),
        ('W30_exact1cVsLL','RawGN2',W_CHARM_VARIABLES[13:15]+W_CHARM_VARIABLES[9:11],(.625,),('LOW','HIGH','INVALID'),'current_sv'),
        ('W31_orderedCvsLight','RawGN2',W_CHARM_VARIABLES[7:11],(.7,),('LL','LH','HL','HH','INVALID'),'counts')]:
        variables=tuple(json.loads(next(r['axis_names'] for r in contracts if r['parent']=='MuonCalibration'+parent+'TruthParent')))
        if not set(axes)<=set(variables):raise ValueError(f'{trial}: cut axes absent from exact parent: {axes}')
        frozen.append(dict(trial=trial,truth_parent='MuonCalibration'+parent+'TruthParent',reco_parent='MuonCalibration'+parent+'Parent',source_axes=json.dumps(variables),cut_axes=';'.join(axes),thresholds=json.dumps(edges),categories=';'.join(cats),observation=observation,within_child_fit_edges_MeV='[-1000,26000]' if observation=='counts' else 'same as W00',pt_edges_GeV=json.dumps(PT_EDGES),ordered_pt_cells=json.dumps(PT_LABELS),pcbt_parents=';'.join(pilot),truth_order=';'.join(W_FLAVOURS),data_available='RECO_SCHEMA',mc_available='ALL_THREE_SIGNALS',flow_policy='preserve W00 encoded-SV support; proxy invalid separate; physical score=1 high; candidate overflow final category',ownership='existing W parent rate and universal SFs; no child NF or new migration',support='geometry frozen; actual template/preprocessing support gate required'))
    write_csv(output/'decision/FROZEN_CANDIDATES.csv',frozen)
    factorial=mdtable([dict(representation=name,one=contrast('factorial',name,'1c_vs_ll')[0],ordered=contrast('factorial',name,'lc_vs_cl')[0]) for name in ('S0','S1','S2','S3')],[('Representation','representation'),('1c/ll contrast','one'),('lc/cl contrast','ordered')])
    rec_table=mdtable(summary['mjj_60_100']+summary['mult3_0.5'],[('Generator','generator'),('Child','child'),('sumW','sumW'),('N_eff','N_eff'),('R_1c','R_1c'),('f_b','f_b_containing'),('Sherpa→PP','T_S_PP_R_1c'),('PP→PH','T_PP_PH_R_1c')])
    validity_table=mdtable(summary['sv_validity'],[('Generator','generator'),('State','child'),('N_eff','N_eff'),('f_lc','f_lc'),('f_cl','f_cl'),('f_cc','f_cc'),('f_b','f_b_containing'),('R_1c','R_1c')])
    scalar_table=mdtable(summary['EXACT1C_VS_LL_0.625'],[('Generator','generator'),('Child','child'),('f_1c','f_1c'),('f_cc','f_cc'),('f_b','f_b_containing'),('Sherpa→PP','T_S_PP_R_1c'),('PP→PH','T_PP_PH_R_1c')])
    ordered_table=mdtable(summary['ORDERED_CVSLIGHT_0.7'],[('Generator','generator'),('Child','child'),('N_eff','N_eff'),('f_lc','f_lc'),('f_cl','f_cl'),('f_cc','f_cc'),('f_b','f_b_containing'),('Sherpa→PP','T_S_PP_R_1c'),('PP→PH','T_PP_PH_R_1c')])
    sv_contrast_table=mdtable([dict(representation=name,one=contrast('sv',name,'1c_vs_ll')[0],ordered=contrast('sv',name,'lc_vs_cl')[0],bottom=contrast('sv',name,'1c_vs_b_containing')[0]) for name in ('S2','msv_2000','msv_2000_6000')],[('SV representation','representation'),('1c/ll','one'),('lc/cl','ordered'),('1c/b','bottom')])
    probe_table=mdtable([dict(representation=name,one=contrast('probe',name,'1c_vs_ll')[0],ordered=contrast('probe',name,'lc_vs_cl')[0]) for name in ('S0','S2','S3','ORDERED_CVSLIGHT_0.7')],[('Observation family','representation'),('1c/ll contrast','one'),('lc/cl contrast','ordered')])
    proxy_rows=load_rows(output/'reconstruction/TRUTH_MATCH_PROXY_VALIDATION.csv')
    proxy_rows=[{k:float(v) if k in ('available_fraction','correct_given_available') and v else v for k,v in r.items()} for r in proxy_rows if (r['family']=='mjj' and r['candidate']=='(60.0, 100.0)') or (r['family']=='mult3' and r['candidate']=='0.5')]
    proxy_table=mdtable(proxy_rows,[('Generator','generator'),('Proxy','family'),('Child','child'),('Matching available','available_fraction'),('Correct | available','correct_given_available')])
    s0=contrast('factorial','S0','1c_vs_ll')[0];s1=contrast('factorial','S1','1c_vs_ll')[0]
    s2=contrast('factorial','S2','1c_vs_ll')[0];s3=contrast('factorial','S3','1c_vs_ll')[0]
    document('muon_tag_feasibility/MUON_TAG_INPUT_AUDIT.md','''
# Muon top-b tag-side feasibility

MUON_TAG_VARIANT_FEASIBILITY=REQUIRES_NEW_FASTFRAMES

Root/TtbarSingleLeptonCalibrationFrame.cc and the live YAML apply the muon
HyPER bLep85+bHad77 selection before all W baseline, reconstruction, SV-pair,
raw-score and W-origin parents are filled. Their audited axes contain W
coordinates, not the joint bLep/bHad PCBT responses. Tightening bLep85→77
requires event-by-event bLep rank jointly with the W coordinates; this was not
stored. A fail85 complement also requires events rejected before these parents.

Electron_basic_final_HyPER_BQualityDiagnosticsReco/Truth does contain detailed
tag-side information, but is an ELECTRON population. It cannot stand in for
the muon W-probe population. Selected 1D controls cannot reconstruct the joint
alternative muon likelihood.

No tag-side source scan is performed. No tag-side candidate is retained.
For a later dedicated tag study the exact missing input is a pre-tag MUON
HyPER parent with bLep and bHad PCBT ranks jointly with ordered W pT/PCBT,
flavour and reconstruction coordinates, including fail-tag events. This task
requires no new FastFrames for its retained observation candidates.
''')
    document('decision/PREFIT_CANDIDATE_SELECTION.md','''
# Frozen pre-fit observation definitions

No candidate closure fits or truth-profile penalties were used. These are
source-motivated definitions, conditional on template support before any fit.
No transfer or independent child rate is introduced.

Pilot parent scope: 100x77,77x100,100x65,65x100; all ten ordered common-pT
cells [20,40),[40,60),[60,140),[140,400) GeV initially audited. Preserve every
other W parent unsplit. This is an explicit population subset, not a global
truth-category cut. Parents with one PCBT100 probe contain 95–96% of 1c in
the problematic coordinate populations. If a pilot pT cell fails support,
retain its entire original unsplit parent via an explicit pT/PCBT whitelist;
do not drop its events or truth components. The final fit whitelist requires
the actual template/support audit and is not silently selected by this report.

| Trial | Source truth/reco parent | Exact observation | Purpose |
| --- | --- | --- | --- |
| W10_mjj | MuonCalibrationReconstructionTruthParent/Parent | GOOD: 60≤mjj<100 GeV; BAD: all other nonnegative mjj; INVALID: mjj<0 or underflow | exhaustive quality/composition contrast |
| W11_mult3 | same | HIGH: mult3≥0.5; LOW: 0≤mult3<0.5; INVALID: negative/underflow | confidence/composition contrast |
| W20_svState | MuonCalibrationSVPairTruthParent/Parent | NONE, W1_ONLY, W2_ONLY, BOTH, valid individual mSV>0 | recover single-probe SV identity |
| W30_exact1cVsLL | MuonCalibrationRawGN2TruthParent/Parent | LOW:<0.625, HIGH:≥0.625, INVALID: per-probe status nonzero or stored scalar<0 | scalar 1c/ll control |
| W31_orderedCvsLight | same | t=0.7; LL both<t; LH C1<t,C2≥t; HL C1≥t,C2<t; HH both≥t; INVALID if either status nonzero/score invalid | preserve ordered probe-flavour response |

Keep current encoded SV as the within-child observable for W10,W11,W30.
W20 is four ordered-validity COUNTS. W31 is five ordered-CvsLight COUNTS,
replacing the current three-bin SV observation only in its pilot parents.
This tests an observation replacement, not a guaranteed additive-information
gain. It does not create a 15-bin SV×score model as the first trial: that
cross-product has worse signed support. Aggregate current encoded SV over
its existing [-1000,26000) MeV fit support for these counts; retain its current
under/overflow convention. Signal content/SumW2 beyond 26000 are zero, but
background/data support must be checked before asserting equal populations.
All raw source-bin low edges implement half-open categories exactly; t=1
valid endpoint belongs to HIGH/HH. Include overflow in BAD (mjj), HIGH
(mult3/valid scores), or the last valid mass category. Probability-status
invalid states override scalar/primitive category labels. Preserve physical
no-SV separately. Empty invalid populations remain accounted for; do not
introduce free parameters for them.

Every child retains ordered truth ll,lc,lb,cl,cc,cb,bl,bc,bb in MC; data has
the same reco child geometry without truth. No source identity is substituted.
The PCBT mappings remain 100–90,90–85,85–77,77–70,70–65,65–0; pT mapping
and physical SF multiplicities are unchanged. All sources are MC usable;
reco parents are available in the common data-safe production schema.

Optional ordered mass: NOT retained for the first matrix. Two valid bins at
2000 MeV were studied (invalid×[0,2000)×[2000,∞), nine ordered children).
They improve b separation, add negligible 1c/ll or lc/cl information beyond
validity on common support, and worsen rare-component signed support.
The 6000 MeV third-bin tail has zero SumW and SumW2 in all three signals.
No W21 is justified before a separate support treatment is demonstrated.

Support prerequisite: actual nine ordered flavour templates × child × current
SV bin × pT/PCBT must be finite and compatible with the maintained expectation
and documented preprocessing. An empty single component is not an empty total
likelihood bin. An integrated component sign audit does not establish total
likelihood support or justify automatic exclusion.
No clipping, nominal fill, hidden bin deletion, altered MC-stat model or
ad hoc child normalisation is authorised. Retain the whole unsplit cell if the
candidate cannot be supported. Rerun source tests after any support/binning
experiment and label that experiment separately.

W32_orderedMSV_plus_exact1cVsLL is not constructible from these marginal
parents; do not fabricate an event join. W40_bestReco_plus_bestProbe is also
not constructible as a joint observation from the existing source schema.
No tag-side candidate is available from these selected parents.
''')
    document('decision/SOURCE_PHYSICS_DECISION.md',f'''
# Source physics decision — completed 1 October signal production

The analysis endpoint is an observation-information diagnosis and a pre-fit
freeze. It does not establish a unique cause of fitted SFc bias. No candidate
fit was run; the validated bLep architecture, W SF/AntiSF algebra and all
production inputs were left untouched.

The current fixed-composition W model shares Norm_W_lcl per ordered pT pair
over ll/lc/cl, with separate existing Norm_W_lb and Norm_W_bl owners; optional
extra-pair factors follow W00's settings. It does not have one common rate
factor spanning every ordered truth class. Each candidate child must inherit
its exact existing sample's factors. In particular, the common lcl rate alone
cannot change R1c, so flavour-composition differences can project onto SFs.

An informative observable can expose a conflict with fixed nominal flavour
composition; it does not create a missing rate/acceptance direction. Improved
source discrimination may therefore yield a better identified fit, a clearer
model failure, or extra conditional-shape bias. The future matched recovery/
covariance/closure controls must distinguish these outcomes. No closure
improvement is inferred from the source effect sizes below.

## Inclusive composition and generator transfers

{composition}

{transfers}

Independent-generator source errors use SumW2 and the delta method. Fractions
retain signed yields; negative/pathological denominator ratios are flagged.

{pt_table}

{coordinate_table}

The coordinate tables are unions of matching probe slots, not SF response
derivatives. C77 denotes exclusive 77–70; C65 denotes 65–0.

## Reconstruction candidates

The first six rows below are mjj [60,100), the next rows mult3≥0.5.

{rec_table}

GOOD mjj retains {100*inclusive('mjj_60_100','Sherpa','GOOD')['sumW']/baseline[0]['sumW']:.1f}%,
{100*inclusive('mjj_60_100','Powheg+Pythia','GOOD')['sumW']/baseline[1]['sumW']:.1f}%,
{100*inclusive('mjj_60_100','Powheg+Herwig','GOOD')['sumW']/baseline[2]['sumW']:.1f}%
of Sherpa,PP,PH net yields. BAD has the larger source transfer and greater b fraction.
Both differ from unity: a good-mass cut does not remove the source mismatch.
mult3 HIGH retains {100*inclusive('mult3_0.5','Sherpa','HIGH')['sumW']/baseline[0]['sumW']:.1f}%,
{100*inclusive('mult3_0.5','Powheg+Pythia','HIGH')['sumW']/baseline[1]['sumW']:.1f}%,
{100*inclusive('mult3_0.5','Powheg+Herwig','HIGH')['sumW']/baseline[2]['sumW']:.1f}%.
Its b contamination is lower than LOW in all generators.
These are complementary populations, not proposals to throw away BAD/LOW.
The 50–110 and 70–90 windows and mult3 .25/.75 controls are in the scan tables;
60–100 and .5 retain useful support and visible mixture separation without
threshold tuning against fitted SFs.

Holding nominal within-category flavour composition fixed and changing only
GOOD/BAD or HIGH/LOW totals to the alternative totals gives:

{mixture_table}

This is a signed-template source decomposition. Delta-method errors retain
the shared conditional-denominator and ratio-change covariance; it is not a
causal assignment fraction or a significance test. Visible migration explains only
a small part of inclusive R1c transfer; most of the generator difference remains
within the quality categories. A quality-transfer nuisance alone is therefore
not justified as the next correction. It does not exclude generator-dependent
latent assignment mixtures within a proxy category, which Sherpa truth matching
cannot currently establish.

PP/PH matching availability is partial:

{proxy_table}

Unknown truth is not a mismatch.
These validate proxy meaning internally in PP/PH, not a Sherpa causal chain.

## Ordered information and the scalar-score question

The comparison below conditions on identical supported pT/PCBT cells across
representations. Half-L1 is a template effect size after proving nonnegative
net category distributions and N_eff≥25 for both truth classes. It is not MI,
ROC, significance, Fisher information or predicted SF precision.

{score_table}

Ordered CvsLight:

{ordered_table}

LH/HL are strongly oriented. HH has enhanced cc and b; expose and support
check it rather than interpreting it as pure one-charm.

Scalar exact1c_vs_ll:

{scalar_table}

It can discriminate but cannot orient jets.

Ordered SV validity:

{validity_table}

W1_ONLY is dominantly cl and W2_ONLY dominantly lc.
The current likelihood merges the two single states and both-valid mass order.
On identical supported cells:

{sv_contrast_table}

Eligible weight is respectively
{100*contrast('sv','S2','1c_vs_ll')[1]:.1f}%,
{100*contrast('sv','S2','lc_vs_cl')[1]:.1f}%,
{100*contrast('sv','S2','1c_vs_b_containing')[1]:.1f}%.
It is mainly added bottom-contamination information with a substantial
support penalty, not evidence for finer charm-calibration mass binning.

## Required SV × score factorial

S0=current SV, S1=S0×exact1c_vs_ll .625,
S2=ordered validity, S3=S2×exact1c_vs_ll .625.

{factorial}

Common supported weight is {100*contrast('factorial','S0','1c_vs_ll')[1]:.1f}%
for 1c/ll and {100*contrast('factorial','S0','lc_vs_cl')[1]:.1f}% for lc/cl.
The scalar 1c/ll gain is {s1-s0:.5f} before and {s3-s2:.5f} after
ordered validity: unchanged.
Ordered validity improves orientation by itself. Therefore coarse validity
merging does not explain the scalar score's weakness. This factorial cannot
test actual individual-mass × score interactions: that joint parent is absent.

The direct probe-family comparison also uses an identical support intersection,
rather than comparing effect sizes from different eligibility masks:

{probe_table}

Common weight fractions are {100*contrast('probe','S0','1c_vs_ll')[1]:.1f}%
for 1c/ll and {100*contrast('probe','S0','lc_vs_cl')[1]:.1f}% for lc/cl.

## Local robustness of the reconstruction candidates

{local_table}

The inclusive purity ordering does NOT imply uniform transfer improvement.
C65 at 60–140 GeV has a small ll denominator: the table flags low-effective-
statistics denominators. mult3 HIGH and LOW likewise give opposite, uncertain
transfer shifts there. Do not choose a universal quality threshold by these
ratios or call a proxy generator-stable in every calibration cell. PH supports
the qualitative proxy interpretation, not removal of local composition mismatch.

## Explicit explanations A–F for the weak scalar-score fit gain

* A (PCBT redundancy): partly, but not fully. The fixed-pT/PCBT common-support
  scalar gain in 1c/ll contrast is material. No source result establishes
  profiled SF information after parent rates/gammas.
* B (ordering loss): supported. Scalar scores are symmetric under jet exchange;
  ordered CvsLight's conditional lc/cl effect is substantially larger.
* C (cc omission): algebraically supported; high-score cc leakage exists, but
  its small inclusive rate does not establish it as the main global cause.
* D (coarse SV blocks score): not supported for validity; factorial score gain
  is unchanged. Actual mass × score unlocking is unavailable, not disproved.
* E (generator instability): partly supported. Even a high-purity scalar
  category has non-unity source transfers, with strong local variation.
* F (only some cells): supported as heterogeneity, not a precision claim.
  Tables show conditional support, contrasts and differing local transfers;
  a fit/covariance study is needed to quantify where information survives.

## Answers to the 25 physics questions

1. Sherpa/PP inclusive R1c is {baseline[0]['R_1c']:.5f}/{baseline[1]['R_1c']:.5f};
   transfer {baseline[0]['T_S_PP_R_1c']:.5f}±{baseline[0]['sigma_T_S_PP_R_1c']:.5f}.
2. The transfer ranges 0.676–0.895 across ordered pT cells; PCBT-local results
   are preserved in r1c_by_pcbt.csv and r1c_by_pt_pcbt.csv. Global agreement
   cannot replace a local source reference.
3. It is not confined to bad coordinates. C77 low-pT has transfer ≈0.511;
   C65 low/high ≈0.900/0.880 but is ≈86–91% b-containing. Their couplings differ.
4. Yes: mjj BAD exposes lower R1c, greater b contamination and a larger source transfer.
5. Yes: LOW mult3 exposes greater b contamination and a larger transfer.
6. mjj gives the stronger good/bad transfer contrast; mult3 is the stronger
   b-purity/match-quality handle. Both merit separate matched trials.
7. Yes in both proxies. This is association, not a Sherpa matched-truth proof.
8. SV0 merges W1-only/W2-only and discards all SV information when both probes
   are tagged; averaging also loses the both-valid ordered mass relationship.
9. Yes: the single-probe states reveal which probe is charm-like.
10. Mass adds b discrimination; little additional 1c/ll or lc/cl separation.
11. No first-stage mass refinement: nine children worsen signed support;
    the ≥6000 MeV source tail is empty in content and SumW2 for both probes.
12. The scalar is symmetric in probes; useful 1c/ll contrast does not resolve
    flavour ordering and rate/SFc coupling. Generator dependence remains.
13. Not wholly redundant: conditional fixed-pT/PCBT 1c/ll contrast improves
    0.209→0.322. Its prior weak fit improvement is not proof of no information.
14. cc is omitted from its denominator by construction. Inclusive cc leakage
    is small, so it is not the dominant global explanation; HH reveals local cc/b.
15. Yes: scalar lc/cl contrast 0.135 versus ordered CvsLight 0.359 on common cells.
16. Ordered validity does not unlock extra scalar gain. Actual mass unlocking
    is untested because the necessary joint source is unavailable.
17. Yes for lc/cl ordering, not for every separation: 1c/ll is 0.289 ordered
    versus 0.311 scalar on common cells. No unique 'best' scalar metric is claimed.
18. Useful but not generator-invariant. LH/HL Sherpa→PP R1c transfers are
    0.893/0.935; HH is less stable (≈0.777, PP→PH≈0.737) and statistically rare.
19. No: muon top-b responses were not retained jointly before tag selection.
20. Not constructible, so no tag-side purity claim or future tag trial is retained.
21. PH shows the same qualitative purity ordering and smaller overall R1c;
    it also flags rare HH as a robustness limitation. No PH tuning was performed.
22. MIXED: reconstruction-associated composition differences plus missing ordered
    probe response. Visible quality fractions alone explain little of the
    inclusive transfer. Source evidence does not uniquely attribute fitted SF bias.
23. Ordered CvsLight for resolving the specific lc/cl ambiguity; ordered SV
    validity is the lower-category complementary/control representation.
24. Physically plausible later, not currently constructible as a joint
    reco×probe observation. Do not invent a join of marginal parents or W40 now.
25. Preserve an exhaustive ordered-probe count partition in selected PCBT parents,
    inheriting the same W rate/SFs. Implement W31 plus the W20 validity control
    with explicit template support gates; do not add composition freedom.

## Signed support, execution and limits

SOURCE_SUPPORT_AUDIT.csv retains signed net yields and SumW2. Event-level
positive/negative sums are NOT recoverable from merged THnSparse contents;
those columns are blank with a reason, while net-cell sign sums are labelled
separately as lower bounds on cancellation. N_eff<25 warns of >20% relative
source error; it is not a promotion/significance threshold.

{gate_table}

These integrated counts are warning diagnostics, not an automatic fit-region
whitelist. In particular, ordered score × current SV has negative components
in every pilot cell. Audit the exact source-to-template preprocessing and
allowed total expectations before claiming it can enter an unchanged
HistFactory likelihood. Source information alone does not solve signed support.

Rare truth children have negative net yields, especially in Sherpa. A zero
individual component does not imply a zero total likelihood bin. No clipping,
discarding, nominal filling or changed gamma model was used. Fine/joint
observations need a separately demonstrated support treatment; these source
definitions are frozen, not certified fit-ready. Background support awaits
the focused candidate implementation, not a broad inventory rebuild here.

W00 config generation was attempted without rebuilding. It fails on a missing
published electron WMax90/CvsB histogram needed for the light truth reference;
the exact path is in logs/W00_availability.log. No W00 or candidate fit ran.
This publication blocker does not invalidate the three-signal source diagnosis.

RECONSTRUCTION_DECISION=BOTH_WORTH_TESTING
SV_DECISION=ORDERED_VALIDITY_PREFERRED
SCORE_DECISION=ORDERED_CVSLIGHT
SV_SCORE_INTERACTION=SCORE_GAIN_UNCHANGED
LEADING_SOURCE_MECHANISM=MIXED

Tests and rerun commands are in README.md. The next implementation plan lists
the retained and deliberately deferred trials; no production physics changed.
''')
    document('decision/NEXT_IMPLEMENTATION_PLAN.md','''
# Exact next implementation plan — no candidate fits in this task

## ALREADY_IMPLEMENTED_AND_REUSABLE

* Exact merged baseline, Reconstruction, SVPair and RawGN2 truth/reco parents.
* Postprocess/wprobe_auxiliary.py: family_axes and marginal validation.
* wprobe_candidate_catalogue.py: WObservation geometry, labels and validation.
* Postprocess/wprobe_candidates.py: project_w_candidates, complete contents/
  SumW2 closure, ROOT writing and saved-projection validation.
* Postprocess/ttbar_projection.py: existing scalar/ordered charm partition
  paths and score validity; do not reimplement GN2 formulas.
* Fit/src/config_tools/wprobe_observation.py: parse_observation and replacement
  of regions/samples with inherited existing NF/SF attachments.
* Fit/src/config_tools/arguments_utils.py: _parse_wprobe_charm_split returns
  one ScoreSplitSettings; existing scalar and ordered score geometry works.
* Existing shared physical SF/AntiSF resolution and W per-pT-pair parent rate.
* Validated W00 process-owned bLep Base A90⊕X90 architecture, mLB/CvsB,
  charm-rate gaussian20%, odds migration nominal_ttbar owner: unchanged.

## POSTPROCESS_CONFIG_CHANGES_REQUIRED

Do not change configs during source diagnosis. In the next task add only the
retained definitions to Postprocess/configs/postprocess.yml's
jobs.split.ttbar.wprobe_candidate_splits (validated by postprocess_context.py):

* W10: family=mjj_window (small extension below), parents=[100x77,77x100,
  100x65,65x100], edges=[60,100] GeV. GOOD/BAD/INVALID; original encoded SV.
* W11: family=mult3, same parents, edges=[0.5]. Existing invalid/bin0/bin1
  names correspond to INVALID/LOW/HIGH; retain those physical output names.
* W20: family=sv_state, same parents, edges=[]; neither/W1only/W2only/both;
  one count per child, aggregating the existing encoded-SV fit support.
* W30: jobs.split.ttbar.wprobe_score_splits, score=exact1c_vs_ll,
  mode=binary, edges=[0.625], invalid=separate, same parents.
* W31: jobs.split.ttbar.wprobe_score_splits, score=ordered_c_vs_light,
  mode=ordered, edges=[0.7], invalid=separate, same parents;
  one count per child, not the current-SV×score cross-product.

Score sections are currently driven by the maintained generic score projection
path, not auxiliary-family guessing. Do not route them through SVPair or
recompute stored scalar values from coarsely binned primitive probabilities.
No new mSV edges, score sweeps or nominal defaults are required.

Before projection publication, audit actual nine-flavour child templates,
current-SV bins, all required samples and expectation support. Record an
explicit per-trial pT/PCBT replacement whitelist. Preserve the unsplit parent
in every excluded cell; never omit population or fill missing samples. The
source definitions are fixed here, but a supported whitelist is a prerequisite
for creating runnable settings. Do not turn negative support into q=0.

## POSTPROCESS_CODE_CHANGES_REQUIRED

* wprobe_candidate_catalogue.py / WObservation: add only mjj_window to the
  existing reconstruction geometry. Categories good,bad,invalid; good
  60≤mjj<100, bad other nonnegative mjj including overflow, invalid<0.
  This prevents existing mjj's below/good/above bins from accidentally becoming
  a different four-child trial than the frozen three-child window.
* Postprocess/wprobe_candidates.py / project_w_candidates: resolve mjj_window
  to W_HyPER_mjj; use the existing complete partition/closure machinery.
* Catalogue + projector: add optional pt_cells (list of exact ordered-pT labels
  used in generator_transfer/r1c_by_pt.csv; default all ten cells). The frozen
  initial scope is all ten; any support-driven restriction must be explicitly
  recorded before fits. Allow this ordered-pT/PCBT whitelist and skip
  replacement for unsupported cells without changing their parent population.
  The current parent-only selection cannot safely express this support gate.
* Score projection path in Postprocess/ttbar_projection.py: carry the same
  explicit pT whitelist through scalar/ordered score generation if needed.
* selection_catalogue.py and Postprocess/postprocess_context.py /
  _validate_wprobe_score_splits: validate the retained score-parent scope.
  Current scalar validators omit 100x65/65x100; current ordered CvsLight uses
  the raw-PCBT65 parent validator and rejects 100x77/77x100. The full raw-score
  source actually contains all four. Extend only the selected score capability
  domains, not the independent RAW_GN2_PARENT_PAIRS discriminator model.

These are required small implementation gaps, not changes authorised here.
No implicit repair, silent fallback or new workflow is proposed. For other
retained geometry/formulas: NONE.

## FIT_INTERFACE_CHANGES_REQUIRED

Use the existing [ttbar.wprobe.observation] owner, not new physics decisions in
the renderer. family=mjj_window|mult3|sv_state, parents=the four pilot parents,
edges=[60,100]|[0.5]|[] respectively. Add the same optional pt_cells key,
using exact PT_LABELS rather than new pT boundaries. Carry the explicit whitelist
to parser/settings and apply_observation so unsupported parents remain intact.
Its labels must exactly match Postprocess; no category-specific rate factors.

For W30/W31 reuse [region_split.wprobe_charm] and its current settings object:
enabled=true, parents=100x77,77x100,100x65,65x100, score=exact1c_vs_ll or
ordered_c_vs_light, mode=binary or ordered, threshold=0.625 or0.7,
invalid=separate; add the same optional pt_cells key. If the canonical
[ttbar.wprobe.cvs_light] section is exposed,
translate it to this same object; currently it explicitly rejects enabled=true.
Do not leave two independently active definitions or redesign settings.
Carry the explicit support whitelist through sample/region replacement.
In arguments_utils.py / _parse_wprobe_charm_split replace the current
score-dependent D1/raw-PCBT65 domain checks with the validated score-parent
scope above. Test acceptance of all four retained parents and rejection of
unsupported/duplicate pairs. Existing split formulas/rendering are reusable;
the old domain restriction is a real interface gap, not missing production.
Add observation=counts for W20/W31 only (default current_sv), resolved before
rendering. Set each selected child to one bin [-1000,26000] MeV over its
encoded-SV histogram. Preserve the baseline's flow convention and prove
contents/SumW2 accounting on all enabled samples; no implicit truncation.
This is explicit observable coarsening, not a signed-bin clipping repair.

Renderer behaviour: exhaustive parent replacement, one occurrence of each
component, current encoded SV in W10/W11/W30, counts in W20/W31, universal SFs and
derived AntiSF expressions unchanged, ordered repeated-W factors retained.
NormFactor ownership: inherit every existing factor of the consumed sample.
Norm_W_lcl_* remains shared over ll/lc/cl at the ordered pT pair; Norm_W_lb_*
and Norm_W_bl_* retain their distinct owners; optional extra-pair factors remain
exactly W00's. Do not collapse these into a single all-flavour parent NF.
Same backgrounds and no independent child NF, new transfer or composition NP.
Physical SF policy, bounds, observations, truth reference and auxiliary
conventions stay W00's. Test exact old/default resolved-model equality.

## NEW_SETTINGS_FILES_REQUIRED

Under Fit/2026-10-01-wprobe-information-campaign/settings/:
W10_mjj.ini, W11_mult3.ini, W20_svState.ini,
W30_exact1cVsLL.ini, W31_orderedCvsLight.ini.
Create only after support and publication requirements pass. Clone W00's
physical model/population; change only the specified observation partition.
For each required Sherpa→PP and PP→PH trial change only declared generators,
retain the same partition, SF/reference policy and all W00 components.

W21_orderedMSV.ini: not retained (small additional charm information/support).
W32_orderedMSV_plus_exact1cVsLL.ini: not retained (joint input unavailable).
W40_bestReco_plus_bestProbe.ini: not retained (joint input unavailable).
No muon tag-side settings are retained.

## NEW_FASTFRAMES_REQUIRED

NONE for the retained trials. No new FastFrames or merge is needed.
Deferred tag-side study needs a pre-tag muon joint bLep/bHad PCBT parent;
deferred mass×score and reco×probe studies need joint coordinates absent from
this production. They are not prerequisites for the selected first trials.

## NEXT MATCHED-FIT CONTRACT

First restore only W00's missing published electron WMax90/CvsB input from
existing parents, with exact contents/SumW2 checks. Do not restart unrelated
Run-2/all-background inventory. Then implement and validate W31 and W20
replacement/support gates as the smallest ordered-information comparison.
The queued W10/W11/W30 trials use the exact frozen definitions above.

For every future fit: same samples, SFs, bLep complement/rates, W parent rate,
backgrounds, pT/PCBT bins, AntiSF, truth policy and nominal MC-stat constraints.
No child NF or migration freedom. Controls, nominal/non-unity recovery,
matched precision/covariance and generator closure are next-task requirements,
not inferred from these source effect sizes. Do not fit unsupported templates.
''')
    status=dict(RECONSTRUCTION_DECISION='BOTH_WORTH_TESTING',SV_DECISION='ORDERED_VALIDITY_PREFERRED',
                SCORE_DECISION='ORDERED_CVSLIGHT',SV_SCORE_INTERACTION='SCORE_GAIN_UNCHANGED',
                LEADING_SOURCE_MECHANISM='MIXED',MUON_TAG_VARIANT_FEASIBILITY='REQUIRES_NEW_FASTFRAMES',
                CANDIDATES_FROZEN='YES_SOURCE_DEFINITIONS_SUPPORT_GATED',W00_AVAILABLE_WITHOUT_REBUILD='NO',
                W00_RUN=False,W00_STATUS='BLOCKED_MISSING_PUBLISHED_INPUT',candidate_fits_run=False,
                NEW_FASTFRAMES_REQUIRED='NONE_FOR_RETAINED_TRIALS',PROPOSED_NEXT_FITS=['W00','W10','W11','W20','W30','W31'])
    (output/'decision/STATUS.json').write_text(json.dumps(status,indent=2)+'\n')
    print('Source contract, physics decision and exact candidate implementation plan written',flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--summarise-only',action='store_true');p.add_argument('--reports-only',action='store_true');p.add_argument('--source-dir',type=Path,default=PRODUCTION);p.add_argument('--output-dir',type=Path,default=Path(__file__).resolve().parent);a=p.parse_args()
    if not a.reports_only:
        if not a.summarise_only:run(a.source_dir,a.output_dir)
        summarise(a.output_dir)
    report(a.output_dir)
