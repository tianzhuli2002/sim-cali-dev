#!/usr/bin/env python3
"""Vectorized-chunk source pass for direct hard-W state and W-pair composition."""
from __future__ import annotations
import argparse, json, math, time
from collections import defaultdict
from pathlib import Path

import awkward as ak
import numpy as np
import uproot

HERE=Path(__file__).resolve().parent
CAMPAIGN=Path('/home/leet/FF/sim_cali_test/Fit/2026-10-18-causal-physics-next')
INPUT=Path('/data/leet/FF/sim_cali_test/2026-10-18-causal-physics-next/continuation/ttbar_b/truth_chain_mc23e')
SOURCES=('PythiaSL','HerwigSL','SherpaSL')
EXPECTED=json.loads((CAMPAIGN/'results/TTBAR_W_TRUTH_IDENTIFIED_PROVENANCE_MC23E.json').read_text())['samples']
PT_EDGES=(20,40,60,140,400)
MJJ_EDGES=(0,40,60,80,100,120,150,200,float('inf'))
BRANCHES=(
 'weight_total_NOSYS','weight_total_squared_NOSYS','Muon_pass_basic_NOSYS',
 'Muon_pass_transverseMass_NOSYS','Muon_pass_pt_NOSYS','Common_pass_met_NOSYS',
 'Common_pass_hyper_NOSYS','bLep_indexHyPER_NOSYS','bHad_indexHyPER_NOSYS',
 'jet_GN2v01_Continuous_quantile_int_NOSYS','jet_pt_NOSYS','jet_truth_flavour_NOSYS',
 'Ttbar_MC_Wdecay1_afterFSR_from_t_pdgId','Ttbar_MC_Wdecay2_afterFSR_from_t_pdgId',
 'Ttbar_MC_Wdecay1_afterFSR_from_tbar_pdgId','Ttbar_MC_Wdecay2_afterFSR_from_tbar_pdgId',
 'parton_truth_match_counts_NOSYS','parton_truth_origin_indices_NOSYS',
 'W1_indexHyPER_NOSYS','W2_indexHyPER_NOSYS','W_HyPER_mjj_NOSYS',
 'probe_W_max_HyPER_score_NOSYS')

def had_roles(pdgs):
    def dtype(a,b):
        a,b=abs(int(a)),abs(int(b))
        if 1<=a<=5 and 1<=b<=5:return 0
        if (a in (11,13,15) and b in (12,14,16)) or (b in (11,13,15) and a in (12,14,16)):return 1
        return -1
    top=dtype(pdgs[0],pdgs[1]); ant=dtype(pdgs[2],pdgs[3])
    if top==0 and ant==1:return (1,2)
    if top==1 and ant==0:return (4,5)
    return None

def pt_label(x):
    if not math.isfinite(x):return 'unavailable'
    if x<20:return 'lt20'
    for lo,hi in zip(PT_EDGES[:-1],PT_EDGES[1:]):
        if lo<=x<hi:return f'{lo}_{hi}'
    return 'ge400'

def mjj_label(x):
    if not math.isfinite(x) or x<0:return None
    for lo,hi in zip(MJJ_EDGES[:-1],MJJ_EDGES[1:]):
        if lo<=x<hi:return f'mjj_{lo:g}_{hi:g}'
    return None

def score_label(x):
    if not math.isfinite(x):return None
    for lo,hi in ((-1e99,0),(0,.25),(.25,.5),(.5,.75),(.75,1.000001),(1.000001,1e99)):
        if lo<=x<hi:return f'score_{lo:g}_{hi:g}'
    return None

def bump(d,key,w,w2):
    v=d[key];v[0]+=1;v[1]+=w;v[2]+=w2

def grouped_add(acc, stage, names, index, weights, weights2, shape):
    ix=index.reshape(-1); ww=weights.reshape(-1); ww2=weights2.reshape(-1)
    cnt=np.bincount(ix,minlength=shape); sw=np.bincount(ix,weights=ww,minlength=shape); sw2=np.bincount(ix,weights=ww2,minlength=shape)
    for flat in np.flatnonzero((cnt!=0)|(sw!=0)|(sw2!=0)):
        key=names(int(flat)); v=acc[key];v[0]+=int(cnt[flat]);v[1]+=float(sw[flat]);v[2]+=float(sw2[flat])

def aggregate_chunk(arrays,parent,acc):
    """Use Awkward vector gathers and NumPy grouped sums, no per-event Python loop."""
    s=arrays[parent]; n=len(s)
    if not n:return 0
    def scalar(name,dtype=float):return np.asarray(ak.to_numpy(s[name]),dtype=dtype)
    w=scalar('weight_total_NOSYS');w2=scalar('weight_total_squared_NOSYS')
    if not np.all(np.isfinite(w)&np.isfinite(w2)&(w2>=0)) or not np.all(np.isclose(w*w,w2,rtol=2e-5,atol=1e-24)):
        raise RuntimeError('selected non-finite/negative/mismatched weights')
    # Identify the hadronic top side from the four after-FSR W daughter PDGs.
    pdg=[np.abs(scalar(k,np.int64)) for k in ('Ttbar_MC_Wdecay1_afterFSR_from_t_pdgId','Ttbar_MC_Wdecay2_afterFSR_from_t_pdgId','Ttbar_MC_Wdecay1_afterFSR_from_tbar_pdgId','Ttbar_MC_Wdecay2_afterFSR_from_tbar_pdgId')]
    topq=(pdg[0]>=1)&(pdg[0]<=5)&(pdg[1]>=1)&(pdg[1]<=5); antq=(pdg[2]>=1)&(pdg[2]<=5)&(pdg[3]>=1)&(pdg[3]<=5)
    top_l=(np.isin(pdg[0],[11,13,15])&np.isin(pdg[1],[12,14,16]))|(np.isin(pdg[1],[11,13,15])&np.isin(pdg[0],[12,14,16]))
    ant_l=(np.isin(pdg[2],[11,13,15])&np.isin(pdg[3],[12,14,16]))|(np.isin(pdg[3],[11,13,15])&np.isin(pdg[2],[12,14,16]))
    top_had=topq&ant_l; ant_had=antq&top_l; side_valid=top_had^ant_had
    role1=np.where(top_had,1,4);role2=role1+1
    counts=s['parton_truth_match_counts_NOSYS'];indices=s['parton_truth_origin_indices_NOSYS'];pts=s['jet_pt_NOSYS'];flavs=s['jet_truth_flavour_NOSYS'];ranks=s['jet_GN2v01_Continuous_quantile_int_NOSYS']
    ei=ak.local_index(pts,axis=0)
    def gather(jag,ix,default=-999):
        length=np.asarray(ak.to_numpy(ak.num(jag,axis=1)));valid=(ix>=0)&(ix<length);safe=ak.Array(np.where(valid,ix,0));padded=ak.pad_none(jag,1,axis=1);v=padded[ei,safe]
        return np.asarray(ak.to_numpy(ak.fill_none(ak.mask(v,valid),default)))
    c1=gather(counts,role1);c2=gather(counts,role2);i1=gather(indices,role1);i2=gather(indices,role2)
    vector_n=np.asarray(ak.to_numpy(ak.num(pts,axis=1)));w1=scalar('W1_indexHyPER_NOSYS',np.int64);w2i=scalar('W2_indexHyPER_NOSYS',np.int64)
    wvalid=(w1>=0)&(w2i>=0)&(w1<vector_n)&(w2i<vector_n)&(w1!=w2i)
    role1_unique=(c1==1)&(i1>=0)&(i1<vector_n);role2_unique=(c2==1)&(i2>=0)&(i2<vector_n)
    role1_unmatched=(c1==0)&(i1==-1);role2_unmatched=(c2==0)&(i2==-1)
    duplicate_role_match=role1_unique&role2_unique&(i1==i2)
    known=side_valid&wvalid&(role1_unique|role1_unmatched)&(role2_unique|role2_unmatched)&~duplicate_role_match
    state=np.full(n,3,dtype=np.int8)
    # Count selected W legs that match a uniquely matched hard-W daughter.
    m1=role1_unique&((i1==w1)|(i1==w2i));m2=role2_unique&((i2==w1)|(i2==w2i));nm=m1.astype(np.int8)+m2.astype(np.int8)
    state[known]=nm[known]
    # Pair flavour categories: l/c/b ordered legs, invalid selected pair separate.
    f1=gather(flavs,w1);f2=gather(flavs,w2i);pair_valid=wvalid&(f1!=-999)&(f2!=-999)
    cat=lambda f:np.where(np.abs(f)==5,2,np.where(np.abs(f)==4,1,0)).astype(np.int8)
    pair=np.full(n,9,dtype=np.int8);pair[pair_valid]=cat(f1[pair_valid])*3+cat(f2[pair_valid])
    p1=gather(pts,w1)/1000.;p2=gather(pts,w2i)/1000.
    def ptbin(x,valid):
        z=np.full(n,6,dtype=np.int8);z[valid&(x<20)]=4;z[valid&(x>=400)]=5
        for ib,(lo,hi) in enumerate(zip(PT_EDGES[:-1],PT_EDGES[1:])):z[valid&(x>=lo)&(x<hi)]=ib
        return z
    b1=ptbin(p1,pair_valid);b2=ptbin(p2,pair_valid)
    flat=(((state.astype(np.int64)*10+pair.astype(np.int64))*7+b1.astype(np.int64))*7+b2.astype(np.int64))
    def pair_name(k):
        a=k//(10*49);r=k%(10*49);p=r//49;pt=r%49;b=pt//7;c=pt%7
        states=('0W','1W','2W','unknown');pairs=('ll','lc','lb','cl','cc','cb','bl','bc','bb','unknown_pair')
        pts=('20_40','40_60','60_140','140_400','lt20','ge400','unavailable')
        return ('selected_pair_flavour_by_direct_M',f'{states[a]}|{pairs[p]}',f'W1recoPt_{pts[b]}_W2recoPt_{pts[c]}')
    grouped_add(acc,'pair',pair_name,flat,w,w2,4*10*49)
    def state_name(k):return ('direct_selected_pair_state',('0W','1W','2W','unknown')[k],'all')
    grouped_add(acc,'state',state_name,state.astype(np.int64),w,w2,4)
    # Quality axes retain the unknown M category as its own bin.
    # The stored branch is already in GeV (validated from its Float_t title and values).
    mjj=scalar('W_HyPER_mjj_NOSYS');mb=np.full(n,-1,dtype=np.int8)
    for ib,(lo,hi) in enumerate(zip(MJJ_EDGES[:-1],MJJ_EDGES[1:])):mb[(mjj>=lo)&(mjj<hi)]=ib
    valid=mb>=0
    if np.any(valid):
        qflat=(state[valid]*8+mb[valid]).astype(np.int64)
        def mjj_name(k):
            st=k//8;ib=k%8;return ('2W_purity_by_mjj',('0W','1W','2W','unknown')[st],f'mjj_{MJJ_EDGES[ib]:g}_{MJJ_EDGES[ib+1]:g}')
        grouped_add(acc,'mjj',mjj_name,qflat,w[valid],w2[valid],32)
    score=scalar('probe_W_max_HyPER_score_NOSYS');sb=np.full(n,-1,dtype=np.int8)
    for ib,(lo,hi) in enumerate(((-1e99,0),(0,.25),(.25,.5),(.5,.75),(.75,1.000001),(1.000001,1e99))):sb[(score>=lo)&(score<hi)]=ib
    valid=sb>=0
    if np.any(valid):
        qflat=(state[valid]*6+sb[valid]).astype(np.int64)
        def score_name(k):
            st=k//6;ib=k%6;lo,hi=((-1e99,0),(0,.25),(.25,.5),(.5,.75),(.75,1.000001),(1.000001,1e99))[ib]
            return ('2W_purity_by_max_HyPER_score',('0W','1W','2W','unknown')[st],f'score_{lo:g}_{hi:g}')
        grouped_add(acc,'score',score_name,qflat,w[valid],w2[valid],24)
    return n

def classify_event(ev,acc):
    w=float(ev['weight_total_NOSYS']);w2=float(ev['weight_total_squared_NOSYS'])
    if not math.isfinite(w) or not math.isfinite(w2) or w2<0 or not math.isclose(w*w,w2,rel_tol=2e-5,abs_tol=1e-24):
        raise RuntimeError('non-finite weight, negative Sumw2, or weight-square mismatch')
    pts=[float(x)/1000. for x in ev['jet_pt_NOSYS']]
    flav=[int(x) for x in ev['jet_truth_flavour_NOSYS']]
    ranks=[int(x) for x in ev['jet_GN2v01_Continuous_quantile_int_NOSYS']]
    counts=[int(x) for x in ev['parton_truth_match_counts_NOSYS']]
    indices=[int(x) for x in ev['parton_truth_origin_indices_NOSYS']]
    had=had_roles((ev['Ttbar_MC_Wdecay1_afterFSR_from_t_pdgId'],ev['Ttbar_MC_Wdecay2_afterFSR_from_t_pdgId'],ev['Ttbar_MC_Wdecay1_afterFSR_from_tbar_pdgId'],ev['Ttbar_MC_Wdecay2_afterFSR_from_tbar_pdgId']))
    roles=[]; role_valid=(had is not None and len(counts)==6 and len(indices)==6)
    if role_valid:
        for role in had:
            c,idx=counts[role],indices[role]
            if c==0 and idx==-1:roles.append(('unmatched',-1))
            elif c==1 and 0<=idx<len(pts):roles.append(('unique',idx))
            elif c>1:roles.append(('ambiguous',-1))
            else:role_valid=False;break
        if role_valid and roles[0][0]=='unique' and roles[1][0]=='unique' and roles[0][1]==roles[1][1]:role_valid=False
    iw1,iw2=int(ev['W1_indexHyPER_NOSYS']),int(ev['W2_indexHyPER_NOSYS'])
    if not role_valid or not (0<=iw1<len(pts) and 0<=iw2<len(pts) and iw1!=iw2) or any(r[0]=='ambiguous' for r in roles):
        state='unknown'
    else:
        state=f"{sum(r[0]=='unique' and r[1] in (iw1,iw2) for r in roles)}W"
    if 0<=iw1<len(pts) and 0<=iw2<len(pts) and iw1!=iw2 and len(flav)==len(pts):
        fc=lambda x:'b' if abs(x)==5 else 'c' if abs(x)==4 else 'l'
        pair=fc(flav[iw1])+fc(flav[iw2]);p1=pt_label(pts[iw1]);p2=pt_label(pts[iw2])
    else:pair='unknown_pair';p1=p2='unavailable'
    bump(acc,('selected_pair_flavour_by_direct_M',f'{state}|{pair}',f'W1recoPt_{p1}_W2recoPt_{p2}'),w,w2)
    for stage,val in (('direct_selected_pair_state',state),):bump(acc,(stage,val,'all'),w,w2)
    # The stored W_HyPER_mjj_NOSYS branch is already in GeV.
    mjj=mjj_label(float(ev['W_HyPER_mjj_NOSYS']))
    if mjj:bump(acc,('2W_purity_by_mjj',state,mjj),w,w2)
    score=score_label(float(ev['probe_W_max_HyPER_score_NOSYS']))
    if score:bump(acc,('2W_purity_by_max_HyPER_score',state,score),w,w2)
    return state

def run_source(src,max_events=None,step_size='100 MB'):
    files=sorted((INPUT/src/'ntuples').glob('*.root'))
    if len(files)!=1:raise RuntimeError(f'{src}: expected one explicit ROOT input, found {files}')
    path=files[0]
    out=defaultdict(lambda:[0,0.,0.]); selected=0; base=0; entries=0
    t0=time.time()
    with uproot.open(path) as f:
        tree=f['reco']
        if tree.classname!='TTree':raise RuntimeError(f'{src}: reco is {tree.classname}, expected TTree')
        names=set(tree.keys())
        missing=set(BRANCHES)-names
        if missing:raise RuntimeError(f'{src}: missing branches {sorted(missing)}')
        if tree.num_entries!=EXPECTED[src]['entries']:raise RuntimeError(f'{src}: entry count mismatch')
        stop=min(tree.num_entries,max_events) if max_events is not None else tree.num_entries
        for arrays in tree.iterate(expressions=list(BRANCHES),entry_start=0,entry_stop=stop,step_size=step_size,library='ak'):
            n=len(arrays);entries+=n
            base_mask=(arrays['Muon_pass_basic_NOSYS'] & arrays['Muon_pass_transverseMass_NOSYS'] & arrays['Muon_pass_pt_NOSYS'] & arrays['Common_pass_met_NOSYS'] & arrays['Common_pass_hyper_NOSYS'])
            base+=int(ak.sum(base_mask))
            bl=arrays['bLep_indexHyPER_NOSYS'];bh=arrays['bHad_indexHyPER_NOSYS'];ranks=arrays['jet_GN2v01_Continuous_quantile_int_NOSYS'];nr=ak.num(ranks,axis=1)
            mb=(bl>=0)&(bl<nr);mh=(bh>=0)&(bh<nr)
            bls=ak.where(mb,bl,0);bhs=ak.where(mh,bh,0); padded=ak.pad_none(ranks,1,axis=1); ei=ak.local_index(ranks,axis=0)
            rb=ak.fill_none(ak.mask(padded[ei,bls],mb),-1);rh=ak.fill_none(ak.mask(padded[ei,bhs],mh),-1)
            parent=base_mask & mb & mh & (rb>=3) & (rh>=4)
            nsel=int(ak.sum(parent));selected+=nsel
            if not nsel:continue
            aggregate_chunk(arrays,parent,out)
            print(f'{src}: entries={entries}/{stop} selected={selected} elapsed={time.time()-t0:.1f}s',flush=True)
    # The pair-flavour × M table and direct-M state totals are two independent
    # partitions of the same exact selected-parent event stream.
    def totals(stage):
        vals=[v for k,v in out.items() if k[0]==stage]
        return (sum(v[0] for v in vals),sum(v[1] for v in vals),sum(v[2] for v in vals))
    state_tot=totals('direct_selected_pair_state')
    pair_tot=totals('selected_pair_flavour_by_direct_M')
    if pair_tot[0]!=selected or state_tot[0]!=selected:raise RuntimeError(f'{src}: selected event partition mismatch pair={pair_tot[0]} state={state_tot[0]} selected={selected}')
    if not math.isclose(pair_tot[1],state_tot[1],rel_tol=1e-12,abs_tol=1e-9) or not math.isclose(pair_tot[2],state_tot[2],rel_tol=1e-12,abs_tol=1e-9):raise RuntimeError(f'{src}: pair-flavour partition SumW/Sumw2 differs from direct-M partition')
    if max_events is None:
        exp=EXPECTED[src]
        if selected!=int(exp['selected_muon_parent_events']):raise RuntimeError(f'{src}: selected count {selected} != provenance {exp["selected_muon_parent_events"]}')
        for key,expected in (('sumw',float(exp['fit_parent_sumw'])),('sumw2',float(exp['fit_parent_sumw2']))):
            col=1 if key=='sumw' else 2;actual=sum(v[col] for k,v in out.items() if k[0]=='direct_selected_pair_state')
            if not math.isclose(actual,expected,rel_tol=1e-10,abs_tol=1e-7):raise RuntimeError(f'{src}: {key} {actual} != provenance {expected}')
    return out,{'source':src,'file':str(path),'entries_scanned':entries,'base_muon_selection':base,'selected_parent':selected,'expected_selected_parent':int(EXPECTED[src]['selected_muon_parent_events']),'full_provenance_closure':'PASS' if max_events is None else 'PREFIX_ONLY','elapsed_s':time.time()-t0}

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--max-events',type=int);ap.add_argument('--step-size',default='100 MB');ap.add_argument('--output-prefix',default='W_ALL_PAIR_M_AND_QUALITY_UPROOT');ap.add_argument('--sources',nargs='+',choices=SOURCES,default=SOURCES);args=ap.parse_args()
    allrows=[];provenance={'selection':'Muon basic, transverse mass, pT, MET, HyPER; selected bLep rank >=3 (WP85) and bHad rank >=4 (WP77)','truth_state':'after-FSR hadronic-W daughter truth matches; ambiguous or malformed stays unknown','pair_flavour':'ordered selected W1/W2 reconstructed jets: abs(truth flavour) 5=b, 4=c, other=light; invalid pair index unknown_pair','pair_pt':'separate reconstructed W1/W2 pT cells [20,40),[40,60),[60,140),[140,400) GeV; outside/unavailable explicit','quality':'mjj (stored in GeV; no unit conversion) and max HyPER score, direct M state including unknown','truth_kinematic_limit':'reduced tree has no truth W daughter pT/eta, W pT, or daughter deltaR'}
    samples={}
    provenance['truth_state'] += '; if both daughter roles uniquely match the same reco jet, state is unknown'
    provenance['state_labels'] = 'number of selected W legs matching the two hard-W daughter jets: 0W/1W/2W; unknown remains explicit'
    for src in args.sources:
        acc,summary=run_source(src,args.max_events,args.step_size);samples[src]=summary
        for (stage,category,conditioning),(events,sw,sw2) in sorted(acc.items()):
            allrows.append({'generator':src,'stage':stage,'category':category,'conditioning':conditioning,'events':events,'sumw':sw,'sumw2':sw2,'neff':sw*sw/sw2 if sw2>0 else ''})
        print(f'{src}: COMPLETE {summary}',flush=True)
    suffix='_PREFIX' if args.max_events else ''
    out=HERE/f'{args.output_prefix}{suffix}.csv'
    import csv
    with out.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(allrows[0]));w.writeheader();w.writerows(allrows)
    provenance['samples']=samples;(HERE/f'{args.output_prefix}{suffix}_PROVENANCE.json').write_text(json.dumps(provenance,indent=2)+'\n')
    print(f'WROTE {out}',flush=True)

if __name__=='__main__':main()
