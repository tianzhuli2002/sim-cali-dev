#!/usr/bin/env python3
"""Independent PyROOT parity check for a source-file prefix."""
import argparse, csv, json, math
from collections import defaultdict
from pathlib import Path
import ROOT
import awkward as ak
import uproot

HERE=Path(__file__).resolve().parent
SOURCES={'PythiaSL':'ttbar_blep_stage_PythiaSL_601229_mc23e_fullsim.root','HerwigSL':'ttbar_blep_stage_HerwigSL_601414_mc23e_fullsim.root','SherpaSL':'ttbar_blep_stage_SherpaSL_700809_mc23e_fullsim.root'}
ap=argparse.ArgumentParser();ap.add_argument('--source',choices=SOURCES,default='PythiaSL');ap.add_argument('--entries',type=int,default=200000);args=ap.parse_args()
INPUT=Path('/data/leet/FF/sim_cali_test/2026-10-18-causal-physics-next/continuation/ttbar_b/truth_chain_mc23e')/args.source/'ntuples'/SOURCES[args.source]
N=args.entries
def ptlabel(x):
    x=x/1000.
    if x<20:return 'lt20'
    for a,b in ((20,40),(40,60),(60,140),(140,400)):
        if a<=x<b:return f'{a}_{b}'
    return 'ge400'
def had_roles(pdgs):
    def d(a,b):
        a,b=abs(a),abs(b)
        if 1<=a<=5 and 1<=b<=5:return 0
        if (a in (11,13,15) and b in (12,14,16)) or (b in (11,13,15) and a in (12,14,16)):return 1
        return -1
    x,y=d(pdgs[0],pdgs[1]),d(pdgs[2],pdgs[3])
    if x==0 and y==1:return (1,2)
    if x==1 and y==0:return (4,5)
    return None
def get(ev,name):return ev[name] if isinstance(ev,dict) else getattr(ev,name)
def state_for(ev):
    pdgs=[int(get(ev,n)) for n in ('Ttbar_MC_Wdecay1_afterFSR_from_t_pdgId','Ttbar_MC_Wdecay2_afterFSR_from_t_pdgId','Ttbar_MC_Wdecay1_afterFSR_from_tbar_pdgId','Ttbar_MC_Wdecay2_afterFSR_from_tbar_pdgId')]
    roles=had_roles(pdgs);counts=list(get(ev,'parton_truth_match_counts_NOSYS'));inds=list(get(ev,'parton_truth_origin_indices_NOSYS'));pts=list(get(ev,'jet_pt_NOSYS'))
    if roles is None or len(counts)!=6 or len(inds)!=6:return 'unknown'
    rr=[]
    for role in roles:
        c,idx=int(counts[role]),int(inds[role])
        if c==0 and idx==-1:rr.append(('unmatched',-1))
        elif c==1 and 0<=idx<len(pts):rr.append(('unique',idx))
        elif c>1:rr.append(('ambiguous',-1))
        else:return 'unknown'
    if rr[0][0]=='unique' and rr[1][0]=='unique' and rr[0][1]==rr[1][1]:return 'unknown'
    w1,w2=int(get(ev,'W1_indexHyPER_NOSYS')),int(get(ev,'W2_indexHyPER_NOSYS'))
    if not (0<=w1<len(pts) and 0<=w2<len(pts) and w1!=w2) or any(x[0]=='ambiguous' for x in rr):return 'unknown'
    return f"{sum(x[0]=='unique' and x[1] in (w1,w2) for x in rr)}W"
def pair_for(ev):
    pts=list(get(ev,'jet_pt_NOSYS'));fl=list(get(ev,'jet_truth_flavour_NOSYS'));i,j=int(get(ev,'W1_indexHyPER_NOSYS')),int(get(ev,'W2_indexHyPER_NOSYS'))
    if not(0<=i<len(pts) and 0<=j<len(pts) and i!=j and len(fl)==len(pts)):return 'unknown_pair','unavailable','unavailable'
    c=lambda x:'b' if abs(int(x))==5 else 'c' if abs(int(x))==4 else 'l'
    return c(fl[i])+c(fl[j]),ptlabel(pts[i]),ptlabel(pts[j])
def sel(a):
    return bool(a.Muon_pass_basic_NOSYS and a.Muon_pass_transverseMass_NOSYS and a.Muon_pass_pt_NOSYS and a.Common_pass_met_NOSYS and a.Common_pass_hyper_NOSYS)
def parent(a):
    r=list(a.jet_GN2v01_Continuous_quantile_int_NOSYS);i,j=int(a.bLep_indexHyPER_NOSYS),int(a.bHad_indexHyPER_NOSYS)
    return 0<=i<len(r) and 0<=j<len(r) and r[i]>=3 and r[j]>=4
fields=('weight_total_NOSYS','weight_total_squared_NOSYS','Muon_pass_basic_NOSYS','Muon_pass_transverseMass_NOSYS','Muon_pass_pt_NOSYS','Common_pass_met_NOSYS','Common_pass_hyper_NOSYS','bLep_indexHyPER_NOSYS','bHad_indexHyPER_NOSYS','jet_GN2v01_Continuous_quantile_int_NOSYS','jet_pt_NOSYS','jet_truth_flavour_NOSYS','Ttbar_MC_Wdecay1_afterFSR_from_t_pdgId','Ttbar_MC_Wdecay2_afterFSR_from_t_pdgId','Ttbar_MC_Wdecay1_afterFSR_from_tbar_pdgId','Ttbar_MC_Wdecay2_afterFSR_from_tbar_pdgId','parton_truth_match_counts_NOSYS','parton_truth_origin_indices_NOSYS','W1_indexHyPER_NOSYS','W2_indexHyPER_NOSYS')
counts=defaultdict(lambda:[0,0.,0.]); selected=base=0
rf=ROOT.TFile.Open(str(INPUT),'READ');assert rf and not rf.IsZombie();t=rf.Get('reco');assert t and t.InheritsFrom('TTree')
selection=('weight_total_NOSYS','weight_total_squared_NOSYS','Muon_pass_basic_NOSYS','Muon_pass_transverseMass_NOSYS','Muon_pass_pt_NOSYS','Common_pass_met_NOSYS','Common_pass_hyper_NOSYS','bLep_indexHyPER_NOSYS','bHad_indexHyPER_NOSYS','jet_GN2v01_Continuous_quantile_int_NOSYS')
t.SetBranchStatus('*',0)
for n in selection:t.SetBranchStatus(n,1)
parents=[]
for i in range(N):
    if t.GetEntry(i)<=0:raise RuntimeError(f'read failure {i}')
    if not sel(t):continue
    base+=1
    if not parent(t):continue
    selected+=1;w=float(t.weight_total_NOSYS);w2=float(t.weight_total_squared_NOSYS)
    if not math.isclose(w*w,w2,rel_tol=2e-5,abs_tol=1e-24):raise RuntimeError(f'weight-square mismatch {i}')
    parents.append((i,w,w2))
detail=tuple(n for n in fields if n not in selection)
t.SetBranchStatus('*',0)
for n in detail:t.SetBranchStatus(n,1)
for i,w,w2 in parents:
    if t.GetEntry(i)<=0:raise RuntimeError(f'detail read failure {i}')
    state=state_for(t);pair,p1,p2=pair_for(t);k=(f'{state}|{pair}',f'W1recoPt_{p1}_W2recoPt_{p2}');v=counts[k];v[0]+=1;v[1]+=w;v[2]+=w2
rf.Close()
py={k:tuple(v) for k,v in counts.items()}
up=uproot.open(str(INPUT))['reco'].arrays(list(fields),entry_start=0,entry_stop=N,library='ak')
bm=up['Muon_pass_basic_NOSYS']&up['Muon_pass_transverseMass_NOSYS']&up['Muon_pass_pt_NOSYS']&up['Common_pass_met_NOSYS']&up['Common_pass_hyper_NOSYS']
bl,bh=up['bLep_indexHyPER_NOSYS'],up['bHad_indexHyPER_NOSYS'];r=up['jet_GN2v01_Continuous_quantile_int_NOSYS'];nr=ak.num(r,axis=1);mb=(bl>=0)&(bl<nr);mh=(bh>=0)&(bh<nr);pad=ak.pad_none(r,1,axis=1);ei=ak.local_index(r,axis=0)
rb=ak.fill_none(ak.mask(pad[ei,ak.where(mb,bl,0)],mb),-1);rh=ak.fill_none(ak.mask(pad[ei,ak.where(mh,bh,0)],mh),-1);pm=bm&mb&mh&(rb>=3)&(rh>=4)
upbase=int(ak.sum(bm));uselected=int(ak.sum(pm)); acc=defaultdict(lambda:[0,0.,0.]); view=up[pm]
lists=[ak.to_list(view[n]) for n in fields]
for vals in zip(*lists):
    e=dict(zip(fields,vals));state=state_for(e);pair,p1,p2=pair_for(e);w=float(e['weight_total_NOSYS']);w2=float(e['weight_total_squared_NOSYS']);v=acc[(f'{state}|{pair}',f'W1recoPt_{p1}_W2recoPt_{p2}')];v[0]+=1;v[1]+=w;v[2]+=w2
upc={k:tuple(v) for k,v in acc.items()}
assert base==upbase,(base,upbase);assert selected==uselected,(selected,uselected);assert py==upc,(len(py),len(upc),[(k,py.get(k),upc.get(k)) for k in set(py)|set(upc) if py.get(k)!=upc.get(k)][:10])
with (HERE/f'W_PYROOT_UPROOT_{args.source}_PREFIX_PARITY.json').open('w') as f:json.dump({'source':args.source,'input':str(INPUT),'entries':N,'base_selection_pyroot':base,'base_selection_uproot':upbase,'selected_parent_pyroot':selected,'selected_parent_uproot':uselected,'pair_M_cells':len(py),'sumw':sum(v[1] for v in py.values()),'sumw2':sum(v[2] for v in py.values()),'parity':'PASS exact per-cell events/SumW/Sumw2'},f,indent=2)
print('PREFIX PARITY PASS',N,base,selected,len(py),flush=True)
