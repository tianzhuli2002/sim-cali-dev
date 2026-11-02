#!/usr/bin/env python3
"""Source-only hard-W state, reconstructed pair-flavour, and quality pass.

This is a campaign-local adaptation of the validated MC23E staged analyzer.
It writes only to this continuation directory. Unknown truth matching remains
an explicit category; pair pT cells refer to reconstructed selected W jets.
"""
from __future__ import annotations
import csv, math, json, io
from array import array
from pathlib import Path
import ROOT

HERE=Path(__file__).resolve().parent
CAMPAIGN=Path('/home/leet/FF/sim_cali_test/Fit/2026-10-18-causal-physics-next')
INPUT=Path('/data/leet/FF/sim_cali_test/2026-10-18-causal-physics-next/continuation/ttbar_b/truth_chain_mc23e')
OUT=HERE
SOURCES=('PythiaSL','HerwigSL','SherpaSL')
WP_RANK={85:3,77:4}
PT_EDGES=(20,40,60,140,400)
ETA_EDGES=(0,1,2.5)
MJJ_EDGES=(0,40,60,80,100,120,150,200,1e9)
RECO_PT_EDGES=(20,40,60,100,200,400,1e9)
TARGET_WPS={85:3,90:2}
FIT_SV_STATES=('no_valid_SV','both_valid','one_valid_SV')

def bucket(x, edges):
    if not math.isfinite(x) or x<edges[0] or x>=edges[-1]: return None
    for i in range(len(edges)-1):
        if edges[i] <= x < edges[i+1]: return i

def add(d,w,w2):
    d['events']+=1; d['sumw']+=w; d['sumw2']+=w2

def new(): return {'events':0,'sumw':0.0,'sumw2':0.0}

def write_csv_identical_or_new(path, rows):
    if not rows: raise RuntimeError(f'{path}: refusing to write an empty result table')
    buf=io.StringIO(newline=''); writer=csv.DictWriter(buf,fieldnames=list(rows[0]))
    writer.writeheader(); writer.writerows(rows); content=buf.getvalue()
    if path.exists():
        if path.read_text(encoding='utf-8') != content: raise FileExistsError(f'{path}: existing result differs')
        return
    path.write_text(content,encoding='utf-8')

def had_roles(t):
    def dtype(a,b):
        a,b=abs(int(a)),abs(int(b))
        if 1<=a<=5 and 1<=b<=5:return 0
        if (a in (11,13,15) and b in (12,14,16)) or (b in (11,13,15) and a in (12,14,16)):return 1
        return -1
    top=dtype(t.Ttbar_MC_Wdecay1_afterFSR_from_t_pdgId,t.Ttbar_MC_Wdecay2_afterFSR_from_t_pdgId)
    ant=dtype(t.Ttbar_MC_Wdecay1_afterFSR_from_tbar_pdgId,t.Ttbar_MC_Wdecay2_afterFSR_from_tbar_pdgId)
    if top==0 and ant==1:return (1,2)
    if top==1 and ant==0:return (4,5)
    return None

def pt_label(pt):
    ib=bucket(pt,PT_EDGES)
    if ib is not None:return f'{PT_EDGES[ib]}_{PT_EDGES[ib+1]}'
    if not math.isfinite(pt):return 'unavailable'
    return 'lt20' if pt<20 else 'ge400'

def add_pair_m_quality(t,src,w,w2,state,acc,bad):
    """Count selected reconstructed W pair and quality for every parent event."""
    pts=[float(x)/1000.0 for x in t.jet_pt_NOSYS]
    flav=[int(x) for x in t.jet_truth_flavour_NOSYS]
    i1,i2=int(t.W1_indexHyPER_NOSYS),int(t.W2_indexHyPER_NOSYS)
    valid=(len(pts)==len(flav) and 0<=i1<len(pts) and 0<=i2<len(pts) and i1!=i2)
    if valid:
        cat=lambda x: 'b' if abs(x)==5 else 'c' if abs(x)==4 else 'l'
        pair=cat(flav[i1])+cat(flav[i2]); p1=pt_label(pts[i1]); p2=pt_label(pts[i2])
    else:
        pair='unknown_pair'; p1=p2='unavailable'; bad['invalid_selected_W_pair_indices']+=1
    cell=acc.setdefault((src,'selected_pair_flavour_by_direct_M',f'{state}|{pair}',f'W1recoPt_{p1}_W2recoPt_{p2}'),new())
    add(cell,w,w2)
    mjj=float(t.W_HyPER_mjj_NOSYS)/1000.0; ib=bucket(mjj,MJJ_EDGES)
    if ib is not None:
        cell=acc.setdefault((src,'2W_purity_by_mjj',state,f'mjj_{MJJ_EDGES[ib]}_{MJJ_EDGES[ib+1]}'),new()); add(cell,w,w2)
    score=float(t.probe_W_max_HyPER_score_NOSYS)
    if math.isfinite(score):
        for lo,hi in ((-1e9,0),(0,0.25),(0.25,0.5),(0.5,0.75),(0.75,1.000001),(1.000001,1e9)):
            if lo<=score<hi:
                cell=acc.setdefault((src,'2W_purity_by_max_HyPER_score',state,f'score_{lo}_{hi}'),new()); add(cell,w,w2); break

def add_mfit_target(t,src,w,w2,m_state,hard_roles,counts,indices,mfit,bad):
    pts=[float(x) for x in t.jet_pt_NOSYS]; ranks=[int(x) for x in t.jet_GN2v01_Continuous_quantile_int_NOSYS]; flavours=[int(x) for x in t.jet_truth_flavour_NOSYS]
    if len(pts)!=len(ranks) or len(pts)!=len(flavours): raise RuntimeError(f'{src}: fit-target vectors disagree')
    i1,i2=int(t.W1_indexHyPER_NOSYS),int(t.W2_indexHyPER_NOSYS)
    if not (0<=i1<len(pts) and 0<=i2<len(pts) and i1!=i2): return
    cat=lambda x: 2 if x==5 else 1 if x==4 else 0
    pair_code=3*cat(flavours[i1])+cat(flavours[i2])
    if pair_code not in (1,3): return
    cidx=i1 if cat(flavours[i1])==1 else i2 if cat(flavours[i2])==1 else -1
    pidx=i2 if cidx==i1 else i1
    if cidx<0 or ranks[pidx]!=1: return
    wp=next((key for key,rank in TARGET_WPS.items() if ranks[cidx]==rank),None); pt=pts[cidx]/1000.0
    if wp is None or not (20.0<=pt<40.0): return
    mass=float(t.ljets_SV_Mass_average_HyPER_NOSYS); sv_code=int(t.W_HyPER_sv_state_NOSYS)
    sv_state='no_valid_SV' if mass<0 else 'both_valid' if mass<10000 else 'one_valid_SV' if mass<26000 else 'overflow'
    expected='no_valid_SV' if sv_code==3 else 'both_valid' if sv_code==0 else 'one_valid_SV' if sv_code in (1,2) else 'invalid'
    if sv_state!=expected: bad['fit_target_sv_state_disagreements']+=1
    if sv_state=='overflow': bad['fit_target_sv_overflow']+=1; return
    hard_c_indices=[]; hard_c_unknown=False
    if hard_roles is None or len(counts)!=6 or len(indices)!=6: hard_c_unknown=True
    else:
        pdgs=(int(t.Ttbar_MC_Wdecay1_afterFSR_from_t_pdgId),int(t.Ttbar_MC_Wdecay2_afterFSR_from_t_pdgId)) if hard_roles==(1,2) else (int(t.Ttbar_MC_Wdecay1_afterFSR_from_tbar_pdgId),int(t.Ttbar_MC_Wdecay2_afterFSR_from_tbar_pdgId))
        for role,pdg in zip(hard_roles,pdgs):
            if abs(pdg)!=4: continue
            if counts[role]==1 and 0<=indices[role]<len(pts): hard_c_indices.append(indices[role])
            elif counts[role]>1 or (counts[role]==0 and indices[role]!=-1): hard_c_unknown=True
    origin='hard_W_c_daughter' if cidx in hard_c_indices else 'unknown_hard_W_c_role' if hard_c_unknown else 'other_truth_c_jet'
    ordered='lc' if pair_code==1 else 'cl'; sv=sv_state
    key=(src,wp,ordered,m_state,sv,origin); cell=mfit.setdefault(key,new()); add(cell,w,w2); bad['fit_target_events']+=1

def row(g,stage,cat,kin='all',d=None):
    d=d or new(); return {'generator':g,'stage':stage,'category':cat,'conditioning':kin,**d,'neff':(d['sumw']**2/d['sumw2'] if d['sumw2']>0 else '')}

def main():
    rows=[]; validation={}; mfit_by_source={}
    direct_provenance=json.loads((CAMPAIGN/'results/TTBAR_W_TRUTH_IDENTIFIED_PROVENANCE_MC23E.json').read_text())
    for src in SOURCES:
        files=sorted((INPUT/src/'ntuples').glob('*.root'))
        if len(files)!=1: raise RuntimeError(f'{src}: expected exactly one explicit source ntuple, got {files}')
        rf=ROOT.TFile.Open(str(files[0]),'READ')
        if not rf or rf.IsZombie(): raise OSError(files[0])
        t=rf.Get('reco')
        if not t or not t.InheritsFrom('TTree'): raise RuntimeError(f'{src}: missing reco TTree')
        needed={'weight_total_NOSYS','weight_total_squared_NOSYS','Muon_pass_basic_NOSYS','Muon_pass_transverseMass_NOSYS','Muon_pass_pt_NOSYS','Common_pass_met_NOSYS','Common_pass_hyper_NOSYS','bLep_indexHyPER_NOSYS','bHad_indexHyPER_NOSYS','jet_GN2v01_Continuous_quantile_int_NOSYS','jet_pt_NOSYS','jet_eta','jet_truth_flavour_NOSYS','Ttbar_MC_Wdecay1_afterFSR_from_t_pdgId','Ttbar_MC_Wdecay2_afterFSR_from_t_pdgId','Ttbar_MC_Wdecay1_afterFSR_from_tbar_pdgId','Ttbar_MC_Wdecay2_afterFSR_from_tbar_pdgId','parton_truth_match_counts_NOSYS','parton_truth_origin_indices_NOSYS','W1_indexHyPER_NOSYS','W2_indexHyPER_NOSYS','W_HyPER_mjj_NOSYS','W_HyPER_sv_state_NOSYS','ljets_SV_Mass_average_HyPER_NOSYS','probe_W_max_HyPER_score_NOSYS'}
        names={b.GetName() for b in t.GetListOfBranches()}
        if missing:=needed-names: raise RuntimeError(f'{src}: missing branches {sorted(missing)}')
        expected=direct_provenance['samples'][src]
        if int(t.GetEntries())!=int(expected['entries']): raise RuntimeError(f'{src}: entry mismatch {t.GetEntries()} vs {expected["entries"]}')
        t.SetBranchStatus('*',0)
        light=('weight_total_NOSYS','weight_total_squared_NOSYS','Muon_pass_basic_NOSYS','Muon_pass_transverseMass_NOSYS','Muon_pass_pt_NOSYS','Common_pass_met_NOSYS','Common_pass_hyper_NOSYS')
        for n in light:t.SetBranchStatus(n,1)
        base=array('Q')
        for i in range(t.GetEntries()):
            if t.GetEntry(i)<=0: raise RuntimeError(f'{src}: read failure at base entry {i}')
            if t.Muon_pass_basic_NOSYS and t.Muon_pass_transverseMass_NOSYS and t.Muon_pass_pt_NOSYS and t.Common_pass_met_NOSYS and t.Common_pass_hyper_NOSYS: base.append(i)
        t.SetBranchStatus('*',0)
        for n in ('bLep_indexHyPER_NOSYS','bHad_indexHyPER_NOSYS','jet_GN2v01_Continuous_quantile_int_NOSYS'):t.SetBranchStatus(n,1)
        parent=array('Q')
        for i in base:
            if t.GetEntry(i)<=0: raise RuntimeError(f'{src}: read failure at parent entry {i}')
            ranks=[int(x) for x in t.jet_GN2v01_Continuous_quantile_int_NOSYS]; il,ih=int(t.bLep_indexHyPER_NOSYS),int(t.bHad_indexHyPER_NOSYS)
            if 0<=il<len(ranks) and 0<=ih<len(ranks) and ranks[il]>=WP_RANK[85] and ranks[ih]>=WP_RANK[77]:parent.append(i)
        t.SetBranchStatus('*',0)
        bulk=('weight_total_NOSYS','weight_total_squared_NOSYS','jet_pt_NOSYS','jet_eta','jet_truth_flavour_NOSYS','jet_GN2v01_Continuous_quantile_int_NOSYS','Ttbar_MC_Wdecay1_afterFSR_from_t_pdgId','Ttbar_MC_Wdecay2_afterFSR_from_t_pdgId','Ttbar_MC_Wdecay1_afterFSR_from_tbar_pdgId','Ttbar_MC_Wdecay2_afterFSR_from_tbar_pdgId','parton_truth_match_counts_NOSYS','parton_truth_origin_indices_NOSYS','W1_indexHyPER_NOSYS','W2_indexHyPER_NOSYS','W_HyPER_mjj_NOSYS','W_HyPER_sv_state_NOSYS','ljets_SV_Mass_average_HyPER_NOSYS','probe_W_max_HyPER_score_NOSYS')
        for n in bulk:t.SetBranchStatus(n,1)
        acc={}; mfit={}; bad={'bad_vectors':0,'unknown_role_state':0,'selected_events':len(parent),'fit_target_events':0,'fit_target_sv_state_disagreements':0,'fit_target_sv_overflow':0,'invalid_selected_W_pair_indices':0}
        def cell(key):return acc.setdefault(key,new())
        for j,i in enumerate(parent):
            if t.GetEntry(i)<=0: raise RuntimeError(f'{src}: selected read failure at {i}')
            w=float(t.weight_total_NOSYS);w2=float(t.weight_total_squared_NOSYS)
            if not math.isfinite(w) or not math.isfinite(w2) or w2<0 or not math.isclose(w*w,w2,rel_tol=2e-5,abs_tol=1e-24): raise RuntimeError(f'{src}: invalid weight/square at {i}')
            counts=[int(x) for x in t.parton_truth_match_counts_NOSYS]; inds=[int(x) for x in t.parton_truth_origin_indices_NOSYS]; had=had_roles(t)
            if had is None or len(counts)!=6 or len(inds)!=6:
                bad['unknown_role_state']+=1
                for stage,cat in (('truth-known','unknown'),('daughter_matching_detail','unknown_hard_W_side_or_role_vector'),('selected_pair_state','unknown'),('selected_pair_nonW_jet_origin','not_identifiable')):add(cell((src,stage,cat,'all')),w,w2)
                add_pair_m_quality(t,src,w,w2,'unknown',acc,bad); add_mfit_target(t,src,w,w2,'unknown',None,counts,inds,mfit,bad); continue
            roles=[]; valid=True
            for role in had:
                c,idx=counts[role],inds[role]
                if c==0 and idx==-1:roles.append(('unmatched',-1))
                elif c==1 and 0<=idx<len(t.jet_pt_NOSYS):roles.append(('unique',idx))
                elif c>1:roles.append(('ambiguous',-1))
                else:valid=False;break
            if not valid or (roles[0][0]=='unique' and roles[1][0]=='unique' and roles[0][1]==roles[1][1]):
                bad['bad_vectors']+=1
                for stage,cat in (('truth-known','unknown'),('daughter_matching_detail','malformed_or_overlapping_role_match'),('selected_pair_state','unknown'),('selected_pair_nonW_jet_origin','not_identifiable')):add(cell((src,stage,cat,'all')),w,w2)
                add_pair_m_quality(t,src,w,w2,'unknown',acc,bad); add_mfit_target(t,src,w,w2,'unknown',had,counts,inds,mfit,bad); continue
            add(cell((src,'truth-known','known','all')),w,w2)
            labels=[r[0] for r in roles]; n_unique=labels.count('unique'); n_ambiguous=labels.count('ambiguous'); n_unmatched=labels.count('unmatched')
            add(cell((src,'daughter_matching_detail',f'unique_{n_unique}_ambiguous_{n_ambiguous}_unmatched_{n_unmatched}','all')),w,w2)
            add(cell((src,'unique_hard_W_daughter_count',str(n_unique),'all')),w,w2)
            if n_ambiguous:add(cell((src,'ambiguous_hard_W_daughter_count',str(n_ambiguous),'all')),w,w2)
            if n_unmatched:add(cell((src,'unmatched_hard_W_daughter_count',str(n_unmatched),'all')),w,w2)
            iw1,iw2=int(t.W1_indexHyPER_NOSYS),int(t.W2_indexHyPER_NOSYS)
            if not (0<=iw1<len(t.jet_pt_NOSYS) and 0<=iw2<len(t.jet_pt_NOSYS) and iw1!=iw2): state='unknown'
            elif any(x=='ambiguous' for x in labels):state='unknown'
            else:state=f"{sum(r[0]=='unique' and r[1] in (iw1,iw2) for r in roles)}W"
            add(cell((src,'selected_pair_state',state,'all')),w,w2); add_pair_m_quality(t,src,w,w2,state,acc,bad); add_mfit_target(t,src,w,w2,state,had,counts,inds,mfit,bad)
            role_indices={k:inds[k] for k,c in enumerate(counts) if c==1 and 0<=inds[k]<len(t.jet_pt_NOSYS)}
            w_indices={idx for label,idx in roles if label=='unique'}; nonw=[idx for idx in (iw1,iw2) if 0<=idx<len(t.jet_pt_NOSYS) and idx not in w_indices]
            if not nonw: contamination='none_both_selected_jets_are_W_roles' if state=='2W' else 'not_identifiable'
            else:
                tags=[]; truth_flavour=[int(x) for x in t.jet_truth_flavour_NOSYS]
                if len(truth_flavour)!=len(t.jet_pt_NOSYS):raise RuntimeError(f'{src}: flavour/pT vector mismatch at {i}')
                for idx in nonw:
                    matched=[role for role,jetidx in role_indices.items() if jetidx==idx]
                    if any(role in (0,3) for role in matched):tags.append('top_b')
                    elif truth_flavour[idx]==5:tags.append('extra_b')
                    elif truth_flavour[idx]==4:tags.append('extra_c')
                    elif matched:tags.append('other_unique_parton_role')
                    else:tags.append('no_identifiable_role')
                contamination='+'.join(sorted(tags))
            add(cell((src,'selected_pair_nonW_jet_origin',contamination,f'selected_pair_state_{state}')),w,w2)
            if n_unique==2 and n_ambiguous==0:
                for leg,(_,idx) in enumerate(roles):
                    pt=float(t.jet_pt_NOSYS[idx])/1000;eta=abs(float(t.jet_eta[idx]));ip=bucket(pt,RECO_PT_EDGES);ie=bucket(eta,ETA_EDGES)
                    if ip is not None:add(cell((src,'unique_match_to_selected_W_role',f'leg{leg+1}_selected' if idx in (iw1,iw2) else f'leg{leg+1}_not_selected',f'matched_reco_pt_{RECO_PT_EDGES[ip]}_{RECO_PT_EDGES[ip+1]}')),w,w2)
                    if ie is not None:add(cell((src,'unique_match_to_selected_W_role',f'leg{leg+1}_selected' if idx in (iw1,iw2) else f'leg{leg+1}_not_selected',f'matched_reco_abseta_{ETA_EDGES[ie]}_{ETA_EDGES[ie+1]}')),w,w2)
        state_parts=[acc.get((src,'selected_pair_state',s,'all'),new()) for s in ('0W','1W','2W','unknown')]
        for label,parts in (('selected_pair_state_partition',state_parts),):
            ev=sum(x['events'] for x in parts);sw=sum(x['sumw'] for x in parts);sw2=sum(x['sumw2'] for x in parts)
            if ev!=len(parent) or ev!=int(expected['selected_muon_parent_events']):raise RuntimeError(f'{src}: {label} event count does not close: {ev}')
            if not math.isclose(sw,float(expected['fit_parent_sumw']),rel_tol=1e-10,abs_tol=1e-7):raise RuntimeError(f'{src}: {label} SumW mismatch {sw}')
            if not math.isclose(sw2,float(expected['fit_parent_sumw2']),rel_tol=1e-10,abs_tol=1e-7):raise RuntimeError(f'{src}: {label} Sumw2 mismatch {sw2}')
        # Pair-flavour × M must partition all selected parent events, including
        # invalid selected-W indices as an explicit unknown pair category.
        pairparts=[d for (g,stage,cat,cond),d in acc.items() if g==src and stage=='selected_pair_flavour_by_direct_M']
        if sum(d['events'] for d in pairparts)!=len(parent):raise RuntimeError(f'{src}: pair-flavour partition event mismatch')
        if not math.isclose(sum(d['sumw'] for d in pairparts),float(expected['fit_parent_sumw']),rel_tol=1e-10,abs_tol=1e-7):raise RuntimeError(f'{src}: pair-flavour partition SumW mismatch')
        if not math.isclose(sum(d['sumw2'] for d in pairparts),float(expected['fit_parent_sumw2']),rel_tol=1e-10,abs_tol=1e-7):raise RuntimeError(f'{src}: pair-flavour partition Sumw2 mismatch')
        for (g,stage,category,conditioning),d in acc.items():rows.append(row(g,stage,category,conditioning,d))
        validation[src]={**bad,'entries':int(t.GetEntries()),'base_muon_selection_events':len(base),'selected_parent_events':len(parent),'file':str(files[0]),'expected_selected_parent_events':int(expected['selected_muon_parent_events']),'closure':'PASS events/SumW/Sumw2 for direct M and pair-flavour partitions'}
        print(f'{src}: entries={t.GetEntries()} base={len(base)} selected={len(parent)} rows={len(acc)} closure=PASS',flush=True);rf.Close()
    write_csv_identical_or_new(OUT/'W_ALL_PAIR_M_AND_QUALITY.csv',rows)
    (OUT/'W_ALL_PAIR_M_AND_QUALITY_PROVENANCE.json').write_text(json.dumps({'selection':'MuonCalibrationTruthParent exact parent: basic, transverse mass, pT, MET, HyPER plus bLep WP85 and bHad WP77','direct_M':'after-FSR hadronic W daughter PDGs plus unique truth match indices; 2W/1W/0W/unknown; unknown is never recoded as non-2W','pair_flavour':'ordered selected HyPER W1/W2 reconstructed jets; abs(truth flavour) 5=b, 4=c, all others=l; invalid indices retained as unknown_pair','pT_cells':'selected reconstructed W1 and W2 jet pT each in [20,40),[40,60),[60,140),[140,400) GeV, with below/above/unavailable retained separately','quality':'direct-M state purity vs stored reconstructed W_HyPER_mjj and probe_W_max_HyPER_score; unknown retained separately','truth_kinematics_limitation':'reduced ntuples do not contain truth W daughter pT/eta, W pT, or daughter deltaR','samples':validation},indent=2)+'\n',encoding='utf-8')

if __name__=='__main__':main()
