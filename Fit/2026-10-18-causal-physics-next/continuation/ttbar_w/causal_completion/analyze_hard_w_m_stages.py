#!/usr/bin/env python3
"""Stage-chain and simple W-quality study from retained MC23E ntuples.

Hard-W truth daughter pT/eta are not stored in these reduced ntuples. The
matched-jet kinematic plots below are explicitly reconstructed-jet response
conditioning and must not be read as truth-phase-space standardisation.
"""
from __future__ import annotations
import csv, math, json, io
from array import array
from pathlib import Path
import ROOT

HERE=Path(__file__).resolve().parent
CAMPAIGN=HERE.parents[2]
INPUT=CAMPAIGN/'continuation/ttbar_b/truth_chain_mc23e'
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
    """Never replace an existing campaign product with different contents."""
    if not rows:
        raise RuntimeError(f'{path}: refusing to write an empty result table')
    buf=io.StringIO(newline='')
    writer=csv.DictWriter(buf,fieldnames=list(rows[0]))
    writer.writeheader(); writer.writerows(rows)
    content=buf.getvalue()
    if path.exists():
        if path.read_text(encoding='utf-8') != content:
            raise FileExistsError(f'{path}: existing result differs; refusing to overwrite')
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

def add_mfit_target(t,src,w,w2,m_state,hard_roles,counts,indices,mfit,bad):
    """Fill exact c+light fit-visible support for direct M-state/SV cells."""
    pts=[float(x) for x in t.jet_pt_NOSYS]
    ranks=[int(x) for x in t.jet_GN2v01_Continuous_quantile_int_NOSYS]
    flavours=[int(x) for x in t.jet_truth_flavour_NOSYS]
    if len(pts)!=len(ranks) or len(pts)!=len(flavours):
        raise RuntimeError(f'{src}: fit-target pT/rank/flavour vectors disagree')
    i1,i2=int(t.W1_indexHyPER_NOSYS),int(t.W2_indexHyPER_NOSYS)
    if not (0<=i1<len(pts) and 0<=i2<len(pts) and i1!=i2): return
    # Match Root/Variables.cc fitFlavourCategory and
    # orderedFitFlavourPairCategory; retain only exact maintained c+light bins.
    cat=lambda x: 2 if x==5 else 1 if x==4 else 0
    pair_code=3*cat(flavours[i1])+cat(flavours[i2])
    if pair_code not in (1,3): return
    cidx=i1 if cat(flavours[i1])==1 else i2 if cat(flavours[i2])==1 else -1
    pidx=i2 if cidx==i1 else i1
    if cidx<0 or ranks[pidx]!=1: return
    wp=next((key for key,rank in TARGET_WPS.items() if ranks[cidx]==rank),None)
    pt=pts[cidx]/1000.0
    if wp is None or not (20.0<=pt<40.0): return
    mass=float(t.ljets_SV_Mass_average_HyPER_NOSYS)
    sv_code=int(t.W_HyPER_sv_state_NOSYS)
    sv_state='no_valid_SV' if mass<0 else 'both_valid' if mass<10000 else 'one_valid_SV' if mass<26000 else 'overflow'
    expected='no_valid_SV' if sv_code==3 else 'both_valid' if sv_code==0 else 'one_valid_SV' if sv_code in (1,2) else 'invalid'
    if sv_state!=expected: bad['fit_target_sv_state_disagreements']+=1
    if sv_state=='overflow':
        bad['fit_target_sv_overflow']+=1
        return
    hard_c_indices=[]; hard_c_unknown=False
    if hard_roles is None or len(counts)!=6 or len(indices)!=6:
        hard_c_unknown=True
    else:
        if hard_roles==(1,2):
            pdgs=(int(t.Ttbar_MC_Wdecay1_afterFSR_from_t_pdgId),int(t.Ttbar_MC_Wdecay2_afterFSR_from_t_pdgId))
        else:
            pdgs=(int(t.Ttbar_MC_Wdecay1_afterFSR_from_tbar_pdgId),int(t.Ttbar_MC_Wdecay2_afterFSR_from_tbar_pdgId))
        for role,pdg in zip(hard_roles,pdgs):
            if abs(pdg)!=4: continue
            if counts[role]==1 and 0<=indices[role]<len(pts): hard_c_indices.append(indices[role])
            elif counts[role]>1 or (counts[role]==0 and indices[role]!=-1): hard_c_unknown=True
    origin='hard_W_c_daughter' if cidx in hard_c_indices else 'unknown_hard_W_c_role' if hard_c_unknown else 'other_truth_c_jet'
    ordered_pair='lc' if pair_code==1 else 'cl'
    key=(src,wp,ordered_pair,m_state,sv_state,origin)
    cell=mfit.setdefault(key,new()); add(cell,w,w2)
    bad['fit_target_events']+=1

def row(g,stage,cat,kin='all',d=None):
    d=d or new(); return {'generator':g,'stage':stage,'category':cat,'conditioning':kin,**d,
      'neff': (d['sumw']**2/d['sumw2'] if d['sumw2']>0 else '')}

def main():
    rows=[]; validation={}; mfit_by_source={}
    direct_provenance=json.loads((CAMPAIGN/'results/TTBAR_W_TRUTH_IDENTIFIED_PROVENANCE_MC23E.json').read_text())
    for src in SOURCES:
        files=sorted((INPUT/src/'ntuples').glob('*.root'))
        if len(files)!=1: raise RuntimeError(f'{src}: expected one explicit source ntuple, got {files}')
        rf=ROOT.TFile.Open(str(files[0]),'READ')
        if not rf or rf.IsZombie(): raise OSError(files[0])
        t=rf.Get('reco')
        if not t or not t.InheritsFrom('TTree'): raise RuntimeError(f'{src}: missing reco tree')
        names={b.GetName() for b in t.GetListOfBranches()}
        needed={'weight_total_NOSYS','weight_total_squared_NOSYS','Muon_pass_basic_NOSYS','Muon_pass_transverseMass_NOSYS','Muon_pass_pt_NOSYS','Common_pass_met_NOSYS','Common_pass_hyper_NOSYS','bLep_indexHyPER_NOSYS','bHad_indexHyPER_NOSYS','jet_GN2v01_Continuous_quantile_int_NOSYS','jet_pt_NOSYS','jet_eta','jet_truth_flavour_NOSYS','Ttbar_MC_Wdecay1_afterFSR_from_t_pdgId','Ttbar_MC_Wdecay2_afterFSR_from_t_pdgId','Ttbar_MC_Wdecay1_afterFSR_from_tbar_pdgId','Ttbar_MC_Wdecay2_afterFSR_from_tbar_pdgId','parton_truth_match_counts_NOSYS','parton_truth_origin_indices_NOSYS','W1_indexHyPER_NOSYS','W2_indexHyPER_NOSYS','W_HyPER_mjj_NOSYS','W_HyPER_sv_state_NOSYS','ljets_SV_Mass_average_HyPER_NOSYS','probe_W_max_HyPER_score_NOSYS'}
        missing=needed-names
        if missing: raise RuntimeError(f'{src}: required W-stage branches missing: {sorted(missing)}')
        # Match the fullsim MuonCalibrationTruthParent selection exactly.
        t.SetBranchStatus('*',0)
        light=('weight_total_NOSYS','weight_total_squared_NOSYS','Muon_pass_basic_NOSYS','Muon_pass_transverseMass_NOSYS','Muon_pass_pt_NOSYS','Common_pass_met_NOSYS','Common_pass_hyper_NOSYS')
        for n in light:t.SetBranchStatus(n,1)
        base=array('Q')
        for i in range(t.GetEntries()):
            if t.GetEntry(i)<=0: raise RuntimeError(f'{src}: read failure at {i}')
            if (t.Muon_pass_basic_NOSYS and t.Muon_pass_transverseMass_NOSYS and t.Muon_pass_pt_NOSYS and t.Common_pass_met_NOSYS and t.Common_pass_hyper_NOSYS): base.append(i)
        t.SetBranchStatus('*',0)
        for n in ('bLep_indexHyPER_NOSYS','bHad_indexHyPER_NOSYS','jet_GN2v01_Continuous_quantile_int_NOSYS'):t.SetBranchStatus(n,1)
        parent=array('Q')
        for i in base:
            if t.GetEntry(i)<=0: raise RuntimeError(f'{src}: read failure at {i}')
            rank=[int(x) for x in t.jet_GN2v01_Continuous_quantile_int_NOSYS]
            il,ih=int(t.bLep_indexHyPER_NOSYS),int(t.bHad_indexHyPER_NOSYS)
            if 0<=il<len(rank) and 0<=ih<len(rank) and rank[il]>=WP_RANK[85] and rank[ih]>=WP_RANK[77]:parent.append(i)
        t.SetBranchStatus('*',0)
        bulk=('weight_total_NOSYS','weight_total_squared_NOSYS','jet_pt_NOSYS','jet_eta','jet_truth_flavour_NOSYS','jet_GN2v01_Continuous_quantile_int_NOSYS','Ttbar_MC_Wdecay1_afterFSR_from_t_pdgId','Ttbar_MC_Wdecay2_afterFSR_from_t_pdgId','Ttbar_MC_Wdecay1_afterFSR_from_tbar_pdgId','Ttbar_MC_Wdecay2_afterFSR_from_tbar_pdgId','parton_truth_match_counts_NOSYS','parton_truth_origin_indices_NOSYS','W1_indexHyPER_NOSYS','W2_indexHyPER_NOSYS','W_HyPER_mjj_NOSYS','W_HyPER_sv_state_NOSYS','ljets_SV_Mass_average_HyPER_NOSYS','probe_W_max_HyPER_score_NOSYS')
        for n in bulk:t.SetBranchStatus(n,1)
        acc={}; mfit={}; bad={'bad_vectors':0,'unknown_role_state':0,'selected_events':len(parent),'fit_target_events':0,'fit_target_sv_state_disagreements':0,'fit_target_sv_overflow':0}
        def cell(key): return acc.setdefault(key,new())
        for j,i in enumerate(parent):
            if t.GetEntry(i)<=0:raise RuntimeError(f'{src}: selected read failure at {i}')
            w=float(t.weight_total_NOSYS);w2=float(t.weight_total_squared_NOSYS)
            if not math.isfinite(w) or not math.isfinite(w2) or w2<0: raise RuntimeError(f'{src}: invalid weight at {i}')
            if not math.isclose(w*w,w2,rel_tol=2e-5,abs_tol=1e-24):raise RuntimeError(f'{src}: weight-square mismatch at {i}')
            had=had_roles(t); counts=[int(x) for x in t.parton_truth_match_counts_NOSYS]; inds=[int(x) for x in t.parton_truth_origin_indices_NOSYS]
            if had is None or len(counts)!=6 or len(inds)!=6:
                bad['unknown_role_state']+=1
                add(cell((src,'truth-known','unknown','all')),w,w2)
                add(cell((src,'daughter_matching_detail','unknown_hard_W_side_or_role_vector','all')),w,w2)
                add(cell((src,'selected_pair_state','unknown','all')),w,w2)
                add(cell((src,'selected_pair_nonW_jet_origin','not_identifiable','selected_pair_state_unknown')),w,w2)
                add_mfit_target(t,src,w,w2,'unknown',None,counts,inds,mfit,bad)
                continue
            roles=[]; valid=True
            for role in had:
                c,idx=counts[role],inds[role]
                if c==0 and idx==-1:roles.append(('unmatched',-1))
                elif c==1 and 0<=idx<len(t.jet_pt_NOSYS):roles.append(('unique',idx))
                elif c>1:roles.append(('ambiguous',-1))
                else:valid=False;break
            if not valid or (roles[0][0]=='unique' and roles[1][0]=='unique' and roles[0][1]==roles[1][1]):
                bad['bad_vectors']+=1
                add(cell((src,'truth-known','unknown','all')),w,w2)
                add(cell((src,'daughter_matching_detail','malformed_or_overlapping_role_match','all')),w,w2)
                add(cell((src,'selected_pair_state','unknown','all')),w,w2)
                add(cell((src,'selected_pair_nonW_jet_origin','not_identifiable','selected_pair_state_unknown')),w,w2)
                add_mfit_target(t,src,w,w2,'unknown',had,counts,inds,mfit,bad)
                continue
            add(cell((src,'truth-known','known','all')),w,w2)
            labels=[r[0] for r in roles]
            n_unique=labels.count('unique'); n_ambiguous=labels.count('ambiguous'); n_unmatched=labels.count('unmatched')
            cat=f'unique_{n_unique}_ambiguous_{n_ambiguous}_unmatched_{n_unmatched}'
            # Separate unique-match multiplicity from ambiguity and genuine
            # no-match outcomes, so an unknown state never becomes physical 0W.
            add(cell((src,'daughter_matching_detail',cat,'all')),w,w2)
            add(cell((src,'unique_hard_W_daughter_count',str(n_unique),'all')),w,w2)
            if n_ambiguous:
                add(cell((src,'ambiguous_hard_W_daughter_count',str(n_ambiguous),'all')),w,w2)
            if n_unmatched:
                add(cell((src,'unmatched_hard_W_daughter_count',str(n_unmatched),'all')),w,w2)
            # A selected W-pair state is only classified when both daughter
            # role matches are known; ambiguity remains unknown.
            iw1,iw2=int(t.W1_indexHyPER_NOSYS),int(t.W2_indexHyPER_NOSYS)
            if not (0<=iw1<len(t.jet_pt_NOSYS) and 0<=iw2<len(t.jet_pt_NOSYS) and iw1!=iw2):
                state='unknown'
            elif any(x in ('ambiguous',) for x in labels):state='unknown'
            else:
                state=f"{sum(r[0]=='unique' and r[1] in (iw1,iw2) for r in roles)}W"
            add(cell((src,'selected_pair_state',state,'all')),w,w2)
            add_mfit_target(t,src,w,w2,state,had,counts,inds,mfit,bad)
            role_indices={k:inds[k] for k,c in enumerate(counts) if c==1 and 0<=inds[k]<len(t.jet_pt_NOSYS)}
            w_indices={idx for label,idx in roles if label=='unique'}
            nonw=[idx for idx in (iw1,iw2) if 0<=idx<len(t.jet_pt_NOSYS) and idx not in w_indices]
            if not nonw:
                contamination='none_both_selected_jets_are_W_roles' if state=='2W' else 'not_identifiable'
            else:
                tags=[]; truth_flavour=[int(x) for x in t.jet_truth_flavour_NOSYS]
                if len(truth_flavour)!=len(t.jet_pt_NOSYS):raise RuntimeError(f'{src}: truth-flavour / jet-pT length mismatch at {i}')
                for idx in nonw:
                    matched_roles=[role for role,jetidx in role_indices.items() if jetidx==idx]
                    if any(role in (0,3) for role in matched_roles):tags.append('top_b')
                    elif truth_flavour[idx]==5:tags.append('extra_b')
                    elif truth_flavour[idx]==4:tags.append('extra_c')
                    elif matched_roles:tags.append('other_unique_parton_role')
                    else:tags.append('no_identifiable_role')
                contamination='+'.join(sorted(tags))
            add(cell((src,'selected_pair_nonW_jet_origin',contamination,f'selected_pair_state_{state}')),w,w2)
            if n_unique==2 and n_ambiguous==0:
                add(cell((src,'selected_pair_state_given_two_unique',state,'all')),w,w2)
            if n_unique==2 and n_ambiguous==0:
                # Conditional selection/assignment efficiency. Reco kinematics
                # of matched jets are not truth daughter kinematics.
                for leg,(_,idx) in enumerate(roles):
                    pt=float(t.jet_pt_NOSYS[idx])/1000
                    eta=abs(float(t.jet_eta[idx]))
                    ip=bucket(pt,RECO_PT_EDGES); ie=bucket(eta,ETA_EDGES)
                    if ip is not None:add(cell((src,'unique_match_to_selected_W_role',f'leg{leg+1}_selected' if idx in (iw1,iw2) else f'leg{leg+1}_not_selected',f'matched_reco_pt_{RECO_PT_EDGES[ip]}_{RECO_PT_EDGES[ip+1]}')),w,w2)
                    if ie is not None:add(cell((src,'unique_match_to_selected_W_role',f'leg{leg+1}_selected' if idx in (iw1,iw2) else f'leg{leg+1}_not_selected',f'matched_reco_abseta_{ETA_EDGES[ie]}_{ETA_EDGES[ie+1]}')),w,w2)
            # Store all selected-parent quality bins for purity denominators.
            mjj=float(t.W_HyPER_mjj_NOSYS)/1000; ib=bucket(mjj,MJJ_EDGES)
            if ib is not None:add(cell((src,'2W_purity_by_mjj',state,f'mjj_{MJJ_EDGES[ib]}_{MJJ_EDGES[ib+1]}')),w,w2)
            score=float(t.probe_W_max_HyPER_score_NOSYS)
            if math.isfinite(score):
                # Fixed coarse score ranges are generator-portable.
                for lo,hi in ((-1e9,0),(0,0.25),(0.25,0.5),(0.5,0.75),(0.75,1.000001),(1.000001,1e9)):
                    if lo<=score<hi:
                        add(cell((src,'2W_purity_by_max_HyPER_score',state,f'score_{lo}_{hi}')),w,w2);break
        truth_totals=[acc.get((src,'truth-known',state,'all'),new()) for state in ('known','unknown')]
        state_totals=[acc.get((src,'selected_pair_state',state,'all'),new()) for state in ('0W','1W','2W','unknown')]
        expected=direct_provenance['samples'][src]
        for label,parts in (('truth_known_partition',truth_totals),('selected_pair_state_partition',state_totals)):
            ev=sum(x['events'] for x in parts); sw=sum(x['sumw'] for x in parts); sw2=sum(x['sumw2'] for x in parts)
            if ev!=len(parent) or ev!=int(expected['selected_muon_parent_events']):
                raise RuntimeError(f'{src}: {label} event count does not close ({ev} vs {len(parent)} / {expected["selected_muon_parent_events"]})')
            if not math.isclose(sw,float(expected['fit_parent_sumw']),rel_tol=1e-10,abs_tol=1e-7):
                raise RuntimeError(f'{src}: {label} SumW does not close ({sw} vs {expected["fit_parent_sumw"]})')
            if not math.isclose(sw2,float(expected['fit_parent_sumw2']),rel_tol=1e-10,abs_tol=1e-7):
                raise RuntimeError(f'{src}: {label} Sumw2 does not close ({sw2} vs {expected["fit_parent_sumw2"]})')
        bad['selected_parent_sumw']=sum(x['sumw'] for x in truth_totals)
        bad['selected_parent_sumw2']=sum(x['sumw2'] for x in truth_totals)
        for (g,stage,category,conditioning),d in acc.items():rows.append(row(g,stage,category,conditioning,d))
        mfit_by_source[src]=mfit
        validation[src]={**bad,'entries':int(t.GetEntries()),'base_muon_selection_events':len(base),'selected_parent_events':len(parent),'file':str(files[0])}
        print(f'{src}: selected={len(parent)} rows={len(acc)}',flush=True)
        rf.Close()
    # Direct M state by the three pair-SV states visible in the maintained
    # likelihood, for the first two SFc coordinates. The extra origin axis
    # tells whether the selected truth-c jet is itself a hard-W c daughter.
    mfit_rows=[]
    origins=('hard_W_c_daughter','other_truth_c_jet','unknown_hard_W_c_role')
    for src in SOURCES:
        for wp in (85,90):
            for ordered_pair in ('lc','cl'):
                for state in ('2W','1W','0W','unknown'):
                    for sv in (*FIT_SV_STATES,'overflow'):
                        for origin in origins:
                            d=mfit_by_source[src].get((src,wp,ordered_pair,state,sv,origin),new())
                            mfit_rows.append({'generator':src,'c_leg_pt_GeV':'20_40','c_leg_WP':wp,'partner_rank':1,
                                'ordered_fit_flavour_pair':ordered_pair,'direct_hard_W_state':state,'fit_pair_SV_state':sv,
                                'selected_c_origin':origin,**d,'neff':d['sumw']**2/d['sumw2'] if d['sumw2']>0 else ''})
    write_csv_identical_or_new(OUT/'W_DIRECT_M_FITVISIBLE_SV_TARGETS.csv',mfit_rows)

    def fitcell(src,wp,pair,state,sv):
        parts=[mfit_by_source[src].get((src,wp,pair,state,sv,origin),new()) for origin in origins]
        return {'events':sum(x['events'] for x in parts),'sumw':sum(x['sumw'] for x in parts),'sumw2':sum(x['sumw2'] for x in parts)}
    oracle_rows=[]
    for alt in ('HerwigSL','SherpaSL'):
        for wp in (85,90):
            for pair in ('lc','cl'):
                nom={s:fitcell('PythiaSL',wp,pair,s,sv) for s in ('2W','1W','0W','unknown') for sv in FIT_SV_STATES}
                other={s:fitcell(alt,wp,pair,s,sv) for s in ('2W','1W','0W','unknown') for sv in FIT_SV_STATES}
                bystate=lambda d:{s:sum(d.get((s,sv),new())['sumw'] for sv in FIT_SV_STATES) for s in ('2W','1W','0W','unknown')}
                nsw= bystate(nom); asw=bystate(other)
                nk=nsw['2W']+nsw['1W']+nsw['0W']; ak=asw['2W']+asw['1W']+asw['0W']
                nom_total=nk+nsw['unknown']; alt_total=ak+asw['unknown']
                valid=(nk>0 and ak>0 and nom_total>0 and alt_total>0 and 0<=nsw['2W']/nk<=1 and asw['2W']>0 and asw['1W']+asw['0W']>0)
                if not valid:
                    oracle_rows.append({'generator':alt,'c_leg_pt_GeV':'20_40','c_leg_WP':wp,'partner_rank':1,'ordered_fit_flavour_pair':pair,
                        'P2W_known_Pythia':nsw['2W']/nk if nk>0 else '', 'P2W_known_alternative':asw['2W']/ak if ak>0 else '',
                        'status':'insufficient or nonpositive signed-weight support','raw_shape_chi2':'','known_only_M_shape_chi2':'','shape_chi2_fraction_reduction':'','alternative_total_before':'','alternative_total_after':''})
                    continue
                target_p2=nsw['2W']/nk
                f2=target_p2*ak/asw['2W']
                fnon=(1-target_p2)*ak/(asw['1W']+asw['0W'])
                if not (math.isfinite(f2) and math.isfinite(fnon) and f2>=0 and fnon>=0):
                    raise RuntimeError(f'{alt} WP{wp} {pair}: invalid known-only M factors {f2}, {fnon}')
                scale=alt_total/nom_total
                rawchi=afterchi=0.0
                for sv in FIT_SV_STATES:
                    n=sum(nom[s,sv]['sumw'] for s in ('2W','1W','0W','unknown'))
                    nv=sum(nom[s,sv]['sumw2'] for s in ('2W','1W','0W','unknown'))
                    a2=other['2W',sv]['sumw']; a2v=other['2W',sv]['sumw2']
                    anon=other['1W',sv]['sumw']+other['0W',sv]['sumw']
                    anonv=other['1W',sv]['sumw2']+other['0W',sv]['sumw2']
                    au=other['unknown',sv]['sumw']; auv=other['unknown',sv]['sumw2']
                    raw=a2+anon+au; rawv=a2v+anonv+auv
                    fixed=a2*f2+anon*fnon+au
                    fixedv=a2v*f2*f2+anonv*fnon*fnon+auv
                    denom=rawv+scale*scale*nv; denom_fixed=fixedv+scale*scale*nv
                    if denom>0:rawchi+=(raw-scale*n)**2/denom
                    elif abs(raw-scale*n)>1e-9:raise RuntimeError(f'{alt} {sv}: nonzero M source residual has zero variance')
                    if denom_fixed>0:afterchi+=(fixed-scale*n)**2/denom_fixed
                    elif abs(fixed-scale*n)>1e-9:raise RuntimeError(f'{alt} {sv}: nonzero M-corrected residual has zero variance')
                after_total=(asw['2W']*f2+(asw['1W']+asw['0W'])*fnon)+asw['unknown']
                if not math.isclose(after_total,alt_total,rel_tol=1e-10,abs_tol=1e-7):raise RuntimeError(f'{alt} WP{wp} {pair}: M counterfactual fails total yield preservation')
                oracle_rows.append({'generator':alt,'c_leg_pt_GeV':'20_40','c_leg_WP':wp,'partner_rank':1,'ordered_fit_flavour_pair':pair,
                    'P2W_known_Pythia':target_p2,'P2W_known_alternative':asw['2W']/ak,'delta_P2W_known_pp':100*(asw['2W']/ak-target_p2),
                    'M_factor_2W':f2,'M_factor_known_0or1W':fnon,'unknown_factor':1.0,
                    'alternative_unknown_sumw':asw['unknown'],'Pythia_to_alternative_total_scale_for_shape_comparison':scale,
                    'raw_shape_chi2':rawchi,'known_only_M_shape_chi2':afterchi,
                    'shape_chi2_fraction_reduction':(rawchi-afterchi)/rawchi if rawchi>0 else '',
                    'alternative_total_before':alt_total,'alternative_total_after':after_total,
                    'status':'PASS total-preserving known-only 2W vs (0W+1W); unknown untouched; 3-bin diagonal Sumw2 shape diagnostic'})
    write_csv_identical_or_new(OUT/'W_DIRECT_M_FITVISIBLE_SV_ORACLE.csv',oracle_rows)
    write_csv_identical_or_new(OUT/'W_HARD_W_STAGE_AND_QUALITY.csv',rows)
    (OUT/'W_HARD_W_STAGE_PROVENANCE.json').write_text(json.dumps({'selection':'MuonCalibrationTruthParent: basic, transverse mass, pT, MET, HyPER plus bLep WP85 and bHad WP77','hard_W_roles':'after-FSR W daughter PDGs identify hadronic side; six-role match counts and indices; unknown retained for malformed/unavailable/ambiguous','stage_categories':'unique hard-W daughter match count 0/1/2, ambiguous and unmatched daughter counts separately; selected-pair 2W/1W/0W/unknown; selected non-W jet origin when role/truth-flavour information identifies it','kinematic_limitation':'No truth W daughter pT/eta, W pT, delta-R, or fiducial/reconstructable truth flag branches are present. An unmatched daughter therefore cannot be attributed to out-of-fiducial phase space versus reconstruction loss. matched_reco_pt/abseta are reconstructed matched-jet conditioning, not truth standardisation.','quality_definition':'selected-pair truth 2W purity versus stored HyPER mjj and max assignment score; unknown is retained as its own state.','samples':validation},indent=2)+'\n',encoding='utf-8')

if __name__=='__main__':main()
