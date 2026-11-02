"""Explicit-input signal source scan; pilot tables never select physics candidates."""
import argparse,csv,math
from pathlib import Path
import ROOT
from muon_tag_side import parent_axes
from projection_core import _read_parent,_matching_edge_bin
from selection_catalogue import muon_tag_side_selections,MuonTagSideSelection
from ttbar_projection import W_FLAVOURS,PCBT_RANK

PT=((20,40),(40,60),(60,140),(140,400));PAIR=[(i,j) for i in range(4) for j in range(i+1)]
CONFIG={'baseline':{'blep_min_wp':85,'bhad_min_wp':77},'variants':[
 {'name':name,'blep_min_wp':l,'bhad_min_wp':h} for name,l,h in [('T1_both77',77,77),('T2_bhad70',85,70),('T3_bhad65',85,65),('T4_both70',70,70),('T5_both65',65,65)]],
 'shells':[{'name':'bHad77to65','side':'bhad','tight_wp':65},{'name':'bLep85to77','side':'blep','tight_wp':77}]}
SELECT=muon_tag_side_selections(CONFIG)+(MuonTagSideSelection('PRETAG_all',tuple(range(1,7)),tuple(range(1,7))),);NAMES=('T0_current85_77',)+tuple(s.name for s in SELECT[1:])

ROOT.gInterpreter.Declare(r'''
#include <THnSparse.h>
#include <vector>
#include <cmath>
#include <stdexcept>
struct TagScan {std::vector<double> composition,tagflavour,eff,reco,excluded;};
TagScan scanTagSide(THnSparseD* h,const std::vector<int>& lo,const std::vector<int>& hi,const std::vector<int>& ho,const std::vector<int>& hh,int tl,int th,int fl,int tf1,int tf2,int match,int mjj,int mult,int mbjj){
 int ns=lo.size();TagScan out;out.excluded.resize(9);out.composition.resize(ns*10*36*9*7);out.tagflavour.resize(ns*9*2);out.eff.resize(ns*3*4*3*6*5);if(mjj>=0)out.reco.resize(ns*3*64*2);
 std::vector<int> c(h->GetNdimensions());
 for(Long64_t k=0;k<h->GetNbins();++k){double w=h->GetBinContent(k,c.data()),v=h->GetBinError2(k);if(!std::isfinite(w)||!std::isfinite(v)||v<0)throw std::runtime_error("nonfinite sparse content/variance");
 auto value=[&](int a){return std::lround(h->GetAxis(a)->GetBinCenter(c[a]));};
 int l=value(tl),b=value(th),f=value(fl),tag1=value(tf1),tag2=value(tf2),r1=value(3),r2=value(4),m=value(match);
 auto rankValid=[](int x){return x==-1||(x>=1&&x<=6);};if(!rankValid(l)||!rankValid(b)||!rankValid(r1)||!rankValid(r2)||f<0||f>8||tag1<0||tag1>2||tag2<0||tag2>2||m<-1||m>2)throw std::runtime_error("unknown categorical encoding");
 if(l==-1||b==-1){out.excluded[0]+=w;out.excluded[1]+=v;out.excluded[2]+=1;continue;}if(r1==-1||r2==-1){out.excluded[3]+=w;out.excluded[4]+=v;out.excluded[5]+=1;continue;}
 auto pt=[](double x){return x>=20&&x<40?0:x>=40&&x<60?1:x>=60&&x<140?2:x>=140&&x<400?3:-1;};
 int a=pt(h->GetAxis(1)->GetBinLowEdge(c[1])),d=pt(h->GetAxis(2)->GetBinLowEdge(c[2]));if(a<0||d<0||d>a){out.excluded[6]+=w;out.excluded[7]+=v;out.excluded[8]+=1;continue;}int cell=a*(a+1)/2+d,pc=(r1-1)*6+r2-1;
 for(int s=0;s<ns;++s){if(l<lo[s]||l>hi[s]||b<ho[s]||b>hh[s])continue;
 if(mjj<0){int off=((((s*10+cell)*36+pc)*9+f)*7);out.composition[off]+=w;out.composition[off+1]+=v;out.composition[off+2]+=std::max(w,0.);out.composition[off+3]+=std::min(w,0.);out.composition[off+4]+=m>=0?w:0.;out.composition[off+5]+=m==2?w:0.;out.composition[off+6]+=m>=0?m*w:0.;
 int tagoff=(s*9+tag1*3+tag2)*2;out.tagflavour[tagoff]+=w;out.tagflavour[tagoff+1]+=v;
 int flavours[2]={f/3,f%3},pts[2]={a,d},rs[2]={r1,r2};
 for(int probe=0;probe<3;++probe)for(int p=0;p<4;++p)for(int flavour=0;flavour<3;++flavour)for(int rank=1;rank<=6;++rank){int pass=0,fail=0;
  for(int j=0;j<2;++j){if(probe<2&&j!=probe)continue;if(pts[j]!=p||flavours[j]!=flavour)continue;if(rs[j]==rank)++pass;else ++fail;}
  int eo=((((s*3+probe)*4+p)*3+flavour)*6+rank-1)*5;out.eff[eo]+=pass*w;out.eff[eo+1]+=fail*w;out.eff[eo+2]+=pass*pass*v;out.eff[eo+3]+=fail*fail*v;out.eff[eo+4]+=pass*fail*v;
 }
 }else{int axes[3]={mjj,mult,mbjj};for(int q=0;q<3;++q){int bin=c[axes[q]];if(bin>=64)throw std::runtime_error("reco axis too many bins");int off=(((s*3+q)*64+bin)*2);out.reco[off]+=w;out.reco[off+1]+=v;}}
 }
 }return out;
}
''')


def write(out,name,rows):
 if not rows:raise ValueError('No source rows '+name)
 with (out/name).open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)


def ratio(n,vn,d,vd):
 if d<=0 or n<=0:return '', '', 'NONPOSITIVE_SOURCE'
 return n/d, math.sqrt(vn/d**2+n*n*vd/d**4),'PASS'


def efficiency(n,f,vn,vf,cov):
 t=n+f
 if t<=0 or n<0 or f<0:return '','','NONPOSITIVE_SIGNED_SUPPORT'
 v=(f*f*vn+n*n*vf-2*n*f*cov)/t**4
 if v< -1e-14:raise ValueError('Negative efficiency variance')
 return n/t,math.sqrt(max(v,0)),'PASS'


def efficiency_covariance(na,fa,nb,fb,vn_intersection,vf_intersection,cov_pf_intersection):
    """Pass/fail gradient covariance using the exact shared-event intersection."""
    ta,tb=na+fa,nb+fb
    if ta<=0 or tb<=0:raise ValueError('Nonpositive efficiency covariance denominator')
    return (fa*fb*vn_intersection+na*nb*vf_intersection-(fa*nb+na*fb)*cov_pf_intersection)/(ta**2*tb**2)


def truth_sf_covariance(en,ea,bn,ba,cov_nominal,cov_alternative):
    if en<=0 or bn<=0:raise ValueError('Nonpositive nominal truth-SF covariance denominator')
    return cov_alternative/(en*bn)+ea*ba*cov_nominal/(en**2*bn**2)


def summary(values):
 t=sum(v[0] for v in values);var=sum(v[1] for v in values);bottom=sum(values[i][0] for i in (2,5,6,7,8));one=values[1][0]+values[3][0];avail=sum(v[4] for v in values)
 row=dict(sumW=t,sumW2=var,N_eff=t*t/var if var>0 else '',net_negative_cell_sum=sum(v[3] for v in values),f_b_containing=bottom/t if t>0 else '',R1c=one/values[0][0] if values[0][0]>0 else '',lc_cl_asymmetry=(values[1][0]-values[3][0])/one if one>0 else '',truthmatch_available_fraction=avail/t if t>0 else '',truthmatch_two_fraction=sum(v[5] for v in values)/avail if avail>0 else '',mean_match_count_available=sum(v[6] for v in values)/avail if avail>0 else '',status='FAIL_NONPOSITIVE_TOTAL' if t<=0 else 'WARN_SIGNED_COMPONENT' if any(v[3]<0 for v in values) else 'PASS')
 vc=values[1][1]+values[3][1];vb=sum(values[i][1] for i in (2,5,6,7,8))
 row['sigma_R1c']=math.sqrt(vc/values[0][0]**2+one**2*values[0][1]/values[0][0]**4) if values[0][0]>0 else ''
 row['sigma_f_b_containing']=math.sqrt((t-bottom)**2*vb+bottom**2*(var-vb))/t**2 if t>0 else ''
 for fl,v in zip(W_FLAVOURS,values):row['N_'+fl]=v[0];row['V_'+fl]=v[1];row['f_'+fl]=v[0]/t if t>0 else ''
 return row


def main():
 ap=argparse.ArgumentParser(description=__doc__)
 for gen in ('sherpa','pp','ph'):ap.add_argument('--'+gen,type=Path,required=True)
 ap.add_argument('--output',type=Path,required=True);ap.add_argument('--pilot',action='store_true');args=ap.parse_args();args.output.mkdir(parents=True,exist_ok=True)
 composition=[];scans=[];tagtruth=[];reco=[];eff=[];fileaudit=[];excluded=[];probe_population=[]
 ranges=[ROOT.std.vector('int')([min(getattr(s,a)) if k==0 else max(getattr(s,a)) for s in SELECT]) for a in ('blep_ranks','bhad_ranks') for k in (0,1)]
 for gen,path in [('Sherpa',args.sherpa),('PP',args.pp),('PH',args.ph)]:
  if not path.is_file():raise FileNotFoundError(f'{gen} exact ROOT input missing: {path}')
  f=ROOT.TFile.Open(str(path));assert f and not f.IsZombie(),path
  coreaxes=parent_axes('Core',False)[1];h=_read_parent(f,'MuonCalibrationPreTagTruthParent',coreaxes);ROOT.SetOwnership(h,True)
  for i in (1,2):
   for edge in (20,40,60,140,400):_matching_edge_bin(h.GetAxis(i),edge,upper=edge==400)
  def run(h,axes,reconstruction=False):
   get=lambda name:axes.index(name)
   return ROOT.scanTagSide(h,*ranges,get('jet_bLep_HyPER_PCBT_rank'),get('jet_bHad_HyPER_PCBT_rank'),get('jet_W_HyPER_ordered_fit_flavour'),get('jet_bLep_HyPER_fit_flavour'),get('jet_bHad_HyPER_fit_flavour'),get('wprobe_W_daughter_match_count'),get('W_HyPER_mjj') if reconstruction else -1,get('hyper_mult3') if reconstruction else -1,get('TopHad_HyPER_mbjj') if reconstruction else -1)
  agg=run(h,coreaxes)
  for i,reason in enumerate(('DECLARED_INVALID_TOP_B_RANK','DECLARED_INVALID_W_PROBE_RANK','OUTSIDE_FITTED_ORDERED_PT')):
   excluded.append(dict(generator=gen,reason=reason,sumW=agg.excluded[3*i],sumW2=agg.excluded[3*i+1],occupied_cells=agg.excluded[3*i+2]))
  a=list(agg.composition);te=list(agg.tagflavour);e=list(agg.eff);fileaudit.append(dict(generator=gen,path=str(path.resolve()),mode='LOWSTAT_PILOT' if args.pilot else 'FULLSTAT_SOURCE',entries=h.GetEntries(),filled_cells=h.GetNbins()))
  def view(s,pts,pcs):
   vals=[[0.]*7 for _ in range(9)]
   for pt in pts:
    for pc in pcs:
     for fl in range(9):
      off=((((s*10+pt)*36+pc)*9+fl)*7)
      for q in range(7):vals[fl][q]+=a[off+q]
   return vals
  for s,name in enumerate(NAMES):
   for pt in range(-1,10):
    for pc in range(-1,36):
     vals=view(s,range(10) if pt<0 else (pt,),range(36) if pc<0 else (pc,));row=summary(vals)
     composition.append(dict(generator=gen,selection=name,scope='inclusive' if pt<0 and pc<0 else 'pcbt' if pt<0 else 'pt' if pc<0 else 'pt_pcbt',pt_pair='all' if pt<0 else f'{PT[PAIR[pt][0]][0]}to{PT[PAIR[pt][0]][1]}x{PT[PAIR[pt][1]][0]}to{PT[PAIR[pt][1]][1]}',pcbt_pair='all' if pc<0 else list(PCBT_RANK)[pc//6]+'x'+list(PCBT_RANK)[pc%6],**row))
   for probe in range(2):
    for pbin in range(4):
     cells=[cell for cell,pair in enumerate(PAIR) if pair[probe]==pbin]
     for rank in range(-1,6):
      pcs=range(36) if rank<0 else [pc for pc in range(36) if (pc//6 if probe==0 else pc%6)==rank]
      probe_population.append(dict(generator=gen,selection=name,probe=('W1','W2')[probe],pt_low=PT[pbin][0],pt_high=PT[pbin][1],PCBT='all' if rank<0 else list(PCBT_RANK)[rank],**summary(view(s,cells,pcs))))
   for ta in range(9):
    off=(s*9+ta)*2;tagtruth.append(dict(generator=gen,selection=name,blep_truth=('l','c','b')[ta//3],bhad_truth=('l','c','b')[ta%3],sumW=te[off],sumW2=te[off+1]))
   for probe in range(3):
    for p in range(4):
     for flavour in range(3):
      for rank in range(6):
       off=(((((s*3+probe)*4+p)*3+flavour)*6+rank)*5);n,ff,vn,vf,cov=e[off:off+5];val,err,status=efficiency(n,ff,vn,vf,cov)
       eff.append(dict(generator=gen,selection=name,probe=('W1','W2','W1plusW2')[probe],flavour=('l','c','b')[flavour],pt_low=PT[p][0],pt_high=PT[p][1],PCBT=list(PCBT_RANK)[rank],numerator=n,complement=ff,numerator_sumW2=vn,complement_sumW2=vf,numerator_complement_covariance=cov,efficiency=val,efficiency_error=err,status=status))
  del h
  recoaxes=parent_axes('Reconstruction',False)[1];rh=_read_parent(f,'MuonCalibrationPreTagReconstructionTruthParent',recoaxes);ROOT.SetOwnership(rh,True);ra=list(run(rh,recoaxes,True).reco)
  for s,name in enumerate(NAMES):
   for q,var in enumerate(('W_HyPER_mjj','hyper_mult3','TopHad_HyPER_mbjj')):
    ax=rh.GetAxis(recoaxes.index(var))
    for b in range(ax.GetNbins()+2):
     off=((s*3+q)*64+b)*2
     reco.append(dict(generator=gen,selection=name,observable=var,bin=b,low=ax.GetBinLowEdge(b),high=ax.GetBinUpEdge(b),flow='underflow' if b==0 else 'overflow' if b>ax.GetNbins() else 'physical',sumW=ra[off],sumW2=ra[off+1]))
  del rh
  f.Close();print(gen,'PASS',flush=True)
 # Validate exhaustive current partitions in both content and variance before any source interpretation.
 inclusive=[r for r in composition if r['scope']=='inclusive']
 for gen in ('Sherpa','PP','PH'):
  get=lambda name:next(r for r in inclusive if r['generator']==gen and r['selection']==name)
  for tight,shell in [('T3_bhad65','bHad77to65'),('T1_both77','bLep85to77')]:
   for v in ('sumW','sumW2'):
    if not math.isclose(get('T0_current85_77')[v],get(tight)[v]+get(shell)[v],rel_tol=1e-10,abs_tol=1e-8):raise ValueError(f'{gen}/{tight}/{shell} failed {v} exhaustive closure')
  for row in [r for r in inclusive if r['generator']==gen]:
   base=get('T0_current85_77');pretag=get('PRETAG_all');row['retained_fraction_T0']=row['sumW']/base['sumW'] if base['sumW']>0 else '';row['retained_fraction_PRETAG']=row['sumW']/pretag['sumW'] if pretag['sumW']>0 else '';scans.append(row)
 compkey=lambda r:tuple(r[k] for k in ('selection','scope','pt_pair','pcbt_pair'))
 compindex={(r['generator'],compkey(r)):r for r in composition}
 transfers=[]
 for row in composition:
  if row['generator']!='Sherpa':continue
  key=lambda r:tuple(r[k] for k in ('selection','scope','pt_pair','pcbt_pair'))
  for nom,alt in [('Sherpa','PP'),('PP','PH')]:
   n=compindex[(nom,key(row))];a=compindex[(alt,key(row))];val,err,status=ratio(a['sumW'],a['sumW2'],n['sumW'],n['sumW2'])
   transfers.append(dict(orientation=nom+'_to_'+alt,selection=row['selection'],scope=row['scope'],pt_pair=row['pt_pair'],pcbt_pair=row['pcbt_pair'],yield_transfer=val,yield_transfer_error=err,R1c_transfer=a['R1c']/n['R1c'] if isinstance(n['R1c'],float) and n['R1c']>0 and isinstance(a['R1c'],float) else '',b_fraction_transfer=a['f_b_containing']/n['f_b_containing'] if isinstance(n['f_b_containing'],float) and n['f_b_containing']>0 and isinstance(a['f_b_containing'],float) else '',status=status))
 effkey=lambda r:tuple(r[k] for k in ('selection','probe','flavour','pt_low','pt_high','PCBT'))
 effindex={(r['generator'],effkey(r)):r for r in eff}
 conditional=[]
 for row in eff:
  if row['generator']!='Sherpa':continue
  key=lambda r:tuple(r[k] for k in ('selection','probe','flavour','pt_low','pt_high','PCBT'))
  for nom,alt in [('Sherpa','PP'),('PP','PH')]:
   n=effindex[(nom,key(row))];a=effindex[(alt,key(row))]
   if n['status']=='PASS' and a['status']=='PASS':val,err,status=ratio(a['efficiency'],a['efficiency_error']**2,n['efficiency'],n['efficiency_error']**2)
   else:val,err,status='','','UNSUPPORTED_SOURCE_EFFICIENCY'
   conditional.append(dict(orientation=nom+'_to_'+alt,selection=row['selection'],probe=row['probe'],flavour=row['flavour'],pt_low=row['pt_low'],pt_high=row['pt_high'],PCBT=row['PCBT'],truth_SF=val,truth_SF_error=err,nominal_efficiency=n['efficiency'],alternative_efficiency=a['efficiency'],status=status))
 # Acceptance transfers are ratios of tag-selection efficiencies, separate from absolute yield transfers.
 def acceptance(gen,selection,scope,pt,pc):
  a=compindex[(gen,(selection,scope,pt,pc))];b=compindex[(gen,(NAMES[0],scope,pt,pc))]
  if a['sumW']<0 or b['sumW']<=0:return '','','NONPOSITIVE_SOURCE'
  if selection==NAMES[0]:return 1.,0.,'PASS'
  narrower=b if selection=='PRETAG_all' else a
  na,nb=a['sumW'],b['sumW'];va,vb=a['sumW2'],b['sumW2'];cov=narrower['sumW2'];v=va/nb**2+na**2*vb/nb**4-2*na*cov/nb**3
  scale=va/nb**2+na**2*vb/nb**4
  if v < -max(1e-24,1e-10*abs(scale)):raise ValueError('Invalid nested acceptance covariance')
  return na/nb,math.sqrt(max(v,0.)),'PASS'
 for row in transfers:
  nom,alt=row['orientation'].split('_to_');key=(row['selection'],row['scope'],row['pt_pair'],row['pcbt_pair'])
  n=compindex[(nom,key)];a=compindex[(alt,key)];en,sn,ns=acceptance(nom,*key);ea,sa,ass=acceptance(alt,*key)
  if ns=='PASS' and ass=='PASS':ac,ace,acs=ratio(ea,sa**2,en,sn**2)
  else:ac,ace,acs='','','UNSUPPORTED_SOURCE_ACCEPTANCE'
  row['nominal_selection_efficiency_to_T0']=en;row['alternative_selection_efficiency_to_T0']=ea;row['selection_efficiency_ratio']=ac;row['selection_efficiency_ratio_error']=ace;row['selection_efficiency_ratio_status']=acs
  for quantity,error in [('R1c','sigma_R1c'),('f_b_containing','sigma_f_b_containing')]:
   if isinstance(n[quantity],float) and isinstance(a[quantity],float) and isinstance(n[error],float) and isinstance(a[error],float):q,qe,qs=ratio(a[quantity],a[error]**2,n[quantity],n[error]**2)
   else:q,qe,qs='','','UNSUPPORTED_SOURCE_COMPOSITION'
   row[quantity+'_transfer_error']=qe;row[quantity+'_transfer_status']=qs
 # Exact covariance of overlapping selections: use pass/fail event moments in their intersection.
 condkey=lambda r:tuple(r[k] for k in ('orientation','probe','flavour','pt_low','pt_high','PCBT'))
 condindex={(r['selection'],condkey(r)):r for r in conditional}
 def eff_covariance(gen,selection,probe,flavour,low,high,wp):
  a=SELECT[NAMES.index(selection)];b=SELECT[0]
  if set(a.blep_ranks)<=set(b.blep_ranks) and set(a.bhad_ranks)<=set(b.bhad_ranks):intersection=selection
  elif set(b.blep_ranks)<=set(a.blep_ranks) and set(b.bhad_ranks)<=set(a.bhad_ranks):intersection=NAMES[0]
  else:raise ValueError('Unsupported non-nested covariance intersection '+selection)
  key=(probe,flavour,low,high,wp)
  aa=effindex[(gen,(selection,)+key)];bb=effindex[(gen,(NAMES[0],)+key)];ii=effindex[(gen,(intersection,)+key)]
  if aa['status']!='PASS' or bb['status']!='PASS':return None
  na,fa=aa['numerator'],aa['complement'];nb,fb=bb['numerator'],bb['complement'];ta,tb=na+fa,nb+fb
  gna,gfa=fa/ta**2,-na/ta**2;gnb,gfb=fb/tb**2,-nb/tb**2
  return efficiency_covariance(na,fa,nb,fb,ii['numerator_sumW2'],ii['complement_sumW2'],ii['numerator_complement_covariance'])
 def nonnegative_variance(value,scale):
  if value < -max(1e-24,1e-10*abs(scale)):raise ValueError('Negative covariance-propagated variance '+str(value))
  return max(value,0.)
 for row in conditional:
  base=condindex[(NAMES[0],condkey(row))]
  ok=isinstance(row['truth_SF'],float) and isinstance(base['truth_SF'],float) and base['truth_SF']>0
  cov=None
  if ok:
   nom,alt=row['orientation'].split('_to_');key=(row['selection'],row['probe'],row['flavour'],row['pt_low'],row['pt_high'],row['PCBT'])
   n=effindex[(nom,key)];a=effindex[(alt,key)];bn=effindex[(nom,(NAMES[0],)+key[1:])];ba=effindex[(alt,(NAMES[0],)+key[1:])]
   cn=eff_covariance(nom,*key);ca=eff_covariance(alt,*key)
   if cn is not None and ca is not None:cov=truth_sf_covariance(n['efficiency'],a['efficiency'],bn['efficiency'],ba['efficiency'],cn,ca)
  row['truth_SF_ratio_to_T0']=row['truth_SF']/base['truth_SF'] if ok else ''
  row['truth_SF_difference_from_T0']=row['truth_SF']-base['truth_SF'] if ok else ''
  row['truth_SF_covariance_with_T0']=cov if cov is not None else ''
  if cov is not None:
   av,bv=row['truth_SF_error']**2,base['truth_SF_error']**2;sv,bs=row['truth_SF'],base['truth_SF']
   vd=0. if row['selection']==NAMES[0] else nonnegative_variance(av+bv-2*cov,av+bv);vr=0. if row['selection']==NAMES[0] else nonnegative_variance(av/bs**2+sv**2*bv/bs**4-2*sv*cov/bs**3,av/bs**2+sv**2*bv/bs**4)
   row['truth_SF_difference_error']=math.sqrt(vd);row['truth_SF_ratio_to_T0_error']=math.sqrt(vr)
   row['truth_SF_difference_source_z']=row['truth_SF_difference_from_T0']/math.sqrt(vd) if vd>0 else ''
  else:row['truth_SF_difference_error']=row['truth_SF_ratio_to_T0_error']=row['truth_SF_difference_source_z']=''
  row['difference_uncertainty_status']='EXACT_NESTED_SELECTION_SOURCE_COVARIANCE' if cov is not None else 'UNSUPPORTED_SOURCE_EFFICIENCY'
 for gen in ('Sherpa','PP','PH'):
  for name in NAMES:
   total=next(r for r in inclusive if r['generator']==gen and r['selection']==name)
   for observable in ('W_HyPER_mjj','hyper_mult3','TopHad_HyPER_mbjj'):
    dist=[r for r in reco if r['generator']==gen and r['selection']==name and r['observable']==observable]
    for metric in ('sumW','sumW2'):
     if not math.isclose(total[metric],sum(r[metric] for r in dist),rel_tol=1e-10,abs_tol=1e-8):raise ValueError(f'{gen}/{name}/{observable} marginal {metric} fails')
 for name,rows in [('TAG_SELECTION_SCAN.csv',scans),('TAG_SELECTION_TRUTH_COMPOSITION.csv',composition),('TAG_SELECTION_TRANSFER.csv',transfers),('TAG_SELECTION_RECO_QUALITY.csv',reco),('TAG_SELECTION_ASSIGNED_TAG_FLAVOUR.csv',tagtruth),('TAG_SELECTION_DIRECT_EFFICIENCY.csv',eff),('TAG_SELECTION_CONDITIONAL_TRUTH_SF.csv',conditional),('TAG_SELECTION_INPUT_AUDIT.csv',fileaudit),('TAG_SELECTION_EXCLUDED_ACCOUNTING.csv',excluded),('TAG_SELECTION_PROBE_POPULATION.csv',probe_population)]:write(args.output,name,rows)
 mode='LOWSTAT_PILOT' if args.pilot else 'FULLSTAT_SOURCE'
 (args.output/'TAG_SELECTION_DECISION.md').write_text(f'# Tag-selection decision\n\nMODE={mode}\nMUON_TAG_SELECTION_DECISION='+('NOT_YET_FULLSTAT' if args.pilot else 'UNRESOLVED')+'\nBASELINE=T0_current85_77\nCANDIDATE_1=NOT_FROZEN\nCANDIDATE_2=NOT_FROZEN\nCONTROL_PARTITION=T3_bhad65 + bHad77to65; T1_both77 + bLep85to77\n\nNo candidate is selected automatically. Interpret signed support, matching availability, acceptance transfer and conditional truth-SF changes before a fullstat source decision. Pilot occupancy cannot justify production of backgrounds.\n')

if __name__=='__main__':main()
