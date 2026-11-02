"""Read the current merged ROOT parents; classify only exact stored raw-GN2 edges."""
from pathlib import Path
import csv,json,math
import ROOT
from projection_core import _read_parent,_matching_edge_bin
from ttbar_projection import W_CHARM_VARIABLES,W_FLAVOURS
OUT=Path(__file__).resolve().parent
INPUT=Path('/data/leet/FFTutorial/sim_cali_postprocess_1_10/all')
SAMPLES={'Sherpa':'ttbar_nonallhad_Sherpa_run3.root','PP':'ttbar_nonallhad_run3.root','PH':'ttbar_nonallhad_Herwig_run3.root'}
PTS=((20,40),(40,60),(60,140),(140,400));PAIRS=[(i,j) for i in range(4) for j in range(i+1)]
ROOT.gInterpreter.Declare(r'''
#include <THnSparse.h>
#include <vector>
#include <cmath>
#include <stdexcept>
std::vector<double> c65RawAggregate(THnSparseD* h,int edge1,int edge2){
 std::vector<double> out(2*10*2*9*5,0.);std::vector<int> c(h->GetNdimensions());
 for(Long64_t k=0;k<h->GetNbins();++k){
  double w=h->GetBinContent(k,c.data()),v=h->GetBinError2(k);
  if(!std::isfinite(w)||!std::isfinite(v)||v<0)throw std::runtime_error("nonfinite source contents/errors");
  int r1=std::lround(h->GetAxis(3)->GetBinCenter(c[3])),r2=std::lround(h->GetAxis(4)->GetBinCenter(c[4]));
  int o=r1==1&&r2==6?0:r1==6&&r2==1?1:-1;if(o<0)continue;
  auto p=[](double x){return x>=20&&x<40?0:x>=40&&x<60?1:x>=60&&x<140?2:x>=140&&x<400?3:-1;};
  int a=p(h->GetAxis(1)->GetBinLowEdge(c[1])),b=p(h->GetAxis(2)->GetBinLowEdge(c[2]));if(a<0||b<0||b>a)continue;
  int pt=a*(a+1)/2+b,f=std::lround(h->GetAxis(15)->GetBinCenter(c[15]));if(f<0||f>8)throw std::runtime_error("invalid flavour");
  int rawaxis=o==0?6:5,category=c[rawaxis]>=(o==0?edge2:edge1)?1:0;
  int statusaxis=o==0?10:9;bool invalid=std::lround(h->GetAxis(statusaxis)->GetBinCenter(c[statusaxis]))!=0;
  int off=((((o*10+pt)*2+category)*9+f)*5);
  out[off]+=w;out[off+1]+=v;out[off+2]+=std::max(w,0.);out[off+3]+=std::min(w,0.);out[off+4]+=invalid?w:0.;
 }
 return out;
}
''')

def write(path,rows):
 with path.open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)

def audit_keys(d,prefix=''):
 for k in d.GetListOfKeys():
  path=prefix+k.GetName();cls=k.GetClassName()
  if cls.startswith('TDirectory'):yield from audit_keys(k.ReadObj(),path+'/')
  elif '/Muon' in path:yield dict(ROOT_key=path,ROOT_class=cls,probability_axis_candidate=any(x in path.lower() for x in ('cvsb','log_c_over_b','gn2_pb','gn2_pc','gn2_plight','gn2_pu','gn2_ptau')))

def main():
 rows=[];inventory=[];schemas=[]
 for gen,filename in SAMPLES.items():
  f=ROOT.TFile.Open(str(INPUT/filename));assert f and not f.IsZombie()
  inv=list(audit_keys(f));assert not any(r['probability_axis_candidate'] for r in inv)
  inventory += [dict(generator=gen,**r) for r in inv]
  h=_read_parent(f,'MuonCalibrationRawGN2TruthParent',W_CHARM_VARIABLES+('jet_W_HyPER_ordered_fit_flavour',))
  assert h.ClassName()=='THnSparseT<TArrayD>' or h.InheritsFrom('THnSparse')
  for i,v in enumerate(W_CHARM_VARIABLES+('jet_W_HyPER_ordered_fit_flavour',)):
   ax=h.GetAxis(i);edges=[ax.GetBinLowEdge(b) for b in range(1,ax.GetNbins()+2)]
   if i in (1,2):assert all(any(abs(e-x)<1e-9 for e in edges) for x in (20,40,60,140,400))
   schemas.append(dict(generator=gen,axis=i,name=v,title=ax.GetTitle(),bin_edges=json.dumps(edges)))
  edges=[_matching_edge_bin(h.GetAxis(i),6,upper=False) for i in (5,6)]
  data=list(ROOT.c65RawAggregate(h,*edges))
  for orientation in range(2):
   for cell in range(-1,10):
    for cat in range(-1,2):
     vals=[[0.]*5 for _ in range(9)]
     for pt in range(10) if cell<0 else (cell,):
      for child in range(2) if cat<0 else (cat,):
       for fl in range(9):
        off=((((orientation*10+pt)*2+child)*9+fl)*5)
        for j in range(5):vals[fl][j]+=data[off+j]
     total=sum(a[0] for a in vals);var=sum(a[1] for a in vals);positive=sum(a[2] for a in vals);negative=sum(a[3] for a in vals);one=sum(vals[i][0] for i in (1,3));charm=sum(vals[i][0] for i in (1,3,4,5,7));bottom=sum(vals[i][0] for i in (2,5,6,7,8))
     a,b=PAIRS[cell] if cell>=0 else (None,None)
     row=dict(generator=gen,orientation=('100x65','65x100')[orientation],ptW1='all' if cell<0 else f'{PTS[a][0]}to{PTS[a][1]}',ptW2='all' if cell<0 else f'{PTS[b][0]}to{PTS[b][1]}',score='raw_GN2',threshold=6,category='PARENT' if cat<0 else ('GN2lt6','GN2ge6')[cat],sumW=total,sumW2=var,N_eff=total*total/var if var>0 else '',net_positive_cell_sum=positive,net_negative_cell_sum=negative,status='FAIL_NONPOSITIVE_TOTAL' if total<=0 else 'WARN_SIGNED_COMPONENT' if negative<0 else 'PASS',f_b_containing=bottom/total if total>0 else '',f_charm_containing=charm/total if total>0 else '',f_ll=vals[0][0]/total if total>0 else '',f_1c=one/total if total>0 else '',R1c=one/vals[0][0] if vals[0][0]>0 else '',probe_probability_invalid_fraction=sum(x[4] for x in vals)/total if total>0 else '',conditional_truth_SF_status='NOT_MEASURED_IN_THIS_SOURCE_SPLIT')
     for fl,v in zip(W_FLAVOURS,vals):row['N_'+fl]=v[0];row['V_'+fl]=v[1];row['f_'+fl]=v[0]/total if total>0 else ''
     row['N_charm_containing']=charm;row['N_b_containing']=bottom;rows.append(row)
  f.Close();print(gen,'PASS',flush=True)
 # Independent-generator acceptance/composition transfers, including exact child fractions.
 for row in rows:
  key=lambda r:tuple(r[k] for k in ('orientation','ptW1','ptW2','category'))
  parent=next(r for r in rows if r['generator']==row['generator'] and r['orientation']==row['orientation'] and r['ptW1']==row['ptW1'] and r['ptW2']==row['ptW2'] and r['category']=='PARENT')
  row['retained_fraction']=row['sumW']/parent['sumW'] if parent['sumW']>0 else ''
  for nom,alt,label in [('Sherpa','PP','Sherpa_to_PP'),('PP','PH','PP_to_PH')]:
   n=next(r for r in rows if r['generator']==nom and key(r)==key(row));a=next(r for r in rows if r['generator']==alt and key(r)==key(row))
   row[label+'_yield_transfer']=a['sumW']/n['sumW'] if n['sumW']>0 else ''
   row[label+'_b_fraction_transfer']=a['f_b_containing']/n['f_b_containing'] if isinstance(n['f_b_containing'],float) and n['f_b_containing']>0 else ''
 for row in rows:
  row['CvsB_comparison_status']='UNAVAILABLE_NO_EXACT_JOINT_PROBABILITIES'
  vb=sum(row['V_'+W_FLAVOURS[i]] for i in (2,5,6,7,8));row['V_b_containing']=vb
  frac=row['f_b_containing'];total=row['sumW']
  row['sigma_f_b_containing']=math.sqrt((1-frac)**2*vb+frac**2*(row['sumW2']-vb))/total if total>0 else ''
  row['sigma_sumW']=math.sqrt(row['sumW2'])
  for nom,alt,label in [('Sherpa','PP','Sherpa_to_PP'),('PP','PH','PP_to_PH')]:
   n=next(r for r in rows if r['generator']==nom and key(r)==key(row));a=next(r for r in rows if r['generator']==alt and key(r)==key(row))
   row[label+'_sigma_yield_transfer']=math.sqrt(a['sumW2']/n['sumW']**2+a['sumW']**2*n['sumW2']/n['sumW']**4) if n['sumW']>0 else ''
 write(OUT/'RAW_GN2_VS_CVSB.csv',rows);write(OUT/'MUON_ROOT_OBJECT_INVENTORY.csv',inventory);write(OUT/'RAW_GN2_PARENT_SCHEMA.csv',schemas)

if __name__=='__main__':main()
