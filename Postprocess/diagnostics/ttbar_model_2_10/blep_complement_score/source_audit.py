#!/usr/bin/env python3
"""Conditional bLep response in the exact stored A90/X90 score populations."""
from pathlib import Path
import csv
import math
import ROOT
from diagnostics.schemas import BLEP_GN2_SCORE_TRUTH
from projection_core import _read_parent, _matching_edge_bin

OUT = Path(__file__).resolve().parent
INPUT = Path('/data/leet/FFTutorial/sim_cali_postprocess_1_10/all')
SAMPLES = {'Sherpa': 'ttbar_nonallhad_Sherpa_run3.root',
           'PP': 'ttbar_nonallhad_run3.root', 'PH': 'ttbar_nonallhad_Herwig_run3.root'}
PTS = ((20,40),(40,60),(60,140),(140,400))
WPS = ('100','90','85','77','70','65')
ROOT.gInterpreter.Declare(r'''
#include <THnSparse.h>
#include <vector>
#include <cmath>
#include <stdexcept>
std::vector<double> blepConditionalScore(THnSparseD* h,int threshold){
 std::vector<double> out(2*4*3*3*6*2,0.);std::vector<int> c(h->GetNdimensions());
 for(Long64_t k=0;k<h->GetNbins();++k){
  double w=h->GetBinContent(k,c.data()),v=h->GetBinError2(k);
  if(!std::isfinite(w)||!std::isfinite(v)||v<0)throw std::runtime_error("invalid bLep source cell");
  double pt=h->GetAxis(1)->GetBinLowEdge(c[1]);
  int p=pt>=20&&pt<40?0:pt>=40&&pt<60?1:pt>=60&&pt<140?2:pt>=140&&pt<400?3:-1;
  if(p<0)continue;
  int rank=std::lround(h->GetAxis(2)->GetBinCenter(c[2]));
  int wrank=std::lround(h->GetAxis(4)->GetBinCenter(c[4]));
  int fl=std::lround(h->GetAxis(7)->GetBinCenter(c[7]));
  // Match Base projection: physical ranks only; no sentinel substitutions.
  if(rank<1||rank>6||wrank<0||wrank>3)continue;
  if(fl<0||fl>2)throw std::runtime_error("invalid bLep truth flavour");
  int status=std::lround(h->GetAxis(6)->GetBinCenter(c[6]));
  int child=status!=0||h->GetAxis(5)->GetBinLowEdge(c[5])<0?2:c[5]>=threshold?1:0;
  int region=wrank==0?0:1;
  int off=(((((region*4+p)*3+fl)*3+child)*6+rank-1)*2);
  out[off]+=w;out[off+1]+=v;
 }
 return out;
}
''')


def efficiency(p, f, vp, vf):
    total = p + f
    if total <= 0 or not math.isfinite(total):
        return None, None
    return p / total, math.sqrt((f*f*vp+p*p*vf)/total**4)


def main():
    points, rows = {}, []
    for generator, filename in SAMPLES.items():
        handle = ROOT.TFile.Open(str(INPUT/filename), 'READ')
        if not handle or handle.IsZombie(): raise OSError(INPUT/filename)
        try:
            for score in ('cvsb','c_vs_light'):
                schema = BLEP_GN2_SCORE_TRUTH[score]
                h = _read_parent(handle,schema.region,schema.axes)
                if not h.GetCalculateErrors(): raise ValueError(f'{filename}:{score}: no SumW2')
                for axis in (1,):
                    for low, high in PTS:
                        _matching_edge_bin(h.GetAxis(axis),low,upper=False)
                        _matching_edge_bin(h.GetAxis(axis),high,upper=True)
                threshold = _matching_edge_bin(h.GetAxis(5),0.70,upper=False)
                values = list(ROOT.blepConditionalScore(h,threshold)); h.Delete()
                for region in range(2):
                    for pt in range(4):
                        for flavour in range(3):
                            for child in range(3):
                                off = (((region*4+pt)*3+flavour)*3+child)*6*2
                                ranks = [(values[off+2*r],values[off+2*r+1]) for r in range(6)]
                                for rank, wp in enumerate(WPS):
                                    p,vp = ranks[rank]; f=sum(x for r,(x,_) in enumerate(ranks) if r!=rank)
                                    vf=sum(x for r,(_,x) in enumerate(ranks) if r!=rank)
                                    e, error = efficiency(p,f,vp,vf)
                                    key=(score,region,pt,flavour,child,wp)
                                    points[(generator,*key)]=(e,error)
                                    rows.append(dict(generator=generator,score=score,threshold=0.70,
                                        region=('A90','X90')[region],pt_low=PTS[pt][0],pt_high=PTS[pt][1],
                                        flavour=('l','c','b')[flavour],category=('low','high','invalid')[child],
                                        PCBT=wp,pass_sumW=p,fail_sumW=f,pass_sumW2=vp,fail_sumW2=vf,
                                        efficiency='' if e is None else e,efficiency_error='' if error is None else error,
                                        denominator_N_eff=(p+f)**2/(vp+vf) if vp+vf>0 else '',
                                        support='FAIL_NONPOSITIVE_DENOMINATOR' if e is None else 'WARN_SIGNED_PASS_FAIL' if p<0 or f<0 else 'PASS'))
        finally: handle.Close()
    comparison=[]
    for nominal,alternative in (('Sherpa','PP'),('PP','PH')):
        for score in ('cvsb','c_vs_light'):
            for region in range(2):
                for pt in range(4):
                    for flavour in range(3):
                        for wp in WPS:
                            results=[]
                            for child in range(3):
                                key=(score,region,pt,flavour,child,wp)
                                n,en=points[(nominal,*key)];a,ea=points[(alternative,*key)]
                                valid=n is not None and a is not None and n>0 and a>=0
                                sf=a/n if valid else None
                                se=math.hypot(ea/n,a*en/n**2) if valid else None
                                results.append((sf,se))
                                comparison.append(dict(orientation=f'{nominal}_to_{alternative}',score=score,
                                    threshold=0.70,region=('A90','X90')[region],pt_low=PTS[pt][0],pt_high=PTS[pt][1],
                                    flavour=('l','c','b')[flavour],PCBT=wp,category=('low','high','invalid')[child],
                                    conditional_truth_SF='' if sf is None else sf,conditional_truth_SF_error='' if se is None else se,
                                    status='PASS' if valid else 'UNAVAILABLE_NONPOSITIVE_EFFICIENCY_OR_DENOMINATOR'))
                            lo,hi=results[:2]
                            delta=lo[0]-hi[0] if lo[0] is not None and hi[0] is not None else None
                            sigma=math.hypot(lo[1],hi[1]) if delta is not None else None
                            for row in comparison[-3:]:
                                row['low_minus_high']='' if delta is None else delta
                                row['low_high_difference_error']='' if sigma is None else sigma
                                row['low_high_difference_pull']='' if not sigma else delta/sigma
    for name,data in (('CONDITIONAL_SOURCE_EFFICIENCIES.csv',rows),('CONDITIONAL_TRUTH_SF.csv',comparison)):
        with (OUT/name).open('w',newline='') as stream:
            writer=csv.DictWriter(stream,fieldnames=list(data[0]));writer.writeheader();writer.writerows(data)
    print(f'PASS: {len(rows)} source points and {len(comparison)} conditional truth ratios')


if __name__=='__main__':main()
