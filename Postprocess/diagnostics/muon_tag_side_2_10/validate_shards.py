"""Validate exact successful native shards against the frozen schema and prior signal shards."""
import argparse,csv,json,math
from pathlib import Path
import ROOT,yaml
from projection_core import _read_parent

ROOT.gInterpreter.Declare(r'''
#include <THnSparse.h>
#include <map>
#include <vector>
#include <cmath>
#include <stdexcept>
std::vector<double> tagShardCompare(THnSparseD* old,THnSparseD* newer,int tl,int th){
 using Cell=std::pair<double,double>;using Key=std::vector<int>;std::map<Key,Cell>a,b;double iw=0,iv=0,ic=0;int n=old->GetNdimensions();
 auto read=[&](THnSparseD*h,std::map<Key,Cell>&out,bool select){std::vector<int>c(h->GetNdimensions());for(Long64_t k=0;k<h->GetNbins();++k){double w=h->GetBinContent(k,c.data()),v=h->GetBinError2(k);if(!std::isfinite(w)||!std::isfinite(v)||v<0)throw std::runtime_error("nonfinite contents/errors");if(select&&tl>=0){int l=std::lround(h->GetAxis(tl)->GetBinCenter(c[tl])),r=std::lround(h->GetAxis(th)->GetBinCenter(c[th]));auto valid=[](int x){return x==-1||(x>=1&&x<=6);};if(!valid(l)||!valid(r))throw std::runtime_error("unknown tag-rank encoding");if(l==-1||r==-1){iw+=w;iv+=v;++ic;}if(l<3||r<4)continue;}Key key(c.begin(),c.begin()+n);auto&cell=out[key];cell.first+=w;cell.second+=v;}};
 read(old,a,false);read(newer,b,true);double sw=0,sv=0,delta=0;for(const auto&x:a){sw+=x.second.first;sv+=x.second.second;auto y=b[x.first];for(auto pair:{std::make_pair(x.second.first,y.first),std::make_pair(x.second.second,y.second)}){double d=std::abs(pair.first-pair.second);delta=std::max(delta,d);if(d>1e-8+1e-8*std::max(std::abs(pair.first),std::abs(pair.second)))throw std::runtime_error("sparse content/SumW2 mismatch");}b.erase(x.first);}for(const auto&x:b)if(std::abs(x.second.first)>1e-8||std::abs(x.second.second)>1e-8)throw std::runtime_error("extra nonzero selected sparse cell");
 return{sw,sv,ic,iw,iv,delta,double(a.size()),double(newer->GetNbins())};
}
''')

def edges(h,variables,label):
 if h.GetNdimensions()!=len(variables):raise ValueError(label+' wrong dimensions')
 for i,v in enumerate(variables):
  b=v['binning'];e=b.get('bin_edges')
  if e is None:e=[b['min']+(b['max']-b['min'])*i/b['number_of_bins'] for i in range(b['number_of_bins']+1)]
  axis=h.GetAxis(i)
  if axis.GetNbins()!=len(e)-1 or any(not math.isclose(axis.GetBinLowEdge(j+1),x,abs_tol=1e-9,rel_tol=0) for j,x in enumerate(e)):raise ValueError(label+' wrong exact axis '+v['name'])


def main():
 ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--expected',type=Path,required=True);ap.add_argument('--config',type=Path,required=True);ap.add_argument('--history',type=Path,required=True);ap.add_argument('--legacy-root',type=Path,required=True);ap.add_argument('--output',type=Path,required=True);ap.add_argument('--passed-log',type=Path);args=ap.parse_args()
 expected=list(csv.DictReader(args.expected.open()));history=json.loads(args.history.read_text());jobs={j['Args']:j for j in history};config=yaml.safe_load(args.config.read_text());regions={r['name']:r for r in config['regions']};parents=[r for r in config['regions'] if r['name'].startswith('MuonCalibrationPreTag')];assert len(parents)==8
 rows=[];inputs=[];passed=set()
 args.output.mkdir(parents=True,exist_ok=True)
 def save_checked():
  # Persist completed shard diagnostics before reading the next ROOT file.
  for name,data in [('FULLSTAT_SHARD_VALIDATION.csv',rows),('FULLSTAT_SHARD_RUNTIME_STORAGE.csv',inputs)]:
   if data:
    with (args.output/name).open('w',newline='') as file:
     writer=csv.DictWriter(file,fieldnames=list(data[0]));writer.writeheader();writer.writerows(data)
 if args.passed_log:
  for line in args.passed_log.read_text().splitlines():
   fields=line.split()
   if len(fields)==4 and fields[-1]=='PASS':passed.add(' '.join(fields[:3]))
 for source in expected:
  sample=source['sample'];key=f"{sample} {source['Njobs']} {source['jobIndex']}";job=jobs.get(key)
  if not job or job['JobStatus']!=4 or job.get('ExitCode')!=0:raise RuntimeError(f'{key}: no authoritative successful terminal job')
  if key in passed:
   for checked in (Path(source['exact_output']),args.legacy_root/Path(source['exact_output']).name):
    if not checked.is_file() or checked.stat().st_size<=0 or checked.stat().st_mtime_ns>=args.history.stat().st_mtime_ns:raise RuntimeError(f'{key}: previous PASS source missing, empty or modified: {checked}')
   print(key,'PREVIOUS_PASS',flush=True);continue
  path=Path(source['exact_output']);legacy=args.legacy_root/path.name
  if not path.is_file() or not legacy.is_file():raise FileNotFoundError(f'{key}: missing exact new/legacy shard {path}, {legacy}')
  f=ROOT.TFile.Open(str(path));oldf=ROOT.TFile.Open(str(legacy))
  if not f or f.IsZombie() or f.TestBit(ROOT.TFile.kRecovered) or not oldf or oldf.IsZombie():raise RuntimeError(f'{key}: invalid/recovered ROOT')
  for region in parents:
   name=region['name'];oldname=name.replace('PreTag','');oldregion=regions[oldname];oldvars=tuple(v['name'] for v in oldregion['variables']);newvars=tuple(v['name'] for v in region['variables']);h=_read_parent(f,name,newvars);o=_read_parent(f,oldname,oldvars);prior=_read_parent(oldf,oldname,oldvars)
   for obj in (h,o,prior):ROOT.SetOwnership(obj,True)
   edges(h,region['variables'],key+'/'+name);edges(o,oldregion['variables'],key+'/'+oldname);edges(prior,oldregion['variables'],key+'/legacy/'+oldname)
   tag=[newvars.index('jet_'+probe+'_HyPER_PCBT_rank') for probe in ('bLep','bHad')]
   try:result=list(ROOT.tagShardCompare(o,h,*tag));comparison=list(ROOT.tagShardCompare(prior,o,-1,-1))
   except Exception as exc:raise RuntimeError(f'{key}/{name}: {exc}') from exc
   if result[1]<=0:raise RuntimeError(f'{key}/{name}: zero variance support')
   if o.GetEntries()!=prior.GetEntries():raise ValueError(f'{key}/{oldname}: prior selected event entries mismatch')
   rows.append(dict(sample=sample,jobIndex=source['jobIndex'],parent=name,dimensions=h.GetNdimensions(),selected_sumW=result[0],selected_sumW2=result[1],invalid_tag_cells=result[2],invalid_tag_sumW=result[3],invalid_tag_sumW2=result[4],pretag_vs_selected_max_difference=result[5],selected_vs_prior1_10_max_difference=comparison[5],selected_entries=o.GetEntries(),prior_selected_entries=prior.GetEntries(),status='PASS'))
   del obj,h,o,prior
  inputs.append(dict(sample=sample,jobIndex=source['jobIndex'],path=str(path),bytes=path.stat().st_size,prior_bytes=legacy.stat().st_size,storage_ratio=path.stat().st_size/legacy.stat().st_size,wall_seconds=job.get('RemoteWallClockTime'),status='PASS'))
  f.Close();oldf.Close();save_checked();print(key,'PASS',flush=True)
 args.output.mkdir(parents=True,exist_ok=True)
 for name,data in [('FULLSTAT_SHARD_VALIDATION.csv',rows),('FULLSTAT_SHARD_RUNTIME_STORAGE.csv',inputs)]:
  with (args.output/name).open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
 gate=[dict(sample=r['sample'],jobIndex=r['jobIndex'],exact_output=r['exact_output'],status='PASS',evidence='prior completed per-shard gate in '+str(args.passed_log) if f"{r['sample']} {r['Njobs']} {r['jobIndex']}" in passed else 'current validation') for r in expected]
 with (args.output/'FULLSTAT_SHARD_GATE.csv').open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=list(gate[0]));w.writeheader();w.writerows(gate)
 print('PASS',len(expected),'shards',len(rows),'newly checked families;',len(passed),'previous successful per-shard gates; prior1_10 selected entries/content/SumW2')

if __name__=='__main__':main()
