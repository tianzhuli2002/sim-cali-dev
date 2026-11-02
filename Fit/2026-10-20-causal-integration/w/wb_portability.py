#!/usr/bin/env python3
"""LINEARISED additive transport of the corrected Herwig W-B response to Sherpa.

Uses final TREx h-step endpoint differences, avoiding undefined per-bin source
ratios and attempts to reproduce TREx negative-bin preprocessing. The absolute
response is scaled by the Sherpa-SL/Herwig ttbar yield of each ordered-pair/pT
parent. Backgrounds and fixed Pythia DL have no response. This transport is a
source hypothesis; nonpositive transported endpoints are counted, never clipped.
"""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import sys
import numpy as np
import pandas as pd
import ROOT
import uproot
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE)); sys.path.insert(0, str(HERE.parent / 'tools'))
import w_likelihood_directions as wl
import w_sherpa_noharm as sh
import prepare_wb_bnf3_candidate as prep
import ttbar_closure as tc
from linear_projection import LinearFit

JOB = 'SIM_CAL_GN2v01_PCBT_HyPER_tt_hw_bnf3_wb'
HIST = Path('/data/leet/FF/campaign_outputs/causal_integration_20_10/tt_hw_bnf3_wb/trex') / JOB / 'Histograms'


def read_response(path):
    ch = path.name.removeprefix(JOB+'_').removesuffix('_histos.root')
    out = {}
    suffix = '_W_B_CORRECTED_ALLFILES_Up'
    with uproot.open(path) as f:
        for key in f.keys(cycle=False):
            if key.endswith(suffix):
                base = key[:-len(suffix)]
                sample = base.removeprefix(ch+'_')
                nom = f[base].values(flow=False)
                down = f[base+'_W_B_CORRECTED_ALLFILES_Down'].values(flow=False)
                up = f[key].values(flow=False)
                if not np.allclose(down, nom, rtol=1e-9, atol=1e-9):
                    raise RuntimeError(f'Corrected Down != nominal: {path}:{base}')
                if not np.all(np.isfinite(up-nom)):
                    raise RuntimeError(f'Nonfinite endpoint: {path}:{base}')
                out[(ch,sample)] = up-nom
    return out


def main():
    files = sorted(HIST.glob('*CL_ENHANCED*_histos.root'))
    response = {}
    with ThreadPoolExecutor(max_workers=8) as pool:
        for item in pool.map(read_response, files):
            response.update(item)
    if len(response) != 1140:
        raise RuntimeError(f'Expected 1140 corrected W responses, got {len(response)}')
    print('Loaded 1140 processed endpoint responses; Down==nominal', flush=True)
    L = LinearFit(sh.K1/sh.JOB/'RooStats'/f'{sh.JOB}_combined_{sh.JOB}_model.root', sh.K1/sh.JOB/'Fits'/f'{sh.JOB}.root')
    if (L.fit_status,L.cov_qual)!=(0,3):
        raise RuntimeError('Unhealthy Sherpa reference')
    cfg = next((sh.K1/'configs').glob('*.config')).read_text()
    blocks = prep.blocks(cfg)
    import re
    hp = Path(re.search(r'(?m)^  HistoPath: (.+)$',cfg)[1])
    hw = ROOT.TFile.Open(str(prep.NOMINAL_PATH/f'{prep.TTBAR_FILE}.root'))
    ss = ROOT.TFile.Open(str(hp/'ttbar_nonallhad_SherpaSL_run3.root'))
    if not hw or hw.IsZombie() or not ss or ss.IsZombie():
        raise RuntimeError('Cannot open explicit Herwig/Sherpa-SL sources')
    groups = {}; totals = {}
    for ch,sample in response:
        if ch not in L.channels or sample not in L.samples[ch]:
            raise RuntimeError(f'Missing target channel/sample: {ch}/{sample}')
        m=wl.SAMPLE.fullmatch(sample); group=(m['pair'],m['c1'],m['c2'])
        groups.setdefault(group,[]).append((ch,sample))
        path=prep.field(blocks[('Sample',sample)],'HistoNames')
        a,b=hw.Get(path),ss.Get(path)
        if not a or not b or a.GetDimension()!=1 or b.GetDimension()!=1:
            raise RuntimeError(f'Missing/non-TH1 source: {path}')
        totals.setdefault(group,[0.,0.])
        totals[group][0]+=a.Integral(0,a.GetNbinsX()+1)
        totals[group][1]+=b.Integral(0,b.GetNbinsX()+1)
    D=np.zeros(L.nbins); negative=0; max_endpoint_deficit=0.; lower=-np.inf; upper=np.inf
    for group,members in groups.items():
        ht,st=totals[group]
        if not np.isfinite(ht+st) or ht<=0 or st<=0:
            raise RuntimeError(f'Invalid source parent {group}: {ht}, {st}')
        for ch,sample in members:
            si=L.samples[ch].index(sample); _,scale=L._funcs[ch][si]
            nominal=L.mu_samples[ch][si]; gamma=[]
            for b in range(len(nominal)):
                g=L.ws.var(f'gamma_stat_{ch}_bin_{b}')
                if not g:
                    raise RuntimeError(f'Missing MCstat gamma: {ch}/{b}')
                gamma.append(g.getVal())
            delta=response[(ch,sample)]*(st/ht)*scale.getVal()*np.array(gamma)
            if delta.shape!=nominal.shape or not np.all(np.isfinite(delta)):
                raise RuntimeError(f'Invalid response shape/content: {ch}/{sample}')
            negative+=int(np.sum(nominal+delta < -1e-9))
            max_endpoint_deficit=max(max_endpoint_deficit,float(np.max(np.maximum(-(nominal+delta),0))))
            if np.any(delta>0): lower=max(lower,float(np.max(-nominal[delta>0]/delta[delta>0])))
            if np.any(delta<0): upper=min(upper,float(np.min(-nominal[delta<0]/delta[delta<0])))
            o=L.offsets[ch];D[o:o+len(delta)]+=delta
    print(f'Transported endpoint: negative bins={negative}; worst deficit={max_endpoint_deficit:.6g}; linear positivity range=({lower:.6g},{upper:.6g})',flush=True)
    idx=L.index(tc.SF_NAMES);cov=L.covariance()[np.ix_(idx,idx)];err=np.sqrt(np.diag(cov));rows=[]
    for name,prior in [('baseline',None),('WB_Herwig_transport_free',0),('WB_Herwig_transport_gaussian',1)]:
        if prior is None:r=wl.closure_from(L,np.zeros(len(L.params)),cov,tc.truth('sherpa'),tc.SF_NAMES)
        else:r=wl.profiled(L,{'WB':D},['WB'],[prior],tc.truth('sherpa'),tc.SF_NAMES,err)
        row={'candidate':name,'method':'LINEARISED','stress':'corrected Sherpa','samples_audited':len(response),'negative_endpoint_bins_at_plus1':negative,'max_endpoint_deficit':max_endpoint_deficit,'positivity_lower':lower,'positivity_upper':upper,**{k:v for k,v in r.items() if not isinstance(v,(np.ndarray,list))}}
        if prior is not None:row.update(amplitude=r['alpha'][0],amplitude_error=r['alpha_error'][0],max_nuisance_sf_correlation=r['max_corr'][0][0])
        rows.append(row)
    out=pd.DataFrame(rows);out.to_csv(HERE/'results/WB_SHERPA_PORTABILITY.csv',index=False);print(out.to_string(index=False))

if __name__=='__main__':main()
