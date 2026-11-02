#!/usr/bin/env python3
"""Small decision plots for direct hard-W source and target-cell diagnostics."""
from __future__ import annotations
import csv
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np

HERE=Path(__file__).resolve().parent
PLOT=HERE/'plots'/'causal_completion'
PLOT.mkdir(parents=True,exist_ok=True)

def rows(name):
    with (HERE/name).open(newline='') as f:return list(csv.DictReader(f))
def val(r,k):
    try:return float(r[k])
    except (ValueError,TypeError):return 0.0

def save(fig,name):
    fig.tight_layout();fig.savefig(PLOT/(name+'.png'),dpi=160);fig.savefig(PLOT/(name+'.pdf'));plt.close(fig)

def main():
    stages=rows('W_HARD_W_STAGE_AND_QUALITY.csv')
    gens=['PythiaSL','HerwigSL','SherpaSL']; labels=['Pythia','Herwig','Sherpa']; colors=['#444444','#d95f02','#1b9e77']
    fig,axs=plt.subplots(1,2,figsize=(11,4.4))
    cats=['0W','1W','2W','unknown']
    for ax,stage,title in zip(axs,['selected_pair_state','unique_hard_W_daughter_count'],['Selected pair hard-W state','Unique hard-W daughter matches']):
        xs=np.arange(4); width=.24
        names=cats if stage=='selected_pair_state' else ['0','1','2','unknown']
        for gi,(g,label,color) in enumerate(zip(gens,labels,colors)):
            dd=[r for r in stages if r['generator']==g and r['stage']==stage and r['conditioning']=='all']
            lookup={r['category']:r for r in dd}
            denom=sum(val(r,'sumw') for r in dd)
            ys=[100*val(lookup.get(c,{}),'sumw')/denom if denom else 0 for c in names]
            ax.bar(xs+(gi-1)*width,ys,width,label=label,color=color)
        ax.set_xticks(xs,names);ax.set_ylabel('Weighted fraction (%)');ax.set_title(title);ax.grid(axis='y',alpha=.25)
    axs[0].legend(frameon=False);save(fig,'W_hard_w_selected_and_match_state_fractions')

    fig,axs=plt.subplots(1,2,figsize=(11,4.4))
    for ax,stage,title in zip(axs,['2W_purity_by_mjj','2W_purity_by_max_HyPER_score'],['Selected 2W purity vs $m_{jj}$','Selected 2W purity vs max HyPER score']):
        cats0=sorted({r['conditioning'] for r in stages if r['stage']==stage},key=lambda x:float(x.split('_')[1]))
        x=np.arange(len(cats0))
        for g,label,color in zip(gens,labels,colors):
            y=[];neff=[]
            for c in cats0:
                dd=[r for r in stages if r['generator']==g and r['stage']==stage and r['conditioning']==c]
                total=sum(val(r,'sumw') for r in dd);two=sum(val(r,'sumw') for r in dd if r['category']=='2W')
                vtot=sum(val(r,'sumw2') for r in dd);n=total**2/vtot if vtot>0 else 0
                y.append(two/total if total else np.nan);neff.append(n)
            ax.plot(x,y,'o-',label=label,color=color)
            for xx,yy,nn in zip(x,y,neff):
                if np.isfinite(yy):ax.annotate(f'{nn:.0f}',(xx,yy),xytext=(0,5),textcoords='offset points',ha='center',fontsize=7,color=color)
        ax.set_xticks(x,[c.replace('mjj_','').replace('score_','') for c in cats0],rotation=35,ha='right');ax.set_ylim(0,1);ax.set_ylabel('P(exact 2W | selected pair)');ax.set_title(title);ax.grid(alpha=.25)
    axs[0].legend(frameon=False);fig.suptitle('Numbers beside points: effective parent counts');save(fig,'W_hard_w_purity_by_reco_quality')

    target=rows('W_DIRECT_M_FITVISIBLE_SV_TARGETS.csv'); oracle=rows('W_DIRECT_M_FITVISIBLE_SV_ORACLE.csv')
    fig,axs=plt.subplots(1,2,figsize=(10,4.2),sharey=False)
    svs=['no_valid_SV','both_valid','one_valid_SV']; labs=['No SV','Both SV','One SV']
    for ax,wp in zip(axs,[85,90]):
        def sums(g):
            out=[]
            for sv in svs:
                out.append(sum(val(r,'sumw') for r in target if r['generator']==g and int(r['c_leg_WP'])==wp and r['fit_pair_SV_state']==sv and r['ordered_fit_flavour_pair'] in ('lc','cl') and r['direct_hard_W_state'] in ('2W','1W','0W')))
            return np.array(out)
        p=sums('PythiaSL');h=sums('HerwigSL')
        scale=h.sum()/p.sum() if p.sum()>0 else np.nan
        def totals(g,state):
            return sum(val(r,'sumw') for r in target if r['generator']==g and int(r['c_leg_WP'])==wp and r['direct_hard_W_state']==state and r['fit_pair_SV_state'] in svs and r['ordered_fit_flavour_pair'] in ('lc','cl'))
        n2,nn=totals('PythiaSL','2W'),sum(totals('PythiaSL',s) for s in ('0W','1W'))
        h2,hn=totals('HerwigSL','2W'),sum(totals('HerwigSL',s) for s in ('0W','1W'))
        target_p2=n2/(n2+nn) if n2+nn else 0
        f2=target_p2*(h2+hn)/h2 if h2 else 0; fn=(1-target_p2)*(h2+hn)/hn if hn else 0
        h_after=[]
        for sv in svs:
            h2=sum(val(r,'sumw') for r in target if r['generator']=='HerwigSL' and int(r['c_leg_WP'])==wp and r['fit_pair_SV_state']==sv and r['direct_hard_W_state']=='2W' and r['ordered_fit_flavour_pair'] in ('lc','cl'))
            hn=sum(val(r,'sumw') for r in target if r['generator']=='HerwigSL' and int(r['c_leg_WP'])==wp and r['fit_pair_SV_state']==sv and r['direct_hard_W_state'] in ('1W','0W') and r['ordered_fit_flavour_pair'] in ('lc','cl'))
            h_after.append(h2*f2+hn*fn)
        ha=np.array(h_after)
        ax.plot(labs,h/(p*scale),'o-',label='Herwig raw / Pythia (total-scaled)',color='#d95f02')
        ax.plot(labs,ha/(p*scale),'s--',label='Herwig after known-only M oracle',color='#1b9e77')
        ax.axhline(1,color='#444444',lw=1);ax.set_title(f'c leg 20–40 GeV, WP{wp}');ax.set_ylabel('Source yield ratio');ax.grid(alpha=.25);ax.tick_params(axis='x',rotation=25)
    axs[0].legend(frameon=False,fontsize=8);save(fig,'W_direct_m_oracle_target_sv_states')
    print(f'W plots written under {PLOT}')

if __name__=='__main__':main()
