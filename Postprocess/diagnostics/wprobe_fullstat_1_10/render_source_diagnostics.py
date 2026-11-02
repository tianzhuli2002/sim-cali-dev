#!/usr/bin/env python3
"""Small source diagnostic plots; no presentation framework or fitted results."""
import argparse,csv
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from scan_fullstat_wprobe import GENERATORS,PT_PAIRS,PT_LABELS,PT_EDGES
COLORS={'Sherpa':'#0072B2','Powheg+Pythia':'#E69F00','Powheg+Herwig':'#009E73'}

def read(path):
    with Path(path).open() as f:return list(csv.DictReader(f))

def numeric(r,key):return float(r[key]) if r.get(key) not in ('',None) else np.nan

def plot(rows,path,title,*,categorical=False):
    children=list(dict.fromkeys(r['child'] for r in rows));fig,axes=plt.subplots(2,2,figsize=(12,8),constrained_layout=True)
    x=np.arange(len(children));lookup={(r['generator'],r['child']):r for r in rows}
    for gen in GENERATORS:
        rr=[lookup.get((gen,c),{}) for c in children];norm=sum(numeric(r,'sumW') for r in rr)
        axes[0,0].errorbar(x,[numeric(r,'sumW')/norm for r in rr],yerr=[np.sqrt(numeric(r,'sumW2'))/norm for r in rr],color=COLORS[gen],label=gen,linewidth=1,marker='.',markersize=3)
        axes[1,0].errorbar(x,[numeric(r,'R_1c') for r in rr],yerr=[numeric(r,'sigma_R_1c') for r in rr],color=COLORS[gen],label=gen,linewidth=1,marker='.',markersize=3)
    for name,color in [('ll','#333333'),('1c','#009E73'),('cc','#CC79A7'),('b_containing','#D55E00')]:
        for gen,style in [('Sherpa','-'),('Powheg+Pythia','--'),('Powheg+Herwig',':')]:
            rr=[lookup.get((gen,c),{}) for c in children];axes[0,1].plot(x,[numeric(r,'f_'+name) for r in rr],style,color=color,label=name+' '+gen,linewidth=1)
    rr=[lookup.get(('Sherpa',c),{}) for c in children]
    for label,color in [('T_S_PP','#E69F00'),('T_PP_PH','#009E73')]:
        axes[1,1].errorbar(x,[numeric(r,label+'_R_1c') for r in rr],yerr=[numeric(r,'sigma_'+label+'_R_1c') for r in rr],label=label,color=color,marker='.',linewidth=1)
    axes[1,1].axhline(1,color='grey',lw=.6)
    for ax,y in zip(axes.flat,['Weighted fraction per source bin/category','Truth composition','R_1c','Generator R_1c transfer']):
        ax.set_ylabel(y);ax.grid(alpha=.2);ax.legend(fontsize=7,ncol=2)
        step=1 if categorical else max(1,len(children)//10);ticks=x[::step];ax.set_xticks(ticks,[children[i] for i in ticks],rotation=45,ha='right',fontsize=7)
    fig.suptitle(title+'\nNet weighted yields; source-stat errors. Empty/pathological ratios are gaps.',fontsize=11)
    path.parent.mkdir(parents=True,exist_ok=True);fig.savefig(path,dpi=140);plt.close(fig)

def run(base):
    inventory=[]
    cases=[('reconstruction/mjj_composition.csv','mjj',False),('reconstruction/mult3_composition.csv','mult3',False),('sv/current_sv_encoding_composition.csv','encoded_SV',False),('sv/current_sv_fit_binning_composition.csv','current_SV_fit_bins',True),('sv/ordered_sv_validity.csv','ordered_SV_validity',True),('sv/mSV1_composition.csv','W1_mSV',True),('sv/mSV2_composition.csv','W2_mSV',True),('sv/msv_2000.csv','ordered_pair_mSV_2bins',True),('scores/D1C_MAX_composition.csv','D1C_MAX',False),('scores/EXACT1C_composition.csv','EXACT1C',False),('scores/EXACT1C_VS_LL_composition.csv','EXACT1C_VS_LL',False),('scores/ORDERED_CVSLIGHT_0.7.csv','ordered_CvsLight_0p7',True)]
    for relative,name,cat in cases:
        rows=read(base/relative);selected=[r for r in rows if r['scope']=='inclusive'];out=base/'plots'/(name+'.png');plot(selected,out,name,categorical=cat);inventory.append(str(out))
    for name,file in [('mjj','reconstruction/mjj_60_100.csv'),('mult3','reconstruction/mult3_0.5.csv'),('SV_validity','sv/ordered_sv_validity.csv'),('CvsLight','scores/ORDERED_CVSLIGHT_0.7.csv')]:
        rows=read(base/file)
        for wp,pt in [('77',0),('65',0),('65',2)]:
            chosen=[]
            for r in rows:
                if r['scope']!='pt_pcbt':continue
                a,b=PT_PAIRS[PT_LABELS.index(r['pt_cell'])];c,d=r['pcbt_cell'].split('x')
                if (a==pt and c==wp)or(b==pt and d==wp):chosen.append(r)
            # Sum sufficient statistics, then recalculate correlated fractions.
            from scan_fullstat_wprobe import metrics,W_FLAVOURS,table
            g={gen:np.zeros((10,36,len(set(r['child'] for r in chosen)),9,4)) for gen in GENERATORS};children=list(dict.fromkeys(r['child'] for r in chosen))
            for r in chosen:
                for i,f in enumerate(W_FLAVOURS):g[r['generator']][0,0,children.index(r['child']),i,:2]+=float(r['N_'+f]),float(r['V_'+f])
            interval='77–70' if wp=='77' else '65–0'
            derived,_=table(g,children,local=False);out=base/'plots'/f'{name}_C{wp}_pt{pt}.png';plot(derived,out,f'{name}: PCBT {interval}, {PT_EDGES[pt]:g}–{PT_EDGES[pt+1]:g} GeV probe population',categorical=True);inventory.append(str(out))
    # Ordered flavour contrast: single-SV states and ordered scores expose lc/cl.
    fig,axes=plt.subplots(1,2,figsize=(11,4),constrained_layout=True)
    for ax,file,title in zip(axes,['sv/ordered_sv_validity.csv','scores/ORDERED_CVSLIGHT_0.7.csv'],['Ordered SV validity','Ordered CvsLight t=0.70']):
        rows=[r for r in read(base/file) if r['scope']=='inclusive'];children=list(dict.fromkeys(r['child'] for r in rows));x=np.arange(len(children))
        for gen in GENERATORS:
            rr={r['child']:r for r in rows if r['generator']==gen}
            for group,style in [('lc','-'),('cl','--')]:
                total=sum(numeric(r,'N_'+group) for r in rr.values());ax.plot(x,[numeric(rr[c],'N_'+group)/total for c in children],style,color=COLORS[gen],label=gen+' '+group)
        ax.set_xticks(x,children,rotation=25);ax.set_ylabel('P(category | ordered truth), net-template shape');ax.set_title(title);ax.legend(fontsize=7)
    out=base/'plots/ordered_lc_cl_separation.png';fig.savefig(out,dpi=140);plt.close(fig);inventory.append(str(out))
    # Individual mass shapes retain lc/cl, rather than showing only 1c totals.
    fig,axes=plt.subplots(2,3,figsize=(14,7),constrained_layout=True)
    for probe in (1,2):
        rows=[r for r in read(base/f'sv/mSV{probe}_composition.csv') if r['scope']=='inclusive']
        children=list(dict.fromkeys(r['child'] for r in rows));x=np.arange(len(children))
        for col,gen in enumerate(GENERATORS):
            ax=axes[probe-1,col];lookup={r['child']:r for r in rows if r['generator']==gen}
            for group,color in [('ll','#333333'),('lc','#0072B2'),('cl','#E69F00'),('cc','#CC79A7'),('b_containing','#D55E00')]:
                norm=sum(numeric(r,'N_'+group) for r in lookup.values())
                if not np.isfinite(norm) or norm<=0:raise ValueError(f'Unsupported mass-shape normalization: {gen}, W{probe}, {group}')
                ax.plot(x,[numeric(lookup[c],'N_'+group)/norm for c in children],marker='.',color=color,label=group)
            ax.set_xticks(x,children,rotation=40,fontsize=7);ax.set_title(f'{gen}: W{probe} mSV, MeV')
            ax.set_ylabel('Normalized net truth-template yield');ax.legend(fontsize=7);ax.grid(alpha=.2)
    out=base/'plots/ordered_individual_mSV_truth_shapes.png';fig.savefig(out,dpi=140);plt.close(fig);inventory.append(str(out))
    (base/'plots/PLOT_INVENTORY.txt').write_text('\n'.join(inventory)+'\n');print(f'{len(inventory)} diagnostic plots generated')

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--diagnostics',type=Path,default=Path(__file__).resolve().parent);a=p.parse_args();run(a.diagnostics)
