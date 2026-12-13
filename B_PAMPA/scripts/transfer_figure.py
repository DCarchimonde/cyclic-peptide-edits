"""Plot B108, B110 and B112 paired effects from their aggregate result tables."""
import argparse
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FormatStrFormatter
import numpy as np
import pandas as pd

DATA=Path(__file__).resolve().parents[1]/'results'
NAMES=['2020_Townsend','2021_Kelly']
TEXT='#123447'
MEAN='#163a4d'
MUTED='#466371'
WITHIN='#087e85'
CROSS='#b14c28'
GRID='#deeaed'


def offsets(x):
    """Greedy vertical packing to show every protocol in a deterministic strip plot."""
    ys=[]
    for i,v in enumerate(x):
        for step in range(40):
            lane=((step+1)//2)*(-1)**step
            if all(abs(v-x[j])>.0026 or lane!=prev for j,prev in enumerate(ys)):
                ys.append(lane)
                break
    return np.asarray(ys)*.113


def make():
    mpl.rcParams.update({'font.family':'DejaVu Sans','axes.edgecolor':GRID,'axes.spines.top':False,
        'axes.spines.left':False,'axes.spines.right':False,'font.size':10.3,'text.color':TEXT,
        'xtick.color':MUTED,'ytick.color':MUTED,'axes.labelcolor':TEXT,'axes.labelpad':7,
        'xtick.major.size':0,'ytick.major.size':0,'svg.fonttype':'none','svg.hashsalt':'paired-112'})
    curves=pd.read_csv(DATA/'query_heterogeneity/budgets.csv').query('available=="32"')
    individual=pd.read_csv(DATA/'query_heterogeneity/protocols.csv').query('available=="32"')
    means=pd.read_csv(DATA/'transfer_pools/contrasts.csv')
    transfer=pd.read_csv(DATA/'transfer_pools/budgets.csv').query('not integrated')
    fig,axes=plt.subplots(2,2,figsize=(13.8,9.5))
    fig.subplots_adjust(left=.115,right=.964,top=.799,bottom=.15,wspace=.359,hspace=.61)
    fig.text(.036,.947,'The value of ring context depends on the reference source',fontsize=20,weight='bold')
    fig.text(.037,.905,'Change in first-choice regret after adding ring states to the original kernel. Negative values favor the mixed kernel.',
             color=MUTED,fontsize=11.6)
    fig.text(.037,.859,'32 available reference backbones   /   16 pool draws per fold   /   20 five-fold layouts',size=10.4,color=MUTED)
    handles=[Line2D([0],[0],color=c,marker=m,ms=6,lw=2,ls=ls,label=lab)
        for c,m,ls,lab in [(WITHIN,'o','-','Same study'),(CROSS,'D','--','Other study')]]
    fig.legend(handles=handles,frameon=False,ncol=2,loc='center right',bbox_to_anchor=(.969,.862),fontsize=11)
    panel_titles=['Townsend targets  ·  636 parents','Kelly targets  ·  458 parents',
                  'Same-study results by sublibrary','Average effect across budgets']
    for i,(ax,label) in enumerate(zip(axes.flat,panel_titles,strict=True)):
        ax.text(-.16,1.114,'ABCD'[i],transform=ax.transAxes,weight='bold',color=MUTED,fontsize=14.5)
        ax.text(-.071,1.114,label,transform=ax.transAxes,weight='bold',fontsize=13.6)
        ax.set_axisbelow(True)
        ax.grid(axis='y' if i<2 else 'x',lw=.7,color=GRID)
        if i<2:
            ax.axhline(0,lw=1.2,color=MUTED)
            v=curves[curves.target==NAMES[i]].sort_values('budget')
            t=transfer[transfer.target==NAMES[i]].sort_values('budget')
            if not np.allclose(t.within_mixture-t.within_original,v.delta,atol=1e-10,rtol=0):
                raise ValueError('Within-study effects differ')
            x=v.budget.to_numpy()
            ax.fill_between(x,v.simultaneous_lo,v.simultaneous_hi,color=WITHIN,alpha=.13,linewidth=0)
            ax.plot(x,v.delta,'o-',color=WITHIN,ms=6.1,mec='white',mew=.8,lw=2.2)
            ax.plot(x,t.cross_mixture-t.cross_original,'D--',color=CROSS,ms=5.4,mec='white',mew=.7,lw=2)
            ax.set(xticks=x,ylim=(-.041,.021),yticks=np.arange(-.04,.021,.01),
                   ylabel='Regret difference',xlabel='Number of variants measured')
            ax.yaxis.set_major_formatter(FormatStrFormatter('%.2f'))
        else:
            ax.axvline(0,color=MUTED,lw=1.1)
            ax.xaxis.set_major_formatter(FormatStrFormatter('%.2f'))
            ax.set_xlabel('Regret difference  (log₁₀ PAMPA)')
    a,b=axes[1]
    for i,s in enumerate(NAMES):
        sub=individual[individual.target==s]
        x=np.sort(sub.delta.to_numpy())
        y=1-i
        a.scatter(x,y+offsets(x),s=46,facecolors=WITHIN,edgecolors='white',lw=.8)
        a.text(.03,y+.26,f'{(x<0).sum()} of {len(x)} improved',ha='right',color=MUTED,fontsize=10)
        r=means[means.target==s].set_index('effect')
        if not np.isclose(np.average(sub.delta,weights=sub.parents),r.loc['within','delta_regret']):
            raise ValueError('Subgroup summary differs')
        for j,(key,col,marker) in enumerate([('within',WITHIN,'o'),('cross',CROSS,'D')]):
            row=r.loc[key]
            u=row.delta_regret
            y=3-2*i-j
            b.errorbar(u,y,xerr=[[u-row.protocol_lo],[row.protocol_hi-u]],fmt=marker,color=col,ms=7,
                       elinewidth=1.9,capsize=4)
            b.text(.043,y,f'{u:+.4f}'.replace('-','−'),ha='right',va='center',fontsize=10.8,color=col,weight='bold')
    a.set(yticks=[1,0],yticklabels=['Townsend','Kelly'],ylim=(-.48,1.53),xlim=(-.068,.034),
          xticks=[-.06,-.04,-.02,0,.02])
    b.set(yticks=[3,2,1,0],yticklabels=['Townsend · same','Townsend · other','Kelly · same','Kelly · other'],
          xlim=(-.026,.044),xticks=[-.02,-.01,0,.01,.02],ylim=(-.53,3.53))
    fig.text(.037,.063,'A–B   Shading covers all eight same-study budgets jointly at 95%. Dashed lines show the other study’s references at the same cost.',
             fontsize=10.2,color=MUTED)
    fig.text(.037,.032,'C   Each dot represents a query sublibrary.      D   Bars show paired 95% intervals from 5,000 query-sublibrary resamples, conditional on each design.',
             fontsize=10.2,color=MUTED)
    return fig


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,required=True)
    args=p.parse_args()
    args.out.parent.mkdir(exist_ok=True,parents=True)
    make().savefig(args.out,dpi=110,metadata={'Date':None} if args.out.suffix=='.svg' else None)
