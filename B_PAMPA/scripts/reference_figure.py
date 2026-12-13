"""Draw four matched comparisons using only the archived aggregate tables."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FormatStrFormatter

STUDIES = ('2020_Townsend','2021_Kelly')
NAMES = ('Townsend   ·   636 parents','Kelly   ·   458 parents')
INK='#112e42'
MID='#506779'
COLORS=('#067e83','#ad4928')
MARKERS=('o','D')
ROOT=Path(__file__).resolve().parent.parent/'results'


def figure():
    mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.edgecolor':'#bac9d1',
        'axes.labelcolor':INK,'xtick.color':MID,'ytick.color':MID,'text.color':INK,
        'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,
        'axes.labelpad':6,'axes.linewidth':.7,'xtick.major.size':0,'ytick.major.size':0,
        'svg.hashsalt':'reference-design-b107','svg.fonttype':'none'})
    fig,axs=plt.subplots(2,2,figsize=(13.5,9.1))
    fig.subplots_adjust(left=.084,right=.971,top=.791,bottom=.126,wspace=.33,hspace=.68)
    fig.text(.044,.95,'Reference selection and ring context in PAMPA site ranking',
             weight='bold',size=20)
    fig.text(.045,.911,'Differences in first-choice regret  (log₁₀ units)     /     Negative values favor the first method in each comparison.',size=11,color=MID)
    handles=[Line2D([],[],color=c,marker=m,markersize=6,lw=2,label=l) for c,m,l in zip(COLORS,MARKERS,NAMES)]
    fig.legend(handles=handles,frameon=False,loc='lower left',bbox_to_anchor=(.605,.862),ncol=2,
               fontsize=10,borderaxespad=0,handlelength=1.6)
    titles=[('A','Measurements per decision batch','Exchange D-opt − random, fixed ring-state sign decoder'),
            ('B','Available reference backbones','Exchange D-opt − random, fixed ring-state sign decoder'),
            ('C','Loss of frequently selected backbones','Exchange D-opt − random, original sign decoder'),
            ('D','Effect of the ring-state representation','Ring-state mix − original, identical exchange purchases')]
    for ax,(tag,title,note) in zip(axs.flat,titles):
        ax.text(-.108,1.165,tag,transform=ax.transAxes,weight='bold',size=14,color='#315d74')
        ax.text(0,1.165,title,transform=ax.transAxes,weight='bold',size=13)
        ax.text(0,1.058,note,transform=ax.transAxes,size=9.8,color=MID)
        ax.set_axisbelow(True)
        ax.grid(axis='y',lw=.7,color='#e3eaed')
        ax.axhline(0,color='#637d8d',ls=(0,(4,3)),lw=1)
        ax.yaxis.set_major_formatter(FormatStrFormatter('%.2f'))
        ax.set_ylabel('Regret difference')
    a,b,c,d=axs.flat
    cost=pd.read_csv(ROOT/'reference_context/curves.csv')
    pool=pd.read_csv(ROOT/'pool_size/contrasts.csv')
    fall=pd.read_csv(ROOT/'reference_stability/subsets/summary.csv')
    state=pd.read_csv(ROOT/'state_ablation/contrasts.csv')
    for i,(study,color,marker) in enumerate(zip(STUDIES,COLORS,MARKERS)):
        kw=dict(color=color,marker=marker,ms=5.5,mec='white',mew=.7,lw=2)
        offset=(2*i-1)*.085
        s=cost[(cost.target==study)&(cost.removed==0)].pivot(index='cost',columns='policy',values='regret')
        a.plot(s.index,s.undirected_exchange_sign-s.undirected_random_sign,**kw)
        s=pool[(pool.target==study)&(pool.control=='undirected_random_sign')].set_index('available').loc[['8','16','32','64','full']]
        y=s.delta_regret.to_numpy()
        b.errorbar(np.arange(5)+offset,y,yerr=[y-s.protocol_lo,s.protocol_hi-y],fmt=marker,
                   color=color,ms=6,elinewidth=1.65,capsize=3.5)
        s=fall.query('target==@study and method=="d_opt_exchange" and decoder=="sign"').sort_values('k')
        if s.sets.sum()!=256:
            raise ValueError('Incomplete missingness grid')
        x=s.k.to_numpy()
        c.fill_between(x,s.minimum,s.maximum,color=color,alpha=.105,lw=0)
        c.plot(x,s.average,**kw)
        s=state[(state.target==study)&(state.cluster=='protocol_id')&
                (state.scenario=='uniform_patterns')].set_index('label').loc[['raw','sign','rank']]
        y=s.delta.to_numpy()
        d.errorbar(np.arange(3)+offset,y,yerr=[y-s.sim_lo,s.sim_hi-y],fmt=marker,color=color,
                   ms=6,elinewidth=1.6,capsize=4)
    a.set(xticks=range(2,17,2),ylim=(-.08,.008),xlabel='Variants measured in each fold')
    b.set(xticks=np.arange(5),xticklabels=['8','16','32','64','Full'],ylim=(-.08,.018),
          xlabel='Backbones available before selection',xlim=(-.45,4.45))
    c.set(xticks=range(9),ylim=(-.056,.025),xlabel='Number missing among the eight most reused backbones')
    d.set(xticks=np.arange(3),xticklabels=['Measured gap','Sign only','Signed rank'],xlim=(-.45,2.45),
          ylim=(-.05,.011),xlabel='Information retained from each measured pair')
    for ax in (c,d):
        ax.set_yticks([-.04,-.02,0.] + ([.02] if ax is c else []))
    fig.text(.044,.046,'A uses the full pool. B–D average eight budgets. B shows pointwise 95% protocol intervals. C shows means and ranges over missing subsets.',
             color=MID,size=9.6)
    fig.text(.044,.021,'D weights all 256 subsets equally. Its 95% bands cover three readouts and nine missing counts jointly within each study. Both studies informed development.',
             color=MID,size=9.6)
    return fig


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,required=True)
    args=p.parse_args()
    args.out.parent.mkdir(exist_ok=True,parents=True)
    fig=figure()
    if args.out.suffix=='.svg':
        fig.savefig(args.out,metadata={'Date':None})
    else:
        fig.savefig(args.out,dpi=155)
