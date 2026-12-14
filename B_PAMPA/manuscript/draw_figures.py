"""Regenerate all vector panels from the archived numerical results."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FormatStrFormatter
HERE=Path(__file__).resolve().parent
R=HERE.parent/'results'
OUT=HERE/'figures'
OUT.mkdir(exist_ok=True)
blue='#087E93';navy='#193858';rust='#C65C33';grey='#556678';pale='#D3E2E8';green='#218769'
fonts={'font.family':'DejaVu Sans','font.size':9,'axes.spines.right':False,'axes.spines.top':False,
       'axes.labelcolor':navy,'axes.edgecolor':pale,'axes.linewidth':.85,'xtick.color':grey,'ytick.color':grey,
       'xtick.major.size':2.5,'ytick.major.size':2.5,'axes.titlecolor':navy,'text.color':navy,
       'legend.frameon':False,'legend.fontsize':9,'pdf.fonttype':42,'axes.axisbelow':True}
mpl.rcParams.update(fonts)
studies=['2020_Townsend','2021_Kelly']
names=['Townsend','Kelly']
alg=['leading_exchange','greedy','exchange']
labels=['Geometry weighted','Greedy D-opt','Exchange D-opt']
cols=[blue,navy,rust]
def label(ax,title):
    ax.set_title(title,loc='left',fontsize=10.6,fontweight='bold',pad=9)
def save(fig,name):
    fig.savefig(OUT/(name+'.pdf'),bbox_inches='tight',pad_inches=.035,metadata={'CreationDate':None,'ModDate':None,'Creator':'Matplotlib'})
    plt.close(fig)
def key(fig,marks=None,ys=1.02):
    if marks is None:marks=[Line2D([0],[0],marker=m,ms=5,c=c,lw=1.75,label=l) for m,c,l in zip('os^',cols,labels)]
    fig.legend(handles=marks,ncol=len(marks),loc='lower center',bbox_to_anchor=(.5,ys),borderaxespad=0.,columnspacing=2.)
def curves():
    f=pd.read_csv(R/'structure_strata/means.csv')
    g=pd.read_csv(R/'structure_strata/effects.csv')
    fig,ax=plt.subplots(2,2,figsize=(7.2,4.6))
    fig.subplots_adjust(hspace=.49,wspace=.36)
    for j,t in enumerate(studies):
        a=ax[0,j];b=ax[1,j]
        label(a,('a   ','b   ')[j]+names[j]+'   /   Mean regret')
        label(b,('c   ','d   ')[j]+names[j]+'   /   Change in regret')
        for k,pol in enumerate(alg):
            x=f[(f.target==t)&(f.scope=='all')&(f.method==pol)&(f.cost>0)]
            a.plot(x.cost,x.regret,color=cols[k],marker='os^'[k],ms=4,ls=['-','--','-.'][k],lw=1.8 if k==0 else 1.4)
            if k:
                y=g[(g.target==t)&(g.scope=='all')&(g.method==alg[0])&(g.control==pol)&(g.cost>0)]
                b.errorbar(y.cost+(-.17 if k==1 else .17),y.delta_regret,yerr=[y.delta_regret-y.protocol_lo,y.protocol_hi-y.delta_regret],
                   fmt='os^'[k],capsize=1.8,color=cols[k],ms=3.6,lw=1.1)
        a.set_ylim([(.105,.167),(.145,.244)][j])
        b.set_ylim(-.093,.012)
        b.axhline(0,color=grey,lw=.9)
        for p in [a,b]:
            p.set_xticks(np.arange(2,17,2))
            p.grid(axis='y',color=pale,lw=.55)
            p.yaxis.set_major_formatter(FormatStrFormatter('%.2f'))
        b.set_xlabel('Variant measurements')
    key(fig,ys=.965)
    save(fig,'budgets')

def heterogeneity():
    p=pd.read_csv(R/'reliability_design/leading/protocols.csv')
    g=pd.read_csv(R/'structure_strata/effects.csv')
    s=pd.read_csv(R/'protocol_generalization/comparisons.csv')
    fig,ax=plt.subplots(2,1,figsize=(7.1,3.85),gridspec_kw={'height_ratios':[1.,1.15]})
    fig.subplots_adjust(hspace=.76)
    a,b=ax
    label(a,'a   Each dot is a held-out sublibrary')
    for j,t in enumerate(studies):
        d=p[(p.target==t)&(p.control=='exchange')].sort_values('delta')
        vals=d.delta.to_numpy()
        ys=np.zeros(len(d))
        for k in range(len(d)):
            for off in (0,.11,-.11,.22,-.22,.33,-.33,.44,-.44):
                if ((abs(vals[:k]-vals[k])>.0059)|(abs(ys[:k]-off)>.09)).all():
                    ys[k]=off
                    break
        a.scatter(vals,1-j+ys,c=np.where(vals<0,blue,rust),s=23,lw=.35,edgecolor='white',zorder=4)
    a.set_yticks([0,1],['Kelly  (19)','Townsend  (36)'])
    a.set_ylim(-.56,1.56)
    label(b,'b   Change when the evaluation or the reference library changes')
    allrows=[]
    for t in studies:
        rows=g[(g.target==t)&(g.method==alg[0])&(g.control=='exchange')&(g.cost==0)]
        for group in ['all','lopo','omit_both']:
            if group=='lopo':
                z=s[(s.target==t)&(s.method==alg[0])&(s.control=='exchange')]
            elif group=='all':z=rows[rows.scope=='all']
            else:z=rows[(rows.scope=='omit_both')&(rows.level==('hepta' if t==studies[0] else 'L3'))]
            assert len(z)==1
            allrows.append(z.iloc[0])
    for k,z in enumerate(allrows):
        x=z.delta_regret
        b.errorbar(x,5-k,xerr=[[x-z.protocol_lo],[z.protocol_hi-x]],fmt='o',ms=4.4,lw=1.35,c=blue if x<0 else rust,capsize=2.6)
    b.set_yticks(np.arange(6)[::-1],['Townsend    Full','One held out','Six-unit only','Kelly    Full','One held out','Without L3'])
    b.set_ylim(-.6,5.6)
    b.axhline(2.5,c=pale,lw=.65)
    for a in ax:
        a.grid(axis='x',color=pale,lw=.55)
        a.axvline(0,color=grey,lw=.85)
        a.set_xlabel('Regret difference from exchange D-opt')
        a.set_xlim((-.215,.09) if a is ax[0] else (-.078,.03))
        if a is ax[0]:a.set_xticks([-.20,-.15,-.10,-.05,0,.05])
    save(fig,'strata')

def transfer():
    p=pd.read_csv(R/'locked_transfer/panels.csv')
    fig,ax=plt.subplots(1,2,figsize=(7.15,2.7),sharey=True)
    fig.subplots_adjust(wspace=.19)
    panels=['ML03','ML49','ML06','ML46','ML47','ML48']
    for j,t in enumerate(studies):
        a=ax[j]
        label(a,['a   Townsend references','b   Kelly references'][j])
        d=p[p.donor==t].pivot(index='parent',columns='policy',values='regret').loc[panels]
        a.set_yticks(np.arange(6),panels)
        a.axhspan(1.5,5.5,color='#EDF5F7')
        for k,name in enumerate(alg):
            a.scatter(d[name]-d.uniform,np.arange(6)+[0,-.16,.16][k],c=cols[k],marker='os^'[k],s=25,zorder=3)
        a.axvline(0,c=grey,lw=.85)
        a.set_xlim(-.27,.45)
        a.set_xticks([-.2,0,.2,.4])
        a.set_ylim(5.5,-.5)
        a.set_xlabel('Regret minus uniform choice')
        a.grid(axis='x',lw=.55,c=pale)
    key(fig,ys=1.02)
    save(fig,'transfer')

def geometry():
    p=pd.read_csv(R/'reference_radius/parents.csv')
    g=pd.read_csv(R/'reference_radius/external.csv')
    v=pd.read_csv(R/'reference_radius/joint.csv')
    fig,ax=plt.subplots(1,2,figsize=(7.2,2.55),gridspec_kw={'width_ratios':[1.34,1.]})
    fig.subplots_adjust(wspace=.37)
    a,b=ax
    label(a,'a   Individual choice sets')
    for i,t in enumerate(studies):
        d=p[p.donor==t].ratio
        h=g[(g.pool=='all')&(g.donor==t)].ratio
        a.scatter(d,np.random.default_rng(i).uniform(.84-i,1.16-i,len(d)),s=5,c=blue,alpha=.33,lw=0)
        a.scatter(h,np.linspace(.79,1.21,6)-i,c=rust,marker='D',s=16,lw=.4,edgecolor='white',zorder=4)
        a.plot([d.median()]*2,[.78-i,1.22-i],c=navy,lw=1.7)
    a.set_yticks([0,1],['Kelly','Townsend'])
    a.grid(axis='x',color=pale,lw=.55)
    a.set_xlim(-.025,1.04)
    a.set_ylim(-.48,1.48)
    a.set_xlabel('Fraction of initial radius remaining')
    label(b,'b   All six external choices')
    y=v[v.pool=='all'].lower.to_numpy()
    result=[v.loc[v.pool=='none','lower'].iloc[0],*y]
    b.bar([0,1,2],result,color=[grey,blue,navy],width=.64,zorder=2)
    for i,q in enumerate(result):b.text(i,q+.013,f'{q:.3f}',ha='center',fontsize=9.5)
    b.set_ylim(0,.53)
    b.set_xticks([0,1,2],['None','Townsend','Kelly'],fontsize=8.5)
    b.set_xlabel('Reference source')
    b.set_ylabel('Joint radius')
    b.grid(axis='y',color=pale,lw=.55)
    key(fig,[Line2D([0],[0],marker='o',ms=5,color=blue,ls='',label='Internal, per parent'),
             Line2D([0],[0],marker='D',ms=5,color=rust,ls='',label='External, per parent')],ys=1.055)
    save(fig,'radius')
if __name__=='__main__':
    curves()
    heterogeneity()
    transfer()
    geometry()
