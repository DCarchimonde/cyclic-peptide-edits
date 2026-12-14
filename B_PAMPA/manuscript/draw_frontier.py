"""Regenerate the three vector figures for the decision-theory companion."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter

ROOT=Path(__file__).resolve().parent
DATA=ROOT.parent/'results/frontier'
sea='#007D8D'; dark='#153953'; rust='#BC522C'; grey='#536C80'; grid='#D9E7EB'
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.spines.right':False,
 'axes.spines.top':False,'axes.labelcolor':dark,'axes.edgecolor':grid,'axes.linewidth':.8,
 'xtick.color':grey,'ytick.color':grey,'axes.titlecolor':dark,'text.color':dark,
 'legend.frameon':False,'legend.fontsize':8,'axes.axisbelow':True,'pdf.fonttype':42,
 'xtick.major.size':3,'ytick.major.size':3,'axes.titlepad':10,'axes.titlesize':10})

def put(f,name):
    (ROOT/'figures').mkdir(exist_ok=True)
    f.savefig(ROOT/'figures'/('frontier_'+name+'.pdf'),bbox_inches='tight',pad_inches=.05,
              metadata={'CreationDate':None,'ModDate':None})
    plt.close(f)

def title(ax,t):
    ax.set_title(t,loc='left',weight='bold')
    ax.grid(axis='y',color=grid,linewidth=.7)

f,(a,b)=plt.subplots(1,2,figsize=(7.62,2.8),gridspec_kw={'wspace':.35})
x=np.linspace(0,1,1001);d=np.sqrt(1-x)
title(a,'A   Known unit ball')
a.axvspan(0,.5,fc='#E4F3F4')
a.plot(x,np.where(x<=.5,1,2*np.sqrt(x)*d)/2,c=rust,lw=2,label='Strict protection')
a.plot(x,d/2,c=sea,lw=2,label='Unrestricted')
a.axvline(.5,ls=':',color=grey,lw=.95)
a.set(xlim=(0,1),ylim=(0,.54),xlabel='Squared projection fraction',ylabel='Worst normalized regret')
a.text(.25,.295,'No strict gain',color=dark,ha='center',weight='bold',fontsize=8.6)
a.legend(loc='lower left',borderpad=.1)
title(b,'B   Unknown scale')
b.plot(x,np.full_like(x,.5),c=rust,lw=2,label='Strict protection')
b.scatter([1],[.5],s=24,fc='white',ec=rust,zorder=4,clip_on=False)
b.plot(x,d/(1+d),lw=2,c=sea,label='Unrestricted')
b.plot(x,d/2,lw=1.6,c=grey,ls='--',label='Mirrored pair, random draw')
b.scatter([1],[0],s=22,fc=rust,zorder=5,clip_on=False)
b.set(xlim=(0,1),ylim=(0,.54),xlabel='Squared projection fraction')
b.legend(loc='lower left',borderpad=.1)
put(f,'theory')

fig,(a,b)=plt.subplots(1,2,figsize=(7.65,3.35),gridspec_kw={'wspace':.48})
g=pd.read_csv(DATA/'geometry/uniform_geometry.csv')
g=g[(g.scope=='joint')&(g.ridge==0)&(g.arm!='recovered')].sort_values(['arm','retained_energy_max'])
labels=[s if s.isdigit() else s.split('_')[-1].title() for s in g.split]
title(a,'A   Squared projection ceiling')
a.barh(np.arange(len(g)),100*g.retained_energy_max,color=np.where(g.arm=='calendar',rust,sea),height=.65)
a.set(yticks=np.arange(len(g)),yticklabels=labels,xlim=(0,9.9),xlabel='Full bank, no ridge (%)')
for i,v in enumerate(g.retained_energy_max):a.text(v*100+.12,i,f'{100*v:.2f}',fontsize=7.5,va='center')
a.tick_params(axis='y',labelsize=8)
a.grid(False);a.grid(axis='x',color=grid,lw=.65)
title(b,'B   One randomized measurement')
c=pd.read_csv(DATA/'cap/caps.csv')
t=pd.read_csv(DATA/'margins/calendar_span.csv',dtype={'menu':str})
c=c.merge(t[['group_id','end','menu']].rename(columns={'menu':'name','group_id':'menu'}),on=['menu','end'],validate='1:1')
assert len(c)==10
for i,(label,k) in enumerate(c.groupby('name')):
    xx=np.array(k.end)-2020
    mark=['o','^','s','D'][i];color=[sea,grey,dark,rust][i]
    b.plot(xx,k.reduction,marker=mark,ms=5.5,lw=1.4,color=color)
    name='Golosov' if 'Golosov' in k.source.iloc[0] else 'Thorpe '+label
    b.text(xx[-1]+.12,k.reduction.iloc[-1],name,va='center',color=color,fontsize=8)
b.set(yscale='log',xticks=[0,1,3],xticklabels=['2020','2021','2023'],xlabel='Reference cutoff',xlim=(-.28,5.63),
      ylim=(2.2e-6,6.1e-4),ylabel='Risk reduction vs best fixed choice')
b.grid(True,which='major',axis='y',color=grid,lw=.7)
put(fig,'geometry')

fig,(a,b)=plt.subplots(1,2,figsize=(7.62,3.10),gridspec_kw={'wspace':.43,'width_ratios':[1,1.18]})
tab=pd.read_csv(DATA/'transfer/teams.csv')
u=tab[(tab.experiment=='external')&(tab.view=='fingerprint')&tab.rule.isin(['hard','uniform'])].copy()
u.loc[u.rule=='uniform','policy']='uniform'
v=u.pivot(index='cluster',columns='policy',values='regret')
val=(v[['greedy','exchange']].min(axis=1)-v.leading).sort_values()
title(a,'A   Withheld teams')
a.barh(np.arange(len(val)),val,color=np.where(val>0,sea,rust),height=.58)
a.set(yticks=np.arange(len(val)),yticklabels=[s.split('_')[-1].title() for s in val.index],
      xlabel='Reduction vs better D-opt',xlim=(-.06,.16))
a.axvline(0,color=dark,lw=.85);a.grid(False);a.grid(axis='x',color=grid,lw=.65)
a.tick_params(axis='y',labelsize=8)
title(b,'B   Reference availability')
t=pd.read_csv(DATA/'transfer/primary.csv',dtype={'cutoff':str})
t=t[(t.view=='fingerprint')&t.experiment.isin(['calendar','events'])].copy()
t.loc[t.rule=='uniform','policy']='uniform'
t=t.pivot(index=['experiment','cutoff'],columns='policy',values='regret')
assert np.allclose(t.greedy,t.exchange)
idx=np.arange(len(t));b.axvspan(2.5,3.45,fc='#E4F3F4')
for col,c,mark,label,shift in [('uniform',grey,'s','Uniform',-.19),('leading',sea,'o','Proposed',0),('greedy',rust,'^','Both D-opt',.19)]:
    b.scatter(idx+shift,t[col],s=30,c=c,marker=mark,label=label,zorder=3)
b.set(xticks=idx,xticklabels=['2020','2021','2023','First\nappearance'],ylabel='Mean regret',xlim=(-.46,3.45),ylim=(.14,.52))
b.legend(loc='upper center',ncol=3,columnspacing=.9,handletextpad=.2,fontsize=7.6)
b.tick_params(axis='x',labelsize=8)
put(fig,'replay')

fig,(a,b)=plt.subplots(1,2,figsize=(7.62,2.62),gridspec_kw={'wspace':.35})
tab=pd.read_csv(DATA/'orthogonal/segments.csv')
title(a,'A   Three orthogonal references')
title(b,'B   Increasing the reference bank')
t=np.linspace(0,.55,501);c=.75
for n,col in [(1,grey),(3,rust),(6,dark),(12,sea)]:
    Q=tab[(tab.n==n)&(tab.c==c)]
    assert len(Q)==(n+1)//2+1
    value=(Q.intercept.values[:,None]-Q.decay.values[:,None]*t).max(axis=0)
    if n==3:
        for row in Q.itertuples():
            a.plot(t,row.intercept-row.decay*t,c=grey,lw=1,ls='--')
            if row.start>0:a.scatter(row.start,row.intercept-row.decay*row.start,s=31,fc='white',ec=rust,zorder=4)
        a.plot(t,value,c=rust,lw=2.6)
        a.text(.345,.399,'Plateau',color=rust,weight='bold')
        a.text(.04,.491,'First slope',color=rust,fontsize=8)
    b.plot(t,value,color=col,lw=1.8,label='n = '+str(n))
for ax in [a,b]:
    ax.set(xlim=(0,.55),ylim=(.31,.515),xlabel='Allowed relative increase  η')
a.set_ylabel('Normalized minimax regret')
b.legend(loc='upper right',ncol=2,columnspacing=.9,fontsize=7.5)
put(fig,'pieces')
