"""Figure 5. Multi-study results from the adjudicated tables."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.ticker import FormatStrFormatter

HERE=Path(__file__).resolve().parent
DATA=HERE.parent/'results/multicentre'
blue='#087E93';navy='#193858';rust='#C65C33';grey='#526779';pale='#D3E2E8'
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.spines.right':False,'axes.spines.top':False,
    'axes.labelcolor':navy,'axes.edgecolor':pale,'axes.linewidth':.85,'xtick.color':grey,'ytick.color':grey,
    'xtick.major.size':2.5,'ytick.major.size':2.5,'axes.titlecolor':navy,'text.color':navy,
    'legend.frameon':False,'legend.fontsize':8.5,'pdf.fonttype':42,'axes.axisbelow':True})
d=pd.read_csv(DATA/'reviewed/budgets.csv').query("arm=='external'").pivot(index='cost',columns='policy',values='regret')
g=pd.read_csv(DATA/'reviewed/clusters.csv').query("arm=='external'").pivot(index='cluster',columns='policy',values='regret')
r=pd.read_csv(DATA/'minimax/certificates.csv').query('cost==16').set_index('team')
assert len(d)==len(g)==len(r)==8 and (d.leading<d[['greedy','exchange']].min(axis=1)).sum()==7
idx=(g.leading-g.greedy).sort_values().index
g=g.loc[idx]
gaps=g.leading-g.greedy
names=[s.split('_')[-1].replace('CHUGAI','Chugai') for s in idx]
fig=plt.figure(figsize=(7.55,4.22))
a=fig.add_axes([.085,.595,.875,.29])
b=fig.add_axes([.15,.095,.455,.36])
c=fig.add_axes([.715,.095,.245,.36])
def title(ax,s):
    ax.set_title(s,loc='left',fontsize=10.2,pad=8,fontweight='bold')
title(a,'a   Regret by measurement budget')
a.grid(axis='y',color=pale,lw=.62)
for j,(key,name,colour,mark) in enumerate([('leading','Proposed',blue,'o'),('greedy','Greedy D-opt',navy,'s'),('exchange','Exchange D-opt',rust,'x')]):
    a.plot(d.index,d[key],color=colour,label=name,marker=mark,markersize=4.5 if j!=1 else 6,
           markerfacecolor='white' if j==1 else colour,lw=1.9 if j==0 else 1.1,ls='--' if j==2 else '-')
a.set(xticks=d.index,yticks=[.02,.05,.08,.11],xlim=(1.5,16.5),ylim=(.008,.13),ylabel='Log regret')
a.set_xlabel('Molecules measured',labelpad=0)
a.legend(ncol=3,loc='lower right',columnspacing=1.1,handlelength=1.8,borderaxespad=.2)
title(b,'b   Proposed minus greedy D-opt')
title(c,'c   Radius retained')
y=np.arange(len(idx))
for ax in [b,c]:
    ax.set_yticks(y)
    ax.set_ylim(7.6,-.6)
    ax.grid(axis='x',color=pale,lw=.6)
    ax.tick_params(axis='y',length=0)
    ax.spines['left'].set_visible(False)
for i in y[::2]:
    for ax in [b,c]:ax.axhspan(i-.47,i+.47,fc='#F0F6F7',zorder=-2)
b.axvline(0,color=navy,lw=.8)
b.barh(y,gaps.values,height=.49,color=[blue if t<0 else rust for t in gaps])
b.plot(0,names.index('Hickey'),'o',ms=4,color=navy)
b.set(yticklabels=names,xlim=(-.16,.064),xticks=[-.15,-.10,-.05,0,.05],xlabel='Change in log regret')
b.xaxis.set_major_formatter(FormatStrFormatter('%.2f'))
v=100*r.loc[idx].fraction.to_numpy()
c.hlines(y,96.5,v,color='#6FA8B8',lw=1.6)
c.scatter(v,y,s=24,fc=navy,ec='white',lw=.6,zorder=3)
c.set(yticklabels=[],xticks=[97,98,99,100],xlim=(96.45,100.3),xlabel='At eight pairs (%)')
fig.savefig(HERE/'figures/external.pdf',bbox_inches='tight',pad_inches=.04,metadata={'CreationDate':None,'ModDate':None,'Creator':'Matplotlib'})

cal=pd.read_csv(DATA/'calendar/budgets.csv').query('field=="archive"')
fig,axes=plt.subplots(1,3,figsize=(7.55,1.42),sharey=True)
fig.subplots_adjust(wspace=.19)
for ax,(year,part) in zip(axes,cal.groupby('end'),strict=True):
    z=part.pivot(index='cost',columns='policy',values='regret')
    np.testing.assert_allclose(z.greedy,z.exchange)
    ax.set_title(str(year)+' cutoff',fontsize=9.5,pad=5,loc='left',fontweight='bold')
    ax.set(ylim=(-.026,.48),xlim=(1.45,16.55),xticks=[2,4,6,8,10,12,14,16],yticks=[0,.2,.4])
    ax.grid(axis='y',color=pale,lw=.55)
    ax.axhline(z.uniform.iloc[0],ls=':',color=grey,lw=1.3,label='Uniform')
    ax.plot(z.index,z.greedy,c=rust,marker='s',mfc='white',ms=3.5,lw=1.1,label='Both D-opt controls')
    ax.plot(z.index,z.leading,c=blue,marker='o',ms=3.2,lw=1.45,label='Proposed')
    ax.tick_params(labelsize=8)
axes[0].set_ylabel('Log regret',fontsize=9)
axes[1].set_xlabel('Molecules measured',fontsize=8.5,labelpad=1)
handles,labels=axes[0].get_legend_handles_labels()
fig.legend(handles[::-1],labels[::-1],loc='lower center',bbox_to_anchor=(.50,-.44),ncol=3,borderaxespad=0,fontsize=8.6)
fig.savefig(HERE/'figures/calendar.pdf',bbox_inches='tight',pad_inches=.04,metadata={'CreationDate':None,'ModDate':None,'Creator':'Matplotlib'})
