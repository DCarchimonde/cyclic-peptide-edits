"""Rebuild the vector panels in value.tex from the frozen CSVs."""
from pathlib import Path
from fractions import Fraction
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator
import pandas as pd
ROOT=Path(__file__).resolve().parent
R=ROOT.parent/'results/value'
F=ROOT/'figures'
ink='#143851';teal='#007C83';orange='#C45631';blue='#5385BC';light='#9AACBB';faint='#DAE6EB'
plt.rcParams.update({'figure.dpi':120,'axes.spines.top':False,'axes.spines.right':False,
 'axes.labelcolor':ink,'text.color':ink,'xtick.color':ink,'ytick.color':ink,
 'axes.edgecolor':'#ABBFCA','font.family':'DejaVu Sans','font.size':9.1,
 'axes.titleweight':'bold','axes.titlesize':10.1,'legend.fontsize':8.4,'pdf.fonttype':42})
def layout(left,right,ylab,xtitle,share=True):
    fig,axs=plt.subplots(1,2,figsize=(7.65,3.37),sharey=share)
    fig.subplots_adjust(left=.095,bottom=.275,right=.98,wspace=.16 if share else .31,top=.85)
    for i,(ax,title) in enumerate(zip(axs,[left,right])):
        ax.set_title(title,loc='left',pad=11)
        ax.set_axisbelow(True);ax.grid(axis='y',color=faint,lw=.7)
        ax.tick_params(length=2,pad=4,labelsize=8.6)
        ax.set_xlabel(xtitle,labelpad=4.5)
        if not i or not share:ax.set_ylabel(ylab,labelpad=5)
    return fig,axs
def curve(ax,x,y,c,label,m='o',ls='-'):
    ax.plot(x,y,ls=ls,c=c,marker=m,label=label,lw=1.7,ms=4.1,
          mfc=c if m=='o' else 'white',mew=1.1,clip_on=False)
def finish(fig,key,ax=None):
    ax=ax or fig.axes[0]
    h,l=ax.get_legend_handles_labels()
    fig.legend(h,l,loc='lower center',ncol=len(l),frameon=False,handlelength=2,
                columnspacing=1.6,handletextpad=.6,bbox_to_anchor=(.5,.002))
    fig.savefig(F/('value_'+key+'.pdf'),metadata={'CreationDate':None,'ModDate':None})
    plt.close(fig)
def cost():
    df=pd.read_csv(R/'budget/budgets.csv').query('arm=="external" and price=="1"')
    f,axs=layout('a   No prior scores','b   Historical NH scores','Mean regret  (log₁₀)','Maximum paid readings',False)
    for ax,prior in zip(axs,['flat','NH']):
        for pol,c,t,m,ls in [('free',light,'No purchase',None,'--'),('reference',orange,'References','^','-'),
                          ('coverage',blue,'Full-menu coverage','s','--'),('direct',teal,'Targeted direct','o','-')]:
            a=df.query('prior==@prior and policy==@pol')
            curve(ax,a.budget,a.regret,c,t,m,ls)
        ax.set_xlim(1.5,16.5);ax.set_xticks(range(2,17,2));ax.set_ylim(0,.135 if prior=='flat' else .06)
        ax.yaxis.set_major_locator(MaxNLocator(5))
    finish(f,'budget')
def scale():
    d=pd.read_csv(R/'scale/partial_curves.csv')
    f,axs=layout('a   Townsend    ·    636 decisions','b   Kelly    ·    458 decisions','Mean regret  (log₁₀)','Budget  (% of distinct products)')
    for ax,source in zip(axs,d.source.unique()):
        g=d[d.source==source]
        for pol,y,c,t,m,ls in [('coverage','regret',blue,'Coverage','s','--'),
            ('partial_bound','regret_full_only',orange,'Complete sets only','^','-'),('partial_bound','regret',teal,'Partial update','o','-')]:
            a=g[g.policy==pol]
            curve(ax,a.budget.map(lambda s:float(Fraction(s))*100),a[y],c,t,m,ls)
        ax.set_xticks([0,25,50,75,100]);ax.set_ylim(-.005,.19);ax.set_xlim(-2,102)
    finish(f,'scale')
def transfer():
    df=pd.read_csv(R/'freesolv/summary.csv')
    f,axs=layout('a   Archived experimental values','b   Interval stress test','Mean regret  (kcal/mol)','Budget  (% of 385 molecules)')
    for ax,radius in zip(axs,['zero','reported']):
        ax.axhline(.14876,color=light,ls='--',lw=1.5,label='GAFF')
        for policy,c,l,m,ls in [('coverage',blue,'Coverage','s','-'),('exposure',orange,'Exposure','^','--'),('gaussian',teal,'Gaussian bound','o','-')]:
            g=df.query('policy==@policy and radius==@radius')
            curve(ax,g.percent,g.regret,c,l,m,ls)
        ax.set_xlim(-2,102);ax.set_ylim(-.005,.166);ax.set_xticks([0,25,50,75,100])
        ax.axvline(25,c=light,lw=.8,ls=':',zorder=0)
    finish(f,'hydration')
def fragile():
    a=pd.read_csv(R/'robust/individual.csv').query('mode=="reverse" and affected=="all"').copy()
    f,axs=layout('a   First reference pair','b   Mean over eight budgets','Regret after one swap','Swapped comparison, ordered by |gap|')
    a=a.sort_values('gap',key=lambda x:abs(x)).reset_index(drop=True)
    for ax,suf in zip(axs,['_at_2','']):
        for name,c,t,m in [('greedy',orange,'Greedy D-opt','^'),('exchange',blue,'Exchange D-opt','s'),('leading',teal,'Agreement','o')]:
            x=np.arange(len(a))+1
            ax.scatter(x,a[name+suf],color=c,marker=m,s=17 if m!='s' else 30,facecolors='none' if m=='s' else c,label=t,linewidths=1.)
        ax.set_xticks([1,4,7,10,13,16,19]);ax.set_ylim(0,.182)
        k=a.index[(a.source=='2024_Thorpe')&(abs(a.gap)<.021)][0]
        ax.annotate('Thorpe 5.4 / 5.3',(k+1,a.loc[k,'leading'+suf]),xytext=(6,.156 if suf else .145),
          fontsize=8.5,color=ink,arrowprops=dict(arrowstyle='-',lw=.8,color=ink))
    finish(f,'shifts')
if __name__=='__main__':
    cost();scale();transfer();fragile()

def independent():
    a=pd.read_csv(R/'matched/comparison.csv')
    f,axs=layout('a   No historical fit','b   Development fit','Mean regret  (log₁₀)','Shared budget  (readings)')
    for ax,model in zip(axs,['flat','kernel']):
        for method,c,t,m,s in [('reference',orange,'Shared references','^','-'),
          ('protected_complete',blue,'Coverage','s','--'),('protected_exposure',ink,'Exposure','D',':'),
          ('protected_safe',teal,'Gaussian bound','o','-')]:
            h=a[(a.prior==model)&(a.policy==method)]
            curve(ax,h.budget,h.regret,c,t,m,s)
        ax.set_xticks(range(2,17,2));ax.set_xlim(1.5,16.5);ax.set_ylim(-.01,.345)
    finish(f,'isomers')
if __name__=='__main__':independent()
