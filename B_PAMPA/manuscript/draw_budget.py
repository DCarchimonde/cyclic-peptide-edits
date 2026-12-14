"""Draw all graphs in the measurement-design update from archived data."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
here=Path(__file__).resolve().parent
r=here.parent/'results/closure'
dest=here/'budget_figures';dest.mkdir(exist_ok=True)
plt.rcParams.update({'font.size':9,'axes.labelsize':9,'axes.titleweight':'bold','axes.titlesize':10,'pdf.fonttype':42,
'axes.spines.right':False,'axes.spines.top':False,'axes.linewidth':.65,'axes.edgecolor':'#8da9b3',
'text.color':'#15364c','axes.labelcolor':'#15364c','xtick.color':'#395566','ytick.color':'#395566',
'legend.frameon':False,'legend.fontsize':8,'xtick.labelsize':8,'ytick.labelsize':8,'lines.linewidth':1.7})
ink,teal,gold,steel='#193858','#007f88','#c47436','#769aad'
def start(titles,h=3.15,w=.36):
    f,a=plt.subplots(1,2,figsize=(7.45,h))
    f.subplots_adjust(left=.092,bottom=.18,top=.84,right=.977,wspace=w)
    for i,ax in enumerate(a):
        ax.set_title(chr(i+65)+'   '+titles[i],loc='left',pad=10)
        ax.grid(axis='y',color='#dbe7eb',linewidth=.55)
        ax.set_axisbelow(True)
    return f,a
def end(f,name):
    f.savefig(dest/(name+'.pdf'),bbox_inches='tight',pad_inches=.06,metadata={'CreationDate':None,'ModDate':None})
    plt.close(f)
t=pd.read_csv(r/'overlap/development.csv')
f,a=start(['Townsend  ·  1,195 products','Kelly  ·  773 products'])
for i,(source,d) in enumerate(t.groupby('source')):
    ax=a[i]
    ax.plot(100*d.rho,d.regret,'-o',ms=3.5,color=teal,label='Balanced components')
    ax.fill_between(100*d.rho,d.regret-d.design_sd,d.regret+d.design_sd,color=teal,alpha=.14,lw=0)
    ax.plot(100*d.rho,d.partial_bound,'--s',ms=3.1,color=gold,label='Model-guided subset')
    ax.set(xlabel='Budget (% of products)',ylim=(-.004,.185),xlim=(-2,102),xticks=[0,25,50,75,100])
    ax.set_yticks([0,.04,.08,.12,.16]);ax.legend(loc='upper right',handlelength=1.7,borderaxespad=0)
a[0].set_ylabel('Mean regret (log₁₀ units)')
end(f,'components')
t=pd.read_csv(r/'strict_pricing/results/profiles.csv').query("pool=='matched_Ly_time'")
f,a=start(['One cap per publication team','Interval width changes the decision'],3.3)
for i,ax in enumerate(a):
    ax.set(xlabel='Maximum reads per team',xlim=(1.65,16.3),xticks=range(2,17,2),ylim=(0,.041))
    ax.axhline(t.baseline.iloc[0],lw=1,color='#748995',ls=':')
    ax.text(15.8,t.baseline.iloc[0]+.00065,'Starting choice',ha='right',fontsize=7.8)
for i,(policy,col,lab,sty) in enumerate([('direct',ink,'Direct model','o-'),('safe',teal,'Protected','s--'),('complete',gold,'Coverage','^-.'),('exposure',steel,'Exposure','d:')]):
    d=t.query("policy==@policy and radius==0")
    a[0].plot(d.cap,d.mean_regret,sty,ms=3.8,color=col,label=lab,zorder=6-i)
for e,col,sty in [(0,teal,'s-'),(.01,ink,'o--'),(.05,gold,'^-.')]:
    d=t.query("policy=='safe' and radius==@e")
    a[1].plot(d.cap,d.mean_regret,sty,ms=3.8,color=col,label=f'Radius {e:.2f}')
for ax in a:ax.legend(loc='upper right',bbox_to_anchor=(1,.90),handlelength=2,ncol=1,fontsize=7.7)
a[0].set_ylabel('Mean regret (log₁₀ units)')
a[1].legend(loc='center right',bbox_to_anchor=(1,.368),fontsize=7.5,handlelength=1.45)
end(f,'peptides')
c=pd.read_csv(r/'macro/dependence/components.csv').query("fit=='historical' and cap==173 and scaffold=='typed'").set_index('control')
b=pd.read_csv(r/'macro/scored/paired.csv').query("fit=='historical' and cap==173").set_index('control')
af=pd.read_csv(r/'macro/anchor/anchor_paired.csv').query("fit=='historical' and cap==173").iloc[0]
labels=['No reads','Coverage','Exposure','Margin','Analytic bound','Diverse partner']
fig,ax=plt.subplots(figsize=(7.45,3.22))
fig.subplots_adjust(left=.19,bottom=.16,right=.96,top=.89)
ax.set_axisbelow(True);ax.grid(axis='x',color='#dbe7eb',lw=.6)
ax.axvline(0,color='#6c7e89',ls=':',lw=1.)
for idx,k in enumerate(['prior','coverage','exposure','margin','bound','anchor']):
    for j,(file,col,d,label) in enumerate([(b,steel,-.14,'239 formula groups'),(c,teal,.14,'106 scaffold components')]):
        if k=='anchor':
            p=['menu_','typed_'][j]
            x,lo,hi=af.left_minus_right,af[p+'q025'],af[p+'q975']
        else:
            row=file.loc[k]
            x,lo,hi=row.control_minus_integrated,row.q025,row.q975
        ax.errorbar(x,idx+d,xerr=[[x-lo],[hi-x]],fmt=['o','s'][j],color=col,capsize=2.4,ms=4.5,lw=1.6,label=label if idx==0 else None)
ax.set(yticks=range(6),yticklabels=labels,ylim=(5.52,-.53),xlim=(-.08,.275),xlabel='Comparator regret − integrated regret (log₁₀ units)')
ax.legend(loc='lower right',borderaxespad=.4)
ax.set_title('Positive values favour the integrated plan',loc='left',pad=8)
end(fig,'transfer')
v=pd.read_csv(r/'repeat/matched_pool.csv')
f,a=start(['Repeat regret across experiments','Decisions on unfiltered readings'],3.35)
for t,col,lab,sty in [('S4',ink,'All reported wells','o-'),('S3',teal,'Retained wells','s--')]:
    z=v[v.table==t]
    a[0].plot(np.arange(5),z.repeat_regret,sty,color=col,ms=4,label=lab)
a[0].set(ylim=(0,.19),ylabel='Mean regret (log₁₀ units)')
a[0].legend(loc='lower right')
z=v[v.table=='S4']
base=0
for k,c,l in [('positive',teal,'Better'),('zero','#d9e6eb','Same'),('negative',gold,'Worse')]:
    a[1].bar(np.arange(5),z[k],bottom=base,color=c,width=.66,label=l)
    for i,num in enumerate(z[k]):
        if num>0:a[1].text(i,np.broadcast_to(base,(5,))[i]+num/2,str(num),ha='center',va='center',fontsize=7 if num<10 else 8,color=ink if k=='zero' else 'white')
    base=base+z[k].values
a[1].set(ylabel='Directed comparisons',ylim=(0,168),yticks=[0,35,70,105,142])
a[1].legend(loc='upper center',ncol=3,handlelength=1,columnspacing=.9)
for ax in a: ax.set(xticks=range(5),xticklabels=['0','.01','.05','.10','.20'],xlabel='Half-width (log₁₀ units, discrete scenarios)')
end(f,'repeat')
s=r/'strict_pricing/bounds'
profiles=pd.read_csv(s/'repeat_profiles.csv')
fee=pd.read_csv(s/'fee_scenarios.csv')
f,a=start(['Worst seven-team mean','Fewest qualifying measurements'],3.4,.32)
ax=a[0]
for plan,n,col,m,lab in [('direct',26,gold,'o-','26 reads'),('direct',31,ink,'s-','31 reads'),('full_minimax',42,teal,'^-','All 42, minimax')]:
    rows=profiles[(profiles.policy==plan)&(profiles['items']==n)&(profiles.half_width<=.075)]
    ax.plot(rows.half_width,rows.worst_omit_one,m,label=lab,ms=3.6,color=col)
ax.axhline(.02,color=steel,lw=1.2,ls=':',label='0.02 target')
ax.set(ylabel='Worst mean regret (log₁₀ units)',xlabel='Repeat half-width (log₁₀ units)',ylim=(-.003,.082),xticks=[0,.025,.05,.075],xticklabels=['0','0.025','0.05','0.075'])
ax.legend(loc='upper left',handlelength=1.6)
ax=a[1]
avail=fee.query("criterion=='worst_omit_one' and attained==1").set_index('half_width').loc[[0,.005,.01,.03,.04,.05]]
xs=np.arange(6)
ax.bar(xs,avail['items'],width=.69,color=[ink if i=='direct' else teal for i in avail.policy],zorder=2)
for j,n in enumerate(avail['items']):
    ax.text(j,n+.7,str(int(n)),ha='center',color=ink,fontsize=9,fontweight='bold')
ax.axhline(42,ls=':',lw=1,color=steel)
ax.set(xlabel='Repeat half-width (selected scenarios)',ylabel='Products out of 42',xticks=xs,xticklabels=['0','.005','.01','.03','.04','.05'],ylim=(0,46),yticks=[0,10,20,30,42])
end(f,'bound')
