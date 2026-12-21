"""Article Figure 3 (analysis ID 7). Vector plots from the empirical regret distributions. Run thresholds.py and bands.py to refresh."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.ticker import MaxNLocator
from matplotlib.lines import Line2D
R=Path(__file__).resolve().parents[1]; d=R/'data/f7'
def read(t):return pd.read_csv(d/(t+'.csv'),float_precision='round_trip')
Z=read('paired');B=read('bands');L=read('areas')
ink='#14344A';teal='#007E83';blue='#3C6FA3';red='#DE7149';grey='#536E82';grid='#DBE7EB';purple='#8068A7'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False,
 'axes.edgecolor':'#AAC0CB','axes.linewidth':.55,'xtick.labelsize':7.45,'ytick.labelsize':7.45,'ytick.color':grey,'xtick.color':grey,
 'xtick.major.size':2,'ytick.major.size':2,'axes.labelcolor':ink,'text.color':ink,'axes.axisbelow':True,'axes.labelpad':3})
f=plt.figure(figsize=(7.2,6.91))
def label(x,y,c,t):
 f.text(x,y,c,fontsize=12,va='baseline',weight='bold')
 f.text(x+.029,y,t,va='baseline',fontsize=9.35,weight='bold')
def choose(t,s,b='whole',k=0):
 return t[(t.src==s)&(t.B==b)&(t.k==k)]
def line(y):
 f.add_artist(Line2D([.01,.994],[y,y],transform=f.transFigure,color=grid,lw=.6))
names=['bace','caco','ppbr','micro','hep'];short=['BACE-1','Caco-2','PPBR','Microsomes','Hepatocytes']
label(.007,.968,'a','Reaching the exact maximum')
label(.547,.968,'b','Shortfall versus exact hits')
a=f.add_axes([.16,.72,.25,.183]);b=f.add_axes([.633,.72,.35,.183]);b.set_xlim(-15,34);b.set_ylim(-5.45,.76)
a.set_xlim(-18,12);a.set_xticks([-15,-10,-5,0,5,10]);a.set_yticks(range(5),short);a.set_ylim(4.55,-.55)
a.axvline(0,lw=.75,color=ink,ls=':');a.set_xlabel('Hit rate difference (pp)');a.grid(axis='y',color=grid,lw=.5)
f.text(.16,.925,'Flexible minus Whole',size=8,color=grey);f.text(.475,.925,'Hits  F / W',size=7.9,ha='center',weight='bold')
b.axvline(0,lw=.85,color=ink);b.axhline(0,lw=.85,color=ink);b.grid(lw=.52,color=grid)
b.set(xlabel='Mean regret reduction (%)',ylabel='Hit rate change (pp)')
for j,s in enumerate(names):
 r=choose(B,s).iloc[0];c=teal if s=='caco' else blue
 a.hlines(j,r.hit_lo*100,r.hit_hi*100,color=c,lw=1.2)
 a.plot(np.array([r.hit_lo,r.hit_hi])*100,[j,j],'|',ms=5,c=c,mew=.9)
 a.plot(100*r.hit_difference,j,'o',ms=5.7,mec='white',mew=.6,c=c)
 a.text(19.8,j,f'{r.hitA:.0f} / {r.hitB:.0f}',ha='center',va='center',fontsize=8.05,color=c,weight='bold')
 x=100*(r.avgB-r.avgA)/r.avgB;y=100*r.hit_difference
 b.scatter(x,y,s=35,c=c,ec='white',lw=.6,zorder=4)
 dx,dy=[(-2,-13),(-30,6),(3,-12),(-45,3),(-16,8)][j]
 b.annotate(short[j],(x,y),xytext=(dx,dy),textcoords='offset points',fontsize=7.4,color=ink)
line(.641);label(.007,.606,'c','Caco-2 groups with unequal regret');label(.505,.606,'d','More hits within a tolerance')
a=f.add_axes([.092,.38,.355,.176]);y=choose(Z,'caco');y=y.loc[y.regret_A!=y.regret_B].sort_values(['regret_A','regret_B'])
assert len(y)==13
for j,(_,r) in enumerate(y.iterrows()):
 c=teal if r.regret_A<r.regret_B else red
 a.plot([r.regret_A,r.regret_B],[j,j],lw=1.4,color=c,zorder=1)
 a.scatter(r.regret_B,j,s=14,fc='white',ec=c,lw=.9,zorder=2)
 a.scatter(r.regret_A,j,s=13,fc=c,ec=c,lw=.4,zorder=3)
a.set(yticks=[0,3,6,9,12],yticklabels=['1','4','7','10','13'],xlim=(-.045,1.055),ylim=(12.85,-.94),xlabel='Regret (Caco-2 log units)',ylabel='Ordered group')
a.grid(axis='x',color=grid,lw=.5)
a.text(.975,.675,'8 improved\n5 worsened\n30 tied (omitted)',transform=a.transAxes,ha='right',va='top',fontsize=7.4,color=ink,bbox=dict(facecolor='white',edgecolor='none',pad=1.5,alpha=.94))
def leg(ax,x,y,fc,ec,t):
 ax.plot(x,y,'o',ms=4.2,mfc=fc,mec=ec,transform=ax.transAxes,clip_on=False);ax.text(x+.045,y,t,va='center',transform=ax.transAxes,size=7.6)
leg(a,.032,1.126,ink,ink,'Flexible');leg(a,.44,1.126,'white',ink,'Whole')
def cdf(ax,s,k,base,limit,yt,xt):
 r=choose(Z,s,base,k)
 v=r.regret_A.to_numpy();w=r.regret_B.to_numpy()
 x=np.unique(np.r_[v,w,0,limit]);diff=(v[:,None]<=x).sum(0)-(w[:,None]<=x).sum(0)
 assert x[-1]==limit
 for sign,c in [(1,teal),(-1,red)]:
  z=np.maximum(sign*diff,0)*sign
  ax.fill_between(x,0,z,step='post',color=c,alpha=.25,lw=0)
  ax.step(x,z,where='post',color=c,lw=1.2)
 ax.axhline(0,c=ink,lw=.8);ax.scatter(0,diff[0],s=23,fc=teal if diff[0]>=0 else red,ec='white',lw=.5,zorder=5)
 ax.set(xlim=(-.04*limit,limit),xticks=xt,yticks=yt,ylim=(min(yt)-.11*np.ptp(yt),max(yt)+.11*np.ptp(yt)))
 ax.grid(axis='y',color=grid,lw=.55)
a=f.add_axes([.584,.38,.397,.176]);cdf(a,'caco',0,'whole',1.055,[-2,0,2,4],[0,.25,.5,.75,1])
a.set_ylabel('Net groups');a.set_xlabel('Allowed regret (Caco-2 log units)')
a.text(.01,1.10,'Flexible ahead',color=teal,weight='bold',transform=a.transAxes);a.text(.61,1.10,'Whole ahead',color=red,weight='bold',transform=a.transAxes)
a.annotate('4 more at 0.19',(.19,4),(.35,3.4),fontsize=7.6,arrowprops=dict(arrowstyle='-',color=ink,lw=.65))
a.annotate('2 fewer at zero',(0,-2),(.125,-2.17),fontsize=7.6,arrowprops=dict(arrowstyle='-',color=ink,lw=.65))
line(.303);label(.007,.266,'e','Gaussian updating versus the fixed Gaussian list at eight readings')
for j,(s,name,m,ticks,xt,unit) in enumerate([('davis','Davis',3.7,[0,5,10,15,20],[0,1,2,3],'p$K_d$'),('kiba','KIBA',4.06,[-2,0,2,4],[0,1,2,3,4],'score'),('pkis','PKIS2',100.4,[0,5,10,15,20],[0,25,50,75,100],'pp')]):
 a=f.add_axes([.078+j*.318,.072,.265,.134]);cdf(a,s,8,'static741',m,ticks,xt);a.set_xlabel('Allowed regret ('+unit+')')
 a.text(.0,1.13,name,color=ink,weight='bold',transform=a.transAxes,fontsize=8.4)
 r=choose(B,s,'static741',8).iloc[0]
 a.text(1,1.13,f'{r.hitA-r.hitB:+.0f} exact hits',ha='right',transform=a.transAxes,color=teal,fontsize=7.9)
 if not j:a.set_ylabel('Net profiles')
f.savefig(R/'art/Fig7.pdf',metadata={'CreationDate':None});f.savefig(R/'art/Fig7.png',dpi=240)
