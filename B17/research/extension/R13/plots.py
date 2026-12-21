"""Regenerate all vector figures using saved forecasts and group losses. No network."""
from pathlib import Path
import json,csv,numpy as np,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator,FormatStrFormatter
D=Path(__file__).resolve().parent
B=D/'bench'
def read(fn):
 with (B/'summary'/(fn+'.csv')).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def data(fn):return json.loads((B/fn).read_bytes())
ink='#16374c';grey='#4f6c7c';line='#d5e4e8';sea='#007e80';sky='#4abfc2';navy='#2e5b89';fire='#ba572f';sun='#efa66c'
plt.rcParams.update({'font.size':9.3,'font.family':'DejaVu Sans','text.color':ink,'xtick.color':grey,'ytick.color':grey,'axes.labelcolor':grey,'axes.edgecolor':line,'axes.spines.right':False,'axes.spines.top':False,'axes.linewidth':.8,'xtick.major.size':2.6,'ytick.major.size':2.6,'legend.frameon':False,'pdf.fonttype':42,'savefig.dpi':185,'svg.fonttype':'none'})
def tag(a,x,s):
 a.text(-.105,1.105,x,weight='bold',fontsize=13,transform=a.transAxes,color=sea,va='baseline');a.text(.004,1.105,s,weight='bold',fontsize=10.7,transform=a.transAxes,va='baseline')
def draw(a,axis='y'):
 a.set_axisbelow(True);a.grid(axis=axis,color=line,alpha=.77,linewidth=.6)
def save(f,i):
 for ext in ('pdf','png'):f.savefig(D/'plates'/('Fig'+str(i)+'.'+ext),metadata={'Creator':'B13 / plots.py'})
 plt.close(f)
pol={(a['id'],a['policy']):a for a in read('policies')}
move=read('movement')
def get(n):return [i for i in move if i['id']==n and i['policy']=='new']
r=get('ExternalPapp')
f=plt.figure(figsize=(8.4,5.36))
a=f.add_axes([.092,.61,.352,.28]);b=f.add_axes([.581,.61,.389,.28])
c=f.add_axes([.092,.116,.878,.292])
tag(a,'a','Allocation of 136 reads')
draw(a,'x');v=[sum(x['ranks']==y for x in r) for y in ['skip','1 2','1 2 3','1 2 3 4']]
a.barh(range(4),v,color=[sun,'#93aab6',sky,sea],height=.55)
for i,n in enumerate(v):a.text(n+.8,i,str(n),va='center',fontsize=9.5,weight='bold')
a.set(xlim=(0,44),yticks=range(4),yticklabels=['Skip','Top 2','Top 3','Top 4'],xticks=[0,10,20,30,40],xlabel='Groups');a.invert_yaxis()
tag(b,'b','Coverage at each tolerance')
draw(b);z,t=np.array([(float(v['top2']),float(v['plan'])) for v in r]).T
cx=np.unique(np.r_[0,z,t]);F=lambda q:100*np.mean(q[:,None]<=cx,axis=0)
assert np.min(F(t)-F(z))>=0
b.fill_between(cx,F(z),F(t),step='post',color='#bee9e4')
for series,name,col in [(z,'Top two',navy),(t,'Calibrated',sea)]:
 b.step(cx,F(series),where='post',color=col,lw=1.8,label=name);b.plot(0,F(series)[0],'o',ms=4,color=col,clip_on=False)
b.set(xlim=(0,2.16),ylim=(51,102.5),xticks=[0,.5,1,1.5,2],ylabel='Coverage (%)',xlabel='Allowed regret',yticks=[60,70,80,90,100])
b.legend(loc='lower right',fontsize=8.8,borderaxespad=.2)
c.text(-.042,1.11,'c',weight='bold',fontsize=13,transform=c.transAxes,color=sea)
c.text(.002,1.11,'Regret avoided in the 15 groups with a change',weight='bold',fontsize=10.6,transform=c.transAxes)
sel=sorted([v for v in r if float(v['actual_gain'])!=0],key=lambda j:float(j['actual_gain']))
y=[float(i['actual_gain']) for i in sel];cl=[fire if j<0 else sea for j in y]
draw(c);c.bar(range(len(y)),y,color=cl,width=.66);c.axhline(0,color=ink,lw=.8)
c.set(xticks=range(len(y)),xticklabels=[v['group'] for v in sel],xlim=(-.6,14.6),ylim=(-.44,2.36),xlabel='Assay–scaffold group ID',ylabel='Top two − calibrated',yticks=[0,1,2])
c.text(.013,.82,'4 losses after skipping',color=fire,weight='bold',transform=c.transAxes)
c.text(.013,.64,'11 gains after expansion',color=sea,weight='bold',transform=c.transAxes)
c.text(.013,.46,'53 unchanged groups omitted',color=grey,transform=c.transAxes)
for i in [0,14]:c.text(i,y[i]+(.09 if i else .45),f'{y[i]:+.2f}'.replace('-','−'),ha='center',color=cl[i],weight='bold',fontsize=9)
save(f,1)
f=plt.figure(figsize=(8.4,3.12))
a=f.add_axes([.084,.214,.372,.628]);b=f.add_axes([.584,.214,.389,.628])
q=data('plans/ExternalPapp.json')
tag(a,'a','Prices fitted on development data')
draw(a)
for cost,color,txt in [(True,fire,'Skip'),(False,sea,'Expand')]:
 arr=sorted([(abs(v['nominal']),v['point_price'],v['stress_price']) for row in q['actions'] for v in (row[:1] if cost else row[2:])])
 u,p,w=np.array(arr).T
 a.plot(u,p,'--',lw=1.35,color=color);a.plot(u,w,lw=1.8,color=color)
 a.scatter(u,w,s=4,c=color,zorder=4,linewidths=0)
a.axhline(1,color=grey,lw=.9,ls=':')
a.text(.366,1.38,'Expand',ha='center',color=sea,weight='bold',fontsize=9)
a.text(.35,.50,'Skip',color=fire,weight='bold',fontsize=9)
a.set(xlim=(0,.45),ylim=(.43,2),xlabel='Forecast magnitude (scale units)',ylabel='Multiplier',yticks=[.5,1,1.5,2])
a.legend(handles=[Line2D([0],[0],color=ink,ls='--',label='Point'),Line2D([0],[0],color=ink,label='Stressed')],loc='upper left',ncol=2,fontsize=8.4,columnspacing=1,borderaxespad=.12)
tag(b,'b','What each list gained and lost')
draw(b)
cols=[('forecast_gain','Forecast','#a9c4ce'),('stressed','Stressed',navy),('actual_gain','Observed',sea)]
for j,(key,label,color) in enumerate(cols):
 vals=[abs(sum(float(i[key]) for i in get(n) if i['change']==act)) for n in ['Papp','ExternalPapp'] for act in ['skip','expand']]
 b.bar(np.arange(4)+.24*(j-1),vals,width=.22,color=color,label=label)
b.axvline(1.5,color=line,lw=1)
b.set(xticks=range(4),xticklabels=['Cost','Gain','Cost','Gain'],ylim=(0,11.4),ylabel='Total magnitude',yticks=[0,2,4,6,8,10])
b.text(.5,-2.27,'Replay',ha='center',weight='bold',fontsize=9.2)
b.text(2.5,-2.27,'External',ha='center',weight='bold',fontsize=9.2)
b.legend(fontsize=8.4,loc='upper center',ncol=3,handlelength=1.0,columnspacing=.75,borderaxespad=.18,handletextpad=.4)
save(f,2)
f=plt.figure(figsize=(8.4,4.25))
a=f.add_axes([.153,.165,.362,.708]);b=f.add_axes([.653,.165,.316,.708])
K=sorted([k for k,m in pol if m=='new' and k.startswith('CHEMBL')],key=lambda k:float(pol[k,'new']['least']))
tag(a,'a','Least gain over Top two')
draw(a,'x')
z=np.array([float(pol[k,'new']['least']) for k in K]);col=np.where(z<0,fire,sea)
a.hlines(range(len(K)),0,z,color=col,lw=1.1);a.scatter(z,range(len(K)),s=26,c=col,ec='white',lw=.45,zorder=5)
a.axvline(0,color=grey,lw=.85)
a.set(xlim=(-.344,.136),ylim=(-.65,18.7),yticks=range(len(K)),yticklabels=K,xlabel='Standardized least gain',xticks=[-.3,-.2,-.1,0,.1]);a.tick_params(axis='y',labelsize=8.2,length=0)
a.text(.02,.905,'14 positive',color=sea,weight='bold',transform=a.transAxes)
a.text(.02,.83,'5 negative',color=fire,weight='bold',transform=a.transAxes)
a.text(.02,.70,'Equal-target mean',color=grey,transform=a.transAxes)
a.text(.02,.625,f'{z.mean():+.4f}',color=ink,weight='bold',transform=a.transAxes)
tag(b,'b','Flexible versus Whole')
draw(b,'both');dx,dy=np.array([[float(pol[k,'mean'][m])-float(pol[k,'whole'][m]) for m in ('regret','hit_rate')] for k in K]).T
dy*=100
assert sum((dx<0)&(dy<0))==13
xl=min(dx)-.01;xr=max(dx)+.01;yl=min(dy)-3;yr=max(dy)+3
b.fill_between([xl,0],yl,0,color='#e3f5f3')
b.axvline(0,color=grey,lw=.85);b.axhline(0,color=grey,lw=.85)
b.scatter(dx,dy,s=39,color=np.where((dx<0)&(dy<0),sea,navy),lw=.6,ec='white',zorder=4,alpha=.93)
b.set(xlabel='Change in mean regret (pKi)',ylabel='Change in exact hits (pp)',xlim=(xl,xr),ylim=(yl,yr));b.xaxis.set_major_locator(MaxNLocator(4))
b.text(.05,.235,'13 of 19 targets',color=sea,weight='bold',transform=b.transAxes,bbox=dict(fc='white',alpha=.9,ec='none',pad=1.5))
save(f,3)
