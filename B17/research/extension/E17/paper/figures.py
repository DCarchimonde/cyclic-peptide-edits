"""Rebuild publication figures from measured contrasts and simulation summaries."""
import matplotlib
matplotlib.use('Agg')
from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
import numpy as np,csv
P=Path(__file__).resolve().parent;E=P.parent
def read(n):
 with (E/n).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
ink='#16364d';grey='#4b687e';sky='#4bafbb';navy='#325989';teal='#007678';warm='#bf5330';ochre='#e59b50';line='#d3e4e9'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9.5,'text.color':ink,'axes.edgecolor':line,'axes.linewidth':.75,'axes.labelcolor':grey,'xtick.color':grey,'ytick.color':grey,'xtick.major.size':2.5,'ytick.major.size':2.5,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'savefig.dpi':170,'legend.frameon':False})
def tag(a,c,t):
 a.text(-.07,1.09,c,color=teal,fontsize=13,fontweight='bold',transform=a.transAxes)
 a.text(.012,1.09,t,color=ink,fontsize=10.5,fontweight='bold',transform=a.transAxes)
def style(a,axis='x'):
 a.grid(axis=axis,color=line,lw=.65);a.set_axisbelow(True)
def export(f,i):
 for ext in ['pdf','png']:f.savefig(P/'plates'/('Fig'+str(i)+'.'+ext),metadata={'Creator':'B17 / figures.py'})
 plt.close(f)
pol={(r['panel'],r['policy']):r for r in read('bridge/policies.csv')}
panel=['ExternalPapp','PappExtra','PappStrict']
lab=['Earlier 68','Inclusive 121','Strict 118']
f=plt.figure(figsize=(8.45,3.05))
a=f.add_axes([.152,.225,.32,.593]);b=f.add_axes([.613,.225,.358,.593])
for x,base,c,title in [(a,'two','a','Versus Top two'),(b,'guard','b','Versus uncalibrated')]:
 tag(x,c,title);style(x);x.axvline(0,color=grey,lw=.9)
 for i,path in enumerate(['m14/intervals.csv','m14/extra/intervals.csv','m14/extra/strict/intervals.csv']):
  [r]=[r for r in read(path) if r['panel'] in ['PappExtra','ExternalPapp'] and r['A']=='new' and r['B']==base and r['metric']=='least_gain' and r.get('method','replanned')=='replanned']
  vals=[float(r[k]) for k in ['estimate','low','high']]
  m,l,h=vals;co=[teal,grey,navy][i]
  x.errorbar([m],[2-i],xerr=[[m-l],[h-m]],fmt='o',ms=6,capsize=3,lw=1.45,color=co,mec='white',mew=.8)
  x.text(m,2-i+.17,f'{m:+.3f}'.replace('-','−'),ha='center',color=co,fontsize=9.2,fontweight='bold')
 x.set(xlim=(-.255,.207),ylim=(-.38,2.56),yticks=[2,1,0],yticklabels=lab,xticks=[-.2,-.1,0,.1,.2],xlabel='Least gain after reallocation')
 x.tick_params(axis='y',length=0)
export(f,1)
K=['EC218','EC235','EC3979','EC4616','AqSol','LogD'];kn=['EC50 · 218','EC50 · 235','EC50 · 3979','EC50 · 4616','Solubility','Log D']
f=plt.figure(figsize=(8.45,3.48))
for i,(key,title,unit,xlim) in enumerate([('dRscaled','Mean regret','Change in scale units',(-.077,.068)),('dH','Exact hits','Change (pp)',(-9.8,16.2)),('M','Least gain','Standardized gain',(-.225,.075))]):
 x=f.add_axes([.15+.286*i,.225,.25,.56]);style(x)
 if i==0:x.set_yticks(range(6),kn)
 else:x.set_yticks([])
 x.tick_params(axis='y',length=0)
 tag(x,'abc'[i],title)
 x.axvline(0,color=grey,lw=.85)
 for j,k in enumerate(K):
  vals=[float(pol[k,p][key])*(100 if i==1 else 1) for p in ['new','imported']]
  if max(vals)>xlim[1] or min(vals)<xlim[0]: print('check scale',key,vals)
  x.plot(vals,[j,j],color='#9ab4be',lw=1.4)
  x.scatter(vals[0],j,s=40,marker='o',color=teal,zorder=3,edgecolor='white',linewidth=.4)
  x.scatter(vals[1],j,s=38,marker='D',color=ochre,zorder=4,edgecolor='white',linewidth=.6)
 x.set(xlim=xlim,ylim=(5.5,-.5),xlabel=unit)
f.legend(handles=[Line2D([0],[0],marker='o',color=teal,ls='',label='Local prices'),Line2D([0],[0],marker='D',color=ochre,ls='',label='Transferred Papp prices')],ncol=2,loc='upper center',bbox_to_anchor=(.53,1.02))
export(f,2)
f=plt.figure(figsize=(8.45,4.92))
a=f.add_axes([.095,.60,.378,.281]);b=f.add_axes([.582,.60,.38,.281]);c=f.add_axes([.15,.119,.733,.285])
tag(a,'a','Where coverage changes');tag(b,'b','Sensitivity to the penalty')
for x in (a,b):
 style(x,'y');x.axhline(0,color=grey,lw=.8)
sl={r['panel']:r for r in read('checks/slopes.csv')}
for i,(panelname,source,label,color) in enumerate([('ExternalPapp','bridge/losses/ExternalPapp.csv','Earlier 68',teal),('PappExtra','new/losses/PappExtra.csv','Inclusive 121','#8f9da6'),('PappStrict','strict/losses/PappExtra.csv','Strict 118',navy)]):
 raw=read(source)
 base,new=[np.array([float(r['regret']) for r in raw if r['policy']==p])/float(pol[panelname,'two']['scale']) for p in ['two','new']]
 cuts=np.unique(np.r_[0,base,new]);y=np.mean(new[:,None]<=cuts,axis=0)-np.mean(base[:,None]<=cuts,axis=0)
 r=sl[panelname]
 assert abs(y[:-1]@np.diff(cuts)-float(r['linear_gain']))<1e-10
 if i!=1:
  a.step(cuts,y*100,where='post',label=label,color=color,lw=1.35)
  if i==2:a.fill_between(cuts,100*np.minimum(y,0),0,step='post',color='#f7cdb9')
 t=np.linspace(1,3,100);m=float(r['linear_gain'])-(t-1)*float(r['negative_area'])+min(float(r['hit_difference']),0)
 b.plot(t,m,color=color,lw=1.7,label=label,ls='--' if i==1 else '-')
 if i:
  b.plot(float(r['slope_zero']),0,'o',color=color,ms=4.2)
a.set(xlabel='Tolerance in scale units',ylabel='Coverage change (pp)',ylim=(-5,15));a.legend(fontsize=8.4,loc='upper right')
b.set(xlabel='Maximum slope',ylabel='Least gain',ylim=(-.049,.111))
b.text(1.19,.019,'1.197',ha='center',fontsize=8.6,color=navy)
b.text(2.37,.013,'2.280',ha='center',fontsize=8.6,color=grey)
b.text(1.12,.065,'Earlier 68',fontsize=8.8,color=teal)
c.text(-.09,1.16,'c',color=teal,fontsize=13,fontweight='bold',transform=c.transAxes)
c.text(-.04,1.16,'From the priced forecast to the recorded least gain',fontsize=10.6,fontweight='bold',transform=c.transAxes)
keys=['priced','unprice','expansion_error','skip_effect','area_effect','hit_effect','recorded']
rows=[next(r for r in read('m16/results/panels.csv') if r['id']==k) for k in ['Papp','ExternalPapp']]+[next(r for r in read('m16/'+folder+'/panels.csv') if r['id']=='PappExtra') for folder in ['new_results','strict_results']]
vals=np.array([[float(r[y]) for y in keys] for r in rows])
assert np.abs(vals[:,0:6].sum(axis=1)-vals[:,-1]).max()<1e-10
cmap=LinearSegmentedColormap.from_list('sea',['#ad401e','#f3c4a7','#fffdf8','#a5ded9','#006b70'])
c.imshow(vals,cmap=cmap,vmin=-.1,vmax=.1,aspect='auto')
for j in range(len(rows)):
 for i in range(7):
  v=vals[j,i];c.text(i,j,f'{v:+.3f}'.replace('-','−') if abs(v)>.00049 else '0',ha='center',va='center',fontsize=9,color='white' if abs(v)>.075 else ink,fontweight='bold' if i in [0,6] else 'normal')
c.set(yticks=range(4),yticklabels=['Replay 74']+lab,xticks=range(7),xticklabels=['Forecast','Unprice','Expand','Skip','Area','Hits','Recorded'])
for z in [.5,5.5]:c.axvline(z,color='white',lw=3)
c.tick_params(length=0)
export(f,3)
f=plt.figure(figsize=(8.45,3.92))
methods=['new','two','guard','qPO','best','qKG','GIBBON','VTL','qEI','logdet']
labels=['Calibrated','Top two','Uncalibrated','qPO','Best score','qKG','GIBBON','Contrast VTL','qEI proxy','Log det']
for i,(val,title,xlabel,lims) in enumerate([('regret','Mean regret','Transformed units',(.235,.355)),('hits','Exact hits','Groups out of 118',(58,92))]):
 a=f.add_axes([.168+.448*i,.17,.339,.691]);style(a)
 tag(a,'ab'[i],title)
 a.set(xlim=lims,ylim=(9.55,-.65),xlabel=xlabel)
 for j,m in enumerate(methods):
  v=float(pol['PappStrict',m][val]);co=navy if m=='new' else (teal if m==['GIBBON','VTL'][i] else grey)
  a.hlines(j,lims[0],v,lw=1.6,color=co,alpha=.42)
  a.scatter(v,j,c=co,s=38 if m in ('new','GIBBON','VTL') else 23,zorder=3)
  a.text(v+.0038 if i==0 else v+1.0,j,f'{v:.3f}' if i==0 else f'{v:.0f}',fontsize=8.55,color=co,va='center',fontweight='bold' if co!=grey else 'normal')
 if i==0:a.set_yticks(range(10),labels);a.set_xticks([.24,.27,.30,.33])
 else:a.set_yticks([])
 a.tick_params(axis='y',length=0)
export(f,4)
