"""Independent empirical audit. Needs numpy, B17/ and original source tree.
No project module is imported. The older 43-group analysis can be audited
directly from the Wang table with --wang 4259569.tab, or from archived losses.
All other source scores are read from their original cached tables.
For the external Papp document bootstrap with re-optimization see rebudget.py.
"""
import argparse,csv,json,hashlib,itertools,math,os
from pathlib import Path
for t in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[t]='1'
import numpy as np
if not __debug__:raise RuntimeError('Enable assertions')
def options():
 p=argparse.ArgumentParser(description=__doc__)
 p.add_argument('--base',type=Path,default='B17')
 p.add_argument('--orig',type=Path,default='orig')
 p.add_argument('--wang',type=Path)
 p.add_argument('--out',type=Path,default=Path(__file__).resolve().parent)
 arg=p.parse_args();arg.out.mkdir(parents=True,exist_ok=True)
 return arg
def read(f,sep=','):
 with f.open(encoding='utf-8-sig',newline='') as h:return list(csv.DictReader(h,delimiter=sep))
def write(f,rs):
 with f.open('w',encoding='utf8',newline='') as out:
  w=csv.DictWriter(out,list(rs[0]),lineterminator='\n')
  w.writeheader();w.writerows(rs)
def load(f):return json.loads(f.read_bytes())
def close(a,b):
 np.testing.assert_allclose(np.asarray(a,float),np.asarray(b,float),atol=1e-9,rtol=0)
def panel_sources(base):
 dirs=[base/'R13/bench',base/'E17/new',base/'E17/strict']
 for d in dirs:
  for f in sorted((d/'input').glob('*.json')):
   k=f.stem if d.name!='strict' else 'PappStrict'
   yield k,d,load(f),load(d/'plans'/f.name)
def chembl(base,key):
 r,e=base/'R13',base/'E17'
 fs=(r/'external/snap').glob('*_*.json') if key=='ExternalPapp' else (e/'m15/transfer/capture').glob('*.json')
 data={x['activity_id']:x for f in fs if f.name!='status.json' for x in load(f).get('activities',[])}
 if key!='ExternalPapp':assert len(data)==16267
 loc={'ExternalPapp':r/'external','PappExtra':e/'m15/transfer','PappStrict':e/'strict'}[key]
 roster=read(loc/'final_roster.csv')
 assert len(roster)==len({x['key'] for x in roster})
 conversion={'ucm/s':1,'nm/s':.1,"10'-6 cm/s":1,'10^-6 cm/s':1}
 scores={};docs={}
 for row in roster:
  i=int(row['activity_id']);x=data[i]
  assert x['document_chembl_id']==row['document'] and x['assay_chembl_id']==row['assay']
  assert x['standard_type']=='Papp' and x['standard_relation']=='='
  assert row['unit']==x['standard_units'] and conversion[row['unit']]==float(row['multiplier'])
  v=conversion[row['unit']]*float(x['standard_value'])
  assert v>0
  scores[i]=math.asinh(v);docs[i]=row['document']
 return scores,docs
def observed(base,k,d):
 r,e=base/'R13',base/'E17'
 ids=[g['ids'] for g in d['targets']]
 assert all(3<=len(z)<=8 for z in ids)
 assert len(set(itertools.chain.from_iterable(ids)))==sum(map(len,ids))
 for g in d['targets']:assert np.all(np.diff(g['mu'])<=0)
 if d['file']=='ChEMBL37':
  scores,docs=chembl(base,k)
  assert set(scores)==set(itertools.chain.from_iterable(ids))
  for i,g in enumerate(ids):assert {docs[a] for a in g}=={d['blocks'][i]}
 else:
  fn=d['file']
  loc=(r/'ki_source/ki' if k.startswith('CHEMBL') else r/'Validation/raw' if fn in ('test.csv','biogen.csv') else e)
  tb=read(loc/fn)
  sign=-1 if k in ('HLM','MLM','Efflux','BioER','BioHLM','LogD') else 1
  assert d['sign']==sign
  if fn!='test.csv':
   used=set(d['train_ids'])|set(itertools.chain.from_iterable(d['calibration_ids']))
   assert not used & set(itertools.chain.from_iterable(ids))
  trans=math.asinh if fn=='test.csv' else float
  scores={i:sign*trans(float(tb[i][d['column']])) for g in ids for i in g}
 return [np.array([scores[i] for i in g]) for g in ids]
def losses(groups,plans):
 out={}
 for method,mix in plans.items():
  assert len(mix)==1 and mix[0]['weight']==1
  sets=mix[0]['sets']
  assert sum(map(len,sets))==2*len(groups)
  assert len(sets)==len(groups)
  for subset,z in zip(sets,groups):
   assert not subset or (len(subset)>=2 and subset[0]==0 and len(set(subset))==len(subset) and set(subset)<=set(range(len(z))))
   if method=='whole':assert not subset or len(subset)==len(z)
   if method=='two':assert subset==[0,1]
  out[method]=np.array([v.max()-v[idx or [0]].max() for idx,v in zip(sets,groups)])
 return out
def resample(labels):
 # Labels sorted to preserve the published random stream. With multiple groups
 # per source the denominator is the number of resampled groups.
 keys=sorted(set(labels));n=len(keys)
 weights=np.random.default_rng(92817).multinomial(n,np.ones(n)/n,size=10_000)
 return weights[:,[keys.index(x) for x in labels]]
def metrics(a,b,scale):
 # Sorted (quantile space) coupling provides an independent calculation of
 # signed positive and negative tolerance areas for the empirical measures.
 r=(a-b).mean();h=((a==0).sum()-(b==0).sum())/len(a)
 x=(np.sort(b)-np.sort(a))/scale
 return np.array([r,h,np.where(x<0,3*x,x).mean()+min(0,h)])
def draws(a,b,scale,counts):
 k=np.unique(np.r_[0.,a,b])
 # Paired signed point masses on the empirical support
 delta=(a[:,None]==k).astype(int)-(b[:,None]==k).astype(int)
 d=counts@delta.astype(float)
 n=counts.sum(axis=1)
 h=d[:,0]/n
 v=np.cumsum(d,axis=1)[:,:-1]
 widths=np.diff(k)/scale
 m=(np.minimum(v,3*v)@widths)/n+np.minimum(h,0)
 return np.column_stack((counts@(a-b)/n,h,m))
def pair(k,aa,bb,obs,sc,w,unit):
 a,b=obs[aa],obs[bb]
 x=metrics(a,b,sc)
 q=draws(a,b,sc,w)
 if k=='Wang':
  # Earlier report used different seeds for mean loss and hit analyses.
  ix=np.random.default_rng(187).integers(0,len(a),size=(10_000,len(a)))
  q[:,0]=(a-b)[ix].mean(axis=1)
 return interval(k,aa,bb,unit,x,q)
def interval(k,aa,bb,unit,x,q):
 z=dict(panel=k,A=aa,B=bb,unit=unit)
 for i,l in enumerate(('dR','dH','M')):
  z[l]=x[i]
  z[l+'_lower'],z[l+'_upper']=np.quantile(q[:,i],[.025,.975])
 return z
def accounting(k,a,b):
 gain=b-a
 f=(a==0);w=(b==0);miss=~(f|w)
 assert np.all(gain[miss]>=0)
 total=gain.sum();gross=np.maximum(gain,0).sum();m=gain[miss].sum()
 assert np.isclose(total,m+gain[f^w].sum())
 return dict(panel=k,G=len(a),flexible_mean=a.mean(),whole_mean=b.mean(),flexible_hits=f.sum(),whole_hits=w.sum(),both_hit=(f&w).sum(),flexible_only=(f&~w).sum(),whole_only=(w&~f).sum(),both_miss=miss.sum(),improved_joint=(gain[miss]>0).sum(),worse_joint=(gain[miss]<0).sum(),tie_joint=(gain[miss]==0).sum(),gross_recovered=gross,gross_surrendered=gross-total,net_gain=total,joint_miss_gain=m,discordant_gain=gain[f^w].sum(),share_net=m/total,share_gross=m/gross,improved_joint_ids=' '.join(str(i+1) for i in np.where(miss & (gain>0))[0]))
def wang(arg):
 bio=arg.orig/'Extension/B_PAMPA/synthesis/general/bio'
 plans=load(bio/'frozen/caco_scaffold.json')
 ref=[x for x in read(bio/'out/bygroup.csv') if x['task']=='caco_scaffold']
 y={k:np.array([float(r[m]) for r in ref]) for k,m in [('mean','mix0'),('whole','whole')]}
 if arg.wang:
  assert hashlib.sha256(arg.wang.read_bytes()).hexdigest()=='447d9f1af487c06b080145a2361dbe45af5b27afc83e1a975dd29b9ea535d6ab'
  raw=read(arg.wang,'\t')
  scores=[np.array([float(raw[i]['Y']) for i in g['idx']]) for g in plans]
  sched={k:[dict(weight=1,sets=[g[m] for g in plans])] for k,m in [('mean','mix0'),('whole','whole')]}
  calc=losses(scores,sched)
  for j in y:close(y[j],calc[j])
  y=calc
 n=len(ref);assert n==43
 sc=load(bio/'frozen/manifest.json')['tasks']['caco_scaffold']['scale']
 z=pair('Wang','mean','whole',y,sc,resample(range(n)),'group')
 regret=next(r for r in read(bio/'out/contrasts.csv') if r['task']=='caco_scaffold' and r['against']=='whole')
 hit=next(r for r in read(arg.orig/'data/f7/bands.csv') if r['src']=='caco' and r['B']=='whole' and r['A']=='flex')
 close([z['dR_lower'],z['dR_upper'],z['dH_lower'],z['dH_upper']],[regret['lo'],regret['hi'],hit['hit_lo'],hit['hit_hi']])
 return z,accounting('Wang',y['mean'],y['whole'])
def main():
 arg=options();e=arg.base/'E17';b=e/'bridge'
 prior={(r['id'],r['A'],r['B'],r['metric']):r for r in read(arg.orig/'Validation/results/intervals.csv')}
 estimates={(r['panel'],r['policy']):r for r in read(b/'policies.csv')}
 diffs={(r['panel'],r['A'],r['B']):r for r in read(b/'direct.csv')}
 intervals={(r['panel'],r['A'],r['B'],r['metric']):r for r in read(b/'intervals.csv')}
 r0,j0=wang(arg);pairs=[r0];joint=[j0];emp={};extra=[];ki=[];npol=0
 external=['ExternalPapp','PappExtra','PappStrict']
 stats=[];setchecks=0;adjusted=[]
 for k,folder,doc,base in panel_sources(arg.base):
  old=folder.name=='bench'
  add=load((folder/'acquisitions.json') if k=='PappStrict' else (e/'m17/plans'/(k+'.json')))
  assert add['groups']==base['groups']==[g['ids'] for g in doc['targets']]
  plans={**base['plans'],**add['plans']}
  path=e/'m15/prior_transfer'/(k+'.json')
  if path.exists():plans.update(load(path)['plans'])
  v=observed(arg.base,k,doc)
  g=len(v);s=doc['sigma']
  assert s>0
  for a,c in [('qPO','hit'),('best','mean'),('best_prefix','prefix')]:
   assert plans[a]==plans[c]
  if k!='PappStrict':setchecks+=g
  y=losses(v,plans)
  if old and not k.startswith('CHEMBL') and k!='ExternalPapp':
   earlier=load(arg.orig/'Validation/frozen'/(k+'.json'))
   assert earlier['groups']==base['groups']
   for name in ('whole','mean','two','robust','hit'):assert plans[name]==earlier['policies'][name]
  if k in ['Papp']+external:joint.append(accounting(k,y['mean'],y['whole']))
  if k.startswith('CHEMBL'):ki.append(k)
  if folder.name=='new' and k!='PappExtra':extra.append(k)
  labels=doc.get('blocks',list(range(g)))
  region='document' if k in external else 'group'
  w=resample(labels)
  for m,loss in y.items():
   r=estimates[k,m]
   close([g,sum(map(len,v)),2*g,s,loss.mean(),(loss==0).sum()],[r[j] for j in ('groups','slots','reads','scale','regret','hits')])
   close(metrics(loss,y['two'],s),[r['dR'],r['dH'],r['M']])
   npol+=1
  for h,a,c in diffs:
   if h!=k:continue
   ref=diffs[h,a,c]
   v0=metrics(y[a],y[c],s);close(v0,[ref['dR'],ref['dH'],ref['M']]);close(v0[0]/s,ref['dRscaled'])
   emp[k,a,c]=(v0,s)
  # Verify all 1,281 archived percentile ranges and the 14-way comparisons.
  if not k.startswith('CHEMBL'):
   for a,c in sorted({(a,c) for h,a,c in diffs if h==k}):
    z=pair(k,a,c,y,s,w,region)
    for metric in ['dR','dH','M']:
     ref=intervals[k,a,c,metric]
     close([z[metric],z[metric+'_lower'],z[metric+'_upper']],[ref['estimate'],ref['lower'],ref['upper']])
     stats.append((k,a,c,metric))
     if ref['adjusted_low']:
      mvals=draws(y[a],y[c],s,w)[:,2]
      lims=np.quantile(mvals,[.025/14,1-.025/14]);close(lims,[ref['adjusted_low'],ref['adjusted_high']])
      adjusted.append((k,z['M_lower']>0,lims[0]>0))
    if (a,c) in [('new','two'),('new','guard'),('mean','whole'),('imported','two')]:pairs.append(z)
   if old and k!='ExternalPapp':
    for a,c in [('mean','whole'),('robust','two')]:
     z=pair(k,a,c,y,s,w,region)
     if a=='robust':pairs.append(z)
     for metric,l in [('regret_difference','dR'),('hit_difference','dH'),('advantage','M')]:
      ref=prior[k,a,c,metric]
      close([z[l],z[l+'_lower'],z[l+'_upper']],[ref['estimate'],ref['low'],ref['high']])
   if k in external:
    z=pair(k,'GIBBON','VTL',y,s,w,region)
    v1=draws(y['GIBBON'],y['VTL'],s,w)
    ref=next(r for r in read(e/'m17/tradeoffs.csv') if r['panel']==k and r['A']=='GIBBON' and r['B']=='VTL')
    for i,m in enumerate(('dR','dH')):
     close([z[m],z[m+'_lower'],z[m+'_upper']],[ref[m],ref[m+'_low'],ref[m+'_high']])
     close(np.quantile(v1[:,i],[.025/42,1-.025/42]),[ref[m+'_adj_low'],ref[m+'_adj_high']])
    pairs.append(z)
 assert npol==len(estimates)==899 and len(emp)==len(diffs)==805 and setchecks==2007
 assert len(ki)==19 and len(extra)==6
 for a,c in sorted({(a,c) for h,a,c in diffs if h in ki}):
  table=np.stack([emp[k,a,c][0] for k in ki])
  z=interval('Ki_macro',a,c,'target',table.mean(axis=0),resample(ki)@table/len(ki))
  for metric in ('dR','dH','M'):
   ref=intervals['Ki_macro',a,c,metric]
   close([z[metric],z[metric+'_lower'],z[metric+'_upper']],[ref['estimate'],ref['lower'],ref['upper']])
   stats.append(('Ki_macro',a,c,metric))
  if c in ['guard','two'] and a=='new':pairs.append(z)
 assert len(stats)==len(intervals)==1281
 for key in external:
  row=[t[1:] for t in adjusted if t[0]==key]
  assert len(row)==14
  print(key,'positive M lower endpoints, before and after 14-way widening',np.sum(row,axis=0))
 for subset in ('new_six','equal_family','Ki'):
  labels=ki if subset=='Ki' else extra
  w=np.ones(len(labels)) if subset!='equal_family' else np.array([.25 if k.startswith('EC') else 1 for k in labels])
  for m in ['new']+(['imported'] if subset!='Ki' else []):
   h=[emp[k,m,'two'] for k in labels]
   avg=np.average([[v[0]/s,v[1],v[2]] for v,s in h],axis=0,weights=w)
   row=next(r for r in read(b/'macro.csv') if r['targets']==subset and r['A']==m and r['B']=='two')
   close(avg,[row['avg_std_regret_difference'],row['avg_hit_difference'],row['avg_M']]);print(subset,m,avg)
 write(arg.out/'paired.csv',pairs)
 write(arg.out/'joint_misses.csv',joint)
 print('PASS',npol,'policy summaries,',len(emp),'contrasts,',len(stats),'fixed-list interval rows and legacy comparisons')
if __name__=='__main__':main()
