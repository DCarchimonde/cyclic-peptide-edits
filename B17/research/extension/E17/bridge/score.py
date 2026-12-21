"""Reconstruct the archived outcomes, then generate direct paired results and fixed-list bootstrap intervals."""
from pathlib import Path
import sys,math
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'common'))
from paths import *
from threadpoolctl import threadpool_limits
import evaluate as prev
import independent13 as verify
J=E/'bridge'
def check():
 for fn,h in [('DECISIONS_BEFORE_NEW_SCORES.sha256','d626182035b47a8c28b991be72267cee0a4787fa3ce37042656d12d93571804d'),('STRICT_BEFORE_NEW_SCORES.sha256','8888bd31fea6b9fb1ccb46e25c66d12fde00331092908d3891f0d1b04f7a6a60')]:
  assert digest(E/fn)==h
  for s in (E/fn).read_text().splitlines():
   t,k=s.split('  ',1);assert digest(E/k)==t,k
 prev.verify()
def new_y(b,d):
 if d['id']=='PappExtra':
  f=b/'final_roster.csv' if b.name=='strict' else E/'m15/transfer/final_roster.csv'
  assert digest(f)==d['source_sha']
  values={int(q['activity_id']):q for q in load(E/'m15/transfer/outcomes.json')['activities']}
  scores={}
  for row in read(f):
   k=int(row['activity_id']);z=values[k]
   assert z['document_chembl_id']==row['document'] and z['standard_relation']=='=' and z['standard_units']==row['unit'] and z['standard_type']=='Papp'
   scores[k]=math.asinh(float(z['standard_value'])*float(row['multiplier']))
 else:
  f=E/d['file'];assert digest(f)==d['source_sha']
  idx={i for t in d['targets'] for i in t['ids']}
  assert idx.isdisjoint(d['train_ids']) and idx.isdisjoint(sum(d['calibration_ids'],[]))
  scores={i:d['sign']*float(r[d['column']]) for i,r in enumerate(read(f)) if i in idx}
 return [np.array([scores[k] for k in t['ids']]) for t in d['targets']]
def observations(b,d,plans):
 ys=prev.observed(d) if b==B else new_y(b,d)
 res=[]
 for m,comps in plans.items():
  for j,c in enumerate(comps):
   assert np.isclose(sum(q['weight'] for q in comps),1.) and len(c['sets'])==len(ys) and sum(map(len,c['sets']))==2*len(ys)
   for i,(arr,a) in enumerate(zip(ys,c['sets'])):
    assert np.isfinite(arr).all()
    assert not a or (a[0]==0 and len(a)>1 and len(a)==len(set(a)) and min(a)>=0)
    res.append(dict(id=d['id'],policy=m,component=j,weight=c['weight'],group=i+1,n=len(arr),reads=len(a),skipped=int(not a),omitted=int(1 not in a),regret=float(arr.max()-arr[a or [0]].max())))
 return res
def from_rows(rows,plans,G,sigma):
 z={}
 for m,cs in plans.items():
  vals=np.full((G,len(cs)),np.nan);w=np.array([i['weight'] for i in cs])
  for row in rows:
   if m!=row['policy']:continue
   j=int(row['component']);i=int(row['group'])-1;vals[i,j]=float(row['regret']);assert float(row['weight'])==w[j] and int(row['reads'])==len(cs[j]['sets'][i])
  assert np.isfinite(vals).all() and vals.min()>=0
  z[m]=(vals/sigma,w,vals@w,(vals==0)@w)
 return z
def direct(a,b,si,W=None):
 x,u,ar,ah=a;y,v,br,bh=b
 knots=np.unique(np.r_[0.,x.ravel(),y.ravel()])
 c=((x[:,:,None]<=knots)*u[None,:,None]).sum(axis=1)-((y[:,:,None]<=knots)*v[None,:,None]).sum(axis=1)
 nz=np.any(np.abs(c)>1e-12,axis=0);nz[0]=True
 dx=np.r_[np.diff(knots),0][nz];c=c[:,nz]
 assert np.max(np.abs(c@dx-(br-ar)/si))<1e-8
 G=len(x)
 A=c.mean(axis=0)
 M=lambda t:(np.minimum(t,3*t)@dx)+np.minimum(0,t[...,0])
 score=M(A)
 if len(u)==len(v)==1:assert abs(score-verify.gain(y[:,0],x[:,0]))<1e-8
 effects=dict(dR=(ar-br).mean(),dH=(ah-bh).mean(),M=score,dRscaled=(ar-br).mean()/si)
 sim={}
 if W is not None:
  sim=dict(dR=W@(ar-br),dH=W@(ah-bh),M=M(W@c))
 return effects,sim
def record(panel,A,B,measure,val,sims,unit,n):
 lo,hi=np.quantile(sims,[.025,.975])
 lf,hf=np.quantile(sims,[.025/14,1-.025/14]) if B in testmethods and A=='new' and measure=='M' else ('','')
 return dict(panel=panel,A=A,B=B,metric=measure,estimate=val,lower=lo,upper=hi,unit=unit,clusters=n,adjusted_low=lf,adjusted_high=hf)
testmethods=[v+s for v in ('qPO','best','qKG','GIBBON','VTL','qEI','logdet') for s in ['','_prefix']]
def one(b,name,d,raw):
 strict=b.name=='strict';base=load(b/'plans'/(d['id']+'.json'));q=load(b/'acquisitions.json' if strict else E/'m17/plans'/(name+'.json'))
 assert base['groups']==q['groups']==[g['ids'] for g in d['targets']]
 plans={**base['plans'],**q['plans']}
 l=E/'m15/prior_transfer'/(name+'.json')
 if l.exists():plans.update(load(l)['plans'])
 L=J/'losses'/(name+'.csv') if b==B else b/'losses'/(d['id']+'.csv')
 if raw:
  rows=observations(b,d,plans);write(L,rows)
 else:rows=read(L)
 G=len(d['targets']);sigma=d['sigma']
 z=from_rows(rows,plans,G,sigma)
 if b==B:
  old=read(B/'losses'/(name+'.csv'))
  mref=from_rows(old,base['plans'],G,sigma)
  for m in mref:assert np.allclose(mref[m][0],z[m][0],atol=1e-12)
 if name.startswith('CHEMBL'):W=None
 else:
  labels=d.get('blocks',list(range(G)));W=prev.bootstrap(labels)
 for m,vals in z.items():
  e,_=direct(vals,z['two'],sigma)
  ps.append(dict(panel=name,family=('PappStrict' if strict else bucket(name)),policy=m,groups=G,slots=sum(len(t['ids']) for t in d['targets']),reads=2*G,scale=sigma,regret=vals[2].mean(),hits=vals[3].sum(),hit_rate=vals[3].mean(),**e))
 pairs=[('new',m) for m in ['two','prefix','guard','cal','mean','robust']+testmethods]
 if 'imported' in z:pairs += [('imported','two'),('imported','guard'),('new','imported')]
 if 'LOEO' in z:pairs += [('LOEO','two'),('new','LOEO')]
 if 'whole' in z:pairs+=[('mean','whole')]
 for m,n in pairs:
  diff,sim=direct(z[m],z[n],sigma,W)
  pairs_all.append(dict(panel=name,family=('PappStrict' if strict else bucket(name)),A=m,B=n,**diff))
  for k,r in sim.items():ci.append(record(name,m,n,k,diff[k],r,'document' if 'blocks' in d else 'group',len(set(labels))))
 print(name,G,'R %0.5f H %.3f M %.5f'%(z['new'][2].mean(),z['new'][3].sum(),direct(z['new'],z['two'],sigma)[0]['M']),flush=True)
def main(raw):
 check()
 for b,k,d in all_input():one(b,k,d,raw)
 one(E/'strict','PappStrict',load(E/'strict/input/PappExtra.json'),raw)
 # Within-target least gain, then equal-target summary. No pooling of scales.
 for aa,bb in sorted({(r['A'],r['B']) for r in pairs_all if r['family']=='Ki'}):
  rows=[r for r in pairs_all if r['family']=='Ki' and r['A']==aa and r['B']==bb];assert len(rows)==19
  W=prev.bootstrap([r['panel'] for r in rows])
  for k in ['dR','dH','M']:
   z=np.array([r[k] for r in rows]);ci.append(record('Ki_macro',aa,bb,k,z.mean(),W@z,'target',19))
 summaries=[]
 for label,fams in [('new_six',['EC50','AqSol','LogD']),('equal_family',['EC50','AqSol','LogD']),('EC50',['EC50']),('Ki',['Ki']),('old_five',['Replay'])]:
  sub=[r for r in pairs_all if r['family'] in fams and (label!='old_five' or r['panel'] in ['Papp','Efflux','HLM','MLM','KSOL'])]
  for aa,bb in sorted({(r['A'],r['B']) for r in sub}):
   rows=[r for r in sub if r['A']==aa and r['B']==bb]
   def mean(k):
    if label=='equal_family':return np.mean([np.mean([r[k] for r in rows if r['family']==f]) for f in fams])
    return np.mean([r[k] for r in rows])
   summaries.append(dict(targets=label,A=aa,B=bb,n=len(rows),avg_std_regret_difference=mean('dRscaled'),avg_hit_difference=mean('dH'),avg_M=mean('M'),n_M_positive=sum(r['M']>1e-10 for r in rows),n_M_negative=sum(r['M']< -1e-10 for r in rows)))
 for name,rows in [('policies',ps),('direct',pairs_all),('intervals',ci),('macro',summaries)]:
  write(J/(name+'.csv'),rows)
 print('PASS',len(ps),len(pairs_all),len(ci),len(summaries))
if __name__=='__main__':
 ps=[];pairs_all=[];ci=[]
 with threadpool_limits(limits=1):main('--raw' in sys.argv)
