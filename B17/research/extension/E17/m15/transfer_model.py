"""Transport Papp to document-disjoint PappExtra and transfer multipliers across earlier endpoints."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'common'))
from paths import *
import prepare as p,planner,design
from threadpoolctl import threadpool_limits
from collections import defaultdict
M=E/'m15'
def extra():
 s=M/'transfer/final_roster.csv';rows=read(s);model=load(R/'model/Papp.json')
 groups=defaultdict(list);docs={};target=[]
 for row in rows:
  n=int(row['group']);groups[n].append((row['smiles'],int(row['activity_id'])));docs[n]=row['document']
  assert row['key']==p.digest(row['smiles']) and row['key'] not in model['fitted_keys'] and p.digest(row['core']) not in model['fitted_cores']
 assert len(set(r['key'] for r in rows))==len(rows)
 assert not {r['core'] for r in rows}&{r['core'] for r in read(R/'external/final_roster.csv')}
 assert not set(docs.values())&{r['document_chembl_id'] for f in (R/'external/snap').glob('*_*.json') for r in load(f)['activities']}
 for i in range(1,len(groups)+1):
  g=groups[i];assert 3<=len(g)<=8
  keys=[k for k,j in g];assert list(map(p.digest,keys))==sorted(map(p.digest,keys))
  mu=p.matrix(keys)@np.array(model['coef'])+model['intercept'];order=np.argsort(-mu,kind='stable')
  target.append(dict(ids=[g[j][1] for j in order],keys=[p.digest(keys[j]) for j in order],mu=mu[order].tolist(),K=p.kernel([keys[j] for j in order]).tolist()))
 d=dict(id='PappExtra',sigma=model['sigma'],targets=target,file='ChEMBL37',source_sha=digest(s),sign=1,column='standard_value',model='ridge',blocks=[docs[i] for i in sorted(groups)])
 plans,gate,act=planner.new(d,load(B/'development/Papp.json'))
 prev=design.design(d)
 for name in ['whole','two','hit','mean','robust']:
  if name in prev['policies']:plans[name]=prev['policies'][name]
 obj=dict(id=d['id'],donor='Papp',plans=plans,gate=gate,actions=act,groups=prev['groups'],scale=d['sigma'])
 dump(N/'input/PappExtra.json',d);dump(N/'plans/PappExtra.json',obj)
 print('extra roster',len(rows),len(target),len(set(docs.values())),gate['new'])
def old():
 # Other endpoints contribute prices, never model coefficients. Different endpoints can share training scaffolds.
 names=['Papp','Efflux','HLM','MLM','KSOL']
 for n in names:
  d=load(B/'input'/(n+'.json'));data=[];donors=[]
  for k in names:
   if k==n:continue
   records=load(B/'development'/(k+'.json'))
   data+=records;donors.append([k,len(records)])
  # OOF calibration uses only ExpansionRx train.csv. Targets are exclusively test.csv.
  plans,gate,act=planner.new(d,data)
  dump(M/'prior_transfer'/(n+'.json'),dict(plans={'LOEO':plans['new']},gate=gate,donors=donors))
  print('LOEO',n,donors,gate['new'])
if __name__=='__main__':
 with threadpool_limits(limits=1):
  if len(sys.argv)==1 or 'old' in sys.argv:old()
  if len(sys.argv)==1 or 'extra' in sys.argv:extra()
