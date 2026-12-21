"""All new endpoint fits and schedules. Run from a copy. Reads evaluation rows for structural keys only."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'common'))
from paths import *
from collections import Counter,defaultdict
from threadpoolctl import threadpool_limits
import datasets as a,planner,design
p=a.p
M=E/'m15'
def specs():
 for f in sorted((M/'ec50/raw').glob('CHEMBL*_EC50.csv')):
  yield 'EC'+f.stem[6:-5],f,'smiles','y [pEC50/pKi]',1
 for k,b,col,y,sgn in [('LogD','Lipophilicity.csv','smiles','exp',-1),('AqSol','AqSolDB.csv','SMILES','Solubility',1)]:
  yield k,M/'phys/raw'/b,col,y,sgn
def prepare():
 p.check()
 old=a.past()
 for l in (R/'ki_source/ki_SHA256SUMS.txt').read_text().splitlines():
  h,n=l.split('  ');f=R/'ki_source'/n
  assert digest(f)==h
  old.update(p.digest(k) for k,h in (p.structure(i['smiles']) for i in a.creader(f)) if k)
 old.update(r['key'] for r in read(R/'external/final_roster.csv'))
 print('legacy unique keys (incl all 23 Ki)',len(old),flush=True)
 assert len(list(specs()))==9
 print('new sources (raw digest)',flush=True)
 structure={};freq=Counter()
 for name,f,col,_,_ in specs():
  print(name,digest(f),flush=True)
  v=structure[name]=[p.structure(r[col]) for r in a.creader(f)]
  freq.update(set(k for k,h in v if k))
 allc=[];parts=[];a.B=N
 for name,f,col,y,sgn in specs():
  st=structure[name];counts=Counter(k for k,h in st if k);ex=Counter()
  pools=defaultdict(list)
  for i,(k,h) in enumerate(st):
   if not k or not h:ex['invalid']+=1
   elif counts[k]>1:ex['dupe']+=1
   elif p.digest(k) in old:ex['legacy']+=1
   elif freq[k]>1:ex['shared']+=1
   else:pools[h].append((k,i))
  pools={h:sorted(li,key=lambda x:p.digest(x[0])) for h,li in sorted(pools.items())}
  tr=[];test=[];pairs=[];nd=0
  for h,li in pools.items():
   if len(li)==2:pairs.append(li);role='pair'
   elif 3<=len(li)<=8 and int(p.digest('B13|'+h),16)%2:test.append(li);role='test'
   else:
    tr+=li; role='train'
    if 3<=len(li)<=8:nd+=1; role='train_oof'
   parts.extend(dict(panel=name,row=i,role=role,structure_key=p.digest(k),scaffold_key=p.digest(h)) for k,i in li)
  slots=sum(map(len,test))
  eligible=len(tr)>=80 and len(pairs)>=10 and nd>=10 and len(test)>=10
  r=dict(panel=name,family=bucket(name),raw=len(st),invalid=ex['invalid'],duplicates=ex['dupe'],historic=ex['legacy'],cross_new=ex['shared'],training=len(tr),scale_pairs=len(pairs),oof=nd,groups=len(test),test_slots=slots,eligible=int(eligible))
  assert sum(ex.values())+len(tr)+2*len(pairs)+slots==len(st)
  print(r,flush=True)
  allc.append(r)
  if not eligible:continue
  idx={i for k,i in tr+sum(pairs,[])}
  assert not {st[i][1] for i in idx}&{st[i][1] for g in test for k,i in g}
  ys={i:sgn*float(row[y]) for i,row in enumerate(a.creader(f)) if i in idx}
  assert len(ys)==len(idx) and np.isfinite(list(ys.values())).all()
  m=a.fit(tr,ys,False);sig=a.scale(m,pairs,ys);assert sig>0
  d=dict(id=name,sigma=sig,targets=[a.rank(m,g) for g in test],file=f.relative_to(E).as_posix(),source_sha=digest(f),sign=sgn,column=y,model='ridge',train_ids=[i for k,i in tr],calibration_ids=[[i for k,i in g] for g in pairs])
  dump(N/'input'/(name+'.json'),d)
  assert a.devfit(name,tr,pairs,ys,{i:h for i,(k,h) in enumerate(st)})==nd
 write(M/'rosters.csv',allc);write(M/'partitions.csv',parts)
 assert len({r['structure_key'] for r in parts})==len(parts)
def fitplans():
 for f in sorted((N/'input').glob('*.json')):
  d=load(f);name=f.stem
  if name=='PappExtra':continue
  own=load(N/'development'/f.name);src=load(B/'development/Papp.json')
  plans,info,act=planner.new(d,own)
  papp,ps,pr=planner.new(d,src)
  prev=design.design(d)
  for k in ['two','hit','mean','robust','whole']:
   if k in prev['policies']:plans[k]=prev['policies'][k]
  plans['imported']=papp['new']
  obj=dict(id=name,donor=name,groups=prev['groups'],scale=d['sigma'],gate=info,plans=plans,actions=act,imported_gate=ps,imported_prices=pr)
  for c in plans.values():
   for h in c:assert sum(map(len,h['sets']))==2*len(d['targets'])
  dump(N/'plans'/f.name,obj)
  print('policy lists',name,len(plans),flush=True)
if __name__=='__main__':
 with threadpool_limits(limits=1):
  prepare();fitplans()
