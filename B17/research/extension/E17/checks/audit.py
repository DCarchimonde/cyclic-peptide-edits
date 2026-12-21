"""Independent accounting on the scored archives, and price-transfer overlap checks."""
import sys,math
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'common'))
from paths import *
from collections import Counter
def numbers(v):return [float(r) for r in v]
def panel(d,k,z,los):
 ref={v['policy']:v for v in pol if v['panel']==k}
 rows={n:[] for n in ref}
 for r in los:rows[r['policy']].append(r)
 G=len(d['targets']);curves={}
 for n,values in rows.items():
  spend=sum(float(r['weight'])*int(r['reads']) for r in values)
  assert abs(spend-2*G)<1e-8
  gain=sum(float(r['weight'])*float(r['regret']) for r in values)/G
  hit=sum(float(r['weight']) for r in values if float(r['regret'])==0)
  assert abs(gain-float(ref[n]['regret']))<1e-10 and abs(hit-float(ref[n]['hits']))<1e-8
  curves[n]=[(float(r['regret'])/d['sigma'],float(r['weight'])/G) for r in values]
 def contrast(a,b):
  events=sorted(curves[a]+[(x,-w) for x,w in curves[b]]+[(0.,0.)])
  c=neg=area=prev=0;at0=0
  for x,w in events:
   neg+=max(-c,0)*(x-prev)
   area+=c*(x-prev)
   c+=w;prev=x
   if x==0:at0=c
  assert abs(c)<1e-9
  return area,neg,at0,area-2*neg+min(0.,at0)
 for r in diffs:
  if r['panel']!=k:continue
  area,neg,h,t=contrast(r['A'],r['B'])
  assert max(abs(t-float(r['M'])),abs(area+float(r['dRscaled'])),abs(h-float(r['dH'])))<1e-9
  if r['A']=='new' and r['B']=='two':
   a=area+min(0.,h)
   threshold='never positive' if a<=1e-12 else ('unbounded' if neg<=1e-12 else 1+a/neg)
   slopes.append(dict(panel=k,linear_gain=area,negative_area=neg,hit_difference=h,least=t,slope_zero=threshold))
   assert abs(t-float(ref['new']['M']))<1e-9
  if k in ['ExternalPapp','PappExtra','PappStrict'] and r['A']=='new' and r['B'] in ('two','guard'):
   path=E/'m14'
   if k!='ExternalPapp':path=path/'extra'
   if k=='PappStrict':path=path/'strict'
   data=read(path/'intervals.csv')
   sel=[x for x in data if x['A']=='new' and x['B']==r['B'] and x['metric']=='least_gain' and x['panel'] in ['ExternalPapp','PappExtra']]
   assert sel and all(abs(float(x['estimate'])-t)<1e-10 for x in sel)
def overlap():
 newkeys={r['structure_key'] for r in read(E/'m15/partitions.csv')}
 held={r['structure_key'] for r in read(E/'m15/partitions.csv') if r['role']=='test' and r['panel'] in [f.stem for f in (N/'input').glob('*.json')]}
 historic={k for f in (B/'input').glob('CHEMBL*.json') for g in load(f)['targets'] for k in g['keys']}
 kr={i for i in historic};allki=None
 if '--raw' in sys.argv:
  import prepare
  allki={p for f in (R/'ki_source/ki').glob('*.csv') for row in read(f) for key,_ in [prepare.structure(row['smiles'])] if key for p in [prepare.digest(key)]}
  assert len(allki)>len(historic) and not newkeys&allki
 print('new property unique eligible evaluation keys',len(held),'all candidate roles incl ineligible',len(newkeys))
 assert len(held)==1105
 for k,f in [('strict',E/'strict/final_roster.csv'),('inclusive',E/'m15/transfer/final_roster.csv')]:
  q=read(f);keys={r['key'] for r in q}
  assert len(q)==len(keys)
  print(k,'overlap among six other new test panels',len(keys&held),'all new roles incl ineligible',len(keys&newkeys),'Ki test',len(keys&historic),'Ki all',len(keys&allki) if allki else 'see raw run')
 print('checks passed')
if __name__=='__main__':
 pol=read(E/'bridge/policies.csv');diffs=read(E/'bridge/direct.csv');slopes=[]
 for b,k,d in all_input():
  path=(E/'bridge' if b==B else b)/'losses'/(k+'.csv')
  panel(d,k,b,read(path))
 panel(load(E/'strict/input/PappExtra.json'),'PappStrict',None,read(E/'strict/losses/PappExtra.csv'))
 write(E/'checks/slopes.csv',slopes)
 print('PASS',len(pol),'policy summaries,',len(diffs),'direct contrasts in',len(slopes),'views')
 overlap()
