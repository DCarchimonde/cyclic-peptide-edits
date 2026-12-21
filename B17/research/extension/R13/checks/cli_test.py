"""Check every chosen candidate, not just totals. Test fallback and input failures."""
import sys,tempfile,json,csv
from pathlib import Path
D=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(D))
from allocate import allocate,threadpool_limits
def main():
 p=D/'examples/candidates.csv'
 r,m,_=allocate(p)
 roster={int(i['activity_id']):i['molecule'] for i in csv.DictReader((D/'external/final_roster.csv').open())}
 doc=json.loads((D/'bench/input/ExternalPapp.json').read_text())
 plan=json.loads((D/'bench/plans/ExternalPapp.json').read_text())
 assert m['reads']==136 and m['skips']==20 and m['overlapping_rows']==0
 assert abs(m['weighted_forecast_minimum']-plan['gate']['stress']['minimum'])<1e-11
 j=0
 for t,s in zip(doc['targets'],plan['plans']['new'][0]['sets']):
  for k,v in enumerate(t['ids']):
   a=r[j];j+=1
   assert a['candidate']==roster[v] and bool(a['read'])==(k in s) and abs(a['forecast_asinh']-t['mu'][k])<1e-11
 assert j==309
 with tempfile.TemporaryDirectory() as folder:
  src=Path(folder)/'trial.csv'
  rows=list(csv.reader(p.open()))
  first=[i for i in rows if i[0] in ('1','group')]
  def run(ls):
   with src.open('w',newline='') as fh:csv.writer(fh).writerows(ls)
   return allocate(src)
  _,info,_=run(first);assert info['reads']==2 and not info['accepted']
  for bad in [first[:3],first+[first[1]],[i+['unexpected'] for i in first],first[:-1]+[['1','foo','CCC']]]:
   try:run(bad)
   except ValueError:continue
   raise AssertionError('accepted malformed table')
 print('PASS 309 forecast ranks and values, 136 selected identities, 20 skips, fallback, 4 malformed tables')
if __name__=='__main__':
 with threadpool_limits(limits=1):main()
