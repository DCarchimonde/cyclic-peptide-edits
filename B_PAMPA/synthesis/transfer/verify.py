"""End-to-end replay with withheld responses, checksum verification, fixed-panel scoring."""
import argparse, tempfile
import audit_transfer as audit
import pooled, score
import plan
from pathlib import Path
import json

def verify(cache,download):
 lock=json.loads(Path("LOCK.json").read_text())
 plan.RDLogger.DisableLog("rdApp.*")
 with tempfile.TemporaryDirectory(dir=cache) as tmp:
  dest=Path(tmp)
  for src in plan.FILES:
   rows=plan.load(src,cache,download)
   training,tests,_=plan.partition(src,rows)
   # Destroy every test response, including every second record, before rebuilding.
   for g in tests:
    for _,a,b in g:
     for i in (a,b):
      rows[i]={k:rows[i].get(k) for k in ['smiles','donotuse','source']}
   assert plan.partition(src,rows)[:2]==(training,tests)
   y=plan.np.array([plan.utility(src,rows[i]) for _,i in training])
   sigma,menus=plan.generate(training,y,tests)
   q=dest/(src+'.json')
   plan.save(q,menus)
   assert plan.checksum(q)==lock['sources'][src]['plan']==plan.checksum(Path('frozen')/q.name)
   print(src,len(menus),'masked plan agrees',flush=True)
  score.run(cache,dest,dest)
  pooled.run_all(cache,dest,dest)
  audit.run_audit(cache,dest,dest,download)
  ref=sorted(Path('results').glob('*'))
  assert len(ref)==9
  for path in ref:
   assert (dest/path.name).read_text()==path.read_text(),path.name
  print('Matched all',len(ref),'result files')
if __name__=='__main__':
 p=argparse.ArgumentParser()
 p.add_argument('--cache',type=Path,default=Path('cache'))
 p.add_argument('--download',action='store_true')
 a=p.parse_args()
 a.cache.mkdir(exist_ok=True,parents=True)
 verify(a.cache,a.download)
