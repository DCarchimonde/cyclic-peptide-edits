from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'common'))
from paths import *
import design
def freeze():
 files=[E/q for q in ['PLAN17.md','ADDENDUM.md','common/paths.py','m15/prepare_new.py','m15/transfer_model.py','m15/rosters.csv','m15/partitions.csv','m15/transfer/final_roster.csv','m15/transfer/outcomes.json','m15/transfer/SCREEN.md','m17/design17.py']]
 for p in ['new/input','new/development','new/plans','m17/plans','m15/prior_transfer']:files+=list((E/p).glob('*.json'))
 assert len(files)==11+7+6+7+36+5
 rows=[]
 for b,k,d in all_input():
  a=load(E/'m17/plans'/(k+'.json'));q=load(b/'plans'/(k+'.json'))
  assert a['groups']==q['groups']==[g['ids'] for g in d['targets']]
  def diff(i,j):
   return sum(aa!=bb for aa,bb in zip(a['plans'][i][0]['sets'],q['plans'][j][0]['sets']))
  rows.append(dict(panel=k,groups=len(d['targets']),qPO_vs_Hit=diff('qPO','hit'),best_vs_mean=diff('best','mean'),best_prefix_vs_prefix=diff('best_prefix','prefix')))
  for plan in [a,q]:
   for v in plan['plans'].values():
    assert abs(sum(s['weight'] for s in v)-1)<1e-9
    for s in v:
     assert len(s['sets'])==len(a['groups']) and sum(map(len,s['sets']))==2*len(a['groups'])
     assert all(not inds or (min(inds)==0 and len(inds)>=2 and max(inds)<len(g) and len(set(inds))==len(inds)) for g,inds in zip(a['groups'],s['sets']))
 print('comparator identities',len(rows),sum(r['groups'] for r in rows),[r for r in rows if sum(list(r.values())[2:])])
 write(E/'m17/identity.csv',rows)
 payload=''.join(digest(f)+'  '+f.relative_to(E).as_posix()+'\n' for f in sorted(files)).encode()
 s=E/'DECISIONS_BEFORE_NEW_SCORES.sha256'
 if s.exists():assert s.read_bytes()==payload
 else:s.write_bytes(payload)
 print('Decisions lock',digest(s))
if __name__=='__main__':freeze()
