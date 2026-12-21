"""Post hoc check only. Remove the single largest absolute forecast-to-outcome contribution, then spend 2G again on the remaining strict panel."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'common'))
from paths import *
sys.path.insert(0,str(E/'bridge'))
import planner,score
from threadpoolctl import threadpool_limits
with threadpool_limits(limits=1):
 b=E/'strict'
 d=load(b/'input/PappExtra.json')
 g=read(E/'m16/strict_results/groups.csv')
 i=int(max(g,key=lambda r:abs(float(r['allocated_F_O'])))['group'])-1
 assert i==101
 print('Strict ID',i+1,'corresponding inclusive ID',d['original_group'][i])
 y=score.new_y(b,d)
 rank=y[i];print('rank-order archived forward scores',np.sinh(rank))
 assert np.allclose(np.sinh(rank),[2.2,44.9,5.1,.9])
 d['targets'].pop(i);y.pop(i)
 plans,gate,actions=planner.new(d,load(B/'development/Papp.json'))
 sets=plans['new'][0]['sets'];G=len(sets);assert sum(map(len,sets))==2*G
 a=np.array([z.max()-z[s or [0]].max() for z,s in zip(y,sets)])
 p=np.array([z.max()-z[:2].max() for z in y])
 print('reindexed forecast draws, prespecified rule reapplied after this outcome-selected exclusion')
 print('G',G,'reads',2*G,'delta regret',float(np.mean(a-p)),'hits',int(sum(a==0)),int(sum(p==0)),'least',score.verify.gain(p/d['sigma'],a/d['sigma']))
