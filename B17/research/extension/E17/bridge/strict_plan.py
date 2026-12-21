"""Metadata amendment after inclusive design lock and before any new policy scores.
Exclude the one ambiguous transport direction and two 'intrinsic' groups.
Restore the indexing convention by numbering the remaining groups from one.
"""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'common'))
from paths import *
sys.path.insert(0,str(E/'m17'))
import planner,design,design17
from threadpoolctl import threadpool_limits
def main():
 D=E/'strict';d=load(N/'input/PappExtra.json')
 orig=read(E/'m15/transfer/final_roster.csv')
 bad={int(v['group']) for v in orig if v['assay']=='CHEMBL3404760' or v['document']=='CHEMBL5120828'}
 assert bad=={26,75,76}
 indices=[i for i in range(121) if i+1 not in bad]
 for k in ['blocks','targets']:d[k]=[d[k][i] for i in indices]
 d['original_group']=[i+1 for i in indices]
 rows=[{**r,'original_group':r['group'],'group':d['original_group'].index(int(r['group']))+1} for r in orig if int(r['group']) not in bad]
 print('strict',len(indices),len(rows),len(set(d['blocks'])),flush=True)
 write(D/'final_roster.csv',rows)
 d['source_sha']=digest(D/'final_roster.csv')
 dump(D/'input/PappExtra.json',d)
 plans,gate,act=planner.new(d,load(B/'development/Papp.json'))
 prev=design.design(d)
 for name in ['whole','two','hit','mean','robust']:
  if name in prev['policies']:plans[name]=prev['policies'][name]
 obj=dict(id=d['id'],donor='Papp',plans=plans,gate=gate,actions=act,groups=prev['groups'],scale=d['sigma'])
 dump(D/'plans/PappExtra.json',obj)
 x=design17.make(d);dump(D/'acquisitions.json',x)
 for v in [obj,x]:
  assert all(sum(map(len,t['sets']))==236 for s in v['plans'].values() for t in s)
 assert x['plans']['qPO']==plans['hit'] and x['plans']['best']==plans['mean']
 paths=[D/f for f in ['input/PappExtra.json','plans/PappExtra.json','final_roster.csv','acquisitions.json']]+[Path(__file__).resolve()]
 data=''.join(digest(f)+'  '+f.relative_to(E).as_posix()+'\n' for f in paths).encode()
 lf=E/'STRICT_BEFORE_NEW_SCORES.sha256'
 if lf.exists():assert data==lf.read_bytes()
 else:lf.write_bytes(data)
 print(digest(lf))
if __name__=='__main__':
 with threadpool_limits(limits=1):main()
