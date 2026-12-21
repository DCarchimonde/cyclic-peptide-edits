"""Allocate exactly two reads per group on average. No labels, downloads or pickled objects.
Example: python -B allocate.py examples/candidates.csv --out try01
Input case: A-to-B Caco-2 Papp. Larger is preferred. One assay and scaffold per group.
"""
from pathlib import Path
import csv,json,sys,argparse
import numpy as np
from threadpoolctl import threadpool_limits
D=Path(__file__).resolve().parent
sys.path.insert(0,str(D/'src'))
import planner as pl
import prepare as f
def require(test,msg):
 if not test:raise ValueError(msg)
def allocate(file):
 model=pl.load(D/'model/Papp.json')
 train=pl.load(D/'bench/development/Papp.json')
 fitted=set(model['fitted_keys']);known=set(model['fitted_cores'])
 groups={};used=set();seen=set()
 with Path(file).open(encoding='utf-8-sig',newline='') as src:
  reader=csv.DictReader(src)
  require(sorted(reader.fieldnames or [])==['candidate','group','smiles'],'Expected exactly group,candidate,smiles.')
  for line,r in enumerate(reader,2):
   require(None not in r and all(x and x.strip() for x in r.values()),f'Incomplete row {line}')
   g,c,s=(r[k].strip() for k in ('group','candidate','smiles'))
   key,core=f.structure(s)
   require(key and core,f'Invalid, disconnected or empty scaffold at row {line}')
   require(key not in seen and c not in used,f'Duplicate candidate or canonical connectivity at row {line}')
   used.add(c);seen.add(key)
   groups.setdefault(g,[]).append((key,c,core))
 require(groups,'No groups')
 targets=[];flags=[];cores=set()
 for g,rows in groups.items():
  require(3<=len(rows)<=8,f'{g}: require 3 to 8 candidates.')
  require(len({r[2] for r in rows})==1,f'{g}: inconsistent typed Murcko scaffolds.')
  core=rows[0][2]
  require(core not in cores,f'{g}: the same scaffold occurs in two groups.');cores.add(core)
  rows.sort(key=lambda v:f.digest(v[0]))
  keys=[r[0] for r in rows]
  mu=f.matrix(keys)@np.array(model['coef'])+model['intercept']
  order=np.argsort(-mu,kind='stable');K=f.kernel(keys)
  targets.append(dict(ids=[rows[j][1] for j in order],mu=mu[order].tolist(),K=K[np.ix_(order,order)].tolist()))
  flags.append(['seen_compound' if f.digest(keys[j]) in fitted else 'seen_scaffold' if f.digest(core) in known else 'unseen' for j in order])
 d=dict(targets=targets,sigma=model['sigma'])
 plans,gate,tab=pl.new(d,train)
 sets=plans['new'][0]['sets'];spend=sum(map(len,sets));assert spend==2*len(groups)
 rec=[]
 for i,(g,t,cur) in enumerate(zip(groups,targets,sets)):
  for j,c in enumerate(t['ids']):
   rec.append(dict(group=g,candidate=c,predicted_rank=j+1,forecast_asinh=t['mu'][j],read=int(j in cur),default_if_skipped=int(not cur and j==0),group_reads=len(cur),development_overlap=flags[i][j]))
 meta=dict(groups=len(groups),candidates=len(rec),reads=spend,skips=sum(not c for c in sets),accepted=gate['new']['accepted'],weighted_forecast_minimum=gate['stress']['minimum'],returned_forecast_minimum=gate['new']['returned_minimum'],overlapping_rows=sum(v['development_overlap']!='unseen' for v in rec))
 return rec,meta,tab
def main():
 ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('file',type=Path);ap.add_argument('--out',type=Path,required=True)
 a=ap.parse_args()
 with threadpool_limits(limits=1):rec,meta,tab=allocate(a.file)
 a.out.mkdir(exist_ok=False,parents=True)
 with (a.out/'schedule.csv').open('w',encoding='utf-8-sig',newline='') as fp:
  writer=csv.DictWriter(fp,list(rec[0]),lineterminator='\n');writer.writeheader();writer.writerows(rec)
 (a.out/'summary.json').write_text(json.dumps(meta,indent=2)+'\n',encoding='utf8')
 (a.out/'action_prices.json').write_text(json.dumps(tab,indent=2)+'\n',encoding='utf8')
 print(json.dumps(meta))
if __name__=='__main__':main()
