"""Choose minimum-average-variance direct panels over the pooled inventory."""
import argparse,sys,json
from itertools import product
from pathlib import Path
import numpy as np
from threadpoolctl import threadpool_limits
sys.path.insert(0,str(Path(__file__).resolve().parent))
from hedge import R,D
def build(out):
    f,C=R.load()
    dp={0:(0,())}
    check={}
    for g in R.folds(f,C,'drop_mixed','NH'):
        best={}
        scores=[]
        for parts in product(*(D.subsets(part) for part in g.parts)):
            paid=tuple(sorted(i for q in parts for i in q))
            info=D.design(g,paid)
            score=int(round(info['V']*1e12))
            scores.append(score)
            k=len(paid)
            best[k]=min(best.get(k,(10**20,())),(score,paid))
        check[g.team]=len(scores)
        nxt={}
        for count,(a,path) in dp.items():
            for k,(b,paid) in best.items():
                key=count+k
                option=(a+b,path+((g.team,paid),))
                nxt[key]=min(nxt.get(key,(10**20,())),option)
        dp=nxt
    schedules=[]
    for b in range(43):
        val,n,path=min((v,k,path) for k,(v,path) in dp.items() if k<=b)
        schedules.append(dict(budget=b,spent=n,total_score=val,by_team=dict(path)))
    assert schedules[-1]['spent']==42 and schedules[-1]['total_score']==0
    print('Counts',check)
    out.parent.mkdir(parents=True,exist_ok=True)
    out.write_text(json.dumps(dict(team_panels=check,plans=schedules),indent=2)+chr(10))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--out',type=Path,required=True)
    with threadpool_limits(1):
        build(p.parse_args().out)
