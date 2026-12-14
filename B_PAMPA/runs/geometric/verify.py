"""Replay all B115 schedules with the final module and no label-bearing task columns."""
from dataclasses import replace
from pathlib import Path
from hashlib import sha256
import json
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts'))
import geometric_design as g
import design_benchmark as bench
import query_design as query
from threadpoolctl import threadpool_limits

def orientation(task):
    """Structural invariance of the B115 signed exchange fallback."""
    bb = task.menus.backbone_id.to_numpy()
    start = task.menus.left.to_numpy()
    state = 2*task.mix-task.gram
    counts = np.zeros(3,dtype=int)
    for i,(_,test,pool) in enumerate(task.layouts):
        u,v,w = query.query_contrasts(task.menus,test)
        r,c,_ = g.geometry(task.gram,start[pool],u,v)
        _,h,_ = g.geometry(state,start[pool],u,v)
        rng = np.random.default_rng([115,task.idx,i])
        q = rng.permutation(len(u))
        t = rng.choice([-1,1],len(u))[:,None]
        s = rng.choice([-1,1],len(pool))
        b = c.T @ (h*w[:,None])
        b = (b+b.T)/2
        old = g.spectral_order(r,b,bb[pool])[1]
        c2,h2 = t*c[q]*s,t*h[q]*s
        b2 = c2.T @ (h2*w[q,None])
        b2 = (b2+b2.T)/2
        np.testing.assert_allclose(b2,s[:,None]*b*s,rtol=0,atol=1.e-12)
        new = g.spectral_order(s[:,None]*r*s,b2,bb[pool])[1]
        np.testing.assert_array_equal(old,new)
        counts += [1,len(pool),len(u)]
    return counts.tolist()


def run():
    folder=ROOT/'results/geometric_design'
    work,truth=bench.tasks()
    rows=[]
    stages=['projection','spectral','residual','anchor','shrink','preserve']
    for stage in stages:
        print('Checking',stage,flush=True)
        dest=folder/stage
        recorded=json.loads((dest/'status.json').read_bytes())
        for file,d in recorded['sha256_lf'].items():
            assert bench.digest(dest/file)==d
        locked=json.loads((dest/'schedules.json').read_bytes())
        fixed=json.loads((dest/'plan.json').read_bytes())
        desc,build,primary=g.STAGES[stage]
        assert json.loads(json.dumps(desc))==fixed['description']
        assert not desc['use_donor']
        assert fixed['code_lf']['design_benchmark.py']==bench.digest(bench.__file__)
        plans=[]
        for (task,ids) in work:
            trial=replace(task,other=None,y=None,frame=pd.DataFrame())
            orders=bench.check(task,ids,build(trial))
            for method,order in orders.items():
                assert sha256(order.astype('<i4').tobytes()).hexdigest()==locked[task.name][method]
            plans.append(orders)
        records={k:[] for k in ('means','comparisons','protocols','replay')}
        for i,(task,_) in enumerate(work):
            bench.summarise(task,plans[i],truth[i],primary,records)
        for key,items in records.items():
            data=pd.DataFrame(items).to_csv(index=False,lineterminator='\n').encode('utf8')
            assert sha256(data).hexdigest()==recorded['sha256_lf'][key+'.csv']
        rows.append(dict(stage=stage,methods=len(orders)-2,studies=len(plans),schedules=sum(100*len(a) for a in plans),
                         historical_module=fixed['code_lf']['geometric_design.py'],replayed_module=bench.digest(g.__file__),
                         schedules_identical=True,all_csv_identical=True))
        print('Replayed',stage,flush=True)
    for task,_ in work:
        print('Verified reorientation',task.name,orientation(task),flush=True)
    check=folder/'verification.csv'
    if check.exists():
        assert check.read_text()==pd.DataFrame(rows).to_csv(index=False,lineterminator='\n')
    else:
        pd.DataFrame(rows).to_csv(check,index=False,lineterminator='\n')
    print(pd.DataFrame(rows).to_string(index=False))
if __name__=='__main__':
    with threadpool_limits(limits=1):
        run()
