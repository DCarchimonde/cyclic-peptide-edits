"""B119. Test matched-pair ties under changes to archive ID order."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
import design_benchmark as bench
import repeated_context as rc
from geometric_design import spectral_order

SEED=20261214119
R=128
K=8

def choose_order(e,bb,vol,score):
    j=e[np.lexsort((-np.round(score,12),np.round(vol,12)))]
    order=np.sort(np.unique(bb[j],return_index=True)[1])[:K]
    return j[order]

def schedule(t,modes):
    x=rc.gaps(t.frame)
    rng=np.random.default_rng([SEED,t.idx])
    priorities=rng.uniform(size=(len(t.menus),R))
    stages=[]
    for tag,test,p in t.layouts:
        bb,r,c,h,w,b,noise,f=rc.group(t,x,test,p)
        z,n=rc.support(f,bb)
        g=int(n.argmax())
        data={**tag,'pool':len(p),'backbones':len(np.unique(bb)),'max_support':int(n.max()),'matched_regime':int(n[g]>=K)}
        if n[g]<K:
            _,sel=spectral_order(r,b,bb)
            stages.append(p[sel])
        else:
            e=np.flatnonzero(z==g)
            v=np.diag(r)[e]
            data['closest_ties']=int((np.round(v,12)==np.round(v.min(),12)).sum())
            stages.append(np.stack([p[choose_order(e,bb,v,o)] for o in [np.zeros(len(e)),e,*priorities[p[e]].T]]))
        modes.append(data)
    return stages

def run(out,work,truth):
    out.mkdir(parents=True,exist_ok=False)
    bench.save(out/'settings.json',dict(development='B119 after B118. Uniform changes to stable tie priority for matches across layouts.',draws=R,seed=SEED,source=bench.digest(__file__)))
    records={k:[] for k in ('means','protocols','comparisons','replay')}
    modes=[]
    stages=[schedule(t,modes) for t,_ in work]
    keys=['stable','reverse']+[f'random{i}' for i in range(R)]
    for it,(t,identity) in enumerate(work):
        order=np.stack([np.broadcast_to(row,(len(keys),8)) for row in stages[it]])
        plans=bench.check(t,identity,{k:v for k,v in zip(keys,order.transpose(1,0,2),strict=True)})
        if np.all(order==order[:,0:1]):
            plans={k:plans[k] for k in (*bench.ANCHORS,'stable')}
        bench.summarise(t,plans,truth[it],'stable',records)
    for key,m in {**records,'eligibility':modes}.items():
        pd.DataFrame(m).to_csv(out/(key+'.csv'),index=False)
    a=pd.DataFrame(records['comparisons'])
    a=a[(a.kernel=='original')&(a.control=='exchange')]
    rand=a[a.method.str.startswith('random')]
    print(a[~a.method.str.startswith('random')][['target','method','delta_regret','protocol_hi','pass_rule']].to_string(index=False))
    print(rand[['delta_regret','protocol_hi']].describe(),rand.pass_rule.sum())

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,required=True)
    a=p.parse_args()
    run(a.out,*bench.tasks())
