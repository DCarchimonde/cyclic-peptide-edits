"""B103. Reread exactly the same references with direction-averaged ring states."""
import argparse
from pathlib import Path
import json

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

import cluster_review as audit
import contrast_precision as prec
import coverage_challenge as split
import decision_compare as review
import heldout_design as study
import reference_stability as stress
import ring_context as ring
import ring_context_controls as controls
import source_swap
import support_design as base
import value_factorial as value

KERNELS = ('original','state_mix','undirected')
SCHED = ('greedy','exchange','random')
ARMS = [(k,s,d) for k in KERNELS for s in SCHED for d in ('raw','sign')]
CANDIDATE = ('undirected','exchange','sign')
PRIMARY = [('original',s,'raw') for s in SCHED[:2]]
OTHERS = [('original','exchange','sign'), ('state_mix','exchange','sign'),
          ('undirected','exchange','raw'), ('undirected','greedy','sign'),
          ('original','random','raw'), ('undirected','random','sign')]
STRESS = (0,1,2,4,8)


def label(arm):
    return '_'.join(arm)


def plan_folds(i,name,menus,ids,gram):
    orig = value.freeze(i,name,menus,ids,gram)
    layouts = study.layouts(i,name,menus,ids,[])
    bb = pd.factorize(menus.backbone_id,sort=True)[0]
    proto = pd.factorize(menus.protocol_id,sort=True)[0]
    eligible = np.unique(np.concatenate([pool for _,_,pool in layouts]))
    intact = np.stack([[o[m] for m in value.ORDERS[:2]] for _,_,o in orig])
    _, _, top = stress.deletions(i,bb,proto,eligible,intact)
    result = {0:orig}
    for n in STRESS[1:]:
        removed = np.isin(bb,top[:n])
        folds = []
        for tag,test,pool in layouts:
            clean = pool[~removed[pool]]
            choices = value.orders_for_fold(i,tag,menus,clean,gram)
            random = stress.random_plans(i,tag,pool,bb,removed[None,:],np.array([],int))[0]
            choices.update(dict(zip(value.STREAMS,random,strict=True)))
            # Entire menus and backbones are disjoint by the layout and identity filters.
            orders = np.stack(list(choices.values()))
            if not np.isin(orders,clean).all() or (np.diff(np.sort(bb[orders]),axis=1)==0).any():
                raise ArithmeticError('Ineligible donor')
            for tokens in ids[3:5]:
                a=menus.left.to_numpy()[orders]
                if any(len(set(tokens[np.r_[x,x+1]]))!=16 for x in a):
                    raise ArithmeticError('Duplicate reference')
            folds.append((tag,test,choices))
        result[n]=folds
    return result


def compare(name,i,menus,n,per,scores,diffs,curves):
    # per is parent x arm x prefix x endpoint. Reweight whole parents after averaging layouts.
    per=np.concatenate((per,per.mean(axis=2,keepdims=True)),axis=2)
    means=per.mean(axis=0)
    for a,arm in enumerate(ARMS):
        scores.append(dict(target=name,removed=n,policy=label(arm),kernel=arm[0],order=arm[1],
                           observation=arm[2], **dict(zip(review.ENDPOINTS,means[a,-1],strict=True))))
        if n in (0,8) and arm in [CANDIDATE,*PRIMARY,*OTHERS]:
            for k,cost in enumerate(review.GRID):
                curves.append(dict(target=name,removed=n,policy=label(arm),cost=cost,
                              **dict(zip(review.ENDPOINTS,means[a,k],strict=True))))
    groups = {key:review.weights(menus[key],i,j) for j,key in enumerate(review.CLUSTERS)}
    for ctrl in PRIMARY+OTHERS:
        a,b=ARMS.index(CANDIDATE),ARMS.index(ctrl)
        delta=per[:,a]-per[:,b]
        main=n==0 and ctrl in PRIMARY
        row=dict(target=name, removed=n, policy=label(CANDIDATE), control=label(ctrl),
                 primary=main,parents=len(menus),**dict(zip(review.ENDPOINTS,delta[:,-1].mean(axis=0),strict=True)))
        for key,(codes,counts,w) in groups.items():
            d=delta[:,-1,0]
            totals=np.bincount(codes,weights=d)
            draws=(w@totals)/(w@counts)
            prefix=key.split('_')[0]
            row[prefix+'_lo'], row[prefix+'_hi']=np.quantile(draws,[.025,.975])
            row[prefix+'_equal']=(totals/counts).mean()
            row[prefix+'_omit_max']=((d.sum()-totals)/(len(d)-counts)).max()
        row['support']=bool(row['regret'] < -audit.TOL and max(row['protocol_hi'],
                         row['protocol_equal'],row['backbone_equal']) < 0)
        diffs.append(row)


def main(out):
    out.mkdir(exist_ok=True,parents=True)
    if any(out.iterdir()) or len(value.STREAMS)!=32 or base.RIDGE!=.25 or audit.DRAWS!=5000:
        raise ValueError('Use a fresh directory and archived controls')
    path=base.ROOT/'reference_stability'/'omissions.csv'
    status=json.loads((path.parent/'status.json').read_bytes())
    if status['status']!='OK' or prec.hash_file(path)!=status['sha256'][path.name]:
        raise ValueError('B100 controls changed')
    ref=pd.read_csv(path)
    split.write(out/'plan.json',dict(candidate=label(CANDIDATE), controls=list(map(label,PRIMARY)),
        comparison='Integrated regret with all references available. Require four negative deltas below -1e-7, negative upper protocol limits and negative equal protocol and backbone effects.',
        sensitivity='Rerank both D-opt methods after removing the top 1, 2, 4, 8 by B100 prefix use. Preserve random streams and query membership.',
        development='Motivated by B99b symmetry, B100 deletion sensitivity and B102 ordinal decoding.',
        arms=list(map(label,ARMS)), inputs=base.ARCHIVE,budgets=review.GRID,seed=review.SEED,
        code_lf={Path(m.__file__).name:prec.hash_file(Path(m.__file__)) for m in
                   (value,ring,controls,stress,prec)},self_lf=prec.hash_file(Path(__file__))))
    data,_=base.frozen_inputs()
    ready,locks={},{}
    for i,(name,total) in enumerate(base.SOURCES.items()):
        f=data[data.source.eq(name)].reset_index(drop=True)
        menus=base.groups(f,total)
        x=f[source_swap.STRUCTURE]
        bank,_=ring.views(x)
        views,_,_=controls.designs(x,menus,i,bank)
        plans=plan_folds(i,name,menus,study.identities(f,menus),views['original'])
        locks[name]={str(k):value.digest(v) for k,v in plans.items()}
        ready[name]=(i,f,menus,{key:views[key] for key in KERNELS},plans)
        print('B103 locked',name,flush=True)
    split.write(out/'schedules.json',locks)
    scores,diffs,curves,replays=[],[],[],[]
    for name,(i,f,menus,views,plans) in ready.items():
        for n,folds in plans.items():
            if locks[name][str(n)]!=value.digest(folds):
                raise ValueError('Changed purchases')
            pack=[]
            for key in KERNELS:
                values,_=value.evaluate(menus,views[key],folds,f.variant_y.to_numpy(float))
                pack.append(values[:,:,:,:2].mean(axis=0).reshape(len(menus),6,8,3))
            per=np.concatenate(pack,axis=1)
            ref_n=ref[(ref.target==name) & (ref.scenario==('intact' if n==0 else 'high_use')) &
                      (ref['index']==n)]
            if len(ref_n)!=4:
                raise ValueError('B100 control mismatch')
            for row in ref_n.itertuples():
                for schedule,col in [(SCHED[value.METHODS.index(row.method)],'regret'),('random','random_regret')]:
                    key=('original',schedule,'sign' if row.decoder=='sign' else 'raw')
                    current=per[:,ARMS.index(key),:,0].mean()
                    expected=getattr(row,col)
                    replays.append(dict(target=name,removed=n,method=row.method,arm=label(key),
                        current=current,expected=expected,match=abs(expected-current)<1e-10))
            compare(name,i,menus,n,per,scores,diffs,curves)
            print(f'B103 {name} removed={n}',flush=True)
    # B100 repeats random results for both anchors. Count each distinct control once.
    replay=pd.DataFrame(replays)
    if not replay.match.all():
        raise ArithmeticError('B100 discrepancy')
    distinct=replay.drop_duplicates(['target','removed','arm']).drop(columns='method')
    if len(distinct)!=60 or len(diffs)!=80 or sum(r['primary'] for r in diffs)!=4:
        raise ArithmeticError('Incomplete readout')
    for file,rows in [('means',scores),('contrasts',diffs),('curves',curves),('replay',distinct)]:
        pd.DataFrame(rows).to_csv(out/(file+'.csv'),index=False,lineterminator='\n')
    passed=sum(r['support'] for r in diffs if r['primary'])
    split.write(out/'status.json',dict(status='OK',passed=passed,replays=len(distinct),
        sha256_lf={p.name:prec.hash_file(p) for p in sorted(out.iterdir())}))
    print(f'B103 replay=60/60 passed={passed}/4',flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',required=True,type=Path)
    p.add_argument('--threads',default=1,type=int)
    args=p.parse_args()
    if args.threads<1:
        p.error('threads must be positive')
    with threadpool_limits(limits=args.threads):
        main(args.out)
