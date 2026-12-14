"""Plan purchases from structural forecasts and optional external-to-menu singletons."""
import argparse
from collections import defaultdict
import csv
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.linalg import solve
from scipy.special import ndtri
from scipy.stats import qmc
from threadpoolctl import threadpool_limits
import budget_joint as bj
from direct_guarantee import plan_menu
import formula_decision as fd
from macro_inventory import fetch, ROOT

DEST=ROOT/'results/closure/macro'
SEED=20261214
CAPS=(69,172,173,346,519,693)
OBJECTIVES=('integrated','bound','independent','coverage','exposure')
SCALE=10**10

def digest(file):
    return sha256(file.read_bytes().replace(b'\r\n',b'\n')).hexdigest()

def get_singles(csv_path, ids):
    wanted=set(ids)
    scores={}
    with csv_path.open(encoding='utf-8-sig',newline='') as f:
        for n,row in enumerate(csv.DictReader(f),1):
            name='a%04d'%n
            if name in wanted:
                scores[name]=float(row['logPeff'])
    assert len(scores)==len(ids)==506
    y=np.array([scores[k] for k in ids])
    assert np.isfinite(y).all()
    return y

def forecasts(q,d,csvfile):
    mu,K=fd.train(q)
    yield 'historical',mu,K
    z=get_singles(csvfile,d.pair_id)
    gram=fd.kernel(pd.concat([d.variant_smiles,q.variant_smiles],ignore_index=True))
    n=len(d)
    np.testing.assert_allclose(K,gram[n:,n:],rtol=0,atol=1e-12)
    a=solve(gram[:n,:n]+.125*np.eye(n),z-z.mean(),assume_a='pos')
    yield 'singletons',z.mean()+gram[n:,:n]@a,K

def menu_options(mu, cov, seed):
    n=len(mu)
    p=bj.probs(mu)
    ci=np.eye(n)
    gr=np.arange(n)
    models=[cov,ci]
    gains=[plan_menu(gr,c,mu,.4,0.) for c in models]
    samples=None
    if n>2:
        z=ndtri(qmc.Sobol(n,scramble=True,seed=seed).random_base2(12))
        z=np.r_[z,-z]
        assert np.isfinite(z).all()
        samples=[np.ascontiguousarray((mu+.4*z@np.linalg.cholesky(c).T).T) for c in models]
    options={k:{0:(0,())} for k in OBJECTIVES}
    for size in range(2,n+1):
        for subset in combinations(range(n),size):
            ix=np.array(subset)
            w=p[ix]
            mass=float(w.sum())
            if mass<=0 and size!=n:
                continue
            vals=[]
            for u,g in enumerate(gains):
                bound=float(w@g[np.ix_(ix,ix)].max(axis=1))
                if size==2:
                    est=bound
                else:
                    peak=samples[u][ix].max(axis=0).mean()
                    est=mass*peak-w@mu[ix]
                vals.append(max(est,bound))
                if u==0:vals.append(bound)
            vals.extend((float(size==n),mass))
            for k,v in zip(OBJECTIVES,vals,strict=True):
                score=round(float(v)*SCALE)
                if score>options[k].get(size,(-1,None))[0]:
                    options[k][size]=(score,subset)
    return options

def optimize(blocks,groups,method):
    # Tie order is the first one visited, considering zero cost before all paid moves.
    n=sum(map(len,groups))
    value=np.full(n+1,-1,dtype=np.int64)
    value[0]=0
    trace=[]
    for c in blocks:
        nxt=value.copy()
        take=np.zeros(n+1,dtype=np.int16)
        for cost,(reward,subset) in c[method].items():
            if cost==0:continue
            mask=(value[:-cost]>=0)&(value[:-cost]+reward>nxt[cost:])
            nxt[cost:][mask]=(value[:-cost]+reward)[mask]
            take[cost:][mask]=cost
        value=nxt
        trace.append(take)
    for cap in CAPS:
        remain=int(np.argmax(value[:cap+1]))
        spent=remain
        bought=[]
        check=0
        for j in reversed(range(len(groups))):
            cost=int(trace[j][remain])
            amount,chosen=blocks[j][method][cost]
            bought.extend(groups[j][list(chosen)])
            remain-=cost
            check+=amount
        assert remain==0 and spent==len(set(bought))==len(bought) and value[spent]==check
        yield cap,sorted(bought),check

def pair_orders(groups,mu):
    pairs=[]; extras=[]
    for h,g in enumerate(groups):
        a=g[np.argsort(-mu[g],kind='stable')]
        pairs.append((mu[a[0]]-mu[a[1]],h,tuple(a[:2])))
        extras.extend((mu[a[0]]-mu[i],h,i) for i in a[2:])
    pairs=sorted(pairs)
    extras=sorted(extras)
    for cap in CAPS:
        b=[i for _,_,q in pairs[:cap//2] for i in q]
        if cap>2*len(groups):
            b.extend(i for _,_,i in extras[:cap-2*len(groups)])
        yield cap,sorted(b),0

def variants(groups,p):
    """Seeded random orderings for ties in coverage and exposure, primary cap only."""
    rng=np.random.default_rng(SEED)
    for draw in range(256):
        idx=rng.permutation(len(groups))
        a=[]
        for j in sorted(idx,key=lambda k:len(groups[k])):
            if len(a)+len(groups[j])>173:break
            a.extend(groups[j])
        # Randomize traversal of equally weighted entries, solving exposure exactly.
        shuffled=[rng.permutation(groups[i]) for i in idx]
        data=[]
        for m in shuffled:
            w=np.argsort(-p[m],kind='stable')
            opts={0:(0,())}
            for k in range(2,len(m)+1):
                opts[k]=(round(float(p[m[w[:k]]].sum())*SCALE),tuple(w[:k]))
            data.append({'exposure':opts})
        b,score=next((b,v) for cap,b,v in optimize(data,shuffled,'exposure') if cap==173)
        yield draw,sorted(a),b,score

def build(args):
    info=json.loads((DEST/'inventory.json').read_text())
    raw=args.inputs
    for name in ['metadata','singles']:
        assert digest(raw/(name+'.csv'))==info[name]
    q=pd.read_csv(raw/'metadata.csv')
    d=pd.read_csv(raw/'singles.csv')
    assert set(q.pair_id).isdisjoint(d.pair_id) and set(q.group_id).isdisjoint(d.group_id)
    fetch(args.csv,False)
    groups=[g.index.to_numpy() for _,g in q.groupby('group_id',sort=False)]
    assert len(groups)==239 and len(q)==693
    out=args.out
    out.mkdir(exist_ok=True,parents=True)
    rows=[];permrows=[]
    manifest=q[['pair_id','group_id']].copy()
    for fit,mu,K in forecasts(q,d,args.csv):
        print('Allocating',fit,flush=True)
        manifest[fit]=mu
        prob=np.zeros(len(q))
        blocks=[]
        for j,g in enumerate(groups):
            prob[g]=bj.probs(mu[g])
            C=.75*K[np.ix_(g,g)]+.25*np.eye(len(g))
            blocks.append(menu_options(mu[g],C,SEED+j))
        manifest[fit+'_p']=prob
        def pack(ids):
            return ' '.join(q.pair_id.iloc[ids])
        obj={}
        for name in (*OBJECTIVES,'margin'):
            plans=pair_orders(groups,mu) if name=='margin' else optimize(blocks,groups,name)
            for cap,idx,v in plans:
                assert len(idx)<=cap
                rows.append((fit,cap,name,len(idx),v,pack(idx)))
                obj[cap,name]=v
        for draw,a,b,val in variants(groups,prob):
            assert len(a)//2*SCALE==obj[173,'coverage'] and obj[173,'exposure']==val
            # No unreported random choices. One row uses two bitsets in the query order.
            def bits(idx):
                z=np.zeros(len(q),dtype=np.uint8);z[idx]=1
                return np.packbits(z).tobytes().hex()
            permrows.append((fit,draw,bits(a),bits(b)))
        print(fit,'fixed',flush=True)
    manifest.to_csv(out/'prior.csv',index=False,float_format='%.16g')
    pd.DataFrame(rows,columns=['fit','cap','method','spend','objective_units','bought']).to_csv(out/'plans.csv',index=False)
    pd.DataFrame(permrows,columns=['fit','permutation','coverage','exposure']).to_csv(out/'ties.csv',index=False)
    lock={'protocol':digest(DEST.parent/'MACRO_PROTOCOL.md'),'source':info['source_sha256'],
          'assets':{file:digest(out/file) for file in ['prior.csv','plans.csv','ties.csv']},
          'code':{f:digest(ROOT/'scripts'/f) for f in ['macro_inventory.py','macro_plans.py','direct_guarantee.py','formula_decision.py']},
          'panels':len(rows),'tie_panels':2*len(permrows),'caps':CAPS}
    (out/'lock.json').write_text(json.dumps(lock,sort_keys=True,indent=2)+'\n')

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--csv',type=Path,default=ROOT/'cache/jm1c02090_si_001.csv')
    parser.add_argument('--inputs',type=Path,required=True)
    parser.add_argument('--out',type=Path,required=True)
    if not __debug__:raise RuntimeError('Enable assertions.')
    with threadpool_limits(1):
        build(parser.parse_args())
