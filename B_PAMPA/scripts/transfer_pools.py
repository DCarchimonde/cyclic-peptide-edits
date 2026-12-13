"""B112. Swap the reference source at the B108 32-backbone budget."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

import cluster_review as audit
import coverage_challenge as split
import cross_study as cross
import decision_compare as review
import heldout_design as study
import policy_history as history
import pool_size as pool
import query_design as query
import reference_stability as stress
import ring_context as ring
import ring_context_controls as controls
import source_swap
import support_design as base

PINS = {
    'pool_factorial/contrasts.csv':'41e2e9ea1158cc0420710c4cdf3cb531299d7ecfa5ea32aa94bdfcd3b22b93a4',
    'pool_factorial/means.csv':'8522915bf66633a6b5b143995151c13b5d5fbccbd191212f4a06b73499f5ffaa',
    'pool_factorial/draws.csv':'98e32ed8f93078502641dee2cdf997d12ec8d3431aea712618b99c5777ebb909',
    'query_heterogeneity/protocols.csv':'c39dd89da9fee14ff5fbe39668866b4a875fef3bc676ee5c1c9c9b2de2d5f33f',
    'cross_study/designs.json':'4148474f6cac75d38791d9ff2ccf17f6552f6c6b8e69e6f07a30e7f2cd39cb42',
}
N, R, K = 32, 16, 8
COSTS = review.GRID


def summary(d, n, w):
    total = d*n
    draws = (w@total)/(w@n)
    lo, hi = np.quantile(draws, [.025, .975])
    return dict(delta_regret=total.sum()/n.sum(), protocol_lo=lo, protocol_hi=hi,
                protocol_equal=d.mean(), lower_protocols=int((d < -audit.TOL).sum()),
                higher_protocols=int((d > audit.TOL).sum()))


def references(name, idx, menus, replay):
    def load(file):
        df = pd.read_csv(base.ROOT/file, float_precision='round_trip')
        return df[(df.target==name) & (df.available=='32')]
    p = load('query_heterogeneity/protocols.csv').set_index('protocol', verify_integrity=True)
    m = load('pool_factorial/means.csv')
    c = load('pool_factorial/contrasts.csv').set_index('effect', verify_integrity=True).loc['decoder_exchange']
    draws = load('pool_factorial/draws.csv').sort_values('draw').decoder_exchange.to_numpy()
    code, n, w = review.weights(menus.protocol_id, idx, 0)
    labels = pd.factorize(menus.protocol_id, sort=True)[1]
    p = p.loc[labels]
    if (not np.array_equal(n, p.parents) or len(draws)!=R or
            not np.allclose(p.mixture-p.original,p.delta,atol=1e-12,rtol=0)):
        raise ValueError('Changed query protocols')
    old = p[['original','mixture']].to_numpy()
    by_cost = p[[f'delta_at_{k}' for k in COSTS]].to_numpy()
    if not np.allclose(by_cost.mean(axis=1),p.delta,atol=1e-12,rtol=0):
        raise ValueError('Within-study budget mismatch')
    result = summary(old[:,1]-old[:,0],n,w)
    for key in ('delta_regret','protocol_lo','protocol_hi','protocol_equal'):
        replay.append(dict(target=name,metric=key,observed=result[key],expected=c[key]))
    baseline = np.stack([m[m.policy.eq(k) & ~m.integrated].set_index('budget').loc[list(COSTS)].regret
                         for k in ('original_exchange_raw','undirected_exchange_raw')],axis=1)
    for j,arm in enumerate(('original','mixture')):
        replay.append(dict(target=name,metric=arm,observed=np.average(old[:,j],weights=n),
                           expected=baseline[:,j].mean()))
    for j, cost in enumerate(COSTS):
        replay.append(dict(target=name,metric=f'delta_at_{cost}',observed=np.average(by_cost[:,j],weights=n),
                           expected=baseline[j,1]-baseline[j,0]))
    return labels, code, n, w, old, by_cost, baseline, draws


def freeze(idx,name,donor,records,g):
    m, ids, _, _ = records[donor]
    q, qids, _, _ = records[name]
    clean, _ = history.eligible((None,m,ids),(None,q,qids))
    available = np.flatnonzero(clean & m['size'].eq(2).to_numpy() & ids[2])
    bb = pd.factorize(m.backbone_id,sort=True)[0]
    choices = np.unique(bb[available])
    previous, = [r for r in json.loads((base.ROOT/'cross_study/designs.json').read_bytes())
                 if r['target']==name and r['donor']==donor]
    if len(choices)<N or len(available)!=previous['available'] or len(choices)!=previous['available_backbones']:
        raise ValueError('Different B109 pool')
    rows = m.left.to_numpy()[available]
    cov = query.contrast_kernel(g, rows, rows+1, rows, rows+1)
    h = g[:,rows]-g[:,rows+1]
    exchange = h[rows]-h[rows+1]
    layouts = study.layouts(idx,name,q,qids,[])
    selected = np.empty((100,R,K),int)
    digest = hashlib.sha256()
    for i,(tag,test,_) in enumerate(layouts):
        digest.update(np.array(test,dtype='u1').tobytes())
        for j in range(R):
            seed = [pool.SEED,0,idx,tag['rep'],tag['block'],j]
            active = np.random.default_rng(seed).permutation(choices)[:N]
            slots = np.flatnonzero(np.isin(bb[available],active))
            order = stress.determinant(slots,bb[available],(cov,exchange))[1]
            held = available[order]
            if (len(set(bb[held]))!=K or not np.isin(bb[held],active).all() or
                    not clean[held].all() or any(len(set(z[np.r_[rows[order],rows[order]+1]]))!=16
                                                for z in ids[3:5])):
                raise ValueError('Changed reference cost or eligibility')
            selected[i,j] = rows[order]
            digest.update(np.array(active,dtype='<i4').tobytes())
            digest.update(np.array(held,dtype='<i4').tobytes())
    return layouts,selected,dict(target=name,donor=donor,parents=len(q),protocols=q.protocol_id.nunique(),
        donor_menus=len(available),donor_backbones=len(choices),scheduled=len(layouts)*R,
        distinct_orders=len(np.unique(selected.reshape(-1,K),axis=0)),sha256=digest.hexdigest())


def score(m, layouts, chosen, views, y, query_offset, donor_offset):
    sizes=m['size'].to_numpy()
    reg=np.zeros((len(m),R,2,K))
    counts=np.zeros(len(m),int)
    for (_,test,_),orders in zip(layouts,chosen,strict=True):
        view=m[test].copy().reset_index(drop=True)
        view['left']=np.cumsum(sizes[test])-sizes[test]
        q=query_offset+np.flatnonzero(np.repeat(test,sizes))
        a=orders+donor_offset
        if np.intersect1d(q,np.r_[a.ravel(),(a+1).ravel()]).size:
            raise ValueError('Query was measured')
        d=y[a]-y[a+1]
        for k,g in enumerate(views):
            p=pool.forecasts(g,q,a,d)
            loss,_=base.outcomes(y[q],p.reshape(len(q),-1),view)
            reg[test,:,k]+=loss.reshape(len(view),R,K)
        counts[test]+=1
    if not np.all(counts==20) or not np.isfinite(reg).all():
        raise ValueError('Incomplete query coverage')
    return reg/20


def compare(name, donor, ref, reg, output):
    labels,code,n,w,old,by_cost,baseline,draws=ref
    current=reg.mean(axis=1)
    group=np.zeros((len(n),2,K))
    np.add.at(group,code,current)
    group/=n[:,None,None]
    now=group.mean(axis=2)
    within=old[:,1]-old[:,0]
    foreign=now[:,1]-now[:,0]
    effects=dict(within=within,cross=foreign,interaction=within-foreign,
                 source_original=old[:,0]-now[:,0],source_mixture=old[:,1]-now[:,1])
    if not np.allclose(effects['source_mixture']-effects['source_original'],effects['interaction'],
                       atol=1e-12,rtol=0):
        raise ArithmeticError('Interaction mismatch')
    tag=dict(target=name,donor=donor)
    for key,d in effects.items():
        output['contrasts'].append(dict(**tag,effect=key,parents=len(reg),protocols=len(n),**summary(d,n,w)))
    for i,protocol in enumerate(labels):
        output['protocols'].append(dict(**tag,protocol=protocol,parents=int(n[i]),
            within_original=old[i,0],within_mixture=old[i,1],cross_original=now[i,0],cross_mixture=now[i,1],
            **{k:v[i] for k,v in effects.items()}))
    means=current.mean(axis=0)
    for j,cost in enumerate((*COSTS,None)):
        a=baseline[j] if cost else baseline.mean(axis=0)
        b=means[:,j] if cost else means.mean(axis=1)
        d=by_cost[:,j]-(group[:,1,j]-group[:,0,j]) if cost else effects['interaction']
        output['budgets'].append(dict(**tag,budget=cost,integrated=cost is None,within_original=a[0],
            within_mixture=a[1],cross_original=b[0],cross_mixture=b[1],**summary(d,n,w)))
    bydraw=reg.mean(axis=(0,3))
    crossdraw=bydraw[:,1]-bydraw[:,0]
    if not np.isclose((draws-crossdraw).mean(),np.average(effects['interaction'],weights=n),
                      rtol=0,atol=1e-12):
        raise ArithmeticError('Inconsistent draw weighting')
    for j in range(R):
        output['draws'].append(dict(**tag,draw=j+1,within=draws[j],cross=crossdraw[j],
                                     interaction=draws[j]-crossdraw[j]))


def main(out, threads=1):
    out.mkdir(parents=True,exist_ok=True)
    if (threads<1 or any(out.iterdir()) or pool.REPEATS!=R or pool.K!=K or base.RIDGE!=.25 or
            pool.SEED!=20261214105 or audit.DRAWS!=5000 or review.SEED!=2026121357):
        raise ValueError('Use a fresh directory with the original B108 protocol')
    for file,digest in PINS.items():
        if cross.file_hash(base.ROOT/file)!=digest:
            raise ValueError('Restore '+file)
    split.write(out/'plan.json',dict(primary='(within mixture - original) - (cross mixture - original)',
        source='Within minus cross, holding each quantitative decoder fixed.',
        seed=pool.SEED,bootstrap_seed=review.SEED,bootstrap_draws=audit.DRAWS,draws=R,
        available=N,budgets=COSTS,inputs=base.ARCHIVE,references_lf=PINS,
        code_lf={p.name:cross.file_hash(p) for p in [Path(__file__),*(Path(x.__file__) for x in
                     (pool,stress,ring,controls,history,study,cross,review))]}))
    data,_=base.frozen_inputs()
    records,frames,prior,plans={},{},{},{}
    output={k:[] for k in ('replay','contrasts','budgets','protocols','draws')}
    with threadpool_limits(limits=threads):
        for i,(name,total) in enumerate(base.SOURCES.items()):
            f=data[data.source.eq(name)].reset_index(drop=True)
            m=base.groups(f,total)
            records[name]=m,study.identities(f,m),sum(map(len,frames.values())),len(f)
            frames[name]=f
            prior[name]=references(name,i,m,output['replay'])
        if len(output['replay'])!=28 or any(not abs(r['observed']-r['expected'])<1.e-10 for r in output['replay']):
            raise ArithmeticError('B108 replay failed')
        print('B112 B108 replay 28/28',flush=True)
        table=pd.concat(frames.values(),ignore_index=True)
        both=pd.concat([r[0] for r in records.values()],ignore_index=True)
        both['left']=both['size'].cumsum()-both['size']
        x=table[source_swap.STRUCTURE]
        bank,_=ring.views(x)
        kernels,_,_=controls.designs(x,both,0,bank)
        views=kernels['original'],kernels['undirected']
        del kernels,bank
        for i,name in enumerate(base.SOURCES):
            donor,=[k for k in base.SOURCES if k!=name]
            _,_,start,length=records[donor]
            jobs=freeze(i,name,donor,records,views[0][start:start+length,start:start+length])
            plans[name]=donor,jobs
            print('B112 locked',name,flush=True)
        split.write(out/'designs.json',[p[1][2] for p in plans.values()])
        for name,(donor,(layouts,orders,_)) in plans.items():
            m,_,offset,_=records[name]
            reg=score(m,layouts,orders,views,table.variant_y.to_numpy(float),offset,records[donor][2])
            compare(name,donor,prior[name],reg,output)
    if [len(v) for v in output.values()]!=[28,10,18,55,32]:
        raise ArithmeticError('Missing report rows')
    for key,rows in output.items():
        pd.DataFrame(rows).to_csv(out/(key+'.csv'),index=False,lineterminator='\n')
    split.write(out/'status.json',dict(status='OK',replay=28,orders=3200,
        sha256_lf={p.name:cross.file_hash(p) for p in sorted(out.iterdir())}))
    print('B112 TRANSFER_POOLS_OK',flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--threads',type=int,default=1)
    args=p.parse_args()
    main(args.out,args.threads)
