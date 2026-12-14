"""B121. Hold out each complete protocol once, preserving the B114e policy."""
import argparse
from dataclasses import replace
from hashlib import sha256
from pathlib import Path
import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits
import cluster_review as audit
import decision_compare as dc
import design_benchmark as bench
import geometric_design as geo
import heldout_design as held
import pool_size as pool
import query_design as query
import reference_stability as rs
import reliability_design as rd
import source_swap
import support_design as base

PIN='a82bad57b45d8435960a6bc708f3ca1f663acc22de2affca805de730a0ce7138'
METHODS=('greedy','exchange',rd.LOCAL,'pool_only')
PLAN=dict(primary=rd.LOCAL,controls=METHODS[:2],sensitivity=METHODS[3],decoder='original',
          layout='Hold out each protocol once. Remove shared backbones, endpoint IDs and endpoint graphs.',
          coefficient='Unlabeled full study in primary. Eligible binary reference pool only in sensitivity.',
          rule='Require delta below -1e-7 and upper protocol limit, equal protocol and equal backbone means all below zero for both studies and controls.',
          costs=dc.GRID,draws=audit.DRAWS,seed=dc.SEED,ridge=base.RIDGE,inputs=base.ARCHIVE)


def layouts(m,identity,name):
    graphs,ids,valid=identity[:3]
    bb=m.backbone_id.to_numpy()
    output=[]
    for protocol in sorted(m.protocol_id.unique()):
        test=m.protocol_id.eq(protocol).to_numpy()
        q=np.flatnonzero(test)
        qm=set.union(*(ids[k] for k in q))
        qg=set.union(*(graphs[k] for k in q))
        eligible=np.flatnonzero((~test)&m['size'].eq(2).to_numpy()&valid)
        avail=np.asarray([k for k in eligible if bb[k] not in set(bb[q]) and
                         qm.isdisjoint(ids[k]) and qg.isdisjoint(graphs[k])],int)
        if len(set(bb[avail]))<8 or test[avail].any():
            raise ValueError('Insufficient distinct backbones or held-out leakage')
        for tokens in (ids,graphs):
            if set.union(*(tokens[k] for k in q)) & set.union(*(tokens[k] for k in avail)):
                raise ValueError('Identity leakage')
        if set(bb[avail]) & set(bb[q]):
            raise ValueError('Backbone leakage')
        output.append((dict(target=name,protocol=protocol,parents=int(test.sum()),
                            eligible=len(avail),backbones=len(set(bb[avail]))),test,avail))
    if not np.all(np.sum([test for _,test,_ in output],axis=0)==1):
        raise ValueError('Query cover changed')
    return output


def coefficient(state,features,left):
    # With one contrast per menu and equal weights the common factor cancels.
    x=features[left]-features[left+1]
    h=x@x.T
    s=query.contrast_kernel(state,left,left+1,left,left+1)/len(left)
    t=float(np.clip(np.sum(h*s)**2/max(1.e-30,np.sum(h*h)*np.sum(s*s)),0.,1.))
    eps=rd.LOCAL_PLAN['relative_eigenvalue_tol']
    val,z=np.linalg.eigh(s)
    top=z[:,val>=val.max()*(1.-eps)]
    proj=x@np.linalg.pinv(x,rcond=np.sqrt(eps))
    d=np.sum((proj@top)**2)/top.shape[1] if val.max()>1.e-12 else 0.
    return rd.angular(t,float(np.clip(d,0.,1.)))


def freeze(task,identity,registries):
    m=task.menus
    lo=layouts(m,identity,task.name)
    t=replace(task,frame=task.frame[source_swap.STRUCTURE].copy(),layouts=lo,anchors={})
    features,weights=rd.local_alignment(t)
    a=weights['leading']
    binary=np.flatnonzero(m['size'].eq(2))
    starts=m.left.to_numpy()
    left=starts[binary]
    bb=pd.factorize(m.backbone_id,sort=True)[0]
    g=t.gram
    state=2*t.mix-g
    k=np.zeros((len(m),len(m)))
    h=k.copy()
    k[np.ix_(binary,binary)]=query.contrast_kernel(g,left,left+1,left,left+1)
    x=g[:,left]-g[:,left+1]
    h[np.ix_(binary,binary)]=x[left]-x[left+1]
    orders=[]
    for (tag,test,p),(r,pos,matched,check,backbones) in zip(lo,rd.gate_basis(t,features),strict=True):
        if not np.array_equal(check,p):
            raise ValueError('Mismatched candidate sets')
        alt=coefficient(state,features,starts[p])
        initial=rs.determinant(p,bb,(k,h))
        chosen=[p[rd.interpolated_order(r,pos,matched,backbones,w)[1]] for w in (a,alt)]
        matrix=np.vstack([initial,*chosen])
        mapping=dict(zip(METHODS,matrix,strict=True))
        held._checked_orders(m,test,p,mapping,identity,tag)
        registries.append(dict(**tag,full_coefficient=a,pool_coefficient=alt,
             **{key:sha256(row.astype('<i4').tobytes()).hexdigest() for key,row in mapping.items()}))
        orders.append(matrix)
    return t,np.stack(orders)


def score(task,orders,truth):
    m=task.menus
    starts=m.left.to_numpy()
    sizes=m['size'].to_numpy()
    result=np.full((len(m),len(METHODS),8,3),np.nan)
    largest=0.
    for (_,test,_),rows in zip(task.layouts,orders,strict=True):
        q=np.flatnonzero(np.repeat(test,sizes))
        view=m.loc[test].reset_index(drop=True).copy()
        view['left']=np.cumsum(sizes[test])-sizes[test]
        a=starts[rows]
        if np.intersect1d(q,np.r_[a.ravel(),(a+1).ravel()]).size:
            raise ValueError('Purchased a query')
        d=truth[a]-truth[a+1]
        pred=pool.forecasts(task.gram,q,a,d)
        for j,row in enumerate(a):
            for n in range(1,9):
                l=row[:n]
                direct=base.adjust(task.gram,np.zeros((len(task.gram),1)),q,l,l+1,d[j,:n])[:,0]
                largest=max(largest,float(np.max(abs(pred[:,j,n-1]-direct))))
        loss,hit=base.outcomes(truth[q],pred.reshape(len(q),-1),view)
        result[test]=np.stack([loss,hit,loss>=audit.LARGE],axis=-1).reshape(len(view),len(METHODS),8,3)
    if not np.isfinite(result).all() or largest>1.e-10:
        raise ValueError('Unscored parent or changed decoder')
    return result,largest


def summarize(task,values,reports):
    m=task.menus
    groups={k:dc.weights(m[k],task.idx,i) for i,k in enumerate(dc.CLUSTERS)}
    for j,method in enumerate(METHODS):
        for n,cost in enumerate((*dc.GRID,0)):
            z=values[:,j,n] if cost else values[:,j].mean(axis=1)
            reports['means'].append(dict(target=task.name,method=method,cost=cost,
                                         **dict(zip(dc.ENDPOINTS,z.mean(0)))))
        if j<2:
            continue
        for h,control in enumerate(METHODS[:2]):
            diff=(values[:,j]-values[:,h]).mean(axis=1)
            tag=dict(target=task.name,method=method,control=control)
            rec=dict(**tag,parents=len(m),primary=j==2,
                     **{'delta_'+k:y for k,y in zip(dc.ENDPOINTS,diff.mean(axis=0))})
            for key,(code,count,w) in groups.items():
                totals=np.bincount(code,weights=diff[:,0])
                by=totals/count
                prefix=key.split('_')[0]
                draws=(w@totals)/(w@count)
                rec[prefix+'_lo'],rec[prefix+'_hi']=np.quantile(draws,[.025,.975])
                rec[prefix+'_equal']=by.mean()
                rec[prefix+'_lower']=int(np.sum(by< -audit.TOL))
                rec[prefix+'_leave_max']=np.max((totals.sum()-totals)/(count.sum()-count))
                if prefix=='protocol':
                    labels=pd.factorize(m[key],sort=True)[1]
                    reports['protocols'].extend(dict(**tag,protocol=label,parents=int(n),delta=v)
                        for label,n,v in zip(labels,count,by,strict=True))
            rec['pass_rule']=bool(rec['delta_regret']< -audit.TOL and
                                  max(rec['protocol_hi'],rec['protocol_equal'],rec['backbone_equal'])<0)
            reports['comparisons'].append(rec)


def main(out):
    out.mkdir(parents=True,exist_ok=True)
    if any(out.iterdir()) or bench.digest(rd.__file__)!=PIN or audit.DRAWS!=5000 or base.RIDGE!=.25:
        raise ValueError('Require unmodified selector, benchmark and a fresh directory')
    bench.save(out/'plan.json',dict(PLAN,code={Path(p).name:bench.digest(p) for p in
        (__file__,rd.__file__,geo.__file__,bench.__file__,held.__file__,rs.__file__,pool.__file__)}))
    work,truth=bench.tasks()
    registry=[]
    frozen=[freeze(t,ids,registry) for t,ids in work]
    if len(registry)!=55 or sum(r['parents'] for r in registry)!=1094:
        raise ValueError('Unexpected query coverage')
    path=out/'schedules.csv'
    pd.DataFrame(registry).to_csv(path,index=False,lineterminator='\n')
    lock=bench.digest(path)
    reports={k:[] for k in ('means','comparisons','protocols')}
    errors=[]
    for (t,plans),y in zip(frozen,truth,strict=True):
        values,err=score(t,plans,y)
        errors.append(err)
        summarize(t,values,reports)
    if bench.digest(path)!=lock or len(reports['protocols'])!=220:
        raise ValueError('Changed schedules or missing comparison')
    for k,v in reports.items():
        pd.DataFrame(v).to_csv(out/(k+'.csv'),index=False,lineterminator='\n')
    cmp=pd.DataFrame(reports['comparisons'])
    state=dict(status='OK',folds=len(registry),primary_passed=int(cmp[cmp.primary].pass_rule.sum()),
               sensitivity_passed=int(cmp[~cmp.primary].pass_rule.sum()),required=4,direct_checks=55*4*8,
               max_error=max(errors),sha256_lf={p.name:bench.digest(p) for p in sorted(out.iterdir())})
    bench.save(out/'status.json',state)
    print(cmp[['target','method','control','delta_regret','protocol_lo','protocol_hi','pass_rule']].to_string(index=False))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out',type=Path,required=True)
    args=parser.parse_args()
    with threadpool_limits(limits=1):
        main(args.out)
