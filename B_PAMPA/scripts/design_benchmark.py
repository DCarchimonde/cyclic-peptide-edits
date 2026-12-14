"""B113. Paired full-library test for purchase schedules, with a fixed decoder."""
from dataclasses import dataclass, replace
from hashlib import sha256
from pathlib import Path
import json
import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

import decision_compare as dc
import cluster_review as cr
import heldout_design as held
import pool_size as pool
import reference_stability as rs
import query_design as qd
import support_design as base
import source_swap as ss

ANCHORS=('greedy','exchange')
KERNELS=('original','undirected')
FIELDS=ss.STRUCTURE+list(base.PRIORS[1:])


@dataclass
class Task:
    idx:int
    name:str
    frame:pd.DataFrame
    menus:pd.DataFrame
    layouts:list
    gram:np.ndarray
    mix:np.ndarray
    anchors:dict
    other:object=None
    y:object=None


def digest(file):
    return sha256(Path(file).read_bytes().replace(b'\r\n',b'\n')).hexdigest()


def save(file,record):
    Path(file).write_text(json.dumps(record,indent=2,ensure_ascii=False,allow_nan=False)+'\n',encoding='utf-8')


def prepare(i,name,frame):
    menus,ids,layouts,(mix,gram)=pool.prepare(i,name,frame)
    left=menus.left.to_numpy()
    possible=np.unique(np.concatenate([e[2] for e in layouts]))
    a=left[possible]
    b=pd.factorize(menus.backbone_id,sort=True)[0]
    g=np.zeros((len(menus),)*2)
    h=np.zeros_like(g)
    u=gram[:,a]-gram[:,a+1]
    g[np.ix_(possible,possible)]=qd.contrast_kernel(gram,a,a+1,a,a+1)
    h[np.ix_(possible,possible)]=u[a]-u[a+1]
    orders=np.stack([rs.determinant(p,b,(g,h)) for _,_,p in layouts])
    anchors={k:orders[:,j,:].copy() for j,k in enumerate(ANCHORS)}
    for mat in (gram,mix,*anchors.values()):mat.flags.writeable=False
    return Task(i,name,frame[FIELDS].copy(),menus,layouts,gram,mix,anchors),ids


def tasks():
    data,_=base.frozen_inputs()
    frames=[data.loc[data.source==s].reset_index(drop=True) for s in base.SOURCES]
    return [prepare(i,name,f) for i,(name,f) in enumerate(zip(base.SOURCES,frames,strict=True))],[f.variant_y.to_numpy() for f in frames]


def check(task,ids,proposals):
    if set(proposals)&set(ANCHORS):raise ValueError('Duplicate control')
    allplans={**task.anchors,**proposals}
    for key,orders in allplans.items():
        if orders.shape!=(100,8) or orders.dtype.kind not in 'iu':raise ValueError(key)
    for f,(tag,test,p) in enumerate(task.layouts):
        held._checked_orders(task.menus,test,p,{k:v[f] for k,v in allplans.items()},ids,tag)
    return allplans


def score(task,plans,truth):
    menus=task.menus
    out=np.zeros((len(menus),len(plans),2,8,3))
    counts=np.zeros(len(menus),int)
    sizes=menus['size'].to_numpy()
    starts=menus.left.to_numpy()
    for f,(_,test,_) in enumerate(task.layouts):
        q=np.flatnonzero(np.repeat(test,sizes))
        view=menus.loc[test].reset_index(drop=True).copy()
        view['left']=np.cumsum(sizes[test])-sizes[test]
        a=starts[np.stack([orders[f] for orders in plans.values()])]
        if np.intersect1d(q,np.r_[a.ravel(),(a+1).ravel()]).size:raise ArithmeticError('Purchased a query')
        d=truth[a]-truth[a+1]
        for j,k in enumerate((task.gram,task.mix)):
            pred=pool.forecasts(k,q,a,d)
            if f==0:
                for n in range(1,9):
                    for h in range(len(a)):
                        l=a[h,:n]
                        direct=base.adjust(k,np.zeros((len(k),1)),q,l,l+1,d[h,:n])[:,0]
                        np.testing.assert_allclose(pred[:,h,n-1],direct,rtol=0,atol=1.e-10)
            loss,hit=base.outcomes(truth[q],pred.reshape(len(q),-1),view)
            out[test,:,j]+=np.stack([loss,hit,loss>=cr.LARGE],axis=-1).reshape(len(view),len(plans),8,3)
        counts[test]+=1
    if not np.all(counts==20) or not np.isfinite(out).all():raise ArithmeticError('Query coverage')
    return out/20


def summarise(task,plans,truth,primary,records):
    result=score(task,plans,truth)
    cluster={k:dc.weights(task.menus[k],task.idx,j) for j,k in enumerate(dc.CLUSTERS)}
    ref=pool.reference()
    for m,method in enumerate(plans):
        for j,kernel in enumerate(KERNELS):
            obs=result[:,m,j]
            tag=dict(target=task.name,method=method,kernel=kernel)
            for b,cost in enumerate((*dc.GRID,0)):
                mean=(obs[:,b] if cost else obs.mean(axis=1)).mean(axis=0)
                records['means'].append(dict(**tag,cost=cost,**dict(zip(dc.ENDPOINTS,mean))))
                if method in ANCHORS and not (cost and kernel=="undirected" and method=="greedy"):
                    policy=kernel+'_'+method+'_raw'
                    old=ref['curves'].loc[task.name,policy,cost] if cost else ref['means'].loc[task.name,policy]
                    for key,x in zip(dc.ENDPOINTS,mean):
                        records['replay'].append(dict(**tag,cost=cost,metric=key,expected=old[key],actual=x))
                        if abs(old[key]-x)>1.e-10:raise ValueError('B103 changed')
            if method in ANCHORS:continue
            for h,control in enumerate(ANCHORS):
                diff=obs-result[:,h,j]
                values=diff.mean(axis=1)
                rec=dict(**tag,control=control,primary=method==primary and j==0,parents=len(obs),
                         **{'delta_'+key:x for key,x in zip(dc.ENDPOINTS,values.mean(axis=0))})
                for key,(code,n,w) in cluster.items():
                    col=key.split('_')[0]
                    total=np.bincount(code,weights=values[:,0])
                    draws=(w@total)/(w@n)
                    rec[col+'_lo'],rec[col+'_hi']=np.quantile(draws,[.025,.975])
                    rec[col+'_equal']=(total/n).mean()
                    rec[col+'_leave_max']=((total.sum()-total)/(n.sum()-n)).max()
                    rec[col+'_lower']=int((total/n < -cr.TOL).sum())
                    if method==primary and j==0 and key=='protocol_id':
                        labels=pd.factorize(task.menus[key],sort=True)[1]
                        for t,level in enumerate(labels):
                            records['protocols'].append(dict(**tag,control=control,protocol=level,
                                parents=int(n[t]),delta=total[t]/n[t]))
                rec['pass_rule']=bool(rec['delta_regret']<-cr.TOL and
                        max(rec['protocol_hi'],rec['protocol_equal'],rec['backbone_equal'])<0)
                records['comparisons'].append(rec)


def run(out,plan,build,primary,threads=1,module=None):
    out=Path(out)
    out.mkdir(parents=True,exist_ok=True)
    if any(out.iterdir()) or threads<1 or cr.DRAWS!=5000 or base.RIDGE!=.25:raise ValueError('Fresh folder and original settings required')
    save(out/'plan.json',dict(primary=primary,description=plan,archive=base.ARCHIVE,
        rule='At the original quantitative decoder, require regret change < -1e-7, upper protocol limit, equal protocol mean and equal backbone mean all negative, in both studies against both controls.',
        costs=list(dc.GRID),repeats=20,draws=cr.DRAWS,seed=dc.SEED,code_lf={Path(p).name:digest(p) for p in (module,__file__)}))
    with threadpool_limits(limits=threads):
        work,truth=tasks()
        frozen=[]
        schedules={}
        for i,(task,ids) in enumerate(work):
            other=work[1-i][0]
            donor=replace(other,frame=other.frame[ss.STRUCTURE].copy(),y=truth[1-i].copy())
            trial=replace(task,other=donor)
            if not plan.get('use_donor',True):trial.other=None
            proposed=build(trial)
            if primary not in proposed:raise KeyError(primary)
            plans=check(task,ids,proposed)
            if frozen and list(frozen[0])!=list(plans):raise ValueError('Methods must match')
            frozen.append(plans)
            schedules[task.name]={key:sha256(v.astype('<i4').tobytes()).hexdigest() for key,v in plans.items()}
        save(out/'schedules.json',schedules)
        records={key:[] for key in ('means','comparisons','protocols','replay')}
        for i,(task,_) in enumerate(work):
            summarise(task,frozen[i],truth[i],primary,records)
        if len(records['replay'])!=168 or len(records['protocols'])!=110:raise ArithmeticError('Incomplete comparison')
        for key,rows in records.items():
            pd.DataFrame(rows).to_csv(out/(key+'.csv'),index=False,lineterminator='\n')
        a=pd.DataFrame(records['comparisons'])
        tab=a[a.primary]
        print(tab[['target','method','control','delta_regret','protocol_lo','protocol_hi','pass_rule']].to_string(index=False))
        state=dict(status='OK',replays=len(records['replay']),primary_passed=int(tab.pass_rule.sum()),required=4,
                   sha256_lf={p.name:digest(p) for p in sorted(out.iterdir())})
        save(out/'status.json',state)
        print(a.groupby(['kernel','method']).pass_rule.sum().to_string(),flush=True)
        return state
