"""Mechanism analysis for B114e by protocol, family and budget."""
from pathlib import Path
import argparse
from hashlib import sha256
import json
import numpy as np
import pandas as pd
from rdkit import Chem
from threadpoolctl import threadpool_limits

import cluster_review as cr
import decision_compare as dc
import design_benchmark as bench
import query_design as qd
import support_design as base
import reference_stability as rs

METHODS = ('exchange','signed_exchange','binary','supported','leading_exchange','greedy','positive_exchange')
SOURCES = ('repeated_context','geometric_design/spectral','matched_context','repeated_context',
           'reliability_design/leading','repeated_context','geometric_design/spectral')
FAMILIES = (('hexa','hepta'), ('L1','L2','L3','L4'))
COSTS = (*dc.GRID,0)
K = 8
PAIR = ((4,0),(4,5),(4,6),(4,1),(4,2),(4,3),(6,0),(1,0),(2,0),(3,0),(3,1),(3,2))
PLAN = dict(primary='leading_exchange',methods=METHODS, archives=SOURCES, arms=PAIR, groups=FAMILIES,
    seed=dc.SEED, draws=cr.DRAWS, costs=COSTS, repetitions=20,
    coefficient='Compute the B114e angular coefficient once from all unlabeled structures. Condition on the same certificate in all deletions.',
    estimand='Paired first-choice outcomes at the original quantitative readout. Cost zero is the uniform budget mean.',
    strata='Group by protocol prefix. Show all 55 individual protocols and six prespecified families.',
    mixture='Each stratum contributes its query parent fraction times its paired change to the pooled change.',
    stress='Delete one family at a time. Freeze forecasts for query-only deletion. For joint deletion remove eligible pairs of the same family and rerun all methods. Skip infeasible comparisons in full.',
    uncertainty='Descriptive paired protocol resampling on retained parents. Do not report between-protocol intervals in single-protocol strata.')


def shell_counts(frame):
    """Read cyclic NH occupancy directly in both directions from the parent graph."""
    original,unique=[],[]
    for row in frame[['parent_smiles','parent_n_idx']].itertuples(index=False):
        m=Chem.MolFromSmiles(row.parent_smiles)
        n=int(row.parent_n_idx)
        ring,=[r for r in m.GetRingInfo().AtomRings() if n in r and len(r)>=9]
        units=[j for j in ring if m.GetAtomWithIdx(j).GetAtomicNum() in (7,8)]
        if len(units)<6:
            raise ValueError('Fewer than six ring units')
        start=units.index(n)
        nh=[m.GetAtomWithIdx(j).GetAtomicNum()==7 and m.GetAtomWithIdx(j).GetTotalNumHs()==1 for j in units]
        def dist(d):return ((start+d)%len(nh),(start-d)%len(nh))
        original.append([sum(nh[j] for j in dist(d)) for d in (3,2,1)])
        unique.append([sum(nh[j] for j in set(dist(d))) for d in (3,2,1)])
    return tuple(np.asarray(x,float) for x in (original,unique))


def match(score,labels,allowed):
    # The frozen archive rounds the score to twelve digits and uses stable row order.
    seen=set()
    order=[]
    for j in np.argsort(-np.round(score,12),kind='stable'):
        if allowed[j] and labels[j] not in seen:
            seen.add(labels[j])
            order.append(j)
            if len(order)==K:
                return np.array(order)
    raise ValueError('Infeasible matched panel')


def signed(r,b,labels,weight=0.,bonus=None):
    """Differentiate log det in the signed transfer direction for each candidate."""
    def increment(selected,avail):
        sub=np.ix_(selected,selected)
        cross=np.ix_(selected,avail)
        p=np.linalg.solve(r[sub],r[cross])
        v=r[avail,avail]-np.sum(r[cross]*p,axis=0)
        h=b[avail,avail]-2*np.sum(b[cross]*p,axis=0)+np.sum(p*(b[sub]@p),axis=0)
        change=np.log(v)+h/v
        if bonus is not None:
            change=(1.-weight)*change+weight*bonus[avail]
        return change
    seq=np.empty(K,int)
    for step in range(K):
        fixed=seq[:step]
        free=np.flatnonzero(~np.isin(labels,labels[fixed]))
        seq[step]=free[increment(fixed,free).argmax()]
    for step in range(K):
        fixed=np.delete(seq,step)
        free=np.flatnonzero(~np.isin(labels,labels[fixed]))
        total=sum(increment(fixed[:n],free) for n in range(step,K))
        winner=total.argmax()
        if total[winner]>total[free==seq[step]].item()+1.e-10:
            seq[step]=free[winner]
    return seq


def certificate(t,features):
    """Use an orthonormal basis in place of forming a pseudoinverse projector."""
    i,j,w=qd.query_contrasts(t.menus,np.ones(len(t.menus),bool))
    y=(features[i]-features[j])*np.sqrt(w[:,None])
    s=qd.contrast_kernel(2*t.mix-t.gram,i,j,i,j)*np.sqrt(w[:,None]*w[None,:])
    nh=y@y.T
    agreement=np.clip((nh*s).sum()**2/max(1.e-30,(nh*nh).sum()*(s*s).sum()),0.,1.)
    values,directions=np.linalg.eigh(s)
    lead=directions[:,values>=values[-1]*(1.-1.e-8)]
    basis,d,_=np.linalg.svd(y,full_matrices=False)
    basis=basis[:,d>1.e-4*d.max()]
    frac=np.clip(np.sum((basis.T@lead)**2)/lead.shape[1],0.,1.) if values[-1]>1.e-12 else 0.
    weight=max(0.,np.sqrt(agreement*frac)-np.sqrt((1.-agreement)*(1.-frac)))
    return dict(target=t.name,parents=len(t.menus),leading_dimension=lead.shape[1],
                nh_rank=basis.shape[1],agreement=agreement,retention=frac,weight=weight)


def orders(t,pool,test,shell,labels,weight):
    left=t.menus.left.to_numpy()[pool]
    bb=labels[pool]
    u,v,w=qd.query_contrasts(t.menus,test)
    col=t.gram[:,left]-t.gram[:,left+1]
    r=col[left]-col[left+1]
    cov=qd.contrast_kernel(t.gram,left,left+1,left,left+1)
    greedy,exchange=rs.determinant(np.arange(len(bb)),bb,(cov,r))
    r=r+np.eye(len(bb))*base.RIDGE
    z=2*(t.mix[:,left]-t.mix[:,left+1])-col
    c,h=col[u]-col[v],z[u]-z[v]
    b=(c.T*w)@h
    fallback=signed(r,(b+b.T)/2,bb)
    raw,f=(a[left]-a[left+1] for a in shell)
    binary=match(np.sum(raw*raw,axis=1)/r.diagonal(),bb,np.ones(len(bb),bool))
    valid=(f.sum(axis=1)==0)&((f*f).sum(axis=1)==6)
    direction=np.where(valid,abs(f).argmax(axis=1),-1)
    count=[np.unique(bb[direction==j]).size for j in range(3)]
    main=int(np.argmax(count))
    repeated=count[main]>=K
    supported=match(-r.diagonal(),bb,direction==main) if repeated else fallback
    state=2*t.mix[:,left]-t.gram[:,left]-(2*t.mix[:,left+1]-t.gram[:,left+1])
    cross=(c.T*w)@(state[u]-state[v])
    val,vec=np.linalg.eigh((cross+cross.T)/2)
    pos=(vec*np.maximum(0.,val))@vec.T
    positive=signed(r,pos,bb)
    leading=signed(r,pos,bb,weight,np.sum(f*f,axis=1)/r.diagonal())
    plans=pool[np.stack([exchange,fallback,binary,supported,leading,greedy,positive])]
    return plans,dict(shell3=count[0],shell2=count[1],shell1=count[2],
        branch='match' if repeated else 'fallback',selected_shell=3-main if repeated else 0,
        same_as_binary=np.array_equal(supported,binary),same_as_geometry=np.array_equal(supported,fallback))


def freeze(t,ids,records):
    family=t.menus.protocol_id.str.split(':').str[1].to_numpy()
    if set(family)!=set(FAMILIES[t.idx]):
        raise ValueError('Protocol family changed')
    labels=pd.factorize(t.menus.backbone_id,sort=True)[0]
    shell=shell_counts(t.frame)
    cert=certificate(t,shell[1])
    records['certificates'].append(cert)
    frozen={}
    for omit in ('none',*FAMILIES[t.idx]):
        keep=family!=omit
        jobs=[(tag,test&keep,pool[keep[pool]]) for tag,test,pool in t.layouts if (test&keep).any()]
        sizes=np.array([len(np.unique(labels[p])) for _,_,p in jobs])
        detail=dict(target=t.name,omit=omit,parents=int(keep.sum()),active_layouts=len(jobs),
            min_backbones=int(sizes.min()),infeasible_layouts=int((sizes<K).sum()),
            missing_exposures=int(sum(test.sum() for (_,test,_),s in zip(jobs,sizes) if s<K)))
        if sizes.min()<K:
            records['availability'].append(dict(**detail,complete=False))
            continue
        blocks=[]
        for tag,test,pool in jobs:
            sched,info=orders(t,pool,test,shell,labels,cert['weight'])
            if np.intersect1d(labels[test],labels[pool]).size or any(len(np.unique(labels[o]))!=K for o in sched):
                raise ValueError('Backbone overlap')
            start=t.menus.left.to_numpy()[sched]
            for key in ids[3:5]:
                if any(len(set(key[np.r_[a,a+1]]))!=2*K for a in start):
                    raise ValueError('Duplicate measurement')
            blocks.append((test,sched))
            records['layouts'].append(dict(omit=omit,**tag,queries=test.sum(),
                eligible=len(pool),backbones=len(np.unique(labels[pool])),**info))
        frozen[omit]=blocks
        records['availability'].append(dict(**detail,complete=True))
        for j,label in enumerate(METHODS):
            arr=np.stack([s[j] for _,s in blocks]).astype('<i4')
            code=sha256(arr.tobytes()).hexdigest()
            if omit=='none':
                path=base.ROOT/SOURCES[j]/'schedules.json'
                if code!=json.loads(path.read_bytes())[t.name][label]:
                    raise ArithmeticError(f'Schedule mismatch {t.name} {label}')
            records['schedules'].append(dict(target=t.name,omit=omit,method=label,sha256=code))
        print(f'Frozen {t.name} {omit}',flush=True)
    return family,frozen


def evaluate(t,blocks,truth,keep):
    sizes=t.menus['size'].to_numpy()
    start=t.menus.left.to_numpy()
    prior=np.zeros((len(truth),1))
    out=np.zeros((len(sizes),len(METHODS),K,3))
    seen=np.zeros(len(sizes),int)
    for test,plans in blocks:
        view=t.menus.loc[test].reset_index(drop=True).copy()
        view['left']=np.cumsum(sizes[test])-sizes[test]
        q=np.flatnonzero(np.repeat(test,sizes))
        pred=[]
        for paid in start[plans]:
            for n in range(1,K+1):
                a=paid[:n]
                pred.append(base.adjust(t.gram,prior,q,a,a+1,truth[a]-truth[a+1]))
        loss,hit=base.outcomes(truth[q],np.column_stack(pred),view)
        out[test]+=np.stack((loss,hit,loss>=cr.LARGE),axis=2).reshape(len(view),len(METHODS),K,3)
        seen[test]+=1
    if not np.array_equal(seen,keep*20):
        raise ArithmeticError('Incomplete query repetitions')
    out/=20.
    return np.concatenate((out,out.mean(axis=2,keepdims=True)),axis=2)


def compare(t,values,mask,scope,level,records):
    idx=t.menus.loc[mask]
    protocol=idx.protocol_id
    summary=dict(target=t.name,scope=scope,level=level,parents=len(idx),
        protocols=protocol.nunique(),backbones=idx.backbone_id.nunique())
    vals=values[mask]
    mean=vals.mean(axis=0)
    for i,label in enumerate(METHODS):
        for j,cost in enumerate(COSTS):
            m=dict(zip(dc.ENDPOINTS,mean[i,j]))
            records['means'].append(dict(**summary,method=label,cost=cost,**m))
    sample=None
    if protocol.nunique()>1:
        sample=dc.weights(protocol,t.idx,0)
    for i,h in PAIR:
        change=vals[:,i]-vals[:,h]
        delta=change.mean(axis=0)
        lower,upper=np.full((2,len(COSTS)),np.nan)
        equal=delta[:,0]
        if sample is not None:
            code,n,wt=sample
            total=np.zeros((len(n),len(COSTS)))
            np.add.at(total,code,change[:,:,0])
            equal=(total/n[:,None]).mean(axis=0)
            draws=(wt@total)/(wt@n)[:,None]
            lower,upper=np.quantile(draws,[.025,.975],axis=0)
        for j,cost in enumerate(COSTS):
            row=dict(**summary,method=METHODS[i],control=METHODS[h],cost=cost,
                delta_regret=delta[j,0],delta_hit=delta[j,1],delta_large_loss=delta[j,2],
                protocol_lo=lower[j],protocol_hi=upper[j],protocol_equal=equal[j])
            if scope in ('family','protocol','all'):
                row.update(contribution=delta[j,0]*len(idx)/len(values))
            records['effects'].append(row)


def recover(t,values,records):
    # Compare direct prefix solves with the independent B113 batch implementation.
    for m,method in enumerate(METHODS):
        path=base.ROOT/SOURCES[m]/'means.csv'
        table=pd.read_csv(path,float_precision='round_trip')
        use=table.query('method==@method and kernel=="original" and target==@t.name').set_index('cost')
        ref=use.loc[list(COSTS),list(dc.ENDPOINTS)].to_numpy()
        error=np.max(np.abs(values[:,m].mean(axis=0)-ref))
        if error>1.e-10:
            raise ArithmeticError(f'Archived means changed {method} {error}')
        records['checks'].append(dict(target=t.name,source=SOURCES[m],method=method,
            reason='Archived budget means and integrated mean',cells=ref.size,max_abs_error=error))


def verify_effects(t,records):
    df=pd.DataFrame(records['effects'])
    sub=df[df.target==t.name]
    for scope in ('family','protocol'):
        by=['method','control','cost']
        add=sub[sub.scope==scope].groupby(by).contribution.sum().sort_index()
        total=sub[sub.scope=='all'].set_index(by).delta_regret.sort_index()
        if not total.index.equals(add.index):
            raise ValueError('Missing decomposition cell')
        err=(total-add).abs().max()
        if err>1.e-10:
            raise ArithmeticError('Contribution mismatch')
        records['checks'].append(dict(target=t.name,source=scope,method='all',
            reason='Additive decomposition',cells=len(total),max_abs_error=err))
    stored=pd.read_csv(base.ROOT/'reliability_design/leading'/'comparisons.csv')
    anchor=stored[(stored.target==t.name)&(stored.kernel=='original')&
                  (stored.method=='leading_exchange')&(stored.control=='exchange')].iloc[0]
    now=sub[(sub.scope=='all')&(sub.method=='leading_exchange')&(sub.control=='exchange')&(sub.cost==0)].iloc[0]
    columns=['delta_regret','delta_hit','delta_large_loss','protocol_lo','protocol_hi','protocol_equal']
    err=max(abs(anchor[k]-now[k]) for k in columns)
    if err>1.e-10:
        raise ArithmeticError('Paired effect changed')
    records['checks'].append(dict(target=t.name,source='reliability_design/leading',method='leading_exchange',
        reason='Archived primary effects and protocol estimates',cells=len(columns),max_abs_error=err))


def run(out):
    out.mkdir(parents=True,exist_ok=True)
    if any(out.iterdir()) or base.RIDGE!=.25 or cr.DRAWS!=5000:
        raise ValueError('Use a fresh output directory and original settings')
    pins={}
    for source in sorted(set(SOURCES)):
        root=base.ROOT/source
        status=json.loads((root/'status.json').read_bytes())
        if status['status']!='OK':
            raise ValueError('Incomplete benchmark archive')
        for file,code in status['sha256_lf'].items():
            if bench.digest(root/file)!=code:
                raise ValueError(f'Archive mismatch {source} {file}')
        pins[source]=bench.digest(root/'status.json')
    bench.save(out/'plan.json',dict(**PLAN,archive_status_lf=pins,code_lf=bench.digest(__file__)))
    records={k:[] for k in ['layouts','availability','schedules','certificates','means','effects','checks']}
    work,truth=bench.tasks()
    jobs=[freeze(task,ids,records) for task,ids in work]
    for key in ('layouts','availability','schedules','certificates'):
        pd.DataFrame(records[key]).to_csv(out/(key+'.csv'),index=False,lineterminator='\n')
    for (t,_),y,(families,frozen) in zip(work,truth,jobs,strict=True):
        valid=np.ones(len(t.menus),bool)
        original=evaluate(t,frozen['none'],y,valid)
        recover(t,original,records)
        compare(t,original,valid,'all','all',records)
        for p in sorted(t.menus.protocol_id.unique()):
            compare(t,original,t.menus.protocol_id.to_numpy()==p,'protocol',p,records)
        for fam in FAMILIES[t.idx]:
            mask=families==fam
            compare(t,original,mask,'family',fam,records)
            compare(t,original,~mask,'omit_query',fam,records)
            if fam in frozen:
                joint=evaluate(t,frozen[fam],y,~mask)
                compare(t,joint,~mask,'omit_both',fam,records)
        verify_effects(t,records)
        print(f'Replayed and scored {t.name}',flush=True)
    for key in ('means','effects','checks'):
        pd.DataFrame(records[key]).to_csv(out/(key+'.csv'),index=False,lineterminator='\n')
    audits=pd.DataFrame(records['checks'])
    status=dict(status='OK',verified_frozen_orders=2*len(METHODS),direct_checks=int(audits.cells.sum()),
        max_abs_error=float(audits.max_abs_error.max()),
        sha256_lf={p.name:bench.digest(p) for p in sorted(out.iterdir())})
    bench.save(out/'status.json',status)
    print(status,flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out',type=Path,required=True)
    args=parser.parse_args()
    with threadpool_limits(limits=1):
        run(args.out)
