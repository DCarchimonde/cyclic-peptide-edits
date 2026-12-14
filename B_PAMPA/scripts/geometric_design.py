"""B115. Reference selection by geometry in the decoder and ring spaces."""
from pathlib import Path
import argparse

import numpy as np

import query_design as query
import support_design as base

PRIMARY='ring_projection'
SETTINGS={
    PRIMARY:('state','cosine',0.),
    'query_unscaled':('state','projection',0.),
    'inner_product':('state','inner',0.),
    'mixed_projection':('mix','cosine',0.),
    'volume_projection':('state','cosine',1.),
    'volume_inner':('state','inner',1.),
}
PLAN=dict(use_donor=False,primary=PRIMARY,settings=SETTINGS,absolute_tol=1.e-12,
    estimand='Average paired first-choice loss across the eight even sample sizes under the original quantitative KRR readout.',
    acquisition='Greedy transfer of query contrasts in auxiliary geometry under fixed original-kernel decoder coefficients, averaging pairs within each query parent.',
    constraints='One binary menu per backbone. B55 layouts, no labels, scores or assay sources used to rank candidates.',
    secondary='Alternative normalizations, alternative geometry, volume regularization and a mixed readout.')


def geometry(g,left,u,v):
    c=g[:,left]-g[:,left+1]
    r=c[left]-c[left+1]+base.RIDGE*np.eye(len(left))
    return r,c[u]-c[v],g[u,u]+g[v,v]-2*g[u,v]+base.RIDGE


def transfer(a,fixed,r,c,s,h):
    # The last coefficient of the augmented fit equals b. The earlier
    # coefficients receive the correction -b times a column of p.
    rr=r[np.ix_(fixed,fixed)]
    p=np.linalg.solve(rr,r[fixed])
    d=np.diag(r)-np.sum(p*r[fixed],axis=0)
    d[fixed]=1.  # selected columns are masked below and have a zero pivot
    if not np.all(d>0):
        raise ArithmeticError("Nonpositive residual variance")
    b=(c-c[:,fixed]@p)/d
    xy=(a*h[:,fixed]).sum(1)[:,None]+b*(h-h[:,fixed]@p)
    ss=s[np.ix_(fixed,fixed)]
    residual=s[fixed]-ss@p
    delta=np.diag(s)-np.sum(p*(s[fixed]+residual),axis=0)
    xx=((a@ss)*a).sum(1)[:,None]+b*(2*(a@residual)+b*delta)
    return xy,xx,d


def normalize(xy,xx,factor,mode):
    if mode=='inner':
        return xy
    if np.min(xx)<-1.e-10:
        raise ArithmeticError('Negative squared length')
    den=np.sqrt(np.maximum(xx,0.))
    if mode=='cosine':
        den*=np.sqrt(factor)[:,None]
    return np.divide(xy,den,out=np.zeros_like(xy),where=den>1.e-12)


def greedy(views,w,bb,aux,mode,volume):
    r,c,_=views['base']
    s,h,factor=views[aux]
    selected=[]
    ok=np.ones(len(bb),bool)
    for _ in range(8):
        j=np.asarray(selected,int)
        a=np.linalg.solve(r[np.ix_(j,j)],c[:,j].T).T
        xy,xx,d=transfer(a,j,r,c,s,h)
        scores=w@normalize(xy,xx,factor,mode)+volume*np.log(d)
        k=int(np.where(ok,scores,-np.inf).argmax())
        if not ok[k]:
            raise ArithmeticError('No legal backbone')
        selected.append(k)
        # Direct calculation for each winner checks incremental updates.
        idx=np.ix_(selected,selected)
        updated=np.linalg.solve(r[idx],c[:,selected].T).T
        projected=np.sum(updated*h[:,selected],axis=1)
        norm2=np.sum((updated@s[idx])*updated,axis=1)
        if max(np.abs(projected-xy[:,k]).max(),np.abs(norm2-xx[:,k]).max())>1.e-9:
            raise ArithmeticError('Direct check failed')
        ok[bb==bb[k]]=False
    return np.asarray(selected)


def build(task):
    m=task.menus
    bb=m.backbone_id.to_numpy()
    start=m.left.to_numpy()
    matrices=dict(base=task.gram,mix=task.mix,state=2*task.mix-task.gram)
    result={k:[] for k in SETTINGS}
    for i,(_,test,pool) in enumerate(task.layouts):
        u,v,w=query.query_contrasts(m,test)
        views={label:geometry(g,start[pool],u,v) for label,g in matrices.items()}
        for name,config in SETTINGS.items():
            result[name].append(pool[greedy(views,w,bb[pool],*config)])
        if (i+1)%25==0:
            print(f'B115 {task.name} {i+1} scheduled',flush=True)
    return {k:np.stack(v) for k,v in result.items()}


SPECTRUM=('positive','first','signed','finite')
SPECTRAL_PLAN=dict(use_donor=False,models=SPECTRUM,passes=['greedy','exchange'],
    motivation='Exploratory extension after the projection experiment on both development studies.',
    operator='B = symmetric part of C.T W H, where C is the original query cross-covariance, H the ring-state equivalent, W the within-parent averaged query weights.',
    score='logdet(R_J)+tr(R_J^-1 M_J), M=positive or first or all modes of B. Finite uses logdet(R_J+Bplus_J). Average over all selected prefixes.',
    constraints=PLAN['constraints'],estimand=PLAN['estimand'])


def score_set(r,b,j):
    idx=np.ix_(j,j)
    sign,det=np.linalg.slogdet(r[idx])
    if sign!=1:
        raise ArithmeticError('Degenerate covariance')
    return det+np.trace(np.linalg.solve(r[idx],b[idx]))


def advances(r,b,j,eligible):
    """Schur pivot and its log derivative for each new column."""
    a,t=np.ix_(j,j),np.ix_(j,eligible)
    p=np.linalg.solve(r[a],r[t])
    d=r[eligible,eligible]-np.sum(p*r[t],axis=0)
    h=b[eligible,eligible]+np.sum(p*(b[a]@p-2*b[t]),axis=0)
    if not np.all(d>0):
        raise ArithmeticError('Infeasible pivot')
    return np.log(d)+h/d


def spectral_order(r,b,bb,forced=()):
    order=np.empty(8,dtype=int)
    available=np.ones(len(bb),bool)
    total=0.
    for t in range(len(order)):
        eligible=np.flatnonzero(available)
        gains=advances(r,b,order[:t],eligible)
        k=gains.argmax() if t>=len(forced) else np.flatnonzero(eligible==forced[t]).item()
        order[t]=eligible[k]
        total+=gains[k]
        if abs(total-score_set(r,b,order[:t+1]))>1.e-9:
            raise ArithmeticError('Increment check failed')
        available[bb==bb[order[t]]]=False
    greedy=order.copy()
    def objective():
        return sum(score_set(r,b,order[:t+1]) for t in range(len(order)))
    total=objective()
    for t in range(len(forced),len(order)):
        held=np.delete(order,t)
        eligible=np.flatnonzero(~np.isin(bb,bb[held]))
        gains=sum(advances(r,b,held[:prefix],eligible) for prefix in range(t,len(order)))
        k=gains.argmax()
        old=np.flatnonzero(eligible==order[t]).item()
        if gains[k]>gains[old]+1.e-10:
            order[t]=eligible[k]
            total+=gains[k]-gains[old]
    if abs(total-objective())>1.e-9:
        raise ArithmeticError('Exchange check failed')
    return greedy,order


def spectral(task):
    m=task.menus
    bb=m.backbone_id.to_numpy()
    start=m.left.to_numpy()
    state=2*task.mix-task.gram
    result={k+'_'+suffix:[] for k in SPECTRUM for suffix in ('greedy','exchange')}
    for i,(_,test,pool) in enumerate(task.layouts):
        u,v,w=query.query_contrasts(m,test)
        r,c,_=geometry(task.gram,start[pool],u,v)
        _,h,_=geometry(state,start[pool],u,v)
        b=(c.T*w)@h
        b=(b+b.T)/2
        d,z=np.linalg.eigh(b)
        pos=(z*np.maximum(0.,d))@z.T
        first=np.outer(z[:,-1],z[:,-1])*max(0.,d[-1])
        for k,mat,deriv in [('positive',r,pos),('first',r,first),
                            ('signed',r,b),('finite',r+pos,np.zeros_like(b))]:
            g,e=spectral_order(mat,deriv,bb[pool])
            result[k+'_greedy'].append(pool[g])
            result[k+'_exchange'].append(pool[e])
        if (i+1)%25==0:
            print(f'B115 spectral {task.name} {i+1} scheduled',flush=True)
    return {k:np.stack(v) for k,v in result.items()}


RESIDUAL=('outside','noise_penalty','squared_error','rank_penalty','deflate','deflate_transfer')
RESIDUAL_PLAN=dict(use_donor=False,models=RESIDUAL,passes=['exchange'],
    motivation='Exploratory extension after the spectral experiment on both development studies.',
    operator='X=sqrt(W) C, Y=sqrt(W) H, N=(I-YY+)X, B=sym(X.T Y). Outside uses B-N.T N, noise penalty -N.T N, squared error 2B-X.T X, rank penalty B minus top mode of X.T X. Deflate removes top feature of original covariance, optionally adding B transfer.',
    score=SPECTRAL_PLAN['score'].split(', M=')[0],constraints=PLAN['constraints'],estimand=PLAN['estimand'])


def residual_terms(c,h,w):
    x,y=c*np.sqrt(w[:,None]),h*np.sqrt(w[:,None])
    b=x.T@y
    b=(b+b.T)/2
    d,z=np.linalg.eigh(y@y.T)
    space=z[:,d>1.e-12*d[-1]]
    n=x-space@(space.T@x)
    if np.linalg.norm(y.T@n)>1.e-7:
        raise ArithmeticError('Residual projection failed')
    noise=n.T@n
    return x,b,noise


def residual(task):
    m=task.menus
    bb=m.backbone_id.to_numpy()
    start=m.left.to_numpy()
    state=2*task.mix-task.gram
    result={k:[] for k in RESIDUAL}
    for i,(_,test,pool) in enumerate(task.layouts):
        u,v,w=query.query_contrasts(m,test)
        r,c,_=geometry(task.gram,start[pool],u,v)
        _,h,_=geometry(state,start[pool],u,v)
        x,b,noise=residual_terms(c,h,w)
        top=np.linalg.eigh(x@x.T)[1][:,-1]@x
        d,z=np.linalg.eigh(r)
        reduced=r-(d[-1]-base.RIDGE)*np.outer(z[:,-1],z[:,-1])
        for k,mat,deriv in [('outside',r,b-noise),('noise_penalty',r,-noise),
                            ('squared_error',r,2*b-x.T@x),('rank_penalty',r,b-np.outer(top,top)),
                            ('deflate',reduced,np.zeros_like(b)),('deflate_transfer',reduced,b)]:
            _,e=spectral_order(mat,deriv,bb[pool])
            result[k].append(pool[e])
        if (i+1)%25==0:
            print(f'B115 residual {task.name} {i+1} scheduled',flush=True)
    return {k:np.stack(v) for k,v in result.items()}


ANCHORED=('variance_first','greedy_first','exchange_first','exchange_two','interaction','interaction_anchor')
ANCHOR_PLAN=dict(use_donor=False,models=ANCHORED,passes=['exchange'],
    motivation='Exploratory extension after the residual experiment on both development studies.',
    operator='Follow the outside penalty after a first maximum-variance pair, resolving ties within 1e-12 by singleton transfer. Alternatives preserve the first greedy, first exchange or first two exchange measurements. Interaction variants remove all singleton transfer terms, with or without an initial variance pair.',
    score=RESIDUAL_PLAN['score'],constraints=PLAN['constraints'],estimand=PLAN['estimand'])


def anchored(task):
    m=task.menus
    bb=m.backbone_id.to_numpy()
    start=m.left.to_numpy()
    state=2*task.mix-task.gram
    result={k:[] for k in ANCHORED}
    for i,(_,test,pool) in enumerate(task.layouts):
        u,v,w=query.query_contrasts(m,test)
        r,c,_=geometry(task.gram,start[pool],u,v)
        _,h,_=geometry(state,start[pool],u,v)
        _,b,noise=residual_terms(c,h,w)
        z=b-noise
        singleton=z.diagonal()/r.diagonal()
        # Trace(R^-1 (diag(singleton) R + R diag(singleton)) / 2)
        # equals sum(singleton) on every principal submatrix.
        interaction=z-r*(singleton[None,:]+singleton[:,None])/2
        best=np.flatnonzero(r.diagonal().max()-r.diagonal()<=1.e-12)
        first=[best[np.argmax(singleton[best])]]
        g,e=[np.searchsorted(pool,task.anchors[k][i]) for k in ('greedy','exchange')]
        if not np.array_equal(pool[e],task.anchors['exchange'][i]) or not np.array_equal(pool[g],task.anchors['greedy'][i]):
            raise ArithmeticError('Pool sort order changed')
        for k,deriv,forced in [('variance_first',z,first),('greedy_first',z,g[:1]),
                               ('exchange_first',z,e[:1]),('exchange_two',z,e[:2]),
                               ('interaction',interaction,()),('interaction_anchor',interaction,first)]:
            _,order=spectral_order(r,deriv,bb[pool],forced)
            result[k].append(pool[order])
        if (i+1)%25==0:
            print(f'B115 anchor {task.name} {i+1} scheduled',flush=True)
    return {k:np.stack(v) for k,v in result.items()}


SHRINK=('shrink','fit_error','single_pair','all_pairs','free','complement')
SHRINK_PLAN=dict(use_donor=False,models=SHRINK,passes=['exchange'],
    motivation='Exploratory extension after the anchor experiment on both development studies.',
    operator='X=sqrt(W) C, Y=sqrt(W) H, G=Y Y.T /pool_size, P=lambda (G+lambda I)^-1. Use B-X.T P X with lambda=ridge/8, holding exchange measurement 1. Controls use squared P, a one- or all-pairs scale, free anchor, or remove singleton terms.',
    score=RESIDUAL_PLAN['score'],constraints=PLAN['constraints'],estimand=PLAN['estimand'])


def shrink(task):
    m=task.menus
    bb=m.backbone_id.to_numpy()
    start=m.left.to_numpy()
    state=2*task.mix-task.gram
    result={k:[] for k in SHRINK}
    for i,(_,test,pool) in enumerate(task.layouts):
        u,v,w=query.query_contrasts(m,test)
        r,c,_=geometry(task.gram,start[pool],u,v)
        _,h,_=geometry(state,start[pool],u,v)
        x,y=c*np.sqrt(w[:,None]),h*np.sqrt(w[:,None])
        b=x.T@y
        b=(b+b.T)/2
        d,z=np.linalg.eigh((y@y.T)/len(pool))
        projected=z.T@x
        def adjust(n,power=1):
            attenuation=(1+d*n/base.RIDGE)**(-power)
            return b-(projected.T*attenuation)@projected
        main=adjust(8)
        singleton=main.diagonal()/r.diagonal()
        interaction=main-r*(singleton[None,:]+singleton[:,None])/2
        first=np.searchsorted(pool,task.anchors['exchange'][i,:1])
        if not np.array_equal(pool[first],task.anchors['exchange'][i,:1]):
            raise ArithmeticError('Pool sort order changed')
        for k,deriv,forced in [('shrink',main,first),('fit_error',adjust(8,2),first),
                               ('single_pair',adjust(1),first),('all_pairs',adjust(len(pool)),first),
                               ('free',main,()),('complement',interaction,first)]:
            _,order=spectral_order(r,deriv,bb[pool],forced)
            result[k].append(pool[order])
        if (i+1)%25==0:
            print(f'B115 shrink {task.name} {i+1} scheduled',flush=True)
    return {k:np.stack(v) for k,v in result.items()}


PRESERVE=('prefix','reverse','sum','worst','lock_first','from_greedy')
PRESERVE_PLAN=dict(use_donor=False,models=PRESERVE,passes=['exchange'],
    motivation='Exploratory extension after the shrinkage experiment on both development studies.',
    operator='Start from the exchange order, retain replacements that do not harm the residual-penalized geometric objective at any affected prefix and maximize the sum of improvements. Controls test reverse sweep, sum only, worst case, lock at first position, or starting with greedy.',
    score=RESIDUAL_PLAN['score'],constraints=PLAN['constraints'],estimand=PLAN['estimand'])


def improve(r,b,bb,initial,rule):
    order=initial.copy()
    def objective():
        return np.array([score_set(r,b,order[:t+1]) for t in range(len(order))])
    first=objective()
    current=first.copy()
    positions=range(1 if rule=='lock_first' else 0,len(order))
    for t in (reversed(positions) if rule=='reverse' else positions):
        held=np.delete(order,t)
        eligible=np.flatnonzero(~np.isin(bb,bb[held]))
        gains=np.stack([advances(r,b,held[:n],eligible) for n in range(t,len(order))])
        old=np.flatnonzero(eligible==order[t]).item()
        change=gains-gains[:,old,None]
        total=change.sum(axis=0)
        worst=change.min(axis=0)
        metric=total if rule=='sum' else worst if rule=='worst' else np.where(worst>=-1.e-10,total,-np.inf)
        k=metric.argmax()
        if metric[k]>1.e-10:
            order[t]=eligible[k]
            current[t:]+=change[:,k]
    if np.max(np.abs(current-objective()))>1.e-9:
        raise ArithmeticError('Prefix score verification failed')
    if rule!='sum' and (current<first-1.e-9).any():
        raise ArithmeticError('Constrained prefix degraded')
    return order


def preserve(task):
    m=task.menus
    bb=m.backbone_id.to_numpy()
    start=m.left.to_numpy()
    state=2*task.mix-task.gram
    result={k:[] for k in PRESERVE}
    for i,(_,test,pool) in enumerate(task.layouts):
        u,v,w=query.query_contrasts(m,test)
        r,c,_=geometry(task.gram,start[pool],u,v)
        _,h,_=geometry(state,start[pool],u,v)
        _,b,noise=residual_terms(c,h,w)
        deriv=b-noise
        for k in PRESERVE:
            baseline=task.anchors['greedy' if k=='from_greedy' else 'exchange'][i]
            idx=np.searchsorted(pool,baseline)
            if not np.array_equal(pool[idx],baseline):
                raise ArithmeticError('Pool sort order changed')
            order=improve(r,deriv,bb[pool],idx,k)
            result[k].append(pool[order])
        if (i+1)%25==0:
            print(f'B115 preserve {task.name} {i+1} scheduled',flush=True)
    return {k:np.stack(v) for k,v in result.items()}


STAGES={'preserve':(PRESERVE_PLAN,preserve,'prefix'),
        'shrink':(SHRINK_PLAN,shrink,'shrink'),
        'anchor':(ANCHOR_PLAN,anchored,'variance_first'),
        'residual':(RESIDUAL_PLAN,residual,'outside'),
        'projection':(PLAN,build,PRIMARY),
        'spectral':(SPECTRAL_PLAN,spectral,'positive_exchange')}


if __name__=='__main__':
    import design_benchmark as bench
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--threads',type=int,default=1)
    p.add_argument('--stage',choices=STAGES,default='projection')
    args=p.parse_args()
    bench.run(args.out,*STAGES[args.stage],threads=args.threads,module=Path(__file__))
