"""Four-solver transfer replay. Run from B_PAMPA with assertions enabled."""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import permutations
from io import StringIO
from pathlib import Path
from urllib.request import urlopen
import json
import time
import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

import panel_allocation as pa

REV='551b22beef8df17de59286b4822ef720e0aa4d6f'
URL=f'https://raw.githubusercontent.com/coseal/aslib_data/{REV}/CPMP-2015/'
PIN={
'algorithm_runs.arff':'ad1c85963b5450cedae431d3b8fd8e93bf009af9518f7d91febad4aad31638ab',
'algorithm_runs_test.arff':'c8969ff69bcb570cb028e91dd1f22c3ddf72a9b793f6d876df766e7c5617deef',
'cv.arff':'a749247cffb8bf73c5203b798efa9b9f4b8bd7ddc56bfa2ce147ed025732e97c',
'feature_values.arff':'f626817d09c5c37504d09cad16a2ae92a6e896f1ffa999237c5e6d6a45d721d5',
'feature_values_test.arff':'47ad2848b8eeb342569eae8ac7f2b6d1032252b2bdc83cc0f0d34bcc2a87d7b3',
'description.txt':'5de92825d02853f1ce5f38c446bd46a333f98e9e536f501560cc5bd550a4df27',
}
SOLVERS=sorted(f'{p}astar-symmul{s}-transmul' for p in ('','id') for s in ('gt','lt'))
PERM=np.array(list(permutations(range(4))))
RIDGE=.25
TOL=1.e-7
MEASURES=['log_regret','par10_regret_seconds','hit','acquisition_seconds']


def load(cache,download):
    txt={}
    for fname,digest in PIN.items():
        dest=cache/fname
        if download and not dest.exists():
            for attempt in range(3):
                try:
                    with urlopen(URL+fname,timeout=90) as response: data=response.read()
                    break
                except OSError:
                    if attempt==2: raise
                    time.sleep(2**attempt)
            assert sha256(data).hexdigest()==digest
            dest.parent.mkdir(parents=True,exist_ok=True)
            dest.write_bytes(data)
        content=dest.read_bytes()
        assert sha256(content).hexdigest()==digest
        txt[fname]=content.decode()
    def table(name):
        body=txt[name+'.arff'].splitlines()
        names=[x.split()[1] for x in body if x.lower().startswith('@attribute ')]
        start=next(i for i,x in enumerate(body) if x.lower()=='@data')
        x=pd.read_csv(StringIO('\n'.join(body[start+1:])),names=names)
        assert x.repetition.eq(1).all() and not x.isna().any().any()
        return x.drop(columns=['repetition']).set_index('instance_id')
    original=txt['description.txt'].split('  orig:\n    provides:\n')[1].split('features_cutoff_memory:')[0]
    cols=[s.strip()[2:] for s in original.strip().splitlines()]
    assert len(cols)==16 and 'algorithm_cutoff_time: 3600' in txt['description.txt']
    train,test=(table('feature_values'+suffix).sort_index() for suffix in ('','_test'))
    cv=table('cv')
    assert train.shape==(527,22) and test.shape==(547,22)
    assert train.index.is_unique and test.index.is_unique and train.index.intersection(test.index).empty
    assert set(cv.index)==set(train.index) and cv.index.is_unique and set(cv.fold)==set(range(1,11))
    assert train.merge(test,on=list(train.columns)).empty
    same=train.reset_index().merge(test.reset_index(),on=cols)
    assert len(same)==1
    collision=same.instance_id_x.item()
    meta=dict(revision=REV,sha256=PIN,features=cols,n_train=len(train),n_test=len(test),
        id_overlap=0,full_feature_overlap=0,original_feature_matches=[[collision,same.instance_id_y.item()]],
        duplicated_original_train=int(train[cols].duplicated().sum()),
        duplicated_original_test=int(test[cols].duplicated().sum()))
    def metrics(x,suffix):
        frame=table('algorithm_runs'+suffix).reset_index()
        assert len(frame)==4*len(x) and set(frame.algorithm)==set(SOLVERS)
        values='performance' if suffix else 'runtime'
        def cube(col):
            a=frame.pivot(index='instance_id',columns='algorithm',values=col).loc[x.index,SOLVERS]
            assert not a.isna().any().any()
            return a.to_numpy()
        run=cube(values)
        ok=cube('runstatus')=='ok'
        assert set(frame.runstatus)=={'ok','memout','timeout'}
        assert np.isfinite(run).all() and (run>=0.).all() and (run<=3600.).all()
        assert (run[~ok]==3600.).all()
        par=np.where(ok,run,36000.)
        meta['status'+suffix]=frame.runstatus.value_counts().to_dict()
        return run,par,np.log10(1+par)
    return (train[cols],test[cols],cv.loc[train.index].fold.to_numpy(),collision,
            metrics(train,''),metrics(test,'_test'),meta)


def allocate(ref,target,frozen=None):
    """Only the unlabelled feature matrices are available."""
    z=np.vstack([ref,target])-ref.mean(axis=0)
    sd=ref.std(axis=0)
    z/=np.where(sd==0.,1.,sd)
    delta=z[:,None,:]-z[None,:,:]
    K=np.kron(np.exp(-.5*np.mean(delta**2,axis=2)),np.eye(4))
    options=np.arange(len(K)).reshape(-1,4)
    menus=options[:len(ref)]
    targets=options[len(ref):]
    if frozen is not None:
        for path in frozen.values():
            assert path.shape==(8,2) and np.all((path>=0)&(path<menus.size))
            assert np.all(path[:,0]//4==path[:,1]//4) and len(np.unique(path//4))==8
            assert np.all(path[:,0]<path[:,1])
        return K,targets,frozen
    H=np.kron(np.exp(-np.mean(abs(delta),axis=2)),np.eye(4))
    pairs=menus[:,np.array(np.triu_indices(4,1)).T].reshape(-1,2)
    group=np.repeat(np.arange(len(ref)),6)
    main,coeff=pa.allocate(K,H,np.zeros((len(K),1)),pairs,group,targets,menus,k=8,ridge=RIDGE)
    assert coeff==0.
    l,r=pairs.T
    C=K[:,l]-K[:,r]
    A=C[l]-C[r]+RIDGE*np.eye(len(pairs))
    greedy=[]
    for step in range(8):
        eligible=np.flatnonzero(~np.isin(group,group[greedy]))
        v=A[eligible,eligible].copy()
        if greedy:
            X=A[np.ix_(greedy,eligible)]
            v-=np.sum(X*np.linalg.solve(A[np.ix_(greedy,greedy)],X),axis=0)
        greedy.append(int(eligible[v.argmax()]))
    exchange=pa._order(A,np.zeros_like(A),np.zeros(len(A)),group,8,0.)
    paths={p:pairs[idx] for p,idx in [('leading',main),('greedy',greedy),('exchange',exchange)]}
    for order in paths.values():
        assert order.shape==(8,2) and len(np.unique(order//4))==8
        assert np.all(order[:,0]//4==order[:,1]//4)
    return K,targets,paths


def choice(scores):
    win=scores>=scores.max(axis=-1,keepdims=True)-TOL
    return win/win.sum(axis=-1,keepdims=True)


def predictions(K,targets,order,observed):
    """Map the k purchased differences for each of the 24 assignments to probabilities."""
    a,b=order.T
    D=K[:,a]-K[:,b]
    gram=D[a]-D[b]+RIDGE*np.eye(len(order))
    coeff=np.linalg.solve(gram,observed.T)
    slots=(D[targets.ravel()]@coeff).T.reshape(len(PERM),len(targets),4)
    # Independent replay through the public decoder on the ordered submatrix.
    seen=order.ravel()
    check=pa.decode(K[np.ix_(seen,seen)],np.arange(len(seen)).reshape(-1,2),
                    observed[0],query_cross=K[np.ix_(targets.ravel(),seen)],ridge=RIDGE)
    err=abs(check-slots[0].ravel()).max()
    G=np.eye(4)[a%4]-np.eye(4)[b%4]
    # Check every solver assignment independently using the product kernel.
    tasks=K[::4,::4]
    t=a//4
    system=tasks[np.ix_(t,t)]*(G@G.T)+RIDGE*np.eye(len(t))
    dual=np.linalg.solve(system,observed.T)
    alt=np.einsum('ni,ij,ip->pnj',tasks[np.ix_(targets[:,0]//4,t)],G,dual)
    err=max(err,abs(alt-slots).max())
    assert err<1.e-10
    global_score=(G.T@np.linalg.solve(G@G.T+RIDGE*np.eye(len(G)),observed.T)).T[:,None,:]
    inv=np.argsort(PERM)[:,None,:]
    canonical=np.take_along_axis(slots,inv,axis=2)
    for ix,row in enumerate(PERM):
        np.testing.assert_array_equal(canonical[ix][:,row],slots[ix])
    return (choice(canonical),
            choice(np.take_along_axis(global_score,inv,axis=2)),float(err))


def run(cache,out,download,replay=None):
    train,test,fold,collision,(secs,_,logs),(_,par,truth),meta=load(cache,download)
    names=test.index
    strata={'all':np.ones(len(test),bool),'BFT':names.str.startswith('BFT'),
            'tdata':names.str.startswith('tdata'),'digit':names.str.match('^[0-9]')}
    assert np.all(sum(strata[g]*1 for g in ('BFT','tdata','digit'))==1)
    winning=choice(-truth)
    full=choice(-logs.mean(axis=0))
    meta.update(full_training_winner=SOLVERS[int(full.argmax())],test_win_shares=dict(zip(SOLVERS,winning.mean(axis=0))),
                distinct_fastest=int((np.count_nonzero(winning,axis=1)==1).sum()),
                n_assignments=len(PERM),solver_slots=SOLVERS)
    performance=np.stack([truth-truth.min(axis=1,keepdims=True),
                          par-par.min(axis=1,keepdims=True),winning>0],axis=2)
    assert performance.shape==(len(test),4,3)
    histories=[]; scores=[];err=0.
    ledger_input=None if replay is None else pd.read_csv(replay)
    for bank in range(1,11):
        eligible=np.flatnonzero(fold==bank)
        for exclude in ([False,True] if collision in train.index[eligible] else [False]):
            members=eligible[train.index[eligible]!=collision] if exclude else eligible
            frozen=None
            if ledger_input is not None:
                old=ledger_input
                selected=old[(old.bank==bank)&(old.rebuild==exclude)]
                frozen={}
                for name in ('leading','greedy','exchange'):
                    s=selected[selected.policy==name].sort_values('step')
                    assert s.step.tolist()==list(range(1,9))
                    ix=train.index[members].get_indexer(s.train_id)
                    assert np.all(ix>=0)
                    frozen[name]=4*ix[:,None]+s[['left_slot','right_slot']].to_numpy()
            K,targets,paths=allocate(train.to_numpy()[members],test.to_numpy(),frozen)
            for name,order in paths.items():
                for k,(a,b) in enumerate(order,1):
                    histories.append((exclude,bank,name,k,train.index[members[a//4]],a%4,b%4))
            for k in range(1,9):
                def record(name,probability,cost):
                    p=np.broadcast_to(probability,(len(PERM),len(test),4))
                    cost=np.broadcast_to(cost,len(PERM))
                    assert abs(p.sum(axis=-1)-1).max()<1.e-10
                    loss=np.einsum('pma,mac->pmc',p,performance)
                    for group,mask in strata.items():
                        m=loss[:,mask].mean(axis=1)
                        for assignment,(stats,t) in enumerate(zip(m,cost)):
                            scores.append((exclude,bank,name,k,group,int(mask.sum()),assignment,*stats,t))
                record('uniform',np.full(4,.25),0.)
                record('all_train_winner',full,secs.sum())
                record('bank_winner',choice(-logs[members].mean(axis=0)),secs[members].sum())
                for name,path in paths.items():
                    order=path[:k]
                    i=members[order[:,0]//4]
                    a,b=PERM[:,order[:,0]%4],PERM[:,order[:,1]%4]
                    # Only the purchased differences enter either predictor.
                    prob,glob,check=predictions(K,targets,order,logs[i,b]-logs[i,a])
                    err=max(err,check)
                    cost=(secs[i,a]+secs[i,b]).sum(axis=1)
                    record(name,prob,cost)
                    record(name+'_global',glob,cost)
            print('bank',bank,'n',len(members),'remove collision',exclude,flush=True)
    rows=pd.DataFrame(scores,columns=['rebuild','bank','policy','pairs','stratum','tasks','assignment',*MEASURES])
    ledger=pd.DataFrame(histories,columns=['rebuild','bank','policy','step','train_id','left_slot','right_slot'])
    if ledger_input is not None:pd.testing.assert_frame_equal(ledger_input,ledger)
    assert len(rows)==11*9*8*4*24 and len(ledger)==11*3*8
    main=rows[~rows.rebuild]
    total=main[main.stratum=='all']
    res=rows[rows.rebuild]
    affected=int(res.bank.unique().item())
    filtered=pd.concat([total[total.bank!=affected],res[res.stratum=='all']])
    # The full train comparator remains fixed. Its training data cover every instance.
    assert len(total)==len(filtered)==10*9*8*24
    def summary(x,*extra):
        return x.groupby(['policy',*extra],as_index=False)[MEASURES].mean()
    tables={'estimates':summary(total),'banks':summary(total,'bank'),'budgets':summary(total,'pairs'),
            'strata':summary(main,'stratum','tasks'),'assignments':summary(total,'assignment'),
            'drop_collision':summary(filtered),'orders':ledger}
    meta.update(collision_bank=affected,direct_decode_max_abs=err,
                n_banks=10,n_panel_replays_including_rebuild=len(ledger)//8)
    print(tables['estimates'].to_string(index=False))
    print(meta)
    out.mkdir(exist_ok=True,parents=True)
    for name,t in tables.items():
        t.to_csv(out/(name+'.csv'),index=False,float_format='%.12g')
    (out/'audit.json').write_text(json.dumps(meta,indent=2)+'\n')


if __name__=='__main__':
    parser=ArgumentParser()
    parser.add_argument('--cache',type=Path,default=Path('cache/cpmp'))
    parser.add_argument('--out',type=Path,required=True)
    parser.add_argument('--download',action='store_true')
    parser.add_argument('--replay',type=Path,help='Use saved orders.csv to score frozen schedules')
    args=parser.parse_args()
    if not __debug__: raise RuntimeError('Enable assertions')
    with threadpool_limits(1):run(args.cache,args.out,args.download,args.replay)
