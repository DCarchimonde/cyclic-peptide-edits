"""Reallocate direct purchases after removing entire menus with mixed Ly durations.

No outcomes are used during allocation. All data are retrospective. The
original archived 23-menu results are consulted only by --root for checks.
"""
from pathlib import Path
import hashlib,sys,argparse,json,itertools
import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

HERE=Path(__file__).resolve().parent
GRID=tuple(range(2,17,2))
POLICIES=('direct','safe','complete','exposure')
RADII=(0.,.01,.05)
POOLS={'archive':(52,23,46),'matched_Ly_time':(48,21,42),'omit_Ly':(46,20,40)}
FEE=800

def dump(frame,path):
    frame.to_csv(path,index=False,float_format='%.13g',lineterminator='\n')

def select(f):
    ly=f[f.source=='2024_Ly']
    mixed=ly.groupby('group_id').ly_hours.nunique()
    bad=f.group_id.isin(mixed[mixed>1].index)
    assert set(f.name[bad])=={'14c','14d','18c','18d'} and len(ly)==6
    return {'archive':f,'matched_Ly_time':f[~bad],'omit_Ly':f[f.source!='2024_Ly']}

def blocks(pool):
    for team,q in pool.groupby('cluster'):
        groups=[]; weights=[]
        for _,g in q.groupby('group_id',sort=False):
            r=g.iloc[0]
            s=q[q.source==r.source]
            w=1/(q.source.nunique()*s.backbone.nunique()*s[s.backbone==r.backbone].group_id.nunique())
            groups.append(g.index.to_numpy())
            weights.append(w)
        assert abs(sum(weights)-1)<1e-12
        yield team,groups,weights

def choose_original(q,weight,products,K,mu,sigma,archive=False):
    import budget_joint as b
    import direct_guarantee as dg
    parts=b.components(q,weight,products)
    C=K+.125*np.eye(len(K)); order=np.empty((0,2),int)
    table,_=b.frontier(C,mu,sigma,order,parts)
    def direct_score(plan,y):
        regret,hit=b.evaluate(plan,parts,order,mu,y,y,C,'direct',q,products,weight)
        return regret,hit
    def protected_score(ids,mp,e,y):
        visible=np.full_like(y,np.nan)
        visible[list(ids)]=y[list(ids)]
        loss=hit=0.
        for m,ii,w,p in mp:
            pr,gain=dg.protected(p,visible[ii],e if archive or not e else e+1e-12)
            yc=y[m]
            np.testing.assert_allclose(yc,y[ii],rtol=0,atol=1e-12)
            assert (pr-p)@yc+1e-12>=gain>=0.
            loss+=w*((yc.max()-yc)@pr)
            hit+=w*((yc>=yc.max()-b.TOL)@pr)
        return loss,hit
    for B in GRID:
        plan=b.choose(table,B,1,[0])
        yield 'direct',0.,B,plan[1][2],plan[0],lambda y,plan=plan:direct_score(plan,y)
    for e in RADII:
        tables,mp=dg.design(parts,C,mu,sigma,e)
        for policy,B in itertools.product(POLICIES[1:],GRID):
            score,(_,_,ids),_=b.choose(tables[policy],B,1)
            yield policy,e,B,ids,score,lambda y,ids=ids,mp=mp,e=e:protected_score(ids,mp,e,y)

def allocate(f,K,sigma,chooser,dest):
    products=list(zip(f.source,f.variant))
    mu=f.prior.to_numpy()
    objects=[]; plans=[]; summary=[]
    for version,pool in select(f).items():
        shape=(len(pool),pool.group_id.nunique(),pool[['source','variant']].drop_duplicates().shape[0])
        assert shape==POOLS[version] and pool.cluster.nunique()==8
        summary.append(dict(pool=version,slots=shape[0],menus=shape[1],products=shape[2],
                            sources=pool.source.nunique(),teams=pool.cluster.nunique()))
        for team,groups,w in blocks(pool):
            valid=set(np.concatenate(groups))
            for policy,e,cap,chosen,score,decoder in chooser(groups,w,products,K,mu,sigma,version=="archive"):
                assert set(chosen)<=valid and len(chosen)<=cap
                assert len({products[k] for k in chosen})==len(chosen)
                bought=' '.join(f.pair_id[list(chosen)])
                plans.append(dict(pool=version,team=team,policy=policy,radius=e,cap=cap,
                                  items=len(chosen),criterion=score,bought=bought))
                objects.append((groups,w,decoder))
    assert len(objects)==3*8*8*10
    frame=pd.DataFrame(plans)
    dump(frame,dest/'plans.csv'); dump(pd.DataFrame(summary),dest/'pools.csv')
    return frame,objects

def evaluate(f,plans,objects,src):
    vals=pd.read_csv(src/'outcomes.csv',float_precision='round_trip')
    assert f.pair_id.tolist()==vals.pair_id.tolist()
    y=vals.centered_ticks.to_numpy(float)/100.
    assert (f.assign(y=y).groupby(['source','variant']).y.nunique()==1).all()
    mu=f.prior.to_numpy()
    estimates=[]
    for (groups,w,decoder),pool in zip(objects,plans.pool):
        loss,hit=decoder(vals.archival_log10.to_numpy() if pool=='archive' else y)
        base=0.
        for g,t in zip(groups,w):
            p=mu[g]>=max(mu[g])-1e-7
            base+=t*(max(y[g])-y[g][p].mean())
        estimates.append(dict(baseline=base,regret=loss,hit=hit))
    result=pd.concat([plans,pd.DataFrame(estimates)],axis=1)
    assert not result.duplicated(['pool','team','policy','radius','cap']).any()
    assert np.isfinite(result.regret).all()
    assert (result.query('policy!="direct"').eval('regret - baseline')<1e-11).all()
    return result

def verify_archive(frame,root):
    f=root/'results/value'
    budget=pd.read_csv(f/'budget/cells.csv',keep_default_na=False).query('arm=="external" and price=="1" and prior=="NH" and policy=="direct"')
    budget['radius']=0.
    protected=pd.read_csv(f/'protected/cells.csv',keep_default_na=False).query('arm=="external" and price=="1" and prior=="NH"')
    old=pd.concat([budget,protected],ignore_index=True).rename(columns={'budget':'cap','spend':'items'})
    keys=['team','policy','radius','cap']
    original=frame.query('pool=="archive"').sort_values(keys).reset_index(drop=True)
    old=old.sort_values(keys).reset_index(drop=True)
    assert len(old)==len(original)==640 and (original[keys+['bought','items']]==old[keys+['bought','items']]).all().all()
    err=max(abs(original[c]-old[c]).max() for c in ['criterion','regret','hit'])
    assert err<1e-10
    print('Original archive reproduced for 640 cells. Maximum absolute difference',err)

def summarize(frame,f,dest):
    profiles=[]; omissions=[]; productsets={}
    ids={r.pair_id:(r.source,r.variant) for r in f.itertuples()}
    for (pool,policy,e,B),g in frame.groupby(['pool','policy','radius','cap'],sort=False):
        assert g.team.nunique()==len(g)==8
        total=int(g['items'].sum())
        keys={ids[k] for cells in g.bought for k in cells.split()}
        assert len(keys)==total
        productsets[pool,policy,e,B]=keys
        loo=(g.regret.sum()-g.regret)/7
        header=dict(pool=pool,policy=policy,radius=e,cap=B)
        for t,r in zip(g.team,loo):omissions.append(dict(**header,dropped=t,regret_7=r))
        profiles.append(dict(**header,items=total,mean_items=total/8,total_CNY=total*FEE,mean_CNY=total*FEE/8,
                  baseline=g.baseline.mean(),mean_regret=g.regret.mean(),mean_hit=g.hit.mean(),
                  min_delete_one=loo.min(),max_delete_one=loo.max(),pass_002=int((loo<=.02+1e-10).sum())))
    profiles=pd.DataFrame(profiles)
    dump(profiles,dest/'profiles.csv'); dump(pd.DataFrame(omissions),dest/'deletions.csv')
    avg=profiles.groupby(['pool','policy','radius'],as_index=False)[['baseline','mean_regret','mean_hit','items']].mean()
    dump(avg,dest/'over_caps.csv')
    selections=[]; sets={}; contrasts=[]
    for threshold in [.01,.02,.03]:
        for test,col in [('mean','mean_regret'),('all_deletions','max_delete_one')]:
            for (pool,policy,e),t in profiles.groupby(['pool','policy','radius'],sort=False):
                ok=t[t[col]<=threshold+1e-10].sort_values(['items','cap'])
                header=dict(target=threshold,criterion=test,pool=pool,policy=policy,radius=e)
                if ok.empty:
                    selections.append(dict(**header,attained=0))
                    continue
                row=ok.iloc[0]
                selections.append(dict(target=threshold,criterion=test,attained=1,**row.to_dict()))
                if threshold==.02 and e==0.:
                    sets[pool,test,policy]=productsets[pool,policy,e,row.cap]
            for pool in POOLS:
                for left,right in itertools.combinations(POLICIES,2):
                    if threshold!=.02 or (pool,test,left) not in sets or (pool,test,right) not in sets:continue
                    a,b=sets[pool,test,left],sets[pool,test,right]
                    nl,nr=len(a-b),len(b-a)
                    contrasts.append(dict(pool=pool,criterion=test,left=left,right=right,shared=len(a&b),
                      only_left=nl,only_right=nr,listed_right_minus_left_CNY=FEE*(nr-nl),
                      boundary_if_non_nested=max(nl,nr)/min(nl,nr) if nl*nr else ''))
    chosen=pd.DataFrame(selections)
    dump(chosen,dest/'thresholds.csv');dump(pd.DataFrame(contrasts),dest/'overlap_002.csv')
    rows=[]; allowed=set(zip(select(f)['matched_Ly_time'].source,select(f)['matched_Ly_time'].variant))
    for p in f.drop_duplicates(['source','variant']).itertuples():
        key=(p.source,p.variant)
        flags={test+'_'+name:int(key in sets['matched_Ly_time',test,name])
               for test in ['mean','all_deletions'] for name in POLICIES}
        rows.append(dict(team=p.cluster,source=p.source,variant=p.variant,product_name=p.name,
               ly_hours=p.ly_hours,eligible_42=int(key in allowed),excluded_reason='' if key in allowed else 'mixed_16h_17h_within_menu',
               **flags,evidence_type='',document_key='',synthesis_CNY='',assay_CNY='',repeat_CNY='',failure_CNY='',other_CNY=''))
    assert len(rows)==46 and sum(r['eligible_42'] for r in rows)==42
    dump(pd.DataFrame(rows),dest/'ledger_template.csv')
    print(chosen.query('target==.02 and radius==0 and pool!="archive"')[['criterion','pool','policy','cap','items','mean_CNY','mean_regret','max_delete_one','pass_002']].to_string(index=False))
    print(avg.query('radius==0').to_string(index=False))

def paired(frame,dest):
    # Empirical bootstrap distribution on eight equal teams without Monte Carlo.
    from math import factorial
    vectors=[]; mass=[]
    for draw in itertools.combinations_with_replacement(range(8),8):
        n=np.bincount(draw,minlength=8)
        vectors.append(n)
        mass.append(factorial(8)//int(np.prod([factorial(int(k)) for k in n])))
    matrix=np.array(vectors)
    assert matrix.shape==(6435,8) and sum(mass)==8**8
    res=[]
    for pool,d in frame[frame.radius==0].groupby('pool'):
        grouped=d.groupby(['team','policy']).regret.mean().unstack()
        grouped['NH']=d.groupby('team').baseline.first()
        for a,b in itertools.combinations(['NH',*POLICIES],2):
            diff=(grouped[a]-grouped[b]).to_numpy()
            x=matrix@diff/8
            ix=np.argsort(x)
            weights=np.cumsum(np.asarray(mass)[ix])
            lo,hi=x[ix][np.searchsorted(weights,np.array([.025,.975])*8**8)]
            omit=(diff.sum()-diff)/7
            res.append(dict(pool=pool,left=a,right=b,regret_left_minus_right=diff.mean(),
                   bootstrap_p025=lo,bootstrap_p975=hi,min_delete_one=omit.min(),max_delete_one=omit.max(),
                   left_lower=int((diff<-1e-10).sum()),equal=int((abs(diff)<=1e-10).sum()),
                   right_lower=int((diff>1e-10).sum())))
    dump(pd.DataFrame(res),dest/'paired_teams.csv')

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--root',type=Path,help='Optional upstream B_PAMPA directory for original-engine comparison')
    p.add_argument('--inputs',type=Path,default=HERE/'inputs')
    p.add_argument('--out',type=Path,required=True)
    a=p.parse_args()
    if not __debug__:raise SystemExit('Enable assertions')
    if a.out.exists() and any(a.out.iterdir()):raise ValueError('Choose a new output folder')
    a.out.mkdir(exist_ok=True,parents=True)
    if a.root:
        sys.path.insert(0,str(a.root.resolve()/'scripts'))
        choose=choose_original
    else:
        from engine import allocate_menu_sets as choose
    f=pd.read_csv(a.inputs/'slots.csv',dtype={'variant':str,'ly_hours':str},keep_default_na=False,float_precision='round_trip')
    K=np.loadtxt(a.inputs/'gram.csv',delimiter=',')
    sigma=json.loads((a.inputs/'calibration.json').read_text())['sigma']
    plans,objects=allocate(f,K,sigma,choose,a.out)
    print('Plan SHA-256',hashlib.sha256((a.out/'plans.csv').read_bytes()).hexdigest())
    frame=evaluate(f,plans,objects,a.inputs)
    if a.root:verify_archive(frame,a.root)
    dump(frame,a.out/'cells.csv');summarize(frame,f,a.out);paired(frame,a.out)

if __name__=='__main__':
    with threadpool_limits(limits=1):main()
