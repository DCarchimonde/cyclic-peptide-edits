"""Retrospective product-level stress tests for the archived cross-team replay.

One product has one log value in its source, including duplicate slots, reference
purchases and held-out appearances. The locked structural order is never changed.
"""
from argparse import ArgumentParser
from pathlib import Path
import json
import warnings
import xml.etree.ElementTree as ET
import numpy as np
import pandas as pd
from rdkit import rdBase
from threadpoolctl import threadpool_limits
import sys
sys.path.insert(0,str(Path.cwd()/"scripts"))
import frontier_external as F

POLICIES=F.POLICIES
SRC=F.DIR/'reviewed'
TOL=1.e-7
GRID=(0.,.001,.002,.005,.01,.02,.05,.1)

class Replay:
    def __init__(self,f,k):
        f=f.reset_index(drop=True)
        assert len(f)==52 and f.cluster.nunique()==8
        keys=f.groupby(['source','variant']).ngroup().to_numpy()
        assert len(np.unique(keys))==46
        self.f,self.keys=f,keys
        self.bank=pd.read_csv(SRC/'orders.csv').query('arm=="external"')
        # A common linear coefficient for each unique measurement automatically
        # accounts for a reused product if multiple menu slots map to it.
        p=np.eye(46)[keys]
        idx=dict(zip(f.pair_id,f.index))
        groups=F.L.menus(f)
        self.groups=groups
        self.size=np.array(list(map(len,groups)))
        self.mask=np.arange(max(self.size))[None,:]<self.size[:,None]
        self.q=np.zeros(self.mask.shape,dtype=int)
        self.q[self.mask]=np.concatenate(groups)
        self.Q=keys[self.q]
        self.shape=(len(POLICIES),8,len(groups),max(self.size))
        self.c=np.zeros(self.shape+(46,))
        self.w=np.zeros(len(groups))
        self.orders={}
        self.teams=[]
        for m,ix in enumerate(groups):
            s=f.loc[ix[0]]
            self.teams.append(s.cluster)
            team=f[f.cluster==s.cluster]
            article=team[team.source==s.source]
            bone=article[article.backbone==s.backbone]
            self.w[m]=1/(f.cluster.nunique()*team.source.nunique()*article.backbone.nunique()*bone.group_id.nunique())
        assert abs(self.w.sum()-1.)<1e-14
        for team in sorted(set(self.teams)):
            menus=np.array(self.teams)==team
            for h,pol in enumerate(POLICIES):
                t=self.bank[(self.bank.held==team)&(self.bank.policy==pol)].sort_values('cost')
                left,right=[t[key].map(idx).to_numpy() for key in ('left','right')]
                assert len(t)==8 and np.all(f.cluster.values[left]!=team)
                assert np.array_equal(f.group_id.values[left],f.group_id.values[right])
                assert len(set(f.backbone.values[left]))==8
                self.orders[pol,team]=np.column_stack([left,right])
                d=k[:,left]-k[:,right]
                g=d[left]-d[right]+.25*np.eye(8)
                obs=p[left]-p[right]
                for n in range(1,9):
                    z=d[:,:n]@np.linalg.solve(g[:n,:n],obs[:n])
                    self.c[h,n-1,menus]=z[self.q[menus]]
        self.c[~np.broadcast_to(self.mask,self.shape)]=0.
        # Subtract the same option vector from every score to improve conditioning.
        self.c-=self.c[:,:,:,:1].copy()
        self.c[~np.broadcast_to(self.mask,self.shape)]=0.
        for m,ix in enumerate(groups):
            assert np.max(abs(self.c[:,:,m][:,:,:,keys[ix]]))==0
        self.maps=self.c.reshape(-1,46)
    def collapse(self,labels):
        y=np.empty(46)
        y[self.keys]=labels
        np.testing.assert_allclose(y[self.keys],labels,rtol=0.,atol=1.e-12)
        return y
    def score(self,observed,truth=None):
        # observed and truth have shape (draws,46), returning policy x budget x draw.
        obs=np.atleast_2d(observed)
        y=obs if truth is None else np.atleast_2d(truth)
        s=(self.maps@obs.T).reshape(self.shape+(len(obs),))
        s=np.where(self.mask[...,None],s,-np.inf)
        win=s>=s.max(axis=-2,keepdims=True)-TOL
        r=np.where(self.mask[...,None], y.T[self.Q], -np.inf)
        gap=r.max(axis=1,keepdims=True)-r
        loss=(np.where(win,gap,0.).sum(axis=-2)/win.sum(axis=-2))
        return np.einsum('pbmd,m->pbd',loss,self.w)
    def accuracy(self,y):
        x=self.score(y)[:,:,0]
        z=pd.read_csv(SRC/'budgets.csv').query('arm=="external"').pivot(index='policy',columns='cost',values='regret')
        archived=z.loc[list(POLICIES)].to_numpy()
        np.testing.assert_allclose(x,archived,atol=1.e-11,rtol=0.)
        return float(np.abs(x-archived).max())
    def envelope(self,y,delta):
        # Exact per-direction interval bound over all perturbed reference labels.
        # If no strict winner is certified, abstain to the uniform distribution.
        masked=np.broadcast_to(self.mask,self.shape)
        pred=np.where(masked,self.c@y,-np.inf)
        top=np.argmax(pred,axis=3)
        c0=np.take_along_axis(self.c,top[...,None,None],axis=3)
        diff=c0-self.c
        margin=diff@y
        err=np.sum(np.abs(diff)*delta,axis=-1)
        competitors=masked&(np.arange(self.shape[-1])!=top[...,None])
        certain=np.all((~competitors)|(margin-err>TOL+1.e-13),axis=-1)
        # Recompute feasible winners as a relaxation. Eliminate a choice if any
        # other alternative beats it by more than TOL throughout the box.
        possible=masked.copy()
        for j in range(self.shape[-1]):
            diff=self.c[:,:,:,j:j+1]-self.c
            low=diff@y-np.sum(abs(diff)*delta,axis=-1)
            possible&=(~masked[:,:,:,j:j+1])|(low<=TOL+1.e-13)
        assert (possible.sum(axis=-1)>0).all()
        assert np.all(~certain|(possible.sum(axis=-1)==1))
        truth=y[self.Q]
        gap=truth.max(axis=1,where=self.mask,initial=-np.inf)[:,None]-truth
        unif=(gap*self.mask).sum(axis=1)/self.size
        decided=np.take_along_axis(np.broadcast_to(gap,self.shape),top[...,None],axis=3)[...,0]
        loss=np.where(certain,decided,unif)
        weighted=lambda a:np.einsum('pbm,m->pb',a,self.w)
        # For each policy pair (control, leading) selection quality is linear
        # in true query values conditional on which two options are returned.
        # Bound all possible differences separately, then sum their lower bounds.
        # Matching the same product in both options cancels its own uncertainty.
        gap_c=truth[:,:,None]-truth[:,None,:]
        jitter=delta[self.Q]
        wid=np.where(self.Q[:,:,None]==self.Q[:,None,:],0.,jitter[:,:,None]+jitter[:,None,:])
        both=possible[0:1,:,:,:,None]&possible[1:,:,:,None,:]
        lower=weighted(np.where(both,gap_c-wid,np.inf).min(axis=(-1,-2)))
        upper=weighted(np.where(both,gap_c+wid,-np.inf).max(axis=(-1,-2)))
        return weighted(certain.astype(float)),weighted(loss),lower,upper
    def individual(self,y):
        rows=[]
        for ix in self.groups:
            if len(ix)!=2:continue
            a,b=self.keys[ix]
            key=self.f.loc[ix[0]]
            assert a!=b
            entry=dict(source=key.source,menu=key.group_id,left=str(key['name']),
                       right=str(self.f.loc[ix[1],'name']),gap=y[a]-y[b])
            for pol in POLICIES:
                pos=[j+1 for (p,team),order in self.orders.items() if p==pol for j,pair in enumerate(order) if set(pair)==set(ix)]
                entry[pol+'_n']=len(pos)
                entry[pol+'_first']=pos.count(1)
            for mode in ('tie','reverse'):
                z=y.copy()
                z[[a,b]]=(y[[b,a]] if mode=='reverse' else y[[a,b]].mean())
                for role,inputs in [('all',(z,z)),('references',(z,y)),('targets',(y,z))]:
                    pr=self.score(*inputs)[:,:,0]
                    rows.append({**entry,'mode':mode,'affected':role,
                        **dict(zip(POLICIES,pr.mean(axis=1))),
                        **{p+'_at_2':v for p,v in zip(POLICIES,pr[:,0])}})
        ans=pd.DataFrame(rows)
        assert len(ans)==114 and ans.menu.nunique()==19
        return ans

def inputs():
    f=F.S.check()
    x=f[~f.source.isin(F.primary.EXCLUDE)].reset_index(drop=True)
    return x,F.L.matrices(x)[0],F.S.observed(x)

def save(tab,path):
    tab.to_csv(path,index=False,float_format='%.13g',lineterminator='\n')

def threshold(r,y,controls,scale=.0102,strict=False,weights=None,cost=0):
    """Minimum error radius preserving the original fractional tie rule.

    Each branch chooses the highest-scoring item and a set of co-winners. For
    the lower bound, close the strict inequality for an excluded item at the
    tie tolerance. For a witness enforce a small inward buffer on both sides.
    """
    from itertools import combinations
    from scipy.optimize import Bounds, LinearConstraint, milp
    from scipy.sparse import coo_matrix
    # x0 = radius in units of scale, x1..x46 = normalized perturbations.
    budgets=list(range(8)) if not cost else [cost//2-1]
    n=len(y)
    if weights is None:weights=np.ones(n)
    assert len(weights)==n and weights.max()==1. and weights.min()>=0.
    upper=[1.]*(n+1)
    lower=[0.]+[-1.]*n
    integer=[0]*(n+1)
    payoff={}
    row=[];col=[];data=[];lb=[];ub=[]
    def new(lo,hi,binary=0):
        j=len(lower)
        lower.append(lo);upper.append(hi);integer.append(binary)
        return j
    def add(a,b=-np.inf,d=np.inf):
        for j,z in a.items():
            if z:
                row.append(len(lb));col.append(j);data.append(z)
        lb.append(b);ub.append(d)
    for j in range(1,n+1):
        add({j:1.,0:-1.},d=0.)
        add({j:-1.,0:-1.},d=0.)
    eps=1.e-9 if strict else 0.
    for p in [0,*controls]:
        from collections import defaultdict
        gain=defaultdict(float)
        constant=0.
        for b in budgets:
            for m,size in enumerate(r.size):
                wt=r.w[m]/len(budgets)
                idx=r.Q[m,:size]
                c=r.c[p,b,m,:size]
                D=c[:,None,:]-c[None,:,:]
                diff=D@y
                radius=(np.abs(D)@weights)*scale
                # For fixed winners always use the more permissive condition.
                eligible=np.where((diff+radius>=-TOL-1e-12).all(axis=1))[0]
                assert len(eligible)
                center=wt*y[idx[0]]
                constant+=center
                if len(eligible)==1:
                    i=eligible.item()
                    gain[1+idx[i]]+=wt*scale*weights[idx[i]]
                    constant+=wt*y[idx[i]]-center
                    continue
                flags=[]
                # Branch on a top scorer and the complete set of tied options.
                for top in np.where((diff+radius>=-1e-12).all(axis=1))[0]:
                    others=[h for h in eligible if h!=top and diff[top,h]-radius[top,h]<=TOL+1e-12]
                    for nt in range(len(others)+1):
                        for ts in combinations(others,nt):
                            tied=(top,*ts)
                            inequalities=[]
                            for h in range(size):
                                if h==top:continue
                                if h in tied:
                                    inequalities.extend([(top,h,0.),(h,top,-TOL+eps)])
                                else:
                                    inequalities.append((top,h,TOL+eps))
                            if any(diff[i,h]+radius[i,h]<m-1e-12 for i,h,m in inequalities):continue
                            z=new(0.,1.,1)
                            v=new(-1.,1.)
                            flags.append(z)
                            # v=z times the average normalized error of tied options.
                            a={1+u:count*weights[u]/len(tied) for u,count in zip(*np.unique(idx[list(tied)],return_counts=True))}
                            add({v:1.,z:-1.},d=0.)
                            add({v:-1.,z:-1.},d=0.)
                            add({**{j:-w for j,w in a.items()},v:1.,z:1.},d=1.)
                            add({**a,v:-1.,z:1.},d=1.)
                            gain[z]+=wt*y[idx[list(tied)]].mean()-center
                            gain[v]+=wt*scale
                            for i,h,margin in inequalities:
                                bound=margin-diff[i,h]+radius[i,h]
                                if bound<=0.:continue
                                nonzero=np.flatnonzero(D[i,h])
                                norm=max(radius[i,h],abs(margin-diff[i,h]))
                                line={1+j:D[i,h,j]*scale*weights[j]/norm for j in nonzero}
                                line[z]=-bound/norm
                                add(line,b=-radius[i,h]/norm)
                assert len(flags)
                add({z:1. for z in flags},1.,1.)
        payoff[p]=(gain,constant)
    # Constrain mean reduction to be nonpositive. A small extra loss ensures
    # negative witnesses, even in a numerical solve.
    for control in controls:
        base,bl=payoff[0]
        ref,rl=payoff[control]
        add({j:(base[j]-ref[j])*1.e3 for j in set(base)|set(ref)},
            d=1.e3*((-1e-8 if strict else 0.)-bl+rl))
    A=coo_matrix((data,(row,col)),shape=(len(lb),len(lower))).tocsc()
    with warnings.catch_warnings():
        warnings.filterwarnings('ignore',message='Unrecognized options detected.*threads.*')
        ans=milp(np.r_[1.,np.zeros(len(lower)-1)],integrality=np.array(integer),
             bounds=Bounds(lower,upper),constraints=LinearConstraint(A,lb,ub),
             options={'threads':1,'mip_rel_gap':1.e-8,'time_limit':90.})
    if ans.x is None or not ans.success:raise RuntimeError(ans.message)
    delta=scale*weights*ans.x[1:n+1]
    assert (abs(delta)<=weights*scale*ans.x[0]+1.e-8).all()
    val=r.score(y+delta)[:,budgets,0].mean(axis=1)
    if strict and any(val[h]>=val[0] for h in controls):raise ArithmeticError((ans.message,val))
    stats={'cost':cost,'control':'+'.join(POLICIES[h] for h in controls),'type':'witness' if strict else 'relaxation',
           'outer_limit':scale,'min_radius_dual':float(scale*ans.mip_dual_bound),
           'solution_radius':float(scale*ans.x[0]),'constraint_rows':len(lb),
           'binary_variables':int(sum(integer)),'optimizer_gap':float(ans.mip_gap),
           'success':bool(ans.success),**{p+'_rescored':float(x) for p,x in zip(POLICIES,val)}}
    return stats,delta


def direct(r,k,y):
    """Check all budget losses using the repository's Cholesky decoder."""
    labels=y[r.keys]
    pr=np.zeros((3,8))
    for h,p in enumerate(POLICIES):
        for team in sorted(set(r.teams)):
            mask=np.array(r.teams)==team
            groups=[r.groups[i] for i in np.flatnonzero(mask)]
            order=r.orders[p,team]
            dy=labels[order[:,0]]-labels[order[:,1]]
            ix,starts,probs,_=F.probabilities(k,order,dy,groups)
            losses,_=F.summarize(labels[ix],starts,probs)['hard']
            pr[h]+=r.w[mask]@losses
    other=r.score(y)[:,:,0]
    np.testing.assert_allclose(pr,other,rtol=0.,atol=1.e-11)
    return float(np.max(np.abs(pr-other)))


def reported(r,y):
    """Read the printed six Thorpe SD values. Every other product stays fixed."""
    tab=ET.parse(F.S.XML).find('.//table-wrap[@id="tab1"]')
    a=[[''.join(c.itertext()).strip() for c in row] for row in tab.iter('tr')]
    assert ''.join(a[0][5].split())=='logPapp'
    t={row[0].split()[0]:[float(x.replace('−','-')) for x in row[5].split('±')]
       for row in a[1:] if '±' in row[5]}
    v=np.zeros_like(y)
    for i in r.f.index[r.f.source=='2024_Thorpe']:
        j=r.keys[i]
        u,v[j]=t[r.f.variant[i]]
        assert abs(y[j]-u)<1.e-12
    assert np.count_nonzero(v)==6
    return v


def bounds(r,y,scenarios):
    rows=[]
    for name,delta in scenarios:
        cert,loss,lo,hi=r.envelope(y,delta)
        for cost in range(0,17,2):
            def at(v):
                return v[:,cost//2-1] if cost else v.mean(axis=1)
            rows.append(dict(scenario=name,cost=cost,
                **{p+'_cert':x for p,x in zip(POLICIES,at(cert))},
                **{p+'_fallback':x for p,x in zip(POLICIES,at(loss))},
                **{p+'_lower':x for p,x in zip(POLICIES[1:],at(lo))},
                **{p+'_upper':x for p,x in zip(POLICIES[1:],at(hi))}))
    return pd.DataFrame(rows)


def stress(r,y,scenarios,seed=20261214,n=8192):
    # Common random numbers across scales, policies, folds, and affected roles.
    gen=np.random.default_rng(seed)
    u=gen.uniform(-1.,1.,size=(n,len(y)))
    z=gen.normal(size=u.shape)
    rows=[]
    for name,delta in scenarios:
        if np.max(delta)==0:continue
        _,_,lo,hi=r.envelope(y,delta)
        for model,x in [('uniform',u),('normal',z)]:
            a=y+x*delta
            for role in ('all','references'):
                s=np.concatenate([r.score(w,None if role=='all' else y)
                                  for w in np.array_split(a,n//256)],axis=-1)
                if model=='uniform':
                    diff=s[1:]-s[:1]
                    assert np.all(diff>=lo[...,None]-1.e-12)
                    assert np.all(diff<=hi[...,None]+1.e-12)
                for cost,t in [(0,s.mean(axis=1)),(2,s[:,0])]:
                    d=np.minimum(t[1],t[2])-t[0]
                    rows.append(dict(scenario=name,model=model,affected=role,cost=cost,
                        draws=n,seed=seed,**dict(zip(POLICIES,t.mean(axis=1))),
                        fraction_better_both=float(np.mean(d>1.e-12)),
                        **dict(zip(['diff_q025','diff_q50','diff_q975'],np.quantile(d,[.025,.5,.975])))))
    return pd.DataFrame(rows)


def run(out):
    out.mkdir(parents=True,exist_ok=True)
    f,k,labels=inputs()
    r=Replay(f,k)
    y=r.collapse(labels)
    sd=reported(r,y)
    baseline=r.score(y)[:,:,0]
    info=dict(menus=len(r.groups),binary=int((r.size==2).sum()),teams=len(set(r.teams)),
              products=len(y),slots=len(r.keys),archive_error=r.accuracy(y),
              cholesky_error=direct(r,k,y),baseline=dict(zip(POLICIES,baseline.mean(axis=1))))
    individuals=r.individual(y)
    save(individuals,out/'individual.csv')
    scenarios=[(f'absolute_{b:g}',np.full_like(y,b)) for b in GRID]+[('thorpe_sd',sd)]
    save(bounds(r,y,scenarios),out/'bounds.csv')
    save(stress(r,y,scenarios),out/'stress.csv')
    print('Stress tests completed.',info,flush=True)
    rows=[]
    products=f[['source','variant']].copy()
    products['index']=r.keys
    products=products.drop_duplicates().sort_values('index').set_index('index')
    assert np.array_equal(products.index,np.arange(len(y)))
    products['sd_scale']=sd
    for scenario,scale,unit,weights in [
            ('absolute',.0102,1.,np.ones_like(y)),
            ('thorpe_sd',2*sd.max(),sd.max(),sd/sd.max())]:
        for cost in (0,2):
            start=len(rows)
            cases=[((1,),False),((2,),False),((1,2),False),((1,2),True)]
            for controls,strict in cases:
                meta,delta=threshold(r,y,controls,scale,strict,weights,cost)
                meta.update(scenario=scenario,dual_units=meta['min_radius_dual']/unit,
                            solution_units=meta['solution_radius']/unit)
                if strict:
                    meta['cholesky_error']=direct(r,k,y+delta)
                    col=scenario+('_mean' if cost==0 else '_cost2')
                    products[col]=delta
                    save(products,out/'witness.csv')
                    saved=pd.read_csv(out/'witness.csv',dtype={'variant':str})
                    assert saved.variant.tolist()==products.variant.tolist()
                    q=y+saved[col].to_numpy()
                    direct(r,k,q)
                    pr=r.score(q)[:,:,0]
                    check=pr.mean(axis=1) if cost==0 else pr[:,0]
                    assert check[0]>max(check[1:])
                rows.append(meta)
                save(pd.DataFrame(rows),out/'threshold.csv')
                print(meta,flush=True)
            assert all(a['min_radius_dual']<=rows[-1]['solution_radius']+1.e-9 for a in rows[start:])
    (out/'checks.json').write_text(json.dumps(info,indent=2)+'\n')


if __name__=='__main__':
    args=ArgumentParser(description=__doc__)
    args.add_argument('--out',type=Path,required=True)
    if not __debug__:raise RuntimeError('Run Python with assertions enabled.')
    with threadpool_limits(1),rdBase.BlockLogs():
        run(args.parse_args().out)
