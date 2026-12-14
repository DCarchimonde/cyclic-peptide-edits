"""Retrospective reallocation from contrasts. Run from anywhere with --out DIR."""
import argparse, csv, hashlib, json, math, sys
from dataclasses import dataclass
from itertools import combinations
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.linalg import block_diag
from scipy.special import ndtr
from threadpoolctl import threadpool_limits
from rdkit import rdBase, Chem
from rdkit.Chem.Scaffolds import MurckoScaffold
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'scripts'))
import batch_scale as dev
import partial_scale as devpart
import formula_decision as formula
from macro_inventory import SHA as macro_sha
DIR=ROOT/'results/closure'
TOL=1.e-7
POLICIES=('conditional','zero_innovation','lower_bound','kg','diverse')
PRICES=(0.,.01,.025,.05,.10,.20)

def top(m):
    p=(m>=m.max()-TOL).astype(float)
    return p/p.sum()

def positive(d,v):
    if v < 1.e-15:
        return max(d,0.)
    s=math.sqrt(v)
    return max(0.,s*.3989422804014327*math.exp(-.5*d*d/v)+d*ndtr(d/s))

def emax(m,u):
    """E[max_j (m_j+u_j Z)] - max m for a standard normal innovation."""
    if len(m)==2:
        return positive(-abs(m[0]-m[1]),(u[0]-u[1])**2)
    # Each slope jump at a breakpoint contributes a normal call option.
    env=[]
    for s,h in sorted(zip(u,m)):
        x=-math.inf
        while env:
            z,b,l=env[-1]
            if s-z<1.e-13:
                if h<b:break
                env.pop()
                continue
            x=(b-h)/(s-z)
            if x<=l:env.pop()
            else:break
        if not env or s-env[-1][0]>=1.e-13:
            env.append((s,h,x if env else -math.inf))
    return sum((s-env[i-1][0])*positive(-abs(x),1.) for i,(s,h,x) in enumerate(env) if i)

@dataclass
class Group:
    key:str
    block:str
    items:np.ndarray
    p:np.ndarray
    weight:float

@dataclass
class Component:
    ids:tuple
    groups:list
    mu:np.ndarray
    cov:np.ndarray
    starts:tuple

@dataclass
class Study:
    name:str
    team:str
    parts:list
    caps:list
    answer:dict

def prepare(f,mu,C,y,weights):
    graph=[]
    for key,g in f.groupby('group_id',sort=False):
        graph.append((key,g.index.to_numpy(),set(g.pid)))
    sets=[frozenset(s) for _,_,s in graph]
    # Reduce separate within-menu score vectors to one coherent product-contrast model.
    def linked():
        ix=set(range(len(sets)))
        while ix:
            connected={min(ix)}
            while True:
                keys=set().union(*(sets[j] for j in connected))
                ext={i for i in ix if keys.intersection(sets[i])}
                if connected==ext: break
                connected=ext
            ix-=connected
            yield sorted(connected)
    parts=[]
    for component in linked():
        ids=tuple(sorted(set().union(*(sets[i] for i in component))))
        n=len(ids)
        groups=[]; starts=set(); flat=[]; pos=[]
        for k in component:
            key,g,s=graph[k]
            ix=np.array([ids.index(i) for i in f.pid.loc[g]])
            assert len(ix)==len(s)
            groups.append(Group(key,f.block.loc[g[0]],ix,top(mu[g]),weights[key]))
            starts.update(combinations(sorted(ix),2))
            flat.extend(g);pos.extend(ix)
        H=block_diag(*(np.eye(len(g.p))-1/len(g.p) for g in groups))
        A=np.linalg.pinv(H@np.eye(n)[pos],rcond=1.e-10)
        model=Component(ids,groups,A@mu[flat],A@C[np.ix_(flat,flat)]@A.T,tuple(sorted(starts)))
        parts.append(model)
    answers={}
    for r in f.itertuples():
        assert abs(answers.setdefault(r.pid,float(y[r.Index]))-y[r.Index])<1.e-9
    return parts,answers

def studies(path):
    f=dev.data()
    tables={s:q.reset_index(drop=True) for s,q in f.groupby('source')}
    assert not any(dev.L.separation(*tables.values()).values())
    K={s:dev.L.base.design_matrix(q[dev.L.STRUCTURE]) for s,q in tables.items()}
    for s,q in tables.items():
        donor,=set(tables)-{s}
        d=tables[donor]
        sigma,_=devpart.dispersion(d,K[donor])
        mu=dev.prior(d,dev.observed(d),q)
        q=q.assign(pid=q.variant_id.astype(str),block=q.protocol_id)
        n=q.pid.nunique()
        c=(K[s]+.125*np.eye(len(q)))*sigma**2
        parts,answers=prepare(q,mu,c,dev.observed(q),dict.fromkeys(q.group_id,1.))
        yield Study(s,'all',parts,[int(n*t) for t in [.1,.25,.5,.75,1]],answers)
    src=DIR/'strict_pricing/inputs'
    hist=pd.read_csv(src/'slots.csv',keep_default_na=False,dtype=str)
    hval=pd.read_csv(src/'outcomes.csv')
    assert (hist.pair_id==hval.pair_id).all()
    y=hval.centered_ticks.to_numpy()/100
    gram=np.loadtxt(src/'gram.csv',delimiter=',')
    scale=json.loads((src/'calibration.json').read_text())['sigma']
    keep=hist.groupby('group_id').ly_hours.transform('nunique').eq(1)
    q=hist[keep].assign(pid=hist.source+'_'+hist.variant,block=hist.cluster)
    assert (len(q),q.group_id.nunique(),q.pid.nunique())==(48,21,42)
    for t,team in q.groupby('cluster'):
        w={}
        for key,g in team.groupby('group_id'):
            s=team[team.source==g.source.iat[0]]
            b=s[s.backbone==g.backbone.iat[0]]
            w[key]=team.group_id.nunique()/(team.source.nunique()*s.backbone.nunique()*b.group_id.nunique())
        parts,answers=prepare(team,hist.prior.to_numpy(float),scale**2*(gram+.125*np.eye(len(hist))),y,w)
        yield Study('time_screened',t,parts,list(range(2,17,2)),answers)
    if path is None:return
    assert hashlib.sha256(path.read_bytes()).hexdigest()==macro_sha
    q=pd.read_csv(DIR/'macro/prior.csv')
    raw=pd.read_csv(path)
    idx=q.pair_id.str.slice(1).astype(int).to_numpy()-1
    smiles=raw.SMILES.to_numpy()[idx]
    features=formula.kernel(smiles)
    scaff=[MurckoScaffold.MurckoScaffoldSmiles(mol=Chem.MolFromSmiles(s)) for s in smiles]
    # Connect all groups sharing a typed scaffold, independently of the allocation model.
    from scipy.sparse import csr_matrix
    from scipy.sparse.csgraph import connected_components
    gid=pd.factorize(q.group_id)[0]
    x=csr_matrix((np.ones(len(gid)),(gid,pd.factorize(np.asarray(scaff))[0])))
    k,b=connected_components(x@x.T,directed=False)
    assert k==106
    q=q.assign(pid=q.pair_id,block=b[gid])
    for mode in ['historical','singletons']:
        parts,answers=prepare(q,q[mode].to_numpy(),.16*(.75*features+.25*np.eye(len(q))),raw.logPeff.to_numpy()[idx],dict.fromkeys(q.group_id,1.))
        yield Study('macro_'+mode,'all',parts,[69,172,173,346,519,693],answers)

def posterior(part,obs,blind=False):
    """One independent innovation per revealed contrast, no absolute levels."""
    u=part.mu.copy(); c=part.cov.copy()
    if len(obs)<2:return u,c
    i=next(iter(obs))
    for j in list(obs)[1:]:
        v=c[:,j]-c[:,i]; d=v[j]-v[i]
        assert d>1e-12
        if not blind:u+=v*((obs[j]-obs[i])-(u[j]-u[i]))/d
        c-=np.outer(v,v)/d
    for j in obs:
        assert abs((u[j]-u[i])-((part.mu[j]-part.mu[i]) if blind else obs[j]-obs[i]))<1.e-8
    return u,c

def pair_values(u,c):
    return [[positive(u[j]-u[i],c[j,j]+c[i,i]-2*c[i,j]) for j in range(len(u))] for i in range(len(u))]

def value_bound(part,obs,mat):
    """Conditional upper bound on full-minus-current protected gain."""
    total=0.
    for g in part.groups:
        s=[i for i in g.items if i in obs]
        missing=[i for i in g.items if i not in obs]
        if not missing:continue
        best=max(s,key=obs.get) if s else None
        for i,p in zip(g.items,g.p):
            if not p:continue
            if i in obs:gain=sum(mat[best][j] for j in missing)
            else:gain=sum(mat[i][j] for j in missing)+(mat[i][best] if s else 0.)
            total+=g.weight*p*gain
    return total

def protected_marginal(part,obs,act,mat):
    gain=0.
    for g in part.groups:
        s=[i for i in g.items if i in obs]
        a=[i for i in act if i in g.items]
        if len(s)+len(a)<2 or not a:continue
        if not s:
            i,j=a
            gain+=g.weight*sum(p*(mat[i][j] if k==i else mat[j][i] if k==j else 0.) for k,p in zip(g.items,g.p))
        else:
            j,=a
            b=max(s,key=obs.get)
            gain+=g.weight*sum(p*(mat[b][j] if k in obs else mat[j][b] if k==j else 0.) for k,p in zip(g.items,g.p))
    return gain

def alternatives(part,obs,mode):
    if len(obs)==len(part.ids):return None
    u,c=posterior(part,obs,mode=='zero_innovation')
    mat=pair_values(u,c)
    if mode=='zero_innovation':obs={i:u[i] for i in obs}
    bound=value_bound(part,obs,mat)
    actions=tuple((i,) for i in range(len(u)) if i not in obs) if obs else part.starts
    proposals=[]
    for action in actions:
        if mode=='kg':
            i,j=action if not obs else (next(iter(obs)),action[0])
            v=c[:,j]-c[:,i]
            v=v/math.sqrt(v[j]-v[i])
            gain=sum(g.weight*emax(u[g.items],v[g.items]) for g in part.groups)
        elif mode in ('lower_bound','diverse'):
            original=pair_values(part.mu,part.cov)
            def fixed(paid):
                result=0.
                for g in part.groups:
                    ix=[i for i in g.items if i in paid]
                    for i,p in zip(g.items,g.p):
                        if not p or i not in paid:continue
                        def score(j):
                            if mode=='diverse':return part.cov[i,i]+part.cov[j,j]-2*part.cov[i,j]
                            return original[i][j]
                        result+=g.weight*p*max(score(j) for j in ix)
                return result
            gain=fixed(set(obs).union(action))-fixed(set(obs))
        else:
            gain=protected_marginal(part,obs,action,mat)
            assert -1e-12<=gain<=bound+1.e-9
        proposals.append((round(gain/len(action),12),action))
    score,action=max(proposals,key=lambda v:v[0])
    return (score,action,bound/len(action))

def path(parts,read,mode,cap,price=0.,rule='certified'):
    """No target values accessible here except via the sequential read function."""
    observed=[{} for _ in parts]
    active=[alternatives(p,{},mode) for p in parts]
    bought=[];steps=[]; upper=0.
    # Enforce equal actual spend at fixed caps without dummy singleton starts.
    target=min(cap,sum(len(p.ids) for p in parts))
    opens=0
    large=sum(len(p.ids)>2 for p in parts)
    def permits(i):
        k=len(active[i][1])
        remaining=target-len(bought)-k
        n=len(parts[i].ids)
        after=opens+(-1 if k==1 else n-2)
        odd_possible=large-int(k==2 and n>2)>0
        return remaining>=0 and (after>0 or remaining%2==0 or (remaining>=3 and odd_possible))

    while len(bought)<target:
        left=cap-len(bought)
        feasible=[i for i,x in enumerate(active) if x and len(x[1])<=left]
        if not price:
            feasible=[i for i in feasible if permits(i)]
            assert feasible
        if not feasible:break
        upper=max(active[i][2] for i in feasible)
        if price and rule=='certified':
            feasible=[i for i in feasible if active[i][2]>price+1.e-12]
            if not feasible:break
        choice=max(feasible,key=lambda i:active[i][0])
        score,action,bd=active[choice]
        if price and rule=='myopic' and score<=price:break
        keys=tuple(parts[choice].ids[i] for i in action)
        n=len(parts[choice].ids)
        opens+=-1 if len(keys)==1 else n-2
        large-=int(len(keys)==2 and n>2)
        values=read(keys)
        observed[choice].update(zip(action,values))
        bought+=keys
        steps.append(keys)
        active[choice]=alternatives(parts[choice],observed[choice],mode)
    if not price:assert len(bought)==target
    return observed,bought,steps,upper

def evaluate(st,seen):
    records=[]
    for part,obs in zip(st.parts,seen):
        y=np.array([st.answer[i] for i in part.ids])
        u,_=posterior(part,obs)
        for g in part.groups:
            s=[i for i in g.items if i in obs]
            actual=y[g.items]
            best=actual.max()
            initial=float(g.p@(best-actual))
            gain=sum(p*(max(obs[j] for j in s)-obs[i]) for i,p in zip(g.items,g.p) if i in obs)
            p=g.p.copy()
            if s:
                mask=np.isin(g.items,s)
                p[mask]=p[mask].sum()*top(y[np.array(s)])
            final=float(p@(best-actual))
            assert abs(initial-final-gain)<1.e-8 and final<=initial+1.e-8
            hit=float(p@(best-actual<=TOL))
            direct=float(top(u[g.items])@(best-actual))
            records.append(dict(group=g.key,block=g.block,k=len(g.p),paid=len(s),weight=g.weight,
                    prior=initial,loss=final,posterior_loss=direct,hit=hit,
                    partial_gain=0 if len(s)==len(g.p) else gain))
    return pd.DataFrame(records)

def run(st,cap,mode,price=0.,rule='certified'):
    seen=set()
    def read(ids):
        assert seen.isdisjoint(ids) and len(ids)==len(set(ids)) and len(seen)+len(ids)<=cap
        seen.update(ids)
        return [st.answer[i] for i in ids]
    panels,bought,steps,upper=path(st.parts,read,mode,cap,price,rule)
    assert seen==set(bought)
    if price and rule=='certified' and len(bought)<cap:assert upper<=price+1.e-12
    g=evaluate(st,panels)
    assert abs(g.weight.sum()-len(g))<1e-9
    w=g.weight/len(g)
    tag=dict(study=st.name,team=st.team,cap=cap,policy=mode,price=price,rule=rule if price else "cap")
    res=dict(**tag,reads=len(bought),steps=len(steps),unspent=cap-len(bought),n=len(g),
        stopping_bound=upper if price and len(bought)<cap else np.nan,total_products=len(st.answer),prior=w@g.prior,loss=w@g.loss,hit=w@g.hit,
        posterior_loss=w@g.posterior_loss,partial_gain=w@g.partial_gain,
        n_partial_better=int((g.partial_gain>1.e-10).sum()),
        n_three=int((g.k>=3).sum()),loss_three=float(g.loc[g.k>=3,'loss'].mean()) if (g.k>=3).any() else np.nan,
        penalized_loss=w@g.loss+price*len(bought)/len(g))
    traces=dict(**tag,steps=steps)
    return res,traces,g

def save(out,name,tbl):
    pd.DataFrame(tbl).to_csv(out/(name+'.csv'),float_format='%.12g',index=False,lineterminator='\n')

def contrast(st,cap,gg):
    group=gg['conditional']
    cluster=pd.factorize(group.block)[0]
    n=max(cluster)+1
    sz=np.bincount(cluster)
    rng=np.random.default_rng(20261214)
    draws=rng.integers(0,n,(10000,n))
    rows=[]
    for control in POLICIES[1:]:
        other=gg[control]
        diff=other.loss-group.loss
        aggregate=np.bincount(cluster,weights=diff)
        boot=aggregate[draws].sum(axis=1)/sz[draws].sum(axis=1)
        lower,upper=np.quantile(boot,[.025,.975])
        rows.append(dict(study=st.name,cap=cap,control=control,blocks=n,other_minus_conditional=diff.mean(),
              q025=lower,q975=upper,better=int((diff>1e-9).sum()),worse=int((diff< -1e-9).sum())))
    return rows

def main(out,macro):
    out.mkdir(exist_ok=True,parents=True)
    rows=[];traces=[];comparisons=[]
    for st in studies(macro):
        for cap in st.caps:
            gg={}
            for mode in POLICIES:
                r,t,gg[mode]=run(st,cap,mode)
                rows.append(r);traces.append(t)
                if cap==len(st.answer): assert r['loss']<1.e-8
            if st.team=='all':comparisons.extend(contrast(st,cap,gg))
        for price in PRICES[1:]:
            for rule in ['certified','myopic']:
                r,t,_=run(st,len(st.answer),'conditional',price,rule)
                rows.append(r);traces.append(t)
        print(st.name,st.team,flush=True)
        save(out,'profiles',rows)
    save(out,'contrasts',comparisons)
    (out/'traces.json').write_text(json.dumps(traces,separators=(',',':'))+'\n',encoding='utf-8')
    frame=pd.DataFrame(rows)
    t=frame.query("study=='time_screened' and rule=='cap'")
    means=t.groupby('policy')[['reads','prior','loss','posterior_loss','partial_gain','hit']].mean()
    assert abs(means.prior.mean()-.0372025462962963)<1.e-10
    save(out,'teams',means.reset_index())
    print(means)
    print(frame.query("team=='all' and cap in [298,193,173] and rule=='cap'").to_string(index=False))

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--out',type=Path,required=True)
    parser.add_argument('--macro',type=Path)
    opt=parser.parse_args()
    if not __debug__:raise SystemExit('Enable assertions')
    with rdBase.BlockLogs(),threadpool_limits(limits=1):
        main(opt.out,opt.macro)
