"""Independent fixed-schedule evaluation from source data, no design code imported.

Run from the extracted study folder after downloading the hash-matched sources.
python -B checker/check.py --evaluate
Run without arguments to exercise only the abstract numerical tests.
The resampling routine uses NumPy and threadpoolctl.
A mixed plan is drawn once for the whole list. The adversary sees its
distribution before the draw. All endpoint-specific scoring uses a common
penalty across all groups and all draws, even for policies fitted with h = 0.
"""
from collections import Counter, defaultdict
from decimal import Decimal as D, getcontext
from functools import lru_cache
from hashlib import sha256
from pathlib import Path
import argparse,csv,json

ROOT=Path(__file__).resolve().parents[1]
getcontext().prec=50
TOL=D('1e-38')
ZERO=D(0); ONE=D(1)
EXPECTED={
    'test.csv':'e21c0ef19795317216287e924e00ca3ef9388b7032a7fa4c7f27e2580372c85e',
    'biogen.csv':'2cfabc2667740c224487876c33b23124159ef43294e0f9e4d926cb6276c95a3b'}
SIGN={
    'test.csv': {'Caco-2 Permeability Papp A>B':1,'KSOL':1,'HLM CLint':-1,
                 'MLM CLint':-1,'Caco-2 Permeability Efflux':-1},
    'biogen.csv': {'LOG SOLUBILITY PH 6.8 (ug/mL)':1,
                   'LOG HLM_CLint (mL/min/kg)':-1,'LOG MDR1-MDCK ER (B-A/A-B)':-1}}
def digest(path): return sha256(path.read_bytes()).hexdigest()
@lru_cache(None)
def original(path):
    assert digest(path)==EXPECTED[path.name],path
    with path.open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))

def orient(v,sign,expansion):
    """Direct evaluation of asinh by its log identity avoids double arithmetic."""
    x=D(v.strip())
    assert x.is_finite()
    if expansion:
        x=((ONE+x*x).sqrt()+abs(x)).ln().copy_sign(x)
    return x*sign

def quantile_area(q,p):
    """Positive and negative areas between weighted empirical CDFs of q and p.
    Rank intervals are intersected in order, splitting point masses as necessary.
    q is the proposed policy. p is Top two. Smaller regret is better.
    """
    def intervals(u):
        w=ZERO; t=[]
        for r in sorted(u):
            assert u[r]>=0 and r>=0
            if u[r]:
                t.append((w,w+u[r],r))
                w+=u[r]
        assert abs(w-1)<TOL
        return t
    a=intervals(q); b=intervals(p)
    i=j=0; win=loss=ZERO
    while i<len(a) and j<len(b):
        l1,u1,r1=a[i]; l2,u2,r2=b[j]
        width=min(u1,u2)-max(l1,l2)
        assert width>=0
        win+=width*max(r2-r1,ZERO)
        loss+=width*max(r1-r2,ZERO)
        i+=u1<=u2; j+=u2<=u1
    assert abs(win-loss-sum(r*w for r,w in p.items())+sum(r*w for r,w in q.items()))<TOL
    return win,loss

def advantage(q,p,sigma):
    """Worst gain against Top two over all slopes in [1,3] and h in [0,1]."""
    plus,minus=quantile_area(q,p)
    hit=q.get(ZERO,ZERO)-p.get(ZERO,ZERO)
    return (plus-3*minus)/sigma+min(hit,ZERO),plus/sigma,minus/sigma,hit

def group_distributions(groups,name,plans):
    """Check every component list and marginalized allocation, then score."""
    n=len(groups)
    weights=[D(plan['weight']) for plan in plans]
    total=sum(weights)
    assert abs(total-1)<=D('1e-8') and min(weights)>=0
    law=[Counter() for _ in groups]
    for plan,w in zip(plans,weights):
        sets=plan['sets']
        assert len(sets)==n
        assert sum(map(len,sets))==(0 if name=='initial' else 2*n),name
        for scores,idx,out in zip(groups,sets,law):
            assert all(type(i)==int and 0<=i<len(scores) for i in idx)
            assert len(set(idx))==len(idx)
            assert not idx or (len(idx)>1 and 0 in idx)
            if name=='two': assert set(idx)=={0,1}
            if name=='whole':assert not idx or len(idx)==len(scores)
            if name=='pair':assert len(idx)==2
            if name=='initial':assert not idx
            # Choose only among revealed entries, or keep the default on a skip.
            choice=max((scores[i] for i in idx),default=scores[0])
            r=max(scores)-choice
            assert ZERO<=r<=max(scores)-scores[0]
            if name=='whole' and idx:assert r==0
            out[r]+=w/total
    for x in law:assert abs(sum(x.values())-ONE)<TOL
    return law

def aggregate(law):
    z=Counter()
    for a in law:
        for r,w in a.items():z[r]+=w/len(law)
    return z

def point(id,name,law,baseline,sigma):
    p=aggregate(baseline)
    q=aggregate(law)
    gain,a,b,h=advantage(q,p,sigma)
    loss=sum((x*y for x,y in q.items()),ZERO)
    hit=q[ZERO]
    coverage=sum((w for r,w in q.items() if 2*r<=sigma),ZERO)
    assert ZERO<=hit<=coverage<=1+TOL
    if name=='two':assert abs(gain)<TOL
    return dict(id=id,policy=name,groups=len(law),
                regret=float(loss),hit_rate=float(hit),expected_hits=float(hit*len(law)),
                coverage=float(coverage),hit_difference=float(h),
                pos_area=float(a),neg_area=float(b),advantage=float(gain))

def replay(obj,raw):
    name=obj['file']
    col=obj['column']
    sg=SIGN[name][col]
    assert obj['sign']==sg
    table=original(raw/name)
    s=D(obj['sigma'])
    assert s.is_finite() and s>ZERO
    G=obj['groups']
    rows=[i for g in G for i in g]
    assert len(rows)==len(set(rows))
    assert all(0<=i<len(table) for i in rows)
    assert G and all(3<=len(g)<=8 for g in G)
    scores=[[orient(table[i][col],sg,name=='test.csv') for i in g] for g in G]
    p=obj['policies']
    assert set(p)>={'two','pair','initial','mean','robust','smooth','hit','fixed'}
    laws={k:group_distributions(scores,k,g) for k,g in p.items() if g}
    if 'whole' not in laws:
        reachable={0}
        for g in G:reachable|={r+len(g) for r in reachable}
        assert 2*len(G) not in reachable
    records=[point(obj['id'],k,v,laws['two'],s) for k,v in sorted(laws.items())]
    return records,laws,s

def resample(id,laws,sigma):
    """Pair both policies in every block draw. Keep each schedule fixed.

    This independent route evaluates differences of weighted CDFs at every
    active threshold. No sampled choice of a single mixture component is used.
    """
    import numpy as np
    from threadpoolctl import threadpool_limits
    n=len(laws['two'])
    rng=np.random.default_rng(92817)
    w=rng.multinomial(n,[1/n]*n,size=10000)
    counts=np.vstack([np.ones((1,n)),(1-np.eye(n)),w])
    sizes=counts.sum(axis=1)
    records=[]
    for a,b in [('mean','whole'),('robust','two')]+[(k,'two') for k in ('box1','box5','box10','box20') if k in laws]:
        if b not in laws: continue
        la,lb=laws[a],laws[b]
        unique=sorted({ZERO}|{x for law in (la,lb) for block in law for x in block})
        events=np.zeros((n,len(unique)))
        means=np.zeros(n)
        for j,(x,y) in enumerate(zip(la,lb)):
            means[j]=float(sum(v*(x[v]-y[v]) for v in x.keys()|y.keys()))
            events[j]=[float(x[u]-y[u]) for u in unique]
        cdf=events.cumsum(axis=1)
        assert abs(cdf[:,-1]).max()<1e-12
        widths=np.array([float((v-u)/sigma) for u,v in zip(unique,unique[1:])])
        idx=sum(2*x<=sigma for x in unique)-1
        assert idx>=0
        with threadpool_limits(limits=1):
            delta=(counts@means)/sizes
            proba=(counts@cdf)/sizes[:,None]
            pos=np.maximum(proba[:,:-1],0)@widths
            neg=np.minimum(proba[:,:-1],0)@widths
        assert np.abs(delta/float(sigma)+pos+neg).max()<1e-9
        hit=proba[:,0]
        cover=proba[:,idx]
        adv=pos+3*neg+np.minimum(hit,0)
        exact=advantage(aggregate(la),aggregate(lb),sigma)[0]
        assert abs(adv[0]-float(exact))<1e-9
        for metric,v in [('regret_difference',delta),('hit_difference',hit),
                         ('coverage_difference',cover),('advantage',adv)]:
            jk=v[1:n+1]
            lo,hi=np.quantile(v[n+1:],[.025,.975])
            records.append(dict(id=id,A=a,B=b,metric=metric,estimate=float(v[0]),
                                low=float(lo),high=float(hi),loo_min=float(jk.min()),
                                loo_max=float(jk.max())))
    return records

def selftest():
    s=ONE
    assert orient('0',1,True)==0
    assert abs(orient('0.75',-1,True)+D(2).ln())<TOL
    assert orient('-1.25',-1,False)==D('1.25')
    # A five-sixths exact hit plan compared to a six-sixths one at zero regret.
    q={ZERO:D(5)/6,D(2):ONE/6}
    p={ZERO:ONE}
    assert abs(advantage(q,p,s)[0]+D(7)/6)<TOL
    assert abs(advantage(p,q,s)[0]-ONE/3)<TOL
    # The gain of a mixture with a shared adversary strictly exceeds its two pure values.
    p={ZERO:ONE/3,D(3):D(3)/6,D(15):ONE/6}
    b={ZERO:D(3)/6,D(4):ONE/3,D(15):ONE/6}
    c={ZERO:ONE/6,D(4):ONE/3,D(3):D(3)/6}
    mix={k:(b.get(k,ZERO)+c.get(k,ZERO))/2 for k in set(b)|set(c)}
    for u,g in [(b,-ONE/2),(c,-ONE/3),(mix,ONE/6)]:
        assert abs(advantage(u,p,s)[0]-g)<TOL
    # Two complete feasible schedules, each with four paid reads across two groups.
    toy=[[D(n) for n in row] for row in [[3,4,6,2],[2,2,1,0]]]
    lst=[{'weight':D('0.7'),'sets':[[],[0,1,2,3]]},{'weight':D('0.3'),'sets':[[0,1,2,3],[]]}]
    m=aggregate(group_distributions(toy,'robust',lst))
    assert m=={ZERO:D('0.65'),D('3'):D('0.35')}

def write(out,table):
    with out.open('w',encoding='utf-8',newline='') as f:
        t=csv.DictWriter(f,fieldnames=table[0].keys(),lineterminator='\n')
        t.writeheader()
        t.writerows(table)

def main():
    if not __debug__: raise RuntimeError("Run with assertions enabled")
    a=argparse.ArgumentParser()
    a.add_argument('--evaluate',action='store_true')
    a.add_argument('--raw',type=Path,default=ROOT/'raw')
    a.add_argument('--frozen',type=Path,default=ROOT/'frozen')
    a.add_argument('--extra',type=Path,default=ROOT/'extra')
    a.add_argument('--out',type=Path,default=Path(__file__).resolve().parent)
    args=a.parse_args()
    selftest()
    print('PASS abstract checks')
    if not args.evaluate: return
    ans=[]; ids=set(); intervals=[]
    for path in sorted(args.frozen.glob('*.json')):
        ob=json.loads(path.read_text(encoding='utf-8'),parse_float=D)
        if not isinstance(ob,dict) or 'policies' not in ob: continue
        assert ob['id'] not in ids
        ids.add(ob['id'])
        extra=json.loads((args.extra/path.name).read_text(encoding='utf-8'),parse_float=D)
        for k in ['id','file','model','column','sigma','sign','groups']: assert ob[k]==extra[k]
        assert set(extra['policies'])=={'box1','box5','box10','box20'}
        assert not (set(ob['policies'])&set(extra['policies']))
        ob['policies'].update(extra['policies'])
        rec,laws,sigma=replay(ob,args.raw)
        ans.extend(rec)
        intervals.extend(resample(ob["id"],laws,sigma))
    assert len(ids)==9,ids
    args.out.mkdir(parents=True,exist_ok=True)
    write(args.out/'audit.csv',ans)
    write(args.out/'intervals.csv',intervals)
    print('PASS hash checks, raw scoring, all budgets and shared-penalty calculations',len(ids),'fits',len(ans),'policies')

if __name__=='__main__':main()
