"""Hard-budget lotteries for disjoint choice sets with one nominated leader."""
import os
for key in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS'):
    os.environ[key]='1'
import argparse,csv,hashlib,itertools,json,math,random,sys
from pathlib import Path
from fractions import Fraction as F
from collections import Counter
import numpy as np
from scipy.optimize import linprog

DIR=Path(__file__).resolve().parent
SYN=DIR.parents[1]
ROOT=SYN.parent
sys.path.insert(0,str(SYN/'transfer'))
import plan as P
import pooled as Q
sources=['brad','esol','lipo','0390','0391','0186']

def solve(A):
    """Overdetermined rational system, last column is RHS."""
    mat=[list(map(F,row)) for row in A]
    n=len(mat[0])-1
    for i in range(n):
        j=next(j for j in range(i,len(mat)) if mat[j][i])
        mat[j],mat[i]=mat[i],mat[j]
        mat[i]=[x/mat[i][i] for x in mat[i]]
        for j in range(len(mat)):
            if i!=j and mat[j][i]:
                mat[j]=[v-mat[j][i]*x for x,v in zip(mat[i],mat[j])]
    assert all(not any(row) for row in mat[n:])
    return [row[-1] for row in mat[:n]]

def max_guard(ks,B):
    """Find and verify rational witnesses of B/N. Search is sufficient only."""
    N=sum(ks)
    counts=Counter(ks)
    labels=sorted(counts)
    rng=random.Random(897)
    target=[F(B*counts[k],N) for k in labels]
    pool=set()
    items=sorted(ks)
    for _ in range(20):
        for i in range(180):
            rng.shuffle(items)
            used=0
            c=Counter()
            for k in items:
                if used+k<=B:
                    used+=k
                    c[k]+=1
                if used==B:
                    pool.add(tuple(c[k] for k in labels))
                    break
        pool0=sorted(pool)
        if not pool0:continue
        p=linprog(np.zeros(len(pool)),A_eq=np.array(pool0).T,b_eq=list(map(float,target)),
                  bounds=(0,None),method='highs-ds')
        if p.success:
            rows=[row for row,w in zip(pool0,p.x) if w>1e-9]
            w=solve([list(v)+[t] for v,t in zip(zip(*rows),target)])
            assert sum(w)==1 and min(w)>0
            for r in rows:
                assert sum(i*j for i,j in zip(labels,r))==B
            return {'sizes':labels,'counts':[counts[k] for k in labels], 'rows':rows, 'weights':list(map(str,w))}
    raise ValueError('Search did not certify equality on this instance')

def aggregate(cases,H,total):
    """Best possible aggregate utility for H equiprobable prefixes before balancing."""
    cap=H*total-sum(max(c) for c in cases)
    assert cap>=0
    dp=np.full(cap+1,-10**18,dtype=np.int64)
    dp[0]=0
    W=[]
    for c in cases:
        for _ in range(H-1):
            new=dp.copy()
            pick=np.zeros(cap+1,dtype=int)
            for k,(u,_) in sorted(c.items()):
                if not k or k>cap:continue
                y=dp[:-k]+u
                flag=y>new[k:]
                new[k:][flag]=y[flag]
                pick[k:][flag]=k
            dp=new
            W.append(pick)
    assert dp[cap]>=0
    selections=[]
    for c in reversed(cases):
        inds=[max(c)]
        for _ in range(H-1):
            chosen=int(W.pop()[cap])
            inds.append(chosen)
            cap-=chosen
        selections.append(inds)
    assert cap==0
    return selections[::-1],int(dp[-1]+sum(c[max(c)][0] for c in cases))

def balance(rows,total,H):
    """Reorder each group's draws without changing utilities. Verify all margins."""
    rng=random.Random(20261214)
    for repeat in range(2000):
        order=list(range(len(rows)))
        rng.shuffle(order)
        if repeat==0:order.sort(key=lambda i:max(rows[i])-min(rows[i]),reverse=True)
        load=[0]*H
        out=[[0]*H for _ in rows]
        for i in order:
            cols=sorted(range(H),key=lambda j:load[j])
            for j,k in zip(cols,sorted(rows[i],reverse=True)):
                load[j]+=k
                out[i][j]=k
        if load==[total]*H:
            return out
    raise ValueError('Could not balance the aggregate optimum')

def relaxed(cases,H,B):
    """LP bound at guard 1/H. Discard coupling between realized purchases."""
    seg=[]
    for c in cases:
        hull=[]
        for x,(y,_) in sorted(c.items()):
            while len(hull)>1:
                a,b=hull[-2];d,e=hull[-1]
                if (e-b)*(x-d)>(d-a)*(y-e):break
                hull.pop()
            hull.append((x,y))
        for (x,y),(a,b) in zip(hull,hull[1:]):
            seg.append((F(b-y,a-x),(H-1)*(a-x)))
    avail=B*H-sum(max(c) for c in cases)
    val=sum(c[max(c)][0] for c in cases)
    for slope,capacity in sorted(seg,reverse=True):
        take=min(avail,capacity)
        val+=slope*take
        avail-=take
    assert not avail
    return val

def design(cases,B,H=4):
    ks=[max(c) for c in cases]
    r=F(B,sum(ks))
    cert=max_guard(ks,B)
    upper=relaxed(cases,H,B)
    for copies in [1,2]:
        rows,best=aggregate(cases*copies,H,B*copies)
        assert upper*copies>=best
        if best!=upper*copies:continue
        groups=len(ks)
        slots=[sum((rows[i+j*groups] for j in range(copies)),[]) for i in range(groups)]
        orders=balance(slots,B,H*copies)
        assert all(r.count(max(c))>=copies for c,r in zip(cases,orders))
        assert best==sum(c[k][0] for r,c in zip(orders,cases) for k in r)
        schedule=[[sorted(c[k][1]) for c,k in zip(cases,col)] for col in zip(*orders)]
        assert all(sum(map(len,policy))==B for policy in schedule)
        return dict(B=B, products=sum(ks), max_fraction=str(r), witness=cert, guard='1/'+str(H),
                    schedules=schedule, optimal_score=str(F(best,copies)), relaxed_upper=str(upper))
    raise ValueError('Aggregate bound unattained in the attempted support sizes')

def get(src,cache,rt):
    # Only molecular structures and sealed predictions enter the allocation.
    ret=src[0]=='0'
    folder=SYN/('retention' if ret else 'transfer')
    file=folder/'frozen'/(src+'.json')
    if ret:
        seal=json.loads((folder/'frozen/seal.json').read_text())
        rec=seal['datasets'][src]
        raw=rt/(src+'_rtdata_isomeric_success.tsv')
        assert P.checksum(raw)==seal['source'][raw.name]
        with raw.open(encoding='utf-8-sig') as f:
            mols=[r['smiles.std'] for r in csv.DictReader(f,delimiter='\t')]
    else:
        rec=json.loads((folder/'LOCK.json').read_text())['sources'][src]
        mols=[r['smiles'] for r in P.load(src,cache)]
    assert P.checksum(file)==rec['plan']
    menus=json.loads(file.read_text())
    gen=P.rdFingerprintGenerator.GetMorganGenerator(radius=2,fpSize=2048)
    cases=[]
    for i,g in enumerate(menus):
        fp=[gen.GetFingerprint(P.Chem.MolFromSmiles(mols[j])) for j in g['first']]
        cases.append(Q.options(g,fp,rec['scale'],741+i))
    return menus,cases

def make(cache,rt,out):
    P.RDLogger.DisableLog('rdApp.*')
    out.mkdir(exist_ok=True,parents=True)
    for src in sources:
        menus,cases=get(src,cache,rt)
        B=2*len(menus)
        plan=design(cases,B)
        flex=Q.dp(cases)
        whole=Q.dp(cases,True)
        if src[0]=='0':
            assert [g['flex'] for g in menus]==flex and [g['whole'] for g in menus]==whole
        plan.update(flex=flex,whole=whole,source=src)
        plan['utilities']=[{k:s[0] for k,s in c.items()} for c in cases]
        plan['prefixes']=[[c[max(c)][1][j] for j in range(max(c))] for c in cases]
        P.save(out/(src+'.json'),plan)
        print(src,B,plan['max_fraction'],len(plan['witness']['rows']),plan['optimal_score'],
              plan['relaxed_upper'],float(F(plan['optimal_score'])/F(plan['relaxed_upper'])),flush=True)
if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('--cache',type=Path,default=SYN/'transfer/cache')
    a.add_argument('--rt',type=Path,default=ROOT/'runs/retention')
    a.add_argument('--out',type=Path,default=DIR/'plans')
    o=a.parse_args()
    make(o.cache,o.rt,o.out)
