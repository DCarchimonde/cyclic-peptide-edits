"""Offline, standard-library certificate check. No source tables or optimizer needed."""
from collections import Counter
from fractions import Fraction as F
import argparse,csv,json,math
from pathlib import Path
from statistics import fmean

BASE=Path(__file__).resolve().parent

def close(x,y):
    assert math.isclose(float(x),float(y),abs_tol=1e-9,rel_tol=1e-9),(x,y)

def check(d):
    v=[{int(k):u for k,u in row.items()} for row in d['utilities']]
    ks=[max(row) for row in v]
    B=d['B']; N=d['products']
    assert B==2*len(ks) and N==sum(ks)
    r=F(d['max_fraction'])
    assert r==F(B,N)
    w=d['witness']
    weights=list(map(F,w['weights']))
    assert sum(weights)==1 and min(weights)>0 and len(weights)==len(w['rows'])
    bins=w['sizes']
    assert sorted(set(ks))==bins
    for j,k in enumerate(bins):
        c=ks.count(k)
        assert c==w['counts'][j]
        assert sum(p*row[j] for p,row in zip(weights,w['rows']))==r*c
    for row in w['rows']:
        assert len(row)==len(bins) and sum(k*a for k,a in zip(bins,row))==B
        assert all(isinstance(a,int) and 0<=a<=c for a,c in zip(row,w['counts']))
    guard=F(d['guard'])
    assert guard==F(1,4)
    batches=d['schedules']
    H=len(batches)
    assert H%4==0 and len(d['prefixes'])==len(v)
    for i,order in enumerate(d['prefixes']):
        assert sorted(order)==list(range(ks[i])) and order[0]==0
        assert sorted(v[i])==[0]+list(range(2,ks[i]+1)) and v[i][0]==0
    for panel in batches+[d['flex'],d['whole']]:
        assert len(panel)==len(v) and sum(map(len,panel))==B
        for seq,u,order in zip(panel,v,d['prefixes']):
            assert len(seq) in u and seq==sorted(order[:len(seq)])
    assert all(len(seq) in (0,k) for seq,k in zip(d['whole'],ks))
    # A single shadow price must make every nonreserved choice optimal.
    lo=F(0);hi=math.inf
    total=0;floor=F(1)
    for j,u in enumerate(v):
        counts=Counter(len(s[j]) for s in batches)
        k=ks[j]
        total+=sum(u[z]*n for z,n in counts.items())
        floor=min(floor,F(counts[k],H))
        assert counts[k]>=H//4
        counts[k]-=H//4
        for z,n in counts.items():
            if not n:continue
            for alt in u:
                if alt>z:lo=max(lo,F(u[alt]-u[z],alt-z))
                if alt<z:hi=min(hi,F(u[z]-u[alt],z-alt))
    assert floor==guard and lo<=hi
    upper=lo*(B-guard*N)
    for u in v:
        upper+=guard*u[max(u)]+(1-guard)*max(a-lo*k for k,a in u.items())
    assert upper==F(total,H)==F(d['optimal_score'])/4==F(d['relaxed_upper'])/4
    return len(ks),float(upper)/1e9/len(ks),r,lo

def read(p):
    with p.open() as f:return list(csv.DictReader(f))

def verify(plans,out):
    groups=read(out/'groups.csv')
    summary=read(out/'summary.csv')
    contrast=read(out/'contrast.csv')
    total=0
    for src in ['brad','esol','lipo','0390','0391','0186']:
        d=json.loads((plans/(src+'.json')).read_text())
        g,gain,r,shadow=check(d)
        print(src,'exact cap',d['B'],'uniform floor',r,'quarter panels',len(d['schedules']),
              'shadow price in billionths',shadow)
        total+=g
        for task in (['A_A','A_P','P_A'] if src=='brad' else [src]):
            z=[x for x in groups if x['task']==task]
            assert len(z)==g and [int(x['size']) for x in z]==[len(c) for c in d['prefixes']]
            s={a['policy']:a for a in summary if a['task']==task}
            close(s['quarter']['model_gain'],gain)
            assert gain>=float(s['mix']['model_gain'])-1e-9
            assert len(s)==8
            for k in s:
                close(s[k]['loss'],fmean(float(x[k]) for x in z))
            alpha=F(1,4)/r
            for x in z:
                close(x['maximal'],float(x['zero'])*(1-r)+float(x['full'])*r)
                close(x['mix'],float(x['maximal'])*alpha+float(x['flex'])*(1-alpha))
                if task not in ('A_P','P_A'):
                    assert float(x['quarter'])<=.75*float(x['zero'])+1e-9
            for c in contrast:
                if c['task']==task:close(c['delta'],float(s['quarter']['loss'])-float(s[c['against']]['loss']))
    assert total==782
    print('PASS',total,'groups. Every draw fits exactly and every quarter objective matches its dual bound.')

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable Python assertions')
    p=argparse.ArgumentParser()
    p.add_argument('--plans',type=Path,default=BASE/'plans')
    p.add_argument('--out',type=Path,default=BASE/'out')
    o=p.parse_args()
    verify(o.plans,o.out)
