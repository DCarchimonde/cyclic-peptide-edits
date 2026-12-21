"""Offline point-estimate audit from individual records. Python 3.12, standard library.
Run python -B plots/check.py. No model fitting or bootstrap regeneration.
"""
import csv, math, statistics as st
from pathlib import Path
from collections import defaultdict, Counter
from fractions import Fraction as Q
from bisect import bisect_right

if not __debug__:
    raise RuntimeError("Use Python without -O")
data=Path(__file__).resolve().parents[1]/'data'
def read(stem):
    with (data/(stem+'.csv')).open(encoding='utf-8',newline='') as fp:
        return list(csv.DictReader(fp))
def check(row,**values):
    for field,val in values.items():
        assert math.isclose(float(row[field]),float(val),rel_tol=1e-9,abs_tol=2e-10),(field,row[field],val)
def key(r):
    return r['src'],r['A'],r['B'],int(r['k'])
def fmt(v,d=5):
    return f'{float(v):.{d}f}'
def ratio(a,b):
    return a/b if b else math.inf
def split(v):
    return sum(max(0,x) for x in v),sum(max(0,-x) for x in v)

paired=defaultdict(dict)
for r in read('f7/paired'):
    g=paired[key(r)];i=int(r['i'])
    assert i not in g
    g[i]=Q(r['regret_A']),Q(r['regret_B']),int(r['block'])
areas={key(r):r for r in read('f7/areas')}
bands={key(r):r for r in read('f7/bands')}
parts=defaultdict(list)
for r in read('f7/intervals'):
    parts[key(r)].append((Q(r['start']),Q(r['stop']),int(r['difference_count'])))
assert paired.keys()==areas.keys()==bands.keys()==parts.keys()
print('Mean loss, mean A-B, outcome counts for A (lower/equal/higher), hits, A-only/B-only hits,')
print('range of hit-count differences over all tolerances, first strictly opposite count from zero tolerance,')
print('and cutoffs personal/shared oriented toward the lower mean. k=0 denotes 2G pooled reads.')
print('src A B k | n | A B A-B | low tie high | hitA hitB Aonly Bonly | min max first | personal shared')
freq=Counter(); gross={}
for idx,g in sorted(paired.items()):
    src,A,B,k=idx
    a,b,blocks=zip(*g.values());n=len(g)
    assert set(g)==set(range(n)) and min(a+b)>=0
    # Directly count hits at each distinct observed tolerance, independently of the event sweep.
    aa,bb=sorted(a),sorted(b)
    grid=sorted({Q(0),*aa,*bb})
    z=[bisect_right(aa,t)-bisect_right(bb,t) for t in grid]
    assert z[-1]==0 and parts[idx]==list(zip(grid,grid[1:],z))
    win,tie,loss=(sum((x<y)-(x>y)==t for x,y in zip(a,b)) for t in [1,0,-1])
    onlyA=sum(x==0<y for x,y in zip(a,b));onlyB=sum(y==0<x for x,y in zip(a,b))
    delta=st.mean(a)-st.mean(b)
    assert onlyA-onlyB==z[0]
    check(bands[idx],n=n,blocks=len(set(blocks)),avgA=st.mean(a),avgB=st.mean(b),
          hitA=a.count(0),hitB=b.count(0),hit_difference=z[0]/n,Aonly=onlyA,Bonly=onlyB,
          strictly_better=win,strictly_worse=loss,same=tie,maxgap=grid[-1],
          range_low=min(z)/n,range_high=max(z)/n)
    # For each tolerance strip, count the two directional areas. Check exact identities.
    W,H=split([y-x for x,y in zip(a,b)])
    gross[idx]=(W,H)
    P,M=split([(v-u)*s for u,v,s in parts[idx]])
    assert W-H==P-M==-delta*n and W-P==H-M>=0
    if delta>0:W,H,P,M=H,W,M,P
    assert areas[idx]['better']==('A' if delta<0 else 'B' if delta>0 else 'tie')
    check(areas[idx],n=n,win=W/n,loss=H/n,pos=P/n,neg=M/n,cancel=(W-P)/n,
          personal=ratio(W,H),shared=ratio(P,M),exact_diff=z[0],min_diff=min(z),max_diff=max(z))
    crossing=min(z)<0<max(z)
    assert crossing==bool(M)
    label='crossing' if crossing else 'equal' if max(z)==min(z) else 'one-sided'
    freq[label]+=1;freq['opposite hit and mean']+=int(delta*z[0]>0)
    first=next((str(float(t)) for t,s in zip(grid,z) if s*z[0]<0),'-')
    print(*idx,'|',n,'|',fmt(st.mean(a)),fmt(st.mean(b)),fmt(delta),'|',win,tie,loss,'|',
          a.count(0),b.count(0),onlyA,onlyB,'|',min(z),max(z),first,'|',fmt(ratio(W,H),3),fmt(ratio(P,M),3))
assert len(paired)==46 and sum(map(len,paired.values()))==11346
print('PASS',len(paired),'contrasts,',sum(map(len,parts.values())),'tolerance intervals.',dict(freq))
print('inf marks a zero denominator. When all observations are tied, both cutoffs are vacuous.')
print('Resampled confidence limits and band radii require the separate numerical replay.')
for r in read('f5/budget')+read('f6/intervals'):
    is_panel='src' in r
    idx=((r['src'],'guard','greedy',int(r['k'])) if is_panel else
         (r['archive'].replace('pkis2','pkis'),'gauss','static741',int(r['reads'])))
    gaps=[a-b for a,b,_ in paired[idx].values()]
    fields=['diff','gain','tie','harm'] if is_panel else ['mean','wins','losses']
    counts=[st.mean(gaps),sum(x<0 for x in gaps),sum(x>0 for x in gaps)]
    if is_panel:counts.insert(2,gaps.count(0))
    check(r,**dict(zip(fields,counts,strict=True)))
print('PASS Figs 5 and 6. Every budget mean difference and directional count.')

p=read('f1/parents');c=read('f1/comparisons')
assert len(c)==583 and st.median(abs(Q(r['additive'])-Q(r['observed'])) for r in c)==Q('0.34')
assert len(p)==23 and sum(int(r['n']) for r in p)==70
loss=[fmt(st.mean(Q(t[x]) for t in p)) for x in ('additive','top_two','random_challenger')]
assert loss==['0.12543','0.02261','0.03989']
print('PASS Fig 1. 583 comparisons, median 0.34. 23 parents, initial / top two / random challenger',*loss)
print('Fig 2. Initial, masked, flexible, whole, top two, partial share (%) | flex minus top-two sums by transition')
groups=read('f2/groups')
for r in read('f2/results'):
    src=r['task'].split('_')[0]
    g=[v for v in groups if v['task']==r['task']];n=len(g)
    v={j:st.mean(Q(t[j]) for t in g) for j in ('prior','mix0','whole','two')}
    partial=[t for t in g if 0<int(t['reads'])<int(t['size'])]
    masked=v['mix0']+sum(Q(t['prior'])-Q(t['mix0']) for t in partial)/Q(n)
    share=(masked-v['mix0'])/(v['prior']-v['mix0'])
    check(r,n=n,reads=sum(int(t['reads']) for t in g),partial=len(partial),skipped=sum(t['reads']=='0' for t in g),
          products=sum(int(t['size']) for t in g),masked=masked,share=share,**v)
    assert int(r['reads'])==2*n
    d=defaultdict(lambda:Q(0))
    for t in g:
        ranks={int(i) for i in t['ranks'].split('|') if i}
        assert len(ranks)==int(t['reads']) and (not ranks or 1 in ranks)
        label='skip' if not ranks else 'same' if ranks=={1,2} else 'added' if 2 in ranks else 'other'
        assert label==t['change']
        d[label]+=Q(t['mix0'])-Q(t['two'])
        for m in ['whole','two']:
            assert paired[src,'flex',m,0][int(t['group'])][:2]==(Q(t['mix0']),Q(t[m]))
    assert d['same']==0 and sum(d.values())==n*(v['mix0']-v['two'])
    check(next(t for t in read('f2/transfer') if t['task']==r['task']),skip_sum=d['skip'],added_sum=d['added'],other_sum=d['other'])
    print(src,*[fmt(x) for x in [v['prior'],masked,v['mix0'],v['whole'],v['two']]],fmt(100*share,1),
          '| skipped',fmt(d['skip']),'extended',fmt(d['added']),'other',fmt(d['other']))
assert len(groups)==261 and sum(int(t['reads']) for t in groups)==522
g=read('f3/groups')
x=[int(t['for_reads'])-int(t['int_reads']) for t in g]
assert len(g)==3528 and split(x)==(2680,2680) and sum(i!=0 for i in x)==2060
assert sum(i for i,t in zip(x,g) if int(t['int_reads'])==0)==60
print('PASS Figs 2 and 3. 522 reads in 261 scaffold groups. 2680 moves, 2620 to open groups.')
changed=0
for r in read('f4/stability'):
    g=[t for t in read('f4/orders') if t['src']==r['src']]
    u=[(t['plus_draw1'].split('.'),t['plus_draw2'].split('.')) for t in g]
    z=sum(set(a)!=set(b) for a,b in u)
    check(r,complete=len(g),leader_disagreements=sum(a[0]!=b[0] for a,b in u),pair_disagreements=z)
    changed+=z
assert changed==96
print('PASS Fig 4. 96 unordered pairs differ between single draws.')
for src,n,cnt,kept in [('davis',379,261,46),('kiba',117,87,87)]:
    g=[t for t in read('f5/profiles') if t['src']==src]
    assert len(g)==n and sum('x' in t['mask'] for t in g)==cnt
    for t in g:
        assert paired[src,'guard','greedy',8][int(t['target'])][:2]==(Q(t['guarded']),Q(t['fixed']))
    assert sum(float(t['support'])>1e-8 for t in g)==kept and max(float(t['unseen']) for t in g)<=0
    print('PASS Fig 5.',src,'changed',cnt,'positive on support',kept,'median TV',fmt(st.median(float(t['radius']) for t in g)))
pk=read('f6/pkis2_regret')
for k in [2,4,8,16]:
    g=paired['pkis','gauss','static741',k]
    assert len(g)==len(pk)==406
    for i,t in enumerate(pk):
        assert (Q(t[f'gauss_{k}']),Q(t[f'static741_{k}']))==g[i][:2]
    print('PKIS2 reads',k,'gross gain, gross harm, net',*[fmt(v,1) for v in [*gross['pkis','gauss','static741',k],-406*st.mean(x-y for x,y,_ in g.values())]])
w,h=gross['pkis','gauss','static741',8];w2,h2=gross['pkis','gauss','static741',16]
assert (w2-w,h-h2,w2-h2-w+h)==(86,229,315)
print('PASS Fig 6. PKIS2 net increase 315.0 = 86.0 higher gross gain + 229.0 less gross harm.')
for j in pk[0]:
    if j.endswith('_8'):
        v=[Q(t[j]) for t in pk]
        print(j,fmt(st.mean(v)),v.count(0),'hits')
