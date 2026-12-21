"""Independent read-only standard-library audit of the fixed kinase panel.

Use --cache for input hashes, independent parsing, mask selection, target
components, train-only mean rankings and every payoff. No serialized object
is instantiated. Policy fitting, fitted certificates and 10,000-draw
intervals require the separate numerical replay. This checks certificate
inequalities, interval ranges and hashes in addition to all point summaries.
"""
import argparse
import ast
from collections import Counter, defaultdict
import csv
import hashlib
import json
from math import comb, exp, fsum, isclose, isfinite, log10, sqrt
from pathlib import Path
import pickletools
from statistics import fmean
from struct import iter_unpack

ROOT = Path(__file__).resolve().parent
K = (2, 4, 8, 16)
ARMS = ('mean', 'global_mean', 'greedy', 'forest', 'guard', 'tree', 'gauss', 'smooth', 'random')
ADAPT = ('guard', 'tree')
SRC = ('davis', 'kiba')


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def near(x, y):
    assert isclose(float(x), float(y), rel_tol=1e-8, abs_tol=2e-9), (x, y)


def index(path, keys):
    with path.open(newline='') as h:
        rows = list(csv.DictReader(h))
    ans = {tuple(int(r[k]) if k in ('k', 'target') else r[k] for k in keys.split()): r for r in rows}
    assert len(rows) == len(ans)
    return ans


def trace(r):
    return tuple(map(int, r['path'].split('.'))) if r['path'] else ()


def inspect_code(manifest):
    # Anchor locally audited files and check the interface between training and replay.
    for name, digest in manifest['hashes'].items():
        f = ROOT / name if name != 'transfer.py' else ROOT.parent / 'bounds' / name
        assert sha(f) == digest, name
    assert sha(ROOT / 'inputs.json') == 'ce9d59ace1b2e6f5f74bf3cf78d77851749cb0f52e9def27f91edc73efad8f23'
    for fn, names in [('run.py', ('fit','execute')), ('policies.py', ('follow','gaussian','continuous'))]:
        fs = {f.name: f for f in ast.parse((ROOT/fn).read_bytes()).body if isinstance(f,ast.FunctionDef)}
        for name in names:
            args = [a.arg for a in fs[name].args.args]
            assert ('ask' in args) == (name != 'fit')
            assert 'y' not in args
    fs = ast.parse((ROOT/'run.py').read_bytes())
    score = next(f for f in fs.body if isinstance(f,ast.FunctionDef) and f.name == 'score')
    calls = [a for a in ast.walk(score) if isinstance(a,ast.Call) and isinstance(a.func,ast.Name)]
    run = next(a for a in calls if a.func.id == 'execute')
    assert [a.id for a in run.args] == ['x','fit_result','make','k']
    assert all(a.lineno > run.lineno for a in calls if a.func.id in ('max','uniform'))
    reads = [a for a in ast.walk(score) if isinstance(a,ast.Subscript) and
             isinstance(a.value,ast.Name) and a.value.id=='y']
    assert len(reads)==1 and reads[0].slice.id=='j'


def verify(out, cache, post=None):
    m = json.loads((out/'manifest.json').read_text())
    inspect_code(m)
    assert m['lig']==4 and m['seq']==100
    r = index(out/'targets.csv','src target')
    c = index(out/'cases.csv','src target k arm')
    h = index(out/'certificates.csv','src target k arm')
    a = index(out/'summary.csv','src k arm')
    u = index(out/'comparisons.csv','src k arm base')
    z = index(out/'stress.csv','src k arm')
    assert (len(r),len(c),len(h),len(a),len(u),len(z)) == (496,17856,3968,72,384,16)
    for src in SRC:
        md = m[src]
        n,w = md['panel']
        assert (n,w) == ((379,68) if src=='davis' else (117,32))
        assert 0 <= md['min'] < md['max'] <= 20 and md['max_cross_cosine'] < .60
        assert len(set(md['columns'])) == w and all(0<=i<md['initial'][1] for i in md['columns'])
        rows = [r[src,i] for i in range(n)]
        original = [int(t['original']) for t in rows]
        assert sorted(set(original)) == original and original[-1]<md['initial'][0]
        block = [int(t['block']) for t in rows]; fold = [int(t['fold']) for t in rows]
        assert [fold.count(k) for k in range(5)] == md['folds']
        assert len(set(block))==md['blocks'] and max(Counter(block).values())==md['largest']
        assert len(set(zip(block,fold)))==len(set(block))
        non = [i for i in range(n) if rows[i]['constant']=='0']
        assert len(non)==n-md['constant']
        for i,t in enumerate(rows):
            assert int(t['train'])==n-md['folds'][fold[i]] and int(t['width'])==w
            initial = float(t['initial'])
            assert 0<=initial<=20
            j = trace(c[src,i,2,'mean'])[0]
            for k in K:
                by_set = {}
                for arm in ARMS:
                    v = c[src,i,k,arm]; path = trace(v)
                    assert (int(v['block']),int(v['fold']))==(block[i],fold[i])
                    x,p = float(v['regret']),float(v['hit'])
                    assert 0<=x<=20 and 0<=p<=1
                    if arm=='random':
                        assert not path and p>=k/w-1e-9
                        continue
                    assert len(path)==len(set(path))==k and 0<=min(path)<=max(path)<w
                    if arm!='global_mean':
                        assert path[0]==j and x<=initial+1e-8
                    assert p==int(x==0)
                    near(x,by_set.setdefault(frozenset(path),x))
                    if arm not in ADAPT:
                        assert path == trace(c[src,i,16,arm])[:k]
                        assert x>=float(c[src,i,16,arm]['regret'])-1e-8
                for arm in ADAPT:
                    v=h[src,i,k,arm]
                    assert (int(v['block']),int(v['fold']))==(block[i],fold[i])
                    b,d,e = (float(v[name]) for name in ('nominal','in_support','wider'))
                    assert b>=-1e-8 and -20<=e<=d+1e-8 and d<=b+1e-8
                    assert -20-1e-7 <= -20+10*(d-e) <= b+1e-7
                    assert e<=.9*b-2+1e-8
        for k in K:
            losses = {}
            for arm in ARMS:
                vals = [c[src,i,k,arm] for i in range(n)]
                e = a[src,k,arm]
                assert int(e['n'])==n
                near(e['initial'], fmean(float(t['initial']) for t in rows))
                for field,col,restricted in [('regret','loss','nonconstant'),('hit','hit','hit_nonconstant')]:
                    data = [float(v[field]) for v in vals]
                    near(e[col],fmean(data));near(e[restricted],fmean(data[i] for i in non))
                    if field=='regret':losses[arm]=data
            for arm in ADAPT:
                e=z[src,k,arm]
                for field,col in [('nominal','nominal'),('in_support','support'),('wider','wider')]:
                    data=[float(h[src,i,k,arm][field]) for i in range(n)]
                    near(e[col],fmean(data))
                    assert int(e[col+'_pos'])==sum(v>1e-8 for v in data)
                    if col=='support':assert int(e['support_neg'])==sum(v< -1e-8 for v in data)
                near(e['observed'],fmean(losses['greedy'])-fmean(losses[arm]))
            for arm in ('guard','tree','greedy','smooth','gauss','forest'):
                for base in ARMS:
                    if arm==base:continue
                    e=u[src,k,arm,base]
                    d=[x-y for x,y in zip(losses[arm],losses[base])]
                    near(e['diff'],fmean(d))
                    assert int(e['gain'])==sum(v< -1e-8 for v in d)
                    assert int(e['harm'])==sum(v>1e-8 for v in d)
                    assert int(e['tie'])==sum(abs(v)<=1e-8 for v in d)
                    if base=='random':assert e['sets_changed']==''
                    else:
                        count=sum(set(trace(c[src,i,k,arm]))!=set(trace(c[src,i,k,base])) for i in range(n))
                        assert int(e['sets_changed'])==count
                    pool=defaultdict(list)
                    for idx,v in zip(block,d):pool[idx].append(v)
                    total=fsum(d)
                    drop=[(total-fsum(v))/(n-len(v)) for v in pool.values()]
                    near(e['drop_min'],min(drop));near(e['drop_max'],max(drop))
                    means=list(map(fmean,pool.values()))
                    assert min(means)-1e-8<=float(e['lo'])<=float(e['hi'])<=max(means)+1e-8
    for name,digest in {
        'cases':'793182c63221b6295131704710941cec4739380c7b00d38659dbafaea4f4ebe6',
        'certificates':'55e946468ae7f26a034360bda6aa12daccb0d9d141b5899bc66349665dee3754',
        'comparisons':'ce07ec8ee4513e3b7917183634046735124d8e458d46247805df816a1ef56be3',
    }.items():
        assert sha(out/(name+'.csv'))==digest, name
    print('PASS 496 rosters, 17,856 policy cases, 3,968 certificate checks and 384 paired summaries')
    extra=matched(post,m,r,c) if post else None
    if cache: source_audit(cache,m,r,c,extra)


def matched(post,m,r,c):
    batch=index(post/'matched.csv','src target k')
    tests=index(post/'contrasts.csv','src k subset arm base')
    assert len(batch)==496*4 and len(tests)==144
    for src in SRC:
        n,w=m[src]['panel']
        shared=[int(batch[src,i,16]['shared']) for i in range(n)]
        assert set(shared)=={0,1} and sum(shared)==100
        for k in K:
            for i in range(n):
                t=batch[src,i,k]
                q=trace(t)
                assert q==trace(batch[src,i,16])[:k] and len(q)==len(set(q))==k
                assert q[0]==trace(c[src,i,k,'gauss'])[0] and min(q)>=0 and max(q)<w
                assert int(t['shared'])==shared[i]
                assert 0<=float(t['regret'])<=float(r[src,i]['initial'])+1e-8
            def loss(i,arm):
                entry=batch[src,i,k] if arm=='blind_gauss' else c[src,i,k,arm]
                return float(entry['regret'])
            for group in ['all','exclusive','shared']:
                pick=[i for i,f in enumerate(shared) if group=='all' or (group=='shared')==bool(f)]
                for a,b in [('gauss','blind_gauss'),('guard','greedy'),('smooth','greedy'),
                            ('guard','tree'),('guard','gauss'),('gauss','greedy')]:
                    t=tests[src,k,group,a,b]
                    assert int(t['n'])==len(pick)
                    near(t['loss'],fmean(loss(i,a) for i in pick))
                    near(t['ref'],fmean(loss(i,b) for i in pick))
                    v=[loss(i,a)-loss(i,b) for i in pick]
                    near(t['delta'],fmean(v))
                    assert sum(d< -1e-8 for d in v)==int(t['wins'])
                    assert sum(d>1e-8 for d in v)==int(t['losses'])
                    by_block=defaultdict(list)
                    for i,d in zip(pick,v):by_block[r[src,i]['block']].append(d)
                    omit=[(fsum(v)-fsum(u))/(len(v)-len(u)) for u in by_block.values()]
                    near(t['drop_min'],min(omit));near(t['drop_max'],max(omit))
                    assert min(v)-1e-8<=float(t['lo'])<=float(t['hi'])<=max(v)+1e-8
    print('PASS 1,984 static Gaussian lists and 144 sensitivity contrasts')
    return batch


def components(seq):
    # Integer sparse products via postings, component edges via exact rational comparison.
    hits=[Counter() for s in seq]
    postings=defaultdict(list)
    norms=[]
    for i,s in enumerate(seq):
        a=Counter(s[j:j+3] for j in range(len(s)-2))
        norms.append(sum(v*v for v in a.values()))
        for token,q in a.items():
            for j,r in postings[token]:
                hits[i][j]+=q*r
            postings[token].append((i,q))
    forest=list(range(len(seq)))
    def root(i):
        while i!=forest[i]:i=forest[i]
        return i
    sim=[[0.]*len(seq) for _ in seq]
    for i,counts in enumerate(hits):
        sim[i][i]=1.
        for j,c in counts.items():
            sim[i][j]=sim[j][i]=c/sqrt(norms[i]*norms[j])
            if 25*c*c>=9*norms[i]*norms[j]:
                u,v=root(i),root(j)
                forest[max(u,v)]=min(u,v)
    codes={}; block=[]
    for i in range(len(seq)):
        block.append(codes.setdefault(root(i),len(codes)))
    used=[0]*5; bins={}
    for g,count in Counter(block).most_common():
        bins[g]=used.index(min(used));used[bins[g]]+=count
    return sim,block,[bins[h] for h in block]


def source_audit(cache,m,r,c,extra):
    for name,digest in json.loads((ROOT/'inputs.json').read_text()).items():
        assert sha(cache/name)==digest
    common={}
    for src in SRC:
        d=cache/src;md=m[src]
        seq=list(json.loads((d/'proteins.txt').read_text()).values())
        lig=list(json.loads((d/'ligands_can.txt').read_text()).values())
        # Raw-string uniqueness independently reproduces the saved canonical roster
        # for these exact files only. The full replay also canonicalizes with RDKit.
        assert [len(seq),len(lig)]==md['initial']
        idx=[seq.index(s) for s in dict.fromkeys(seq)]
        cols=[lig.index(s) for s in dict.fromkeys(lig)]
        assert len(idx)==md['unique_sequences'] and len(cols)==md['unique_ligands']
        ops=[(o.name,arg) for o,arg,_ in pickletools.genops((d/'Y').read_bytes())]
        assert [a for k,a in ops if k=='LONG1']==[len(lig),len(seq)]
        assert ('SHORT_BINSTRING','f8') in ops and ('SHORT_BINSTRING','<') in ops
        payload,=[v for k,v in ops if k=='BINSTRING']
        flat=[v for v, in iter_unpack('<d',payload.encode('latin1'))]
        assert len(flat)==len(lig)*len(seq)
        if src=='kiba':
            valid={j:{i for i in idx if isfinite(flat[j*len(seq)+i])} for j in cols}
            active=set(idx); cols=[]
            for _ in range(32):
                winner=max(valid,key=lambda j:len(valid[j]&active))
                cols.append(winner);active &= valid.pop(winner)
            idx=sorted(active)
        assert cols==md['columns'] and idx==[int(r[src,i]['original']) for i in range(len(idx))]
        select=[seq[i] for i in idx]
        if extra:
            other='davis' if src=='kiba' else 'kiba'
            records=list(json.loads((cache/other/'proteins.txt').read_text()).values())
            otherseq={records[int(r[other,j]['original'])] for j in range(m[other]['panel'][0])}
            assert all(int(extra[src,i,16]['shared'])==(s in otherseq) for i,s in enumerate(select))
        common[src]=(set(select),{lig[j] for j in cols})
        sim,block,fold=components(select)
        near(max(sim[i][j] for i in range(len(idx)) for j in range(i) if fold[i]!=fold[j]),md['max_cross_cosine'])
        rows=[[flat[j*len(seq)+i] for j in cols] for i in idx]
        if src=='davis':
            rows=[[9-log10(x) for x in y] for y in rows]
            assert sum(y.count(5.) for y in rows)==md['floor_davis']
        near(min(map(min,rows)),md['min']);near(max(map(max,rows)),md['max'])
        global_orders={}
        for i,y in enumerate(rows):
            assert all(isfinite(x) and 0<=x<=20 for x in y)
            t=r[src,i]
            assert int(t['block'])==block[i] and int(t['fold'])==fold[i]
            assert int(t['constant'])==(max(y)==min(y))
            train=[j for j in range(len(idx)) if fold[j]!=fold[i]]
            assert i not in train and len(train)==int(t['train'])
            weight=[exp(12*sim[i][j]) for j in train]
            def order(weights):
                a=fsum(weights)
                means=[fsum(w*rows[j][col] for w,j in zip(weights,train))/a for col in range(len(cols))]
                return tuple(sorted(range(len(cols)),key=lambda j:-round(means[j],12))[:16])
            if fold[i] not in global_orders:
                global_orders[fold[i]]=order([1]*len(train))
            assert global_orders[fold[i]]==trace(c[src,i,16,'global_mean'])
            rank=order(weight)
            assert rank==trace(c[src,i,16,'mean'])
            near(t['initial'],max(y)-y[rank[0]])
            for k in K:
                if extra:
                    t1=extra[src,i,k]
                    near(t1['regret'],max(y)-max(y[j] for j in trace(t1)))
                for arm in ARMS:
                    v=c[src,i,k,arm]
                    if arm=='random':
                        a=sorted(y,reverse=True);w=len(y)
                        loss=fsum((max(y)-value)*comb(w-pos-1,k-1) for pos,value in enumerate(a))/comb(w,k)
                        hit=1-comb(w-y.count(max(y)),k)/comb(w,k)
                    else:
                        acquired=[y[j] for j in trace(v)]
                        loss=max(y)-max(acquired);hit=int(max(y)==max(acquired))
                    near(loss,v['regret']);near(hit,v['hit'])
    assert len(common['davis'][0]&common['kiba'][0])==m['seq']
    assert len(common['davis'][1]&common['kiba'][1])==m['lig']
    print('PASS input hashes, coverage mask, sequence clustering, held-out mean rankings and all payoffs')


if __name__=='__main__':
    if not __debug__: raise SystemExit('Enable Python assertions.')
    p=argparse.ArgumentParser()
    p.add_argument('--out',type=Path,default=ROOT/'out')
    p.add_argument('--cache',type=Path)
    p.add_argument('--post',type=Path)
    args=p.parse_args()
    verify(args.out,args.cache,args.post)
