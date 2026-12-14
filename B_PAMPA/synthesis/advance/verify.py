"""Read-only consistency checks for forest, calibration and positions.

No third-party packages or source downloads. Does not regenerate predictors,
chemical identities or bootstrap samples. Run each full replay for those.
"""
from pathlib import Path
from statistics import fmean
from itertools import combinations
from collections import Counter
import csv, hashlib, json, math

BASE = Path(__file__).resolve().parent
FOREST, CAL, POS = [BASE / name for name in ('forest', 'calibration', 'positions')]

def load(path):
    return json.loads(path.read_bytes())

def digest(file, expected):
    assert hashlib.sha256(file.read_bytes()).hexdigest() == expected, file

def close(a,b):
    assert math.isclose(float(a),float(b),rel_tol=3e-9,abs_tol=3e-8), (a,b)

def rows(root,table):
    with (root/'out'/(table+'.csv')).open(encoding='utf-8',newline='') as f:
        out=list(csv.DictReader(f))
    assert out,table
    return out

def by(root,table,*columns):
    data=rows(root,table)
    result={tuple(r[k] for k in columns):r for r in data}
    assert len(result)==len(data),table
    return result

def plan(root,src,meta,field):
    p=root/'frozen'/(src+'.json')
    digest(p,meta.get('hash',meta.get('plan')))
    ms=load(p)
    assert len(ms)==meta['menus']
    ids=[i for q in ms for i in q[field]]
    assert len(ids)==len(set(ids))==meta['products']
    assert min(ids)>=0 and max(ids)<meta['rows']
    assert all(len(q[field])>=3 for q in ms)
    return ms

def checked(ids,n,opened=True):
    assert len(set(ids))==len(ids) and all(0<=i<n for i in ids)
    if opened: assert not ids or (len(ids)>=2 and 0 in ids)

def old():
    cases=by(FOREST,'legacy_cases','src','menu','arm')
    summary=by(FOREST,'legacy','src','arm')
    table=rows(FOREST,'reversal')
    assert len(summary)==42 and len(table)==6 and len(cases)==782*7
    for z in table:
        src=z['src'];n=int(z['n'])
        def group(a):return [cases[src,str(i),a] for i in range(n)]
        for arm in ['prior','pair','two','flex','whole','restricted','forest']:
            rr=group(arm);y=summary[src,arm]
            assert sum(int(q['paid']) for q in rr)==int(y['reads'])==(0 if arm=='prior' else 2*n)
            for name in ['loss','bound']:close(fmean(float(q[name]) for q in rr),y[name])
        d=[float(x['loss'])-float(y['loss']) for x,y in zip(group('flex'),group('whole'))]
        close(z['total'],sum(d));close(z['netmean'],fmean(d))
        close(max(d),z['worst_delta']);close(d[int(z['worst_index'])],max(d))
        close(z['omitted'],(sum(d)-max(d))/(n-1))
        for kind in ['skip','partial','full']:
            close(z[kind],sum(v for v,q in zip(d,group('flex')) if
                ('skip' if q['paid']=='0' else 'full' if q['paid']==q['n'] else 'partial')==kind))
    print('PASS historical budgets, 782 groups and six reversal decompositions')

def forest():
    f=load(FOREST/'frozen/manifest.json')
    for name,h in f['hashes'].items():
        folder=BASE.parent/'transfer' if name in ('plan.py','pooled.py') else FOREST
        digest(folder/name,h)
    prior=load(FOREST/'provenance/before_cas_normalization.json')
    digest(FOREST/'provenance/first_sources.py.txt',prior['hashes']['sources.py'])
    cases=by(FOREST,'bygroup','task','group','arm')
    stats=by(FOREST,'summary','task','arm')
    screen=by(FOREST,'screen','task')
    arms=['prior','two','pair','whole','flex','restricted','forest']
    tasks=f['tasks']
    assert len(tasks)==len(screen)==6 and len(stats)==70
    assert len(cases)==sum(t['menus'] for t in tasks.values())*len(arms)
    frozen={}
    for src,meta in tasks.items():
        ms=plan(FOREST,src,meta,'indices');frozen[src]=ms
        scr=screen[src,]
        assert int(scr['groups'])==len(ms) and int(scr['products'])==meta['products']
        groups=Counter(cases[src,str(j),'prior']['block'] for j in range(len(ms)))
        assert len(groups)==int(scr['clusters']) and max(groups.values())==int(scr['largest'])
        assert sum(int(cases[src,str(j),'prior']['clean']) for j in range(len(ms)))==int(scr['untouched'])
        for j,q in enumerate(ms):
            n=len(q['indices'])
            assert all(0<m<(1<<n)-1 and w>0 for m,w in q['cert'])
            assert all((a&b) in (0,a,b) for (a,_),(b,_) in combinations(q['cert'],2))
            for a in arms:
                ids=q[a];checked(ids,n)
                if a=='whole':assert len(ids) in (0,n)
                v=cases[src,str(j),a]
                assert int(v['n'])==n and int(v['reads'])==len(ids)
                mask=1|sum(1<<i for i in ids)
                close(v['bound'],sum(w for m,w in q['cert'] if not mask&m)/1e9)
        for a in arms:
            detail=[cases[src,str(i),a] for i in range(len(ms))]
            for name in [src]+([src+'_reverse',src+'_within'] if src in ('tm','tb') else []):
                r=stats[name,a]
                assert len(ms)==int(r['groups'])
                assert sum(len(q[a]) for q in ms)==int(r['reads'])==(0 if a=='prior' else 2*len(ms))
                assert int(r['skipped'])==sum(not q[a] for q in ms)
                assert int(r['full'])==sum(len(q[a])==len(q['indices']) for q in ms)
                close(r['bound'],fmean(float(z['bound']) for z in detail))
                assert 0<=float(r['hit'])<=1
                if name==src:close(r['loss'],fmean(float(z['loss']) for z in detail))
            assert float(stats[src,'forest']['bound'])<=float(stats[src,a]['bound'])+1e-8
    cmp=by(FOREST,'comparisons','task','comparator')
    assert len(cmp)==60
    for (s,a),r in cmp.items():
        close(r['delta'],float(stats[s,'forest']['loss'])-float(stats[s,a]['loss']))
        if s not in tasks:continue
        clean=[str(i) for i in range(tasks[s]['menus']) if cases[s,str(i),'prior']['clean']=='1']
        assert len(clean)==int(r['clean_n'])
        if clean:close(r['clean_delta'],fmean(float(cases[s,i,'forest']['loss'])-float(cases[s,i,a]['loss']) for i in clean))
        for arm,k in [('forest','clean_forest'),(a,'clean_other')]:
            assert int(r[k])==sum(int(cases[s,i,arm]['reads']) for i in clean)
    v=load(FOREST/'out/validation.json')
    assert [v[k] for k in ('instances','subsets','lp','pooled')]==[480,60720,952,400] and v['lp_max_error']<1e-5
    for z in rows(FOREST,'intervals'):
        if float(z['halfwidth'])==0:close(z['loss'],stats[z['task'],z['arm']]['loss'])
    print('PASS forest hashes, laminar cuts, risk totals, budgets and proxy controls',len(cases))
    return frozen

def calibration(frozen):
    m=load(CAL/'frozen/index.json')
    digest(CAL/'PROTOCOL.md',m['protocol']);digest(CAL/'fit.py',m['code'])
    a=load(FOREST/'identity.json')['tasks']
    cases=by(CAL,'instances','task','group','arm')
    sums=by(CAL,'summary','task')
    arms='pair pair_c flex flex_c forest forest_c flex_counts forest_counts'.split()
    assert len(sums)==len(m['tasks'])==10 and len(cases)==8*sum(t['menus'] for t in m['tasks'].values())
    for src,meta in m['tasks'].items():
        ms=plan(CAL,src,meta,'idx');y=sums[src,]
        for k in ('training','menus','products','scale','pair_scale','pairs'):close(y[k],meta[k])
        assert a[src]['shared_between_splits']==0 and a[src]['test_keys']==meta['products']
        for i,q in enumerate(ms):
            if src in frozen:
                z=frozen[src][i]
                assert q['idx']==z['indices']
                for k in ['forest','flex','pair']:assert sorted(z[k])==q[k]
            for b in ['forest','flex']:assert len(q[b])==len(q[b+'_counts'])
            for k in arms:
                checked(q[k],len(q['idx']))
                assert int(cases[src,str(i),k]['reads'])==len(q[k])
        for k in arms:
            assert sum(len(q[k]) for q in ms)==2*len(ms)
            close(y[k],fmean(float(cases[src,str(i),k]['loss']) for i in range(len(ms))))
            assert sum(not q[k] for q in ms)==int(y['skip_'+k])
    for x in rows(CAL,'intervals'):
        y=sums[x['task'],]
        close(fmean(float(cases[x["task"],str(i),x["policy"]]["loss"])-float(cases[x["task"],str(i),x["against"]]["loss"]) for i in range(int(y["menus"]))),x["difference"])
    print('PASS calibration locks, matched group IDs, prefix counts, loss summaries',len(cases))

def positions(frozen):
    m=load(POS/'frozen/manifest.json')
    digest(POS/'PROTOCOL.md',m['protocol']);digest(POS/'lock_site.py',m['code'])
    sums=by(POS,'summary','src','arm');cases=by(POS,'bygroup','src','group','arm')
    assert len(cases)==457*9 and len(sums)==18
    for s in ['site','aq']:
        ms=plan(POS,s,m[s],'idx');G=len(ms)
        assert G==m[s]['old_ties']==sum(m[s]['edits'].values())
        if s=='site':assert [sorted(q['idx']) for q in ms]==[sorted(q['indices']) for q in frozen['site']]
        for i,q in enumerate(ms):
            n=len(q['idx'])
            for k in ['top2','prior','chal','anypair']:
                checked(q[k],n,False);assert len(q[k])==(1 if k=='prior' else 2)
            assert q['prior']==q['top2'][:1]==q['chal'][:1]
            assert len(q['away'])==n
            for j,u in enumerate(q['away']):
                checked(u,n,False);assert u and j not in u
        for k in ['top2','prior','chal','anypair','hash','uniform','random_pair','hash_pair','far']:
            y=sums[s,k];c=[cases[s,str(i),k] for i in range(G)]
            assert int(y['n'])==G and int(y['reads'])==(0 if k in ('prior','hash','uniform') else 2*G)
            for j in ['regret','hit']:close(y[j],fmean(float(v[j]) for v in c))
            clusters=Counter(v['block'] for v in c)
            assert int(y['blocks'])==len(clusters) and int(y['largest'])==max(clusters.values())
    for v in rows(POS,'delta'):
        s=v['src'];close(v['diff'],float(sums[s,v['arm']]['regret'])-float(sums[s,v['versus']]['regret']))
    assert load(POS/'out/shared.json')['shared']==172
    print('PASS site selection locks, target rosters, nine policies and two budgets',len(cases))

def bridge():
    def get(name):
        with (POS/'bridge'/(name+'.csv')).open(newline='') as f:
            return list(csv.DictReader(f))
    d=get('allocations')
    assert len(d)==457*7
    losses=by(POS,'bygroup','src','group','arm')
    cells={(r['src'],r['arm'],int(r['group'])):r for r in d}
    shares={(r['src'],r['arm']):r for r in get('shares')}
    assert len(cells)==len(d) and len(shares)==len(get('bridge'))==14
    for s in ('site','aq'):
        plans=load(POS/'frozen'/(s+'.json'))
        n=len(plans)
        for r in get('bridge'):
            if r['src']!=s:continue
            a=r['arm'];z=shares[s,a]
            counts=[];gains=[];fixed=[];v=[];hist=[]
            for i,g in enumerate(plans):
                q=cells[s,a,i]
                m=len(g['idx']);assert m==int(q['n'])
                o=[int(x) for x in q['orders'].split('.') if x]
                checked(o,m,False)
                h=len(o);counts.append(h)
                assert h==int(q['paid']) and (not o or h>=2 and o[0]==g['prior'][0])
                b=float(losses[s,str(i),'prior']['regret'])
                x=float(q['regret']);assert -1e-10<=x<=b+1e-8
                if h==0:close(b,x)
                if h==m:close(0,x)
                if a=='whole':assert h in (0,m)
                if a=='two':
                    assert o==g['top2']
                    close(x,losses[s,str(i),'top2']['regret'])
                hist.append((h,m));fixed.append(b if 0<h<m else x)
                gains.append(b-x);v.append(x)
            assert sum(counts)==int(r['reads'])==2*n
            assert counts.count(0)==int(r['skip']) and sum(h==m for h,m in hist)==int(r['full'])
            assert int(r['sets'])==sum(2**(m-1) for h,m in hist)
            close(fmean(v),r['mean']);close(fmean(v),z['observed']);close(fmean(fixed),z['masked'])
            close(fmean(gains)+fmean(v),z['initial'])
            close((sum(fixed)-sum(v))/sum(gains),z['share'])
            assert sum(0<h<m for h,m in hist)==int(z['partial'])
            assert sum(y-x>1e-8 for x,y in zip(v,fixed))==int(z['improved'])
        for r in get('contrasts'):
            if r['src']!=s:continue
            control=r['relative_to']
            diffs=[]
            for i in range(n):
                other=cells[s,control,i] if (s,control,i) in cells else losses[s,str(i),control]
                diffs.append(float(cells[s,'mix0',i]['regret'])-float(other['regret']))
            close(fmean(diffs),r['delta'])
            assert sum(x< -1e-8 for x in diffs)==int(r['wins'])
            assert sum(x>1e-8 for x in diffs)==int(r['losses'])
    print('PASS ridge allocations, measured choices, partial shares and comparisons',len(d))

if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable Python assertions.')
    old();frozen=forest();calibration(frozen);positions(frozen);bridge()
