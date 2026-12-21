"""Standard-library read-only verification for the positional conformer study."""
import csv,hashlib,json,math
from pathlib import Path
from statistics import mean

D=Path(__file__).resolve().parent
S=D.parents[1]/'advance'/'positions'
def rows(p):
    with p.open(encoding='utf-8',newline='') as f:
        return list(csv.DictReader(f))
def close(a,b):
    assert math.isclose(float(a),float(b),rel_tol=1e-8,abs_tol=2e-9),(a,b)
def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
def verify():
    info=json.loads((D/'frozen/manifest.json').read_text())
    gen=info['generation']
    assert gen['code']==digest(D/'embed.py') and gen['protocol']==digest(D/'PROTOCOL.md')
    assert info['planner']==digest(D/'recommend.py') and info['orders']==digest(D/'frozen/orders.csv')
    orders=rows(D/'frozen/orders.csv')
    summaries=rows(D/'out/summary.csv');stats=rows(D/'out/contrast.csv')
    losses={(r['src'],r['policy'],int(r['group']),int(r['per_group'])):float(r['regret']) for r in rows(D/'out/group.csv')}
    old={(r['src'],r['arm'],int(r['group'])):r for r in rows(S/'out/bygroup.csv')}
    assert len(orders)==457 and len(losses)==457*16
    stability={r['src']:r for r in rows(D/'out/stability.csv')}
    assert len(summaries)==64 and len(stats)==48
    for s,n,nt in [('site',378,9133),('aq',79,3373)]:
        menu=json.loads((S/'frozen'/(s+'.json')).read_text())
        p=[v for v in orders if v['src']==s]
        assert len(p)==n==len(menu)
        assert sum(info[s]['train'].values())==nt
        assert sum(info[s]['test'].values())==sum(len(g['idx']) for g in menu)
        common=[i for i,v in enumerate(p) if v['fallback']=='0']
        assert len(common)==int(stability[s]['complete'])==info[s]['complete']
        assert len(common)+info[s]['missing_groups']==n
        assert len(common)==int(stability[s]['complete'])
        lead=pair=0
        for i,(r,q) in enumerate(zip(p,menu)):
            assert int(r['group'])==i and int(r['n'])==len(q['idx'])
            assert int(r['block'])==int(old[s,'prior',i]['block'])
            assert list(map(int,r['full'].split('.')))==q['top2']
            seen={}
            for k in list(r)[5:]:
                j,h=map(int,r[k].split('.'))
                assert j!=h and min(j,h)>=0 and max(j,h)<len(q['idx'])
                if i not in common:assert r[k]==r['full']
                a,b=losses[s,k,i,0],losses[s,k,i,2]
                assert 0<=b<=a+1e-10
                for iv,v in [(j,a),(tuple(sorted((j,h))),b)]:
                    close(seen.setdefault(iv,v),v)
            close(losses[s,'full',i,0],old[s,'prior',i]['regret'])
            close(losses[s,'full',i,2],old[s,'top2',i]['regret'])
            a,b=[r[k].split('.') for k in ('plus_draw1','plus_draw2')]
            lead+=a[0]!=b[0];pair+=set(a)!=set(b)
        assert lead==int(stability[s]['leader_disagreements']) and pair==int(stability[s]['pair_disagreements'])
        for r in summaries+stats:
            if r['src']!=s:continue
            use=range(n) if r['pool']=='all' else common
            assert int(r['groups'])==len(use)
            budget=int(r['per_group'])
            v=[losses[s,r['policy'],i,budget] for i in use]
            if 'control' in r:
                d=[e-losses[s,r['control'],i,budget] for e,i in zip(v,use)]
                close(mean(d),r['delta'])
                assert int(r['blocks'])==len(set(p[i]['block'] for i in use))
                assert int(r['ties'])==sum(t==0 for t in d)
                assert int(r['wins'])==sum(t<0 for t in d)
                assert int(r['losses'])==sum(t>0 for t in d)
            else:
                close(mean(v),r['regret']);close(mean(x==0 for x in v),r['hit'])
                assert int(r['paid'])==len(use)*budget
    print('PASS positional conformers, matched 2D controls, two budgets, 457 groups and',len(losses),'losses.')
if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable Python assertions.')
    verify()
