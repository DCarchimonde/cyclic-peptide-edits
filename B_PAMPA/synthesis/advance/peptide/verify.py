"""Offline cross-check for the supplement. Run under standard Python without -O."""
from pathlib import Path
from csv import DictReader
from itertools import product, combinations
from hashlib import sha256
from json import loads
from statistics import mean

D = Path(__file__).resolve().parent
def digest(p): return sha256((D/p).read_bytes()).hexdigest()
def read(p): return loads((D/p).read_text())
def close(a,b): assert abs(float(a)-b) < 1e-9,(a,b)
def rows(p):
    with (D/'results'/p).open() as f:
        return list(DictReader(f))

# Table S2 numerical data in hundredths of a log unit. Missing logs remain absent.
data = {'1A10':-690, '1C5':-604, '2B5':-640, '1E7':-638, '2B8':-609, '2C8':-760,
        '2A8':-516, '2C6':-687, '2D6':-579, 'morti01':-642, 'morti09':-606,
        'morti13':-791, 'morti07':-785, 'morti10':-786, 'morti12':-740}
unknown = {'morti08','morti02','morti14','morti05','morti11'}
n = [3,3,3,3,3,5]
counts = [m for m in product(*(range(k+1) for k in n)) if sum(m)<=12]
def weight(m): return sum(max(t-1,0) for t in m)
assert len(counts)==4855 and max(map(weight,counts))==8
counts = [m for m in counts if sum(m)==12 and 1 not in m]
ties = read('results/ties.json')
assert len(counts)==ties['feasible_counts']==141
seal = read('plans/seal.json')
assert seal['code']==digest('order.py') and seal['order_rule']==digest('ORDER.md')
assert digest('lock.json')==seal['2']['plan']
allgroups = rows('group.csv')
means = rows('means.csv')
for r in ['2','4','6']:
    f='plans/r'+r+'.json'
    assert digest(f)==seal[r]['plan']
    spec=read(f)
    assert spec['code']==digest('plan.py') and spec['protocol']==digest('PROTOCOL.md')
    groups=spec['groups']
    assert [len(g['names']) for g in groups]==n
    assert {x for g in groups for x in g['names']}==set(data)|unknown
    assert all(len({tuple(sorted(s)) for s in g['seq']})==1 for g in groups)
    assert seal[r]['unique_bits']==ties['sparse'][r]==([1]*6 if r=='2' else n)
    for method in ['gain','forest','pair','whole']:
        def val(a):
            return round(1e10*(-a['tree'] if method=='forest' else a['gain']))
        # Independent verification by exhaustive enumeration over group count vectors.
        choices=[]
        total=0
        for g,opts in zip(groups,spec['options']):
            by_size={}
            for a in opts:
                k=len(a['order'])
                if method=='whole' and k not in [0,len(g['names'])]: continue
                if method=='pair' and k!=2:continue
                by_size[k]=max(val(a),by_size.get(k,val(a)))
            choices.append(by_size)
            total+=val(next(a for a in opts if a['order']==g[method]))
        assert total==max(sum(s[k] for k,s in zip(m,choices)) for m in counts if all(k in s for k,s in zip(m,choices)))
        assert sum(len(g[method]) for g in groups)==12
    ys=[[data.get(x) for x in g['names']] for g in groups]
    for method in ['prior','gain','forest','pair','whole','top_two','full','fair']:
        rs=[v for v in allgroups if (v['radius'],v['prior'],v['plan'])==(r,'id',method)]
        assert len(rs)==6
        gains=[];regrets=[]
        for j,(g,y,row) in enumerate(zip(groups,ys,rs),1):
            assert int(row['group'])==j
            order=range(len(y)) if method in ['full','fair'] else g.get(method,[])
            leader=g['leader']
            values=[y[k] for k in order if y[k] is not None]
            gain=(max(values)-y[leader])/100 if leader in order and y[leader] is not None else 0.
            if method=='fair':gain*=4/7
            close(row['gain'],gain)
            gains.append(gain)
            if None in y: assert row['regret']==''
            else:
                regrets.append((max(y)-y[leader])/100-gain)
                close(row['regret'],regrets[-1])
        assert len(regrets)==3
        summary,=[v for v in means if (v['radius'],v['prior'],v['plan'])==(r,'id',method)]
        close(summary['gain'],mean(gains))
        close(summary['observed_regret'],mean(regrets))
        close(summary['attempts'],{'prior':0,'full':20}.get(method,12))
# Draw a uniform set first, then designate a uniform member to be the original leader.
def tie_value(y,k):
    if not k: return 0.
    def gain(S):
        obs=[v for v in S if v is not None]
        return (len(obs)*max(obs,default=0)-sum(obs))/(k*100)
    return mean(map(gain,combinations(y,k)))
for method in ['forest','gain']:
    objective=lambda m:weight(m) if method=='forest' else sum(ties['gain'][str(k)] for k in m)
    best=max(map(objective,counts))
    scores=[mean(tie_value(y,k) for y,k in zip(ys,m)) for m in counts if abs(objective(m)-best)<1e-10]
    record=ties['summary'][method]
    assert len(scores)==record['count']
    for key,fn in [('low',min),('mean',mean),('high',max)]: close(record[key],fn(scores))
audit=read('overlap.json')
assert len(audit['checks'])==8 and all(c['matched_strings']==c['unreadable']==0 for c in audit['checks'].values())
assert {'2020_Townsend','2021_Kelly'}<=set(audit['author_matches'])
print('Passed peptide replay and count enumeration at all three radii.')
