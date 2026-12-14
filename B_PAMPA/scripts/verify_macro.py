"""Independent integer audit of fixed plans and exact-spend lotteries. Standard library."""
import argparse
import csv
import hashlib
import itertools
import json
import statistics
from collections import Counter, defaultdict
from decimal import Decimal
from pathlib import Path

D = 10_000_000  # resolution of the public log Peff column
FITS = ('historical', 'singletons')
DEFAULT = Path(__file__).resolve().parents[1]


def table(path):
    with path.open(newline='', encoding='utf-8-sig') as f:
        return list(csv.DictReader(f))


def panel_stats(group, chosen, y, weight, radius):
    # Doubled probabilities are integers. Work in 1e-7 raw log units.
    have = [i for i in group if i in chosen]
    assert len(have) != 1
    best = max((y[i] for i in have), default=None)
    top = max(y[i] for i in group)
    reg = hit = gain = moved = 0
    for i in group:
        d = best-y[i] if i in have else 0
        improvement = d if d > 2*radius else 0
        moved += weight[i] * (improvement > 0)
        difference = top-y[i]-improvement
        reg += weight[i]*difference
        hit += weight[i]*(difference <= 1)
        gain += weight[i]*improvement
    return reg, hit, gain, int(moved > 0), gain-2*radius*moved


def aggregate(groups, chosen, y, weight, radius):
    n = len(groups)
    parts = [panel_stats(g, chosen, y, weight, radius) for g in groups]
    reg, hit, gain, changed, floor = map(sum, zip(*parts))
    assert gain >= floor >= 0
    return dict(spend=len(chosen), regret=reg/(2*n*D), hit=hit/(2*n),
                gain=gain/(2*n*D), changed=changed, guarantee=floor/(2*n*D),
                complete=sum(set(g)<=chosen for g in groups),
                gain_from_partial=sum(x[2] for g,x in zip(groups,parts) if not set(g)<=chosen)/(2*n*D),
                changed_partial=sum(x[3] for g,x in zip(groups,parts) if not set(g)<=chosen))


def uniform(groups, y, weight):
    # Propagate integer sums, enumerating every subset of each group independently.
    dp = {0: (1, 0, 0)}
    for g in groups:
        new = defaultdict(lambda: [0, 0, 0])
        for j in [0, *range(2, len(g)+1)]:
            local = [panel_stats(g, s, y, weight, 0) for s in itertools.combinations(g, j)]
            n, r, h = len(local), sum(t[0] for t in local), sum(t[1] for t in local)
            for k, (m, loss, hits) in dp.items():
                v = new[k+j]
                v[0] += m*n
                v[1] += m*r + n*loss
                v[2] += m*h + n*hits
        dp = new
    return {k: dict(sets=str(count), regret=r/(2*len(groups)*count*D),
                    hit=h/(2*len(groups)*count)) for k, (count,r,h) in dp.items()}


def compare(path, data, keys, values):
    def key(r):
        return tuple(str(float(r[k])) if k=='radius' else str(r[k]) for k in keys)
    reference = table(path)
    lookup = {key(row):row for row in reference}
    assert len({key(row) for row in data})==len(data)==len(lookup)==len(reference)
    maxerr = 0.
    for row in data:
        saved = lookup[key(row)]
        for col in values:
            if col=='sets':
                assert row[col]==saved[col]
                continue
            diff=abs(float(row[col])-float(saved[col]))
            assert diff<1e-12,(path,key(row),col,diff)
            maxerr=max(diff,maxerr)
    return dict(rows=len(data),fields=values,max_abs_diff=maxerr)


def audit(base, source, out, scored):
    frozen = base/'results/closure/macro'
    lock = json.loads((frozen/'lock.json').read_text())
    assert hashlib.sha256(source.read_bytes()).hexdigest() == lock['source']
    for path, digest in lock['assets'].items():
        assert hashlib.sha256((frozen/path).read_bytes().replace(b'\r\n',b'\n')).hexdigest() == digest
    rows = table(source)
    assert len(rows) == len({r['Compound'] for r in rows}) == 3600
    scaled = [D*Decimal(r['logPeff']) for r in rows]
    assert all(i.is_finite() and int(i) == i for i in scaled)
    pairs = defaultdict(list)
    y = {}
    for j, row in enumerate(rows):
        pairs[row['SMILES']].append(int(scaled[j]))
        y[f'a{j+1:04}'] = int(scaled[j])
    gaps = [(max(t)-min(t))/D for t in pairs.values() if len(t) > 1]
    prior = table(frozen/'prior.csv')
    ids = [r['pair_id'] for r in prior]
    assert len(set(ids)) == len(ids) == 693
    groups = defaultdict(list)
    for r in prior:
        groups[r['group_id']].append(r['pair_id'])
    groups = list(groups.values())
    assert len(groups) == 239
    extremes = (min(y.values()), max(y.values()))
    inside = [g for g in groups if all(y[i] not in extremes for i in g)]
    diagnostic = dict(repeated_smiles=len(gaps), repeat_sizes=Counter(map(len,pairs.values())),
                      same_value=gaps.count(0.), median_gap=statistics.median(gaps),
                      max_gap=max(gaps), unique_values=len(set(y.values())),
                      extreme_rows=[list(y.values()).count(t) for t in extremes],
                      extreme_test_rows=[sum(y[i]==t for i in ids) for t in extremes],
                      interior_groups=len(inside), ties_at_top=sum(
                          sorted(y[i] for i in g)[-2]==max(y[i] for i in g) for g in groups))
    scores, permuted, lottery = [], [], []
    for fit in FITS:
        w = {r['pair_id']: int(2*Decimal(r[fit+'_p'])) for r in prior}
        mu = {r['pair_id']: float(r[fit]) for r in prior}
        for g in groups:
            best = max(mu[i] for i in g)
            assert sum(w[i] for i in g)==2 and all((w[i]>0)==(best-mu[i]<=1e-7) for i in g)
        for radius in (0,.01,.05,.1):
            scores.append(dict(fit=fit, cap=0, method='prior', radius=radius,
                               **aggregate(groups,set(),y,w,0),
                               without_archive_extremes=aggregate(inside,set(),y,w,0)['regret']))
        random = uniform(groups,y,w)
        for plan in table(frozen/'plans.csv'):
            if plan['fit'] != fit:
                continue
            cap, method = int(plan['cap']), plan['method']
            chosen = set(plan['bought'].split())
            assert chosen <= set(ids) and len(chosen)==int(plan['spend'])<=cap
            if method=='integrated':
                lottery.append(dict(fit=fit, cap=cap, spend=len(chosen), **random[len(chosen)]))
            for r in (0, 100_000, 500_000, 1_000_000):
                scores.append(dict(fit=fit, cap=cap, method=method, radius=r/D,
                                   **aggregate(groups,chosen,y,w,r),
                                   without_archive_extremes=aggregate(inside,chosen,y,w,r)['regret']))
        for trial in table(frozen/'ties.csv'):
            if trial['fit'] != fit:
                continue
            for method in ('coverage','exposure'):
                bits = ''.join(f'{x:08b}' for x in bytes.fromhex(trial[method]))
                assert len(bits)==696 and bits[693:]=='000'
                chosen = {i for i,b in zip(ids,bits) if b=='1'}
                assert len(chosen)==172
                permuted.append(dict(fit=fit, permutation=int(trial['permutation']), method=method,
                                     **aggregate(groups,chosen,y,w,0)))
    assert len(scores)==296 and len(permuted)==1024 and len(lottery)==12
    report = dict(checks=diagnostic)
    if scored:
        main=['spend','regret','hit','gain','changed']
        report['fixed']=compare(scored/'scores.csv',scores,['fit','cap','method','radius'],
            main+['guarantee','complete','without_archive_extremes','gain_from_partial','changed_partial'])
        report['permuted']=compare(scored/'tie_scores.csv',permuted,['fit','method','permutation'],main)
        report['lottery']=compare(scored/'lottery.csv',lottery,['fit','cap'],['spend','regret','hit','sets'])
    if out:
        out.mkdir(parents=True,exist_ok=True)
        for name, items in [('fixed',scores),('tie',permuted),('random',lottery)]:
            with (out/(name+'.csv')).open('w',newline='') as f:
                w = csv.DictWriter(f,fieldnames=list(items[0]),lineterminator='\n')
                w.writeheader()
                w.writerows(items)
    return report


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Use Python with assertions enabled')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--base',type=Path,default=DEFAULT)
    p.add_argument('--csv',type=Path)
    p.add_argument('--out',type=Path)
    p.add_argument('--scored',type=Path,help='Optional path to the saved macro score tables')
    args=p.parse_args()
    report=audit(args.base,args.csv or args.base/'cache/jm1c02090_si_001.csv',args.out,args.scored)
    print(json.dumps(report,sort_keys=True,indent=2))
