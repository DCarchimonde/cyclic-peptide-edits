"""Sequential reference or target purchases on the time-screened historical panels."""
from pathlib import Path
from dataclasses import dataclass
from itertools import combinations, product
import argparse
import hashlib
import json
import math
import sys

import numpy as np
import pandas as pd
from scipy.special import ndtr
from threadpoolctl import threadpool_limits

ROOT = Path(__file__).resolve().parents[2]
INP = ROOT / 'results/closure/strict_pricing/inputs'
AUDIT = ROOT / 'results/closure/source_audit/inputs/slots.csv'
sys.path.insert(0, str(ROOT / 'scripts'))
from budget_joint import components
from decision_baselines import gaussian_value


@dataclass(frozen=True)
class Action:
    kind: str
    a: int
    b: int
    bill: int
    group: str


@dataclass
class Fold:
    team: str
    menus: list
    refs: list
    parts: list
    mean: np.ndarray
    raw: np.ndarray
    cov: np.ndarray
    prod: list
    keys: list
    contrasts: tuple


def load():
    f = pd.read_csv(INP / 'slots.csv', dtype={'variant': str}, float_precision='round_trip')
    extra = pd.read_csv(AUDIT, usecols=['pair_id', 'flat', 'drop_mixed', 'drop_Ly'])
    f = f.merge(extra, on='pair_id', how='left', validate='one_to_one')
    bad = f.groupby('group_id').ly_hours.transform('nunique') > 1
    assert set(f.loc[bad, 'name']) == {'14c', '14d', '18c', '18d'}
    assert (~bad == f.drop_mixed.astype(bool)).all()
    assert ((f.source != '2024_Ly') == f.drop_Ly.astype(bool)).all()
    scale = json.loads((INP / 'calibration.json').read_text())['sigma']
    C = (np.loadtxt(INP / 'gram.csv', delimiter=',') + .125*np.eye(len(f))) * scale**2
    assert np.linalg.eigvalsh(C).min() > 0
    return f, C


def folds(f, C, pool, prior):
    d = f[f[pool] == 1]
    prods = list(zip(f.source, f.variant))
    assert len(set(prods[i] for i in d.index)) == (42 if pool == 'drop_mixed' else 40)
    assert d.group_id.nunique() == (21 if pool == 'drop_mixed' else 20)
    raw = f.prior.to_numpy() if prior == 'NH' else np.zeros(len(f))
    for team, q in d.groupby('cluster'):
        other = d[d.cluster != team]
        assert not set(other.flat) & set(q.flat)
        assert not set(other.source) & set(q.source)
        refs = []
        for _, r in other.groupby('group_id', sort=False):
            if len(r) == 2:
                assert r.backbone.nunique() == r.source.nunique() == 1
                refs.append(Action('R', *r.index, 2, r.iloc[0].backbone))
        assert len({a.group for a in refs}) >= 8
        menus, weights = [], []
        for _, m in q.groupby('group_id', sort=False):
            s = q[q.source == m.iloc[0].source]
            b = s[s.backbone == m.iloc[0].backbone]
            weights.append(1 / (q.source.nunique()*s.backbone.nunique()*b.group_id.nunique()))
            menus.append(m.index.to_numpy())
        assert abs(sum(weights)-1) < 1e-12
        # Preserve the original reference coordinates. Target coordinates are distinct products.
        T = np.eye(len(f))
        old_to_new = {}
        parts = []
        for c in components(menus, weights, prods):
            T[c.ids] = 0.
            T[np.ix_(c.ids, c.idx)] = c.T
            parts.append(tuple(map(int, c.ids)))
            old_to_new.update({prods[i]: int(i) for i in c.ids})
        mapped = []
        pairs = []
        for m, w in zip(menus, weights):
            z = np.asarray([old_to_new[prods[i]] for i in m])
            mapped.append((m, z, w))
            pairs.extend((i,j,w/math.comb(len(z),2)) for i,j in combinations(z,2))
        i, j, v = zip(*pairs)
        yield Fold(team, mapped, refs, parts, T @ raw, raw, T @ C @ T.T, prods,
                   f.pair_id.tolist(), (np.array(i),np.array(j),np.array(v)))


def actions(fold, access, left, price, taken, used):
    if len(taken) == sum(map(len, fold.parts)):
        return  # No reference can improve a fully known choice.
    if access != 'direct' and left >= 2:
        for a in fold.refs:
            if a.group not in used:
                yield a
    if access == 'reference':
        return
    for part in fold.parts:
        own = sorted(taken.intersection(part))
        if not own and left >= price*2:
            for i, j in combinations(part, 2):
                yield Action('T', i, j, 2*price, '')
        elif own and left >= price:
            for i in part:
                if i not in taken:
                    yield Action('T', own[0], i, price, '')


def updates(cov, choices):
    i, j = np.array([(a.a,a.b) for a in choices]).T
    vec = cov[:,i] - cov[:,j]
    k = np.arange(len(choices))
    sd = np.sqrt(vec[i,k] - vec[j,k])
    assert min(sd) > 1e-7
    return vec/sd, sd, i, j


def scores(fold, rule, mean, slopes):
    if rule == 'V':
        i,j,w = fold.contrasts
        return w @ ((slopes[i] - slopes[j])**2)
    return np.array([sum(w*gaussian_value(mean[z], v[z]) for _,z,w in fold.menus)
                     for v in slopes.T])


def upper_bound(fold, mean, C, i, j):
    # All potentially reachable contrasts lie in the span of these feasible rows.
    cross = C[:,i] - C[:,j]
    P = cross @ np.linalg.pinv(cross[i]-cross[j], rcond=1e-11, hermitian=True) @ cross.T
    total = 0.
    for _, z, w in fold.menus:
        best = z[np.argmax(mean[z])]
        sd = np.sqrt(np.maximum(0., np.diag(P)[z]+P[best,best]-2*P[z,best]))
        gap = mean[best] - mean[z]
        t = np.divide(gap,sd,out=np.zeros_like(gap),where=sd>0)
        val = sd*np.exp(-.5*t*t)/np.sqrt(2*np.pi) - gap*ndtr(-t)
        val[sd==0] = 0
        total += w*np.sum(np.maximum(0.,val))
    return float(total)


class Reader:
    """Exposes only paid contrasts. Costs are recomputed before each lookup."""
    def __init__(self, fold, limit, price, mode, responses):
        self.f, self.mode, self.limit, self.price = fold, mode, limit, price
        self._data = responses
        self._purchased = set()
        self._cores = set()
        self.rows = []
        self.values = []
        self.spent = 0

    def buy(self, a):
        if a.kind == 'R':
            assert self.mode != 'direct' and a in self.f.refs and a.group not in self._cores
            self._cores.add(a.group)
            unit = 1
        else:
            assert self.mode != 'reference' and any(a.a in g and a.b in g for g in self.f.parts)
            unit = self.price
        new = {self.f.prod[a.a], self.f.prod[a.b]} - self._purchased
        assert len(new)*unit == a.bill > 0 and self.spent + a.bill <= self.limit
        self._purchased.update(new)
        self.spent += a.bill
        row = np.zeros(len(self.f.mean))
        row[a.a], row[a.b] = 1., -1.
        self.rows.append(row)
        y = self._data[a.a] - self._data[a.b]
        self.values.append(y)
        return y

    def check(self, mean, cov):
        if not self.rows:
            return
        R = np.stack(self.rows)
        C = self.f.cov
        A = R@C@R.T
        B = np.linalg.solve(A, R@C).T
        m = self.f.mean + B@(self.values-R@self.f.mean)
        v = C - B@(R@C)
        assert np.max(np.abs(m-mean)) < 1e-10
        assert np.max(np.abs(v-cov)) < 1e-10


def sequence(fold, access, rule, cap, price, buy, check):
    used, taken = set(), set()
    left = cap
    m, C = fold.mean.copy(), fold.cov.copy()
    records = []
    while True:
        opts = list(actions(fold, access, left, price, taken, used))
        if not opts:
            break
        B, sd, i, j = updates(C, opts)
        utility = scores(fold, rule, m, B)
        cost = np.array([a.bill for a in opts])
        index = np.argmax(np.round(utility / cost, 14))
        a = opts[index]
        upper = math.nan
        if rule == 'KG' and access == 'joint':
            upper = upper_bound(fold, m, C, i, j)
            assert upper + 1e-9 >= utility.max()
        records.append((m.copy(), left, len(used), len(taken), a, utility[index]/a.bill,
                        upper, cost.min()))
        diff = buy(a)
        v = B[:,index]
        m += v * ((diff - m[a.a]+m[a.b])/sd[index])
        C -= np.outer(v,v)
        check(m,C)
        if a.kind == 'R':
            used.add(a.group)
        else:
            taken.update([a.a,a.b])
        left -= a.bill
    records.append((m, left, len(used), len(taken), None, 0., 0., 0))
    return records


def evaluate(fold, mu, truth, raw=False):
    loss, hit = 0., 0.
    for m,z,w in fold.menus:
        read = mu[m if raw else z]
        best = read >= np.max(read)-1e-7
        delta = np.max(truth[m]) - truth[m][best]
        loss += w*np.mean(delta)
        hit += w*np.mean(delta<=1e-7)
    return float(loss),float(hit)


def protected(fold, plan, truth):
    """Read target products only, starting from the raw NH or tied prior."""
    bought = set()
    for row in plan[:-1]:
        a = row[4]
        if a.kind == 'T':
            bought.update([a.a,a.b])
    complete, partial = 0., 0.
    for m,z,w in fold.menus:
        mu = fold.raw[m]
        best = z[mu >= mu.max()-1e-7]
        seen = [s for s in z if s in bought]
        top = max(truth[z])
        before = top - truth[best].mean()
        complete += w * (0. if len(seen)==len(z) else before)
        after = np.mean([max(truth[seen]) if s in seen else truth[s] for s in best])
        partial += w * (top-after)
    assert partial <= complete+1e-10
    return complete,partial


def run(out):
    out.mkdir(exist_ok=True,parents=True)
    f,C = load()
    y = pd.read_csv(INP/'outcomes.csv')
    assert (f.pair_id == y.pair_id).all()
    truth = y.centered_ticks.to_numpy()/100.
    assert f.assign(y=truth).groupby(['source','variant']).y.nunique().max() == 1
    rows, paths, stops = [], [], []
    for pool, prior in [('drop_mixed','NH'), ('drop_mixed','flat'), ('drop_Ly','NH')]:
        for fold in folds(f,C,pool,prior):
            for price,cap in product([1,2,3,4,8], range(2,17,2)):
                common = dict(pool=pool,prior=prior,team=fold.team,price=price,cap=cap)
                for raw in [True,False]:
                    lr,hr = evaluate(fold, fold.raw if raw else fold.mean, truth, raw)
                    rows.append(dict(**common,policy='raw' if raw else 'projected',
                                     regret=lr,hit=hr,spend=0,refs=0,direct=0,mixed=0,complete=lr,protected=lr))
                for access,rule in product(['reference','direct','joint'],['KG','V']):
                    oracle = Reader(fold, cap, price, access, truth)
                    plan = sequence(fold, access, rule, cap, price, oracle.buy, oracle.check)
                    policy = access+'_'+rule
                    mu,left,nr,nt,*_ = plan[-1]
                    assert 2*nr+price*nt == cap-left == oracle.spent
                    loss,hit = evaluate(fold,mu,truth)
                    complete,partial = protected(fold,plan,truth)
                    rows.append(dict(**common,policy=policy,regret=loss,hit=hit,spend=cap-left,
                                     complete=complete,protected=partial,
                                     refs=2*nr,direct=nt,mixed=int(nr>0 and nt>0)))
                    if prior == 'NH' and pool == 'drop_mixed':
                        for k,rec in enumerate(plan[:-1]):
                            _,rem,_,_,a,rate,ub,low = rec
                            paths.append(dict(team=fold.team,price=price,cap=cap,policy=policy,
                                step=k+1,kind=a.kind,left_id=fold.keys[a.a],right_id=fold.keys[a.b],
                                bill=a.bill,available=rem,rate=rate,upper=ub,least_bill=low))
                    if policy=='joint_KG':
                        for penalty in (.001,.01,.03):
                            # Same policy until the first action below threshold.
                            # No score or decision at that prefix uses a later observation.
                            mu,rem,nr,nt,a,rate,ub,low = next(x for x in plan if x[5]<=penalty)
                            label = ('exhausted' if a is None else 'bounded' if ub<=penalty*low+1e-12 else 'unresolved')
                            ls,hs = evaluate(fold,mu,truth)
                            stops.append(dict(**common,penalty=penalty,reason=label,regret=ls,hit=hs,spend=cap-rem,
                                refs=2*nr,direct=nt,start_rate=plan[0][5],start_upper=plan[0][6],
                                start_min_bill=plan[0][7],last_rate=rate,last_upper=ub,last_min_bill=low,
                                full_regret=loss,full_spend=cap-left,net_gain=loss-ls+penalty*(rem-left)))
    cells = pd.DataFrame(rows)
    assert len(cells)==7680
    assert not cells.duplicated(['pool','prior','team','price','cap','policy']).any()
    stop = pd.DataFrame(stops)
    assert len(stop)==2880
    for r in ['exhausted','bounded','unresolved']:
        stop[r]=(stop.reason==r).astype(int)
    stop['shorter']=(stop.spend < stop.full_spend).astype(int)
    stop['worse']=(stop.regret > stop.full_regret+1e-10).astype(int)
    stop['no_reads']=(stop.spend==0).astype(int)
    keys = ['pool','prior','price']
    metrics = ['regret','hit','spend','refs','direct','mixed','complete','protected']
    summary = cells.groupby(keys+['policy'])[metrics].mean().reset_index()
    team = cells.groupby(keys+['policy','team'])[metrics].mean().reset_index()
    caps = cells.groupby(keys+['policy','cap'])[metrics].mean().reset_index()
    sc = stop.groupby(keys+['penalty'])[['regret','hit','spend','full_regret','full_spend','net_gain']].mean()
    counts = stop.groupby(keys+['penalty'])[['no_reads','shorter','worse','bounded','unresolved','exhausted']].sum()
    st = sc.join(counts).reset_index()
    strict = summary.query("prior=='NH' and pool=='drop_mixed'")
    assert np.max(abs(strict.query("policy=='raw'").regret - .037202546296296296))<1e-12
    for name, table in [('cells',cells),('summary',summary),('teams',team),('budgets',caps),
                        ('purchases',pd.DataFrame(paths)),('stopping',stop),('stop_summary',st)]:
        table.to_csv(out/(name+'.csv'),index=False,lineterminator='\n',float_format='%.13g')
    inputs = [INP/x for x in ['slots.csv','outcomes.csv','gram.csv','calibration.json']]
    inputs += [AUDIT, ROOT/'scripts/budget_joint.py', ROOT/'scripts/decision_baselines.py']
    hashes = {str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes().replace(b'\r\n', b'\n')).hexdigest() for p in inputs}
    (out/'input_hashes.json').write_text(json.dumps(hashes,indent=2)+'\n')
    print(strict.pivot(index='policy',columns='price',values='regret').to_string())
    print(st.query("prior=='NH' and pool=='drop_mixed'").to_string(index=False))


if __name__ == '__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--out',type=Path,required=True)
    with threadpool_limits(1):
        run(p.parse_args().out)
