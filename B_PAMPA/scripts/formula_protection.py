"""Post hoc exact-budget protection in the frozen anonymous menu table.

Construct both probability laws before reading any outcome file. Check
the full-support optimum by a layered LP and a separate weighted bound.
The protected readout is the original archived implementation.
"""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations
from math import comb
from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
from budget_joint import probs
from direct_guarantee import protected
from verify_protection import partition_rows

POLICIES = ['safe', 'exposure', 'complete']
YHASH = '9f7ea57a2727fcebd21ecd82899f903256d6a68c195516733cce9a155b49619f'
CAP = 10


def digest(path):
    return sha256(path.read_bytes().replace(b'\r\n', b'\n')).hexdigest()


def panel_parts(menu, members):
    return {i for i, j in enumerate(menu) if j in members}


def scenarios(menus, mass, radius, benchmarks):
    """All relevant threshold states for each menu, normalized by best benchmark."""
    rows = []
    for group, p in zip(menus, mass, strict=True):
        size = len(group)
        subsets = [set(x) for b in range(size+1) for x in combinations(range(size), b)]
        targets = [panel_parts(group, panel) for panel in benchmarks]
        r = partition_rows(p, [radius]*size, subsets, targets)
        rows.append((group, subsets, r))
    return rows


def payoff(rows, support):
    out = []
    for group, subsets, r in rows:
        ix = [subsets.index(panel_parts(group, z)) for z in support]
        out.append(r[:, ix])
    return np.vstack(out)


def solve_restricted(rows, support):
    a = payoff(rows, support)
    cons = np.c_[-a, np.ones(len(a))]
    lp = linprog([0., 0., 0., -1.], A_ub=cons, b_ub=np.zeros(len(a)),
                 A_eq=[[1., 1., 1., 0.]], b_eq=[1.], bounds=(0., 1.), method='highs')
    assert lp.success
    # An optimum symmetric between the first two archived policy names
    # exists on these inputs. Solve once without, then check this tie rule.
    sym = linprog([0., 0., 0., -1.], A_ub=cons, b_ub=np.zeros(len(a)),
                  A_eq=[[1., 1., 1., 0.], [1., -1., 0., 0.]], b_eq=[1., 0.],
                  bounds=(0., 1.), method='highs')
    assert sym.success and abs(sym.fun-lp.fun) < 1e-10
    q = sym.x[:3]
    assert abs((a@q).min()+lp.fun) < 1e-10
    return q, -lp.fun


def full_flow(rows, cap, *, no_singletons=False):
    """Realization weights over all subsets of the required cardinality."""
    arcs = []
    active = {0:1}
    for t, (group, subsets, _) in enumerate(rows):
        nxt = {}
        future = sum(len(g) for g, _, _ in rows[t+1:])
        for b, paths in sorted(active.items()):
            for j, selection in enumerate(subsets):
                if no_singletons and len(selection)==1:
                    continue
                end = b+len(selection)
                if end <= cap <= end+future:
                    arcs.append((t, b, end, j))
                    nxt[end] = nxt.get(end, 0)+paths
        active = nxt
    if no_singletons:
        assert cap == 10 and active == {cap:125748}
    else:
        assert active == {cap:comb(40, cap)}
    dim = len(arcs)+1
    count = sum(len(r) for _, _, r in rows)
    k = np.cumsum([0]+[len(r) for _, _, r in rows])
    conservation, gain = [], []
    for i, (t, b, end, j) in enumerate(arcs):
        conservation.extend([(t*(cap+1)+b, i, 1.), ((t+1)*(cap+1)+end, i, -1.)])
        col = rows[t][2][:, j]
        gain.extend([(k[t]+h, i, -col[h]) for h in np.flatnonzero(col)])
    gain.extend([(h, len(arcs), 1.) for h in range(count)])
    def matrix(cells, height):
        i, j, v = zip(*cells)
        return coo_matrix((v, (i, j)), shape=(height, dim)).tocsr()
    rhs = np.zeros((len(rows)+1)*(cap+1))
    rhs[0], rhs[-1] = 1., -1.
    lp = linprog(np.r_[np.zeros(dim-1), -1.], A_eq=matrix(conservation, len(rhs)),
                 b_eq=rhs, A_ub=matrix(gain, count), b_ub=np.zeros(count),
                 bounds=(0., 1.), method='highs')
    assert lp.success
    return -lp.fun, len(arcs), len(gain), count


def design(data, plans, prior, radius):
    menus = [x.index.to_numpy() for _, x in data.groupby('group_id', sort=False)]
    mass = [probs(data.loc[ix, prior].to_numpy()) for ix in menus]
    use = plans[(plans.scope == 'pooled') & (plans.ordering == 'forward') &
                (plans.budget == CAP) & (plans.prior == prior) & (plans.radius == radius)]
    use = use.set_index('policy').loc[POLICIES]
    assert list(use.cost) == [10, 10, 9]
    ids = {name:i for i, name in enumerate(data.pair_id)}
    targets = [{ids[name] for name in s.split()} for s in use.bought]
    union = set.union(*targets)
    full = [set(ix) for ix in menus if union.intersection(ix)]
    assert set().union(*full) == union and len(union) == 11
    binary = [b for b in full if len(b) == 2]
    triple, = [b for b in full if len(b) == 3]
    assert len(binary) == 4
    filler = next(int(ix[0]) for ix in menus if not set(ix).intersection(union))
    restricted = [targets[0], targets[1], targets[2] | {filler}]
    rows = scenarios(menus, mass, radius, targets)
    q, rho = solve_restricted(rows, restricted)
    rstar, arcs, _, constraints = full_flow(rows, CAP)
    panels = [(union-b) | {filler} for b in binary]+[union-{i} for i in sorted(triple)]
    pi = np.array([2.]*4+[1.]*3)/11.
    assert all(len(s) == CAP for s in panels+restricted)
    lower = (payoff(rows, panels)@pi).min()
    assert abs(lower-9./11.) < 1e-10 and abs(rstar-lower) < 1e-10
    # Independent finite upper bound on the active union. The four
    # binaries contribute one each. Every triple pair contributes 1/2.
    edges = [*binary, *map(set, combinations(sorted(triple), 2))]
    assert min(sum(x for s, x in zip(panels, pi) if e <= s) for e in edges) > 9./11.-1e-12
    bound = max(sum(w for e, w in zip(edges, [1.]*4+[.5]*3) if e <= set(s))
                for s in combinations(sorted(union), CAP))
    assert bound == 4.5
    # For exact outcomes the sum of singleton-high gains divided by
    # the appropriate constants may depend on p. Check the two cases.
    p3, = [p for ix, p in zip(menus, mass) if set(ix) == triple]
    assert np.allclose(p3, [.5, .5, 0.]) or np.allclose(p3, np.ones(3)/3.)
    return dict(prior=prior, radius=radius, menus=menus, mass=mass,
                targets=targets, restricted=restricted, q=q, rho=rho,
                panels=panels, pi=pi, rstar=rstar, arcs=arcs, constraints=constraints)


def run(archive, outcomes, out):
    frozen = archive/'frozen'
    lock = json.loads((frozen/'lock.json').read_text())
    for name in ['manifest', 'plans']:
        assert digest(frozen/(name+'.csv')) == lock[name]
    data = pd.read_csv(frozen/'manifest.csv', float_precision='round_trip')
    plans = pd.read_csv(frozen/'plans.csv', keep_default_na=False, float_precision='round_trip')
    assert len(data) == 40 and data.pair_id.is_unique
    assert data.source.nunique() == 6 and data.group_id.nunique() == 16
    # No outcomes or historical regrets are read above this design step.
    fits = [design(data, plans, p, e) for p in ('kernel', 'flat') for e in [0., .01, .05]]
    assert digest(outcomes) == YHASH
    y = pd.read_csv(outcomes).set_index('pair_id', verify_integrity=True).y.loc[data.pair_id].to_numpy()
    base = pd.read_csv(archive/'results/quarter.csv')
    src = data.groupby('source').group_id.nunique()
    summary, mix = [], []
    for fit in fits:
        p, e = fit['prior'], fit['radius']
        def score(panel):
            total = np.zeros(4)
            seen = np.where(np.isin(np.arange(len(y)), list(panel)), y, np.nan)
            for ix, v in zip(fit['menus'], fit['mass'], strict=True):
                w = 1./(len(src)*src[data.source[ix[0]]])
                choice, cert = protected(v, seen[ix], e)
                gap = y[ix].max()-y[ix]
                assert (v-choice)@gap >= cert-1.e-10
                total += w*np.array([v@gap, choice@gap, cert, choice@(gap <= 1e-7)])
            return total
        part = base[(base.scope == 'pooled') & (base.ordering == 'forward') &
                    (base.prior == p) & (base.radius == e)].set_index('policy')
        old = np.stack([score(x) for x in fit['targets']])
        np.testing.assert_allclose(old, part.loc[POLICIES, ['baseline','regret','guaranteed','hit']],
                                   atol=2e-12, rtol=0.)
        padded = np.stack([score(x) for x in fit['restricted']])
        np.testing.assert_allclose(old, padded, atol=2e-12, rtol=0.)
        for form, panels, q, rho in [('support', fit['restricted'], fit['q'], fit['rho']),
                                      ('all', fit['panels'], fit['pi'], fit['rstar'])]:
            values = np.stack([score(x) for x in panels])
            b, regret, cert, hit = q@values
            assert cert >= rho*old[:, 2].max()-1.e-10
            summary.append(dict(prior=p, radius=e, family=form, exact_cost=CAP,
                                rho=rho, baseline=b, regret=regret, gain=b-regret,
                                certificate=cert, hit=hit, gaussian_regret=old[0, 1],
                                exposure_regret=old[1, 1], completion_regret=old[2, 1],
                                gaussian_exposure_same=int(fit['targets'][0] == fit['targets'][1]),
                                flow_arcs=fit['arcs'], threshold_constraints=fit['constraints']))
            for j, (z, prob) in enumerate(zip(panels, q, strict=True)):
                mix.append(dict(prior=p, radius=e, family=form, component=j,
                                name=POLICIES[j] if form == 'support' else 'omit_binary' if j < 4 else 'omit_one_in_triple',
                                probability=prob, manifest_rows=' '.join(map(str, sorted(z)))))
    out.mkdir(parents=True, exist_ok=True)
    for name, values in [('formula_protection', summary), ('formula_laws', mix)]:
        pd.DataFrame(values).to_csv(out/(name+'.csv'), index=False, float_format='%.16g', lineterminator='\n')
    print(pd.DataFrame(summary).to_string(index=False))


if __name__ == '__main__':
    a = ArgumentParser()
    a.add_argument('--archive', type=Path, default=Path('results/value/formula'))
    a.add_argument('--outcomes', type=Path, required=True)
    a.add_argument('--out', type=Path, required=True)
    args = a.parse_args()
    run(args.archive, args.outcomes, args.out)
