"""Lock an outcome-free purchase plan. Reconstruct it and score against a fixed prior."""
import argparse
import csv
import hashlib
import io
import json
import math
from pathlib import Path
import re

import numpy as np
from threadpoolctl import threadpool_limits

import direct_guarantee as policy
import budget_joint as b


FIELDS = ['menu_id', 'option_id', 'product_id', 'weight', 'prior']
LIMIT = 12  # exponential search per connected component, independent of budget


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def encode(obj):
    return (json.dumps(obj, sort_keys=True, indent=2, allow_nan=False) + '\n').encode()


def records(data, header):
    reader = csv.reader(io.StringIO(data.decode('utf-8'), newline=''), strict=True)
    require(next(reader, None) == header, 'expected only ' + ','.join(header))
    for i, row in enumerate(reader, 2):
        require(len(row) == len(header) and all(v and v == v.strip() for v in row),
                f'empty, extra or untrimmed field in row {i}')
        yield row


def numeric(v):
    require(re.fullmatch(r'[+-]?(?:[0-9]+\.?[0-9]*|\.[0-9]+)(?:[eE][+-]?[0-9]+)?', v),
            'expected a decimal number')
    x = float(v)
    require(math.isfinite(x), 'nonfinite number')
    return x


def inventory(data):
    rows = []
    groups = {}
    for menu, option, product, w, prior in sorted(records(data, FIELDS)):
        for key in (menu, option, product):
            require(re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]*', key), 'invalid identifier')
        groups.setdefault(menu, []).append(len(rows))
        rows.append((menu, option, product, numeric(w), numeric(prior)))
    require(rows, 'empty inventory')
    menus, weights, pools = [], [], []
    for ids in groups.values():
        _, options, products, w, mu = zip(*(rows[i] for i in ids))
        require(len(set(options)) == len(set(products)) == len(ids) >= 2,
                'each menu needs at least two distinct options and distinct products')
        require(len(set(w)) == 1 and w[0] > 0, 'inconsistent or nonpositive menu weight')
        require(abs(math.fsum(mu)) <= 1e-9, 'center the prior scores within each menu')
        menus.append(np.array(ids))
        weights.append(w[0])
        merged = set(products)
        for pool in pools.copy():
            if pool & merged:
                merged.update(pool)
                pools.remove(pool)
        require(len(merged) <= LIMIT, f'connected component exceeds {LIMIT} products')
        pools.append(merged)
    require(abs(math.fsum(weights) - 1) <= 1e-10, 'distinct menu weights must sum to one')
    return rows, menus, weights


def allocate(data, budget, price, radius, pair_sd):
    """No read or evaluation fields are accepted in this function."""
    require(type(price) is int and price > 0 and type(budget) is int and budget >= 0
            and budget // price <= 16, 'use positive integer price and a cap of 0 to 16 reads')
    require(math.isfinite(radius) and radius >= 0 and math.isfinite(pair_sd) and pair_sd > 0,
            'use a finite nonnegative radius and finite positive pair SD')
    rows, menus, weights = inventory(data)
    products = [r[2] for r in rows]
    mu = np.array([r[4] for r in rows])
    parts = b.components(menus, weights, products)
    # Same product, same variance. Distinct products have unit contrast variance.
    C = 0.5 * np.equal.outer(products, products)
    tables, mapping = policy.design(parts, C, mu, pair_sd, radius)
    utility, (spend, _, ids), _ = b.choose(tables['safe'], budget, price)
    bought = sorted(products[i] for i in ids)
    require(len(bought) == len(set(bought)) and spend == price * len(bought) <= budget,
            'invalid purchase count')
    lock = dict(version=1, direction='higher', rule='safe', menu_sha256=digest(data),
                code_sha256={p.name: digest(p.read_bytes()) for p in map(
                    Path, (__file__, policy.__file__, b.__file__))},
                settings=dict(budget=budget, price=price, radius=radius, pair_sd=pair_sd),
                purchased=bought, spend=spend, planning_utility=float(utility))
    return lock, rows, mapping


def values(data, field, expected):
    observed = {}
    for key, v in records(data, ['product_id', field]):
        require(key not in observed, f'duplicate {field} for {key}')
        observed[key] = numeric(v)
    require(set(observed) == set(expected), f'missing or extra {field} products')
    return observed


def score(menus, lock, sha256, reads, outcomes):
    """Validate the sealed plan. Freeze all decisions before opening the evaluation file."""
    raw = lock.read_bytes()
    require(digest(raw) == sha256, 'lock digest differs from the retained digest')
    sealed = json.loads(raw)
    require(isinstance(sealed, dict) and isinstance(sealed.get('settings'), dict),
            'invalid lock schema')
    rebuilt, rows, mapping = allocate(menus.read_bytes(), **sealed['settings'])
    require(raw == encode(rebuilt), 'plan, inventory or implementation changed')
    e = rebuilt['settings']['radius']
    data = reads.read_bytes()
    paid = values(data, 'read', rebuilt['purchased'])
    decisions = []
    for m, _, weight, p in mapping:
        ids = [rows[i][2] for i in m]
        x = np.array([paid.get(key, np.nan) for key in ids])
        q, gain = policy.protected(p, x, e)
        decisions.append(dict(menu_id=rows[m[0]][0], weight=float(weight), products=ids,
                              options=[rows[i][1] for i in m], prior=p.tolist(),
                              protected=q.tolist(), conditional_bound=float(gain)))
    frozen = digest(encode(decisions))

    evaluation = outcomes.read_bytes()
    truth = values(evaluation, 'outcome', [row[2] for row in rows])
    misses = sorted(k for k, v in paid.items() if not v - e <= truth[k] <= v + e)
    metrics = {}
    for d in decisions:
        y = np.array([truth[key] for key in d['products']])
        for name in ('prior', 'protected'):
            d[name + '_regret'] = float((y.max() - y) @ d[name])
            d[name + '_hit'] = float((y >= y.max() - b.TOL) @ d[name])
        d['gain'] = d['prior_regret'] - d['protected_regret']
        d['covered'] = set(misses).isdisjoint(d['products'])
        if d['covered']:
            require(d['gain'] + 1e-10 >= d['conditional_bound'], 'bound verification failed')
    for key in ['prior_regret', 'protected_regret', 'gain', 'conditional_bound',
                'prior_hit', 'protected_hit']:
        metrics[key] = math.fsum(d['weight'] * d[key] for d in decisions)
    return dict(lock_sha256=sha256, read_sha256=digest(data), outcome_sha256=digest(evaluation),
                decision_sha256=frozen, spend=rebuilt['spend'], paid_count=len(paid),
                outside_radius=misses, bound_applies=not misses, metrics=metrics, menus=decisions)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest='command', required=True)
    plan = commands.add_parser('plan')
    plan.add_argument('--budget', type=int, required=True)
    plan.add_argument('--price', type=int, default=1)
    plan.add_argument('--pair-sd', type=float, required=True)
    plan.add_argument('--radius', type=float, required=True)
    audit = commands.add_parser('score')
    audit.add_argument('--sha256', required=True)
    for name in ('lock', 'reads', 'outcomes'):
        audit.add_argument('--' + name, type=Path, required=True)
    for sub in (plan, audit):
        sub.add_argument('--menus', type=Path, required=True)
        sub.add_argument('--out', type=Path, required=True)
    args = parser.parse_args(argv)
    try:
        require(__debug__, 'run without -O')
        with threadpool_limits(1), np.errstate(over='raise', invalid='raise'):
            if args.command == 'plan':
                result, _, _ = allocate(args.menus.read_bytes(), args.budget, args.price,
                                        args.radius, args.pair_sd)
            else:
                result = score(args.menus, args.lock, args.sha256, args.reads, args.outcomes)
            payload = encode(result)
        args.out.parent.mkdir(exist_ok=True, parents=True)
        with args.out.open('xb') as f:
            f.write(payload)
        print(digest(payload))
    except (OSError, ValueError, TypeError, ArithmeticError, AssertionError, csv.Error) as exc:
        parser.error(str(exc) or 'validation failed')


if __name__ == '__main__':
    main()
