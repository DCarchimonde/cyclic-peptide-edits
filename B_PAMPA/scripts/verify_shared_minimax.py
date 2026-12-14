"""Verify serialized one-draw rules and lower witnesses with NumPy alone.

No optimization, label access, chemistry software or external data files.
Run with --out results/shared_minimax from the B_PAMPA directory.
"""
from argparse import ArgumentParser
from itertools import product
from pathlib import Path
import csv
import json
import numpy as np


def close(a, b):
    np.testing.assert_allclose(a, b, rtol=0., atol=2e-10)


def run(folder):
    def read(name):
        with (folder/(name+'.csv')).open(newline='') as f:
            return list(csv.DictReader(f))
    blob = json.loads((folder/'geometry.json').read_text())
    k = np.array(blob['gram'])
    close(k, k.T)
    vals, vec = np.linalg.eigh(k)
    assert vals.min() >= -1e-11
    feature = vec*np.sqrt(np.maximum(0., vals))
    checks = []
    records, witnesses = read('rules'), read('witnesses')
    for line in read('bounds'):
        study, split = line['study'], line['split']
        prefix = study+'_'+split+'_'
        def select(table):
            return [row for row in table if row['study'] == study and row['split'] == split]
        rows, cert = select(records), select(witnesses)
        sizes, weights, pairs, ix = (np.array(blob[prefix+name]) for name in ('sizes', 'weights', 'pairs', 'ix'))
        n, m = len(pairs), len(ix)
        assert n == int(line['references']) and m == sum(sizes)
        assert not np.intersect1d(ix, pairs).size and len(rows) == m*n
        def field(key):
            return np.array([float(row[key]) for row in rows]).reshape(m, n)
        p = field('center')[:, 0]
        q = field('draw')[0]
        slopes = field('slope')
        cap = float(line['cap'])
        close(field('cap'), cap)
        close(field('center'), np.repeat(p[:, None], n, axis=1))
        close(field('draw'), np.tile(q, (m, 1)))
        close(q.sum(), 1.)
        assert min(q) >= 0. and min(p) >= 0.
        assert (p[:, None] - abs(slopes)*cap).min() > -1e-11
        groups = np.split(np.arange(m), np.cumsum(sizes)[:-1])
        for ids, weight in zip(groups, weights, strict=True):
            close(p[ids].sum(), weight)
            close(slopes[ids].sum(axis=0), 0.)
        choices = np.array(list(product(*groups)))
        assert len(choices) == int(line['actions'])
        vertices = np.zeros((len(choices), m))
        vertices[np.arange(len(choices))[:, None], choices] = weights
        active = np.array([int(row['action']) for row in cert])
        lam = np.array([float(row['weight']) for row in cert])
        close(lam.sum(), 1.)
        assert min(lam) >= 0.
        close(lam@vertices[active], p)
        phi = np.pad(feature[ix], ((0, 0), (0, n)))
        a, b = pairs.T
        v = np.c_[feature[a]-feature[b], .5*np.eye(n)]
        scale = np.linalg.norm(v, axis=1)
        close(field('scale'), np.tile(scale, (m, 1)))
        v /= scale[:, None]
        basis, singular, trans = np.linalg.svd(v, full_matrices=False)
        assert min(singular) > 1.e-12
        res = phi - (phi@trans.T)@trans
        w = ((phi@trans.T)/singular)@basis.T
        u = vertices-p
        dist = np.linalg.norm(u@res, axis=1)
        lower = np.sqrt(lam@(dist[active]**2))
        r = dist.max()
        lift = slopes*q
        d = (abs(lift[p > 0.])/p[p > 0., None]).max(axis=0).sum()
        close(cap, min(1., 1./d) if d else 1.)
        close(d, float(line['D']))
        aux = res.T@lift
        e = r*w - res@aux
        kval = singular.max()*np.linalg.norm(aux, ord=2)/r
        close(kval, float(line['K']))
        if cap == 1.:
            invg = (basis/singular**2)@basis.T
            j = r*r*invg + r*(lift.T@w+w.T@lift) - aux.T@aux
            chol = np.linalg.cholesky(j)
            mass = np.linalg.norm(np.linalg.solve(chol, e.T@u.T), axis=0)
            upper = (r*r+(dist**2+mass**2).max())/(2*r)
        else:
            assert kval*d <= 4.*(np.sqrt(2.)-1.)
            upper = r+2.*np.linalg.norm(u@e@v, axis=1).max()/r
        close([lower, r, upper], [float(line[k]) for k in ('lower', 'radius', 'upper')])
        close(lower, upper)
        checks.append(abs(upper-lower))
    assert len(checks) == 12
    print(json.dumps(dict(verified=len(checks), max_abs_gap=max(checks), tolerance=2e-10)))


if __name__ == '__main__':
    parser = ArgumentParser()
    parser.add_argument('--out', type=Path, required=True)
    run(parser.parse_args().out)
