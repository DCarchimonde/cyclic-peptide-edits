"""Retain the one-reference optimum under a pointwise relative regret cap.

Use only the ten calendar geometries in randomized_contrast. All sign cones are
independently projected by NNLS. For each cap, solve the full primal LP, check
a dual lower bound, and compare with the deterministic-acquisition formula.
"""
from argparse import ArgumentParser
from itertools import product
import json
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import rdBase
from scipy.optimize import linprog, nnls
from threadpoolctl import threadpool_limits

import multicentre_lock as L
import randomized_contrast as rc


SCALE = 1e6  # Optimize gain over 1/2 and signed masses in millionths.
GRID = (0., 1e-9, 1e-6, 1e-5, 1e-4, 1e-3, 1e-2, .1, 1.)
RETENTION = 1e-12  # Allowed absolute increase in normalized risk.
TOL = 1e-10


def linear(c, a, rhs):
    res = linprog(c, A_ub=a, b_ub=rhs, method='highs-ds', options=rc.TOL)
    if not res.success:
        raise ArithmeticError(res.message)
    return res.x, np.maximum(-res.ineqlin.marginals, 0.)


class Orthants:
    """Rows for signed weights b are r_s*(1-s@b), r_s = cone radius / 2."""
    def __init__(self, gram, cross):
        self.n = n = len(cross)
        chol = np.linalg.cholesky(np.block([[gram, cross[:, None]],
                                            [cross[None, :], np.ones((1, 1))]]))
        v, a = chol[:-1], chol[-1]
        self.sign = s = np.array(list(product((-1., 1.), repeat=n)))
        self.r = r = np.array([nnls(-(row[:, None]*v).T, a)[1] for row in s])/2
        assert abs(r.max()-.5) < 1e-13 and r.min() > 0.
        self.A = np.column_stack((-r[:, None]*s, r[:, None]*s))
        self.B = np.vstack((np.column_stack((self.A, np.ones(len(r)))),
                            np.r_[np.ones(2*n), 0.]))
        self.rhs = (.5-r)*SCALE

    def value(self, eta):
        """Return feasible risk, dual bound and signed weights at a fixed cap."""
        assert 0. <= eta <= 1.
        n, r, s = self.n, self.r, self.sign
        x, w = linear(np.r_[np.zeros(2*n), -1.], self.B, np.r_[self.rhs, SCALE*eta])
        b = (x[:n]-x[n:2*n])/SCALE
        mass = abs(b).sum()
        if mass > eta:
            b *= eta/mass
        w = w[:-1]/w[:-1].sum()
        lo = w@r - eta*abs((w*r)@s).max()
        hi = max(r*(1.-s@b))
        assert abs(hi-lo) < TOL and abs(b).sum() <= eta+1e-14
        return hi, lo, b, w

    def least_cap(self, target):
        """Minimum 1-norm for risk <= target, and an independent dual bound."""
        n, r, s = self.n, self.r, self.sign
        x, w = linear(np.ones(2*n), self.A, (target-r)*SCALE)
        b = (x[:n]-x[n:])/SCALE
        w /= max(1., abs((w*r)@s).max())
        hi, lo = abs(b).sum(), w@(r-target)
        assert abs(hi-lo) < TOL and max(r*(1.-s@b)) <= target+1e-14 and hi <= 1.
        return hi, lo, b


def instances():
    data = rc.calendar_data()
    k = L.base.design_matrix(data)
    assert L.base.RIDGE == .25
    years = data.source.str[:4].astype(int)
    starts = years.groupby(data.cluster).transform('min')
    for end, count in [(2020, 9), (2021, 10), (2023, 14)]:
        pool, query = data[years <= end], data[starts > end]
        assert not any(L.separation(pool, query).values())
        pairs = np.stack([ix for ix in L.menus(pool) if len(ix)==2])
        assert len(pairs) == count
        l, r = pairs.T
        c = k[:, l] - k[:, r]
        g = c[l] - c[r] + L.base.RIDGE*np.eye(len(l))
        for i, j in L.menus(query):
            norm = np.sqrt(k[i, i]+k[j, j]-2*k[i, j])
            h = (c[i]-c[j])/norm
            key = dict(end=end, source=data.source[i], menu=data.group_id[i])
            yield key, g, h


def run(out):
    out.mkdir(exist_ok=True, parents=True)
    details, curve, weights, dual = [], [], [], []
    for key, g, h in instances():
        _, original, _ = rc.solve(g, h)
        model = Orthants(g, h)
        hi, lo, _, _ = model.value(1.)
        assert max(hi-original['lower'], original['upper']-lo) < 2e-9
        d = np.sqrt(1.-h*h/np.diag(g))
        det = min(d/(1.+d))
        assert abs(det-original['deterministic']) < 1e-13 and hi < det
        # Bracket the least cap that achieves V(1)+RETENTION, propagating
        # the small numerical uncertainty in the unrestricted optimum.
        eta, _, b0 = model.least_cap(min(hi, lo)+RETENTION)
        _, eta_lo, _ = model.least_cap(max(hi, lo)+RETENTION)
        assert abs(eta-eta_lo) < TOL
        # The uniform lower bound meets V(1) at eta = 1-2*V(1).
        knee = 1.-2*hi
        u0, l0, _, w0 = model.value(knee)
        # If a third supporting line is needed, take its dual at the knee.
        # Verify its two intersections by direct solves. Convexity then
        # propagates the primal-dual check to the full interval [0,1].
        if l0-hi > 1e-13:
            intercept = w0@model.r
            decay = abs((w0*model.r)@model.sign).max()
            left = (.5-intercept)/(.5-decay)
            right = (intercept-lo)/decay
            assert 0. < left < knee < right < 1.
            dual.extend(dict(**key, orthant=''.join('+' if z>0 else '-' for z in row),
                             mass=w) for row, w in zip(model.sign, w0) if w > 0.)
        else:
            intercept, decay = lo, 0.
            left = right = 1.-2*lo
        group = []
        grid = sorted(set(GRID + (knee/2, knee, (eta+knee)/2, eta, 2*eta, left, right)))
        for e in grid:
            u, l, policy, _ = model.value(e)
            envelope = max((1.-e)/2, lo, intercept-decay*e)
            assert abs(u-envelope) < 1e-12
            fixed = max((1.-e)/2, det)
            p = np.minimum(1./(1.+d), (1.+e)/2)
            direct = min(np.maximum(1.-p, p*d))
            assert abs(direct-fixed) < 1e-14 and u <= fixed+TOL
            assert l >= max((1.-e)/2, lo)-TOL
            group.append(dict(**key, eta=e, lower=l, upper=u, gap=abs(u-l),
                              mass=abs(policy).sum(), deterministic=fixed,
                              saving_relative_to_fixed=(fixed-u)/fixed,
                              simple=max((1.-e)/2, hi), envelope=envelope,
                              excess_lower=l-max((1.-e)/2, hi)))
        curve.extend(group)
        error_bound = max(abs(r['upper']-r['envelope']) for r in group)
        details.append(dict(**key, references=len(h), unrestricted_lower=lo,
                            unrestricted_upper=hi, deterministic=det,
                            reduction=det-hi, saving_relative_to_fixed=(det-hi)/det,
                            saving_relative_to_uniform=1.-2*hi,
                            minimum_eta_lower=eta_lo, minimum_eta_upper=eta,
                            cap_saved_vs_one=1.-eta, simple_knee=knee,
                            eta_excess=eta-knee,
                            max_excess_lower=l0-hi, max_excess_upper=u0-lo,
                            left_break=left, right_break=right,
                            extra_intercept=intercept, extra_decay=decay,
                            all_eta_envelope_gap=error_bound,
                            original_face_upper=original['upper']))
        weights.extend(dict(**key, slot=j, signed_mass=z) for j, z in enumerate(b0))
        print(key, 'eta', eta, 'excess', eta-knee, 'gap', hi-lo, flush=True)
    for name, rows in [('caps', details), ('curve', curve), ('least_cap_design', weights), ('extra_line_dual', dual)]:
        pd.DataFrame(rows).to_csv(out/(name+'.csv'), index=False, float_format='%.17g', lineterminator='\n')
    assert len(details)==10
    report = dict(problems=len(details), distinct_menus=len({r['menu'] for r in details}),
                  orthants=sum(2**r['references'] for r in details),
                  cap_checks=len(curve), grid=GRID, retention_tolerance=RETENTION,
                  max_risk_gap=max(r['gap'] for r in curve),
                  max_cap_gap=max(abs(r['minimum_eta_upper']-r['minimum_eta_lower']) for r in details),
                  max_original_delta=max(abs(r['unrestricted_upper']-r['original_face_upper']) for r in details),
                  max_excess_lower=max(r['max_excess_lower'] for r in details),
                  max_all_eta_envelope_gap=max(r['all_eta_envelope_gap'] for r in details),
                  three_pieces=int(sum(r['left_break'] < r['right_break'] for r in details)),
                  outcomes_used=False, ridge=.25, kernel='original', rdkit=rdBase.rdkitVersion)
    (out/'checks.json').write_text(json.dumps(report, indent=2)+'\n')
    print(json.dumps(report, indent=2))


if __name__ == '__main__':
    parser = ArgumentParser()
    parser.add_argument('--out', type=Path, required=True)
    with threadpool_limits(limits=1), rdBase.BlockLogs():
        run(parser.parse_args().out)
