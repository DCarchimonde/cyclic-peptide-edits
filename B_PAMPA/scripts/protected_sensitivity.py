"""Post hoc sensitivity of fixed eight-team purchase lists. No allocation is fitted."""
from argparse import ArgumentParser
from pathlib import Path
import json

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

from direct_guarantee import b, protected

ARCHIVE = b.ROOT / 'results'
VALUE = ARCHIVE / 'value'
NUMERIC = ARCHIVE / 'closure' / 'sensitivity' / 'centered.csv'
POL = ('safe', 'complete', 'exposure')
CAP = list(range(2, 17, 2))
EPS = 1e-11


def save(rows, out, name):
    pd.DataFrame(rows).to_csv(out / (name + '.csv'), index=False, float_format='%.17g' if name == 'centered' else '%.15g')


def load(numeric):
    cells = pd.read_csv(VALUE / 'protected' / 'cells.csv', keep_default_na=False)
    cells = cells.query("arm=='external' and prior=='NH' and price=='1' and radius==0")
    teams = sorted(cells.team.unique())
    assert len(teams) == 8 and len(cells) == 192
    assert not cells.duplicated(['team', 'budget', 'policy']).any()
    f = pd.read_csv(ARCHIVE / 'multicentre' / 'lock' / 'inventory.csv', dtype=str)
    f = f[(f.role == 'eligible') & f.cluster.isin(teams)].reset_index(drop=True)
    if numeric is None:
        # Optional source check uses only the repository's numerical value readers.
        from source_sensitivity import precision, S
        y = S.observed(f)
        tick = pd.Series(np.rint(100 * y).astype(int))
        np.testing.assert_allclose(tick / 100, y, rtol=0, atol=EPS)
        val = pd.DataFrame(dict(pair_id=f.pair_id, ticks=tick-tick.groupby(f.source).transform('first'),
                                precision_shift=precision(f, y)-y))
    else:
        val = pd.read_csv(numeric, float_precision='round_trip')
    assert val.pair_id.tolist() == f.pair_id.tolist()
    prior = pd.read_csv(VALUE / 'prior' / 'predictions.csv').set_index('pair_id')
    f['mu'] = prior.loc[f.pair_id, 'prior'].to_numpy()
    f['product'] = f.groupby(['source', 'variant']).ngroup()
    sd = pd.read_csv(VALUE / 'robust' / 'witness.csv', dtype={'variant': str})
    assert len(f) == 52 and f.group_id.nunique() == 23 and f['product'].nunique() == 46
    f = f.merge(sd[['source', 'variant', 'sd_scale']], on=['source', 'variant'], how='left',
                validate='many_to_one').merge(val, on='pair_id', validate='one_to_one')
    keys = ['ticks', 'precision_shift', 'sd_scale']
    assert not f[keys].isna().any().any() and (f.groupby('product')[keys].nunique() == 1).all().all()
    f['team'] = f.cluster.map(teams.index)
    assert f.groupby('product').team.nunique().max() == 1
    return f, cells, teams, val


def archive(f, cells, teams):
    # Per positive gap k, collect probability shifts by policy, team, cap and product.
    xy = f.drop_duplicates('product').sort_values('product')
    x, shift, sd = (xy[c].to_numpy() for c in ['ticks', 'precision_shift', 'sd_scale'])
    assert np.count_nonzero(sd) == 6 and np.count_nonzero(shift) == 11
    dims = (3, 8, 8)
    events = {}
    scenarios = {
        'precision': (x/100, x/100+shift, np.abs(shift)),
        'thorpe_sd': (x/100, x/100, sd),
        'all_max_precision': (x/100, x/100, np.full_like(sd, np.abs(shift).max())),
    }
    point = {s: np.zeros((*dims, len(x))) for s in scenarios}
    obs = np.zeros(dims)
    tests = []
    maxerr = 0.
    for row in cells.itertuples():
        key = (POL.index(row.policy), teams.index(row.team), CAP.index(row.budget))
        q = f[f.team == key[1]]
        bought = q.loc[q.pair_id.isin(row.bought.split()), 'product'].to_numpy()
        assert len(set(bought)) == row.read_count == row.spend == len(row.bought.split()) <= row.budget
        baseline = regret = hit = 0.
        changed = 0
        for _, menu in q.groupby('group_id', sort=False):
            bone, src = menu.iloc[0][['backbone', 'source']]
            a = q[q.source == src]
            w = 1 / (q.source.nunique() * a.backbone.nunique() *
                     a[a.backbone == bone].group_id.nunique())
            p = b.probs(menu.mu.to_numpy())
            ids = menu['product'].to_numpy()
            assert len(set(ids)) == len(ids)
            mask = np.isin(ids, bought)
            t = x[ids]
            read = np.where(mask, t, np.nan)
            final, _ = protected(p, read, 0.)
            loss = (max(t) - t) / 100
            baseline += w * (loss @ p)
            regret += w * (loss @ final)
            hit += w * ((loss <= b.TOL) @ final)
            changed += int(np.max(abs(p - final)) > EPS)
            if mask.sum() < 2:
                continue
            tests.append((key, w, p, ids, read))
            j = np.nanargmax(read)
            for i in np.where(mask & (p > 0) & (t < t[j]))[0]:
                k = int(t[j]-t[i])
                if k not in events:
                    events[k] = np.zeros((*dims, len(x))), np.zeros(dims)
                vector, weight = events[k]
                vector[key][ids[j]] += w*p[i]
                vector[key][ids[i]] -= w*p[i]
                weight[key] += w*p[i]
            for s, (values, _, widths) in scenarios.items():
                out, _ = protected(p, np.where(mask, values[ids], np.nan), widths[ids])
                point[s][key][ids] += w * (out-p)
        obs[key] = row.guaranteed
        check = [baseline, regret, hit, changed, baseline-regret]
        want = [row.baseline, row.regret, row.hit, row.changed, row.guaranteed]
        maxerr = max(maxerr, max(abs(np.subtract(check, want))))
    assert maxerr < EPS
    qual = dict(cells=len(cells), menus=f.group_id.nunique(), teams=8, slots=len(f), products=len(x),
                max_archive_difference=maxerr, precision_products=11, max_precision_shift=max(abs(shift)),
                thorpe_products=6)
    return x / 100, events, obs, tests, point, scenarios, qual


def linear(events, edge):
    # edge is twice the read half-width, in ticks. Equality keeps the prior mass.
    return tuple(sum((v[j] for k, v in events.items() if k > edge),
                     np.zeros_like(next(iter(events.values()))[j])) for j in range(2))


def verify(events, tests, x, obs):
    nominal = linear(events, 0)[0] @ x
    np.testing.assert_allclose(nominal, obs, rtol=0, atol=EPS)
    checks = 0
    for k in (0, *sorted(events)):
        vec, mass = linear(events, k)
        for edge in (k, k + .25):
            direct = np.zeros_like(vec)
            gain = np.zeros_like(mass)
            for key, w, p, ids, read in tests:
                out, cert = protected(p, read, edge/2)
                direct[key][ids] += w*(out-p)
                gain[key] += w*cert/100
            np.testing.assert_allclose(direct, vec, rtol=0, atol=EPS)
            np.testing.assert_allclose(gain, vec@x - mass*edge/100, rtol=0, atol=EPS)
            checks += 1
    return checks


def average(v):
    return v.mean(axis=(1, 2))


def extremes(c, x, width):
    center = c @ x
    slope = abs(c).sum()
    lo = center - abs(c) @ np.broadcast_to(width, x.shape)
    hi = 2*center - lo
    # Both extremizers are single shared outcome vectors, including duplicate slots.
    assert abs(c @ (x - np.sign(c)*width) - lo) < EPS
    assert abs(c @ (x + np.sign(c)*width) - hi) < EPS
    return center, slope, lo, hi


def comparisons(v):
    for i, name in enumerate(POL):
        yield name, v[i]
    for j in (1, 2):
        yield 'safe_minus_' + POL[j], v[0]-v[j]


def profile(events, x, knots):
    output, peer = [], []
    for k, stop in zip(knots, [*knots[1:], np.inf]):
        vec, mass = linear(events, k)
        r = k/200
        mean = average(vec)
        for name, c in comparisons(mean):
            center, slope, lo, hi = extremes(c, x, r)
            if name in POL:
                j = POL.index(name)
                tv = vec[j].mean(axis=1)
                bv = vec[j].mean(axis=0)
                teams = tv@x - r*abs(tv).sum(axis=1)
                caps = bv@x - r*abs(bv).sum(axis=1)
                leave = (8*c-tv)/7
                minleave = (leave@x - r*abs(leave).sum(axis=1)).min()
                local_slope = 2*average(mass)[j]
                assert lo+EPS >= center-r*local_slope >= -EPS
                assert abs(teams.mean()-lo) < EPS
                output.append(dict(policy=name, left=r, right=stop/200, center=center,
                    loss_slope=slope, lower=lo, upper=hi, cell_slope=local_slope,
                    cell_bound=center-r*local_slope, positive_teams=sum(teams>EPS),
                    positive_caps=sum(caps>EPS), min_cap_lower=min(caps), min_leave_team_lower=minleave))
            else:
                root = abs(center)/slope if slope>EPS else None
                # Width at which the fixed decisions of this segment could first tie.
                u = vec[0] - vec[POL.index(name.split('_minus_')[1])]
                team = u.mean(axis=1)
                different = np.flatnonzero(abs(team).sum(axis=1) > EPS)
                cap = u.mean(axis=0)
                leave = (8*c-team)/7
                peer.append(dict(contrast=name, left=r, right=stop/200, center=center,
                    loss_slope=slope, lower=lo, upper=hi,
                    different_teams=' '.join('T'+str(i+1) for i in different),
                    min_leave_team_lower=(leave@x-r*abs(leave).sum(axis=1)).min(),
                    caps_positive=sum(cap@x-r*abs(cap).sum(axis=1)>EPS),
                    caps_negative=sum(cap@x+r*abs(cap).sum(axis=1)<-EPS),
                    root_inside=root if root is not None and r<=root<stop/200 else None))
    return output, peer


def thresholds(events, x, knots):
    # Guaranteed per-menu gains form a continuous sum of positive-part lines.
    vectors, weights = zip(*(linear(events, k) for k in knots))
    output = []
    for name, axis in [('mean', None), ('team', 1), ('cap', 2)]:
        for k in range(1 if axis is None else 8):
            def agg(v):
                return average(v) if axis is None else np.take(v, k, axis=axis).mean(axis=1)
            base = agg(vectors[0])
            target = base @ x
            norm = abs(base).sum(axis=-1)
            heights = np.array([agg(v)@x - (z/100)*agg(w)
                                for z, v, w in zip(knots, vectors, weights)])
            assert (np.diff(heights, axis=0) <= EPS).all() and abs(heights[-1]).max() < EPS
            for j, pol in enumerate(POL):
                half = cutoff = fixed = None
                if target[j] > EPS:
                    fixed = target[j]/norm[j]
                    i = np.where(heights[:, j] > EPS)[0][-1]
                    cutoff = knots[i+1]/200
                    h = np.where(heights[:, j] > target[j]/2)[0][-1]
                    half = (knots[h] + (knots[h+1]-knots[h]) *
                            (heights[h,j]-target[j]/2)/(heights[h,j]-heights[h+1,j]))/200
                    assert 0 < half < cutoff and fixed <= cutoff + EPS
                label = 'all' if axis is None else (f'T{k+1}' if axis==1 else CAP[k])
                output.append(dict(group=name, unit=label, policy=pol, center_gain=target[j],
                    fixed_zero=fixed, adaptive_half=half, adaptive_zero=cutoff))
    return output


def main(out, numeric):
    f, cells, teams, val = load(numeric)
    x, events, obs, tests, point, scenarios, check = archive(f, cells, teams)
    knots = [0, *sorted(events)]
    check['positive_gap_count'] = len(events)
    check['verified_profile_positions'] = verify(events, tests, x, obs)
    curve, peer = profile(events, x, knots)
    groups = thresholds(events, x, knots)
    old = average(linear(events, 0)[0])
    audit = []
    for s, (seen, target, width) in scenarios.items():
        base = dict(comparisons(old))
        for name, c in comparisons(average(point[s])):
            center, slope, low, high = extremes(c, seen, width)
            assert low-EPS <= c@target <= high+EPS
            if name in POL:
                assert low >= -EPS
            _, _, lower, upper = extremes(base[name], seen, width)
            audit.append(dict(scenario=s, policy=name, nominal_fixed=base[name]@seen,
                fixed_lower=lower, fixed_upper=upper,
                adjusted_fixed=base[name]@target, nominal_protected=center,
                adjusted_protected=c@target, lower=low, upper=high))
    check['max_shared_correction_at_knots'] = max(a['lower']-a['cell_bound'] for a in curve)
    check['sup_shared_correction'] = max((a['cell_slope']-a['loss_slope'])*a['right']
                                         for a in curve if np.isfinite(a['right']))
    out.mkdir(exist_ok=True, parents=True)
    for name, rows in [('centered', val), ('profile', curve), ('paired', peer),
                       ('thresholds', groups), ('source_checks', audit)]:
        save(rows, out, name)
    (out/'checks.json').write_text(json.dumps(check, indent=2)+'\n')
    print(json.dumps(check, indent=2))


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, required=True)
    g = parser.add_mutually_exclusive_group()
    g.add_argument('--numeric', type=Path, default=NUMERIC)
    g.add_argument('--from-archive', action='store_true')
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    with threadpool_limits(1):
        main(args.out, None if args.from_archive else args.numeric)
