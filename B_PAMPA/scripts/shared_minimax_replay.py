"""Retrospective scoring only. Load stored policies without re-optimizing.

Radius choices are declared constants. The minimum compatible norm uses
query labels solely to diagnose model violations after evaluation.
"""
from pathlib import Path
from argparse import ArgumentParser
import numpy as np
import pandas as pd
from rdkit import rdBase
from threadpoolctl import threadpool_limits
import multicentre_score as S
import multicentre_lock as L
from randomized_contrast import calendar_data
from recovered_query import recover
from shared_minimax import cases, pack, menu_geometry

RADII = [.125, .25, .5, 1., 2., 4., 8., 16.]


def block_scores(gram, ix, pairs, f, truth):
    left, right = pairs.T
    c = gram[:, left] - gram[:, right]
    g = c[left] - c[right] + .25*np.eye(len(left))
    h = gram[np.ix_(ix, ix)]
    dif = truth[left]-truth[right]
    pred = c[ix]*(dif/np.diag(g))
    m = np.block([[g, c[ix].T@f.T], [f@c[ix], f@h@f.T]])
    obs = np.r_[dif, f@truth[ix]]
    np.linalg.cholesky(m)
    norm = np.sqrt(obs@np.linalg.solve(m, obs))
    bank = np.sqrt(dif@np.linalg.solve(g, dif))
    return dif, pred, norm, bank


def run(folder):
    rules = pd.read_csv(folder/'rules.csv', dtype={'split':str}, float_precision='round_trip')
    bounds = pd.read_csv(folder/'bounds.csv', dtype={'split':str}, float_precision='round_trip')
    data = calendar_data()
    ordinary = data[data.source != '2021_Golosov']
    new, labels, _ = recover()
    np.testing.assert_array_equal(new.pair_id, data.pair_id.iloc[len(ordinary):])
    truth = np.r_[S.observed(ordinary), labels]
    gram = L.base.design_matrix(data)
    panels = pd.read_csv(L.DIR/'reviewed/panels.csv').query("arm=='external' and cost==2")
    result = []
    for study, split, ref, q in cases(data):
        r = rules[(rules.study == study) & (rules.split == split)]
        info, = list(bounds[(bounds.study == study) & (bounds.split == split)].itertuples())
        pairs, ix, sizes, weights = pack(ref, q)
        _, f, _, groups = menu_geometry(sizes, weights)
        dif, pred, norm, bank = block_scores(gram, ix, pairs, f, truth)
        n, m = len(pairs), len(ix)
        np.testing.assert_array_equal(r.option, np.repeat(data.pair_id.values[ix], n))
        for field, col in [('left', 0), ('right', 1)]:
            np.testing.assert_array_equal(r[field], np.tile(data.pair_id.values[pairs[:, col]], m))
        s = r.slope.values.reshape(m, n)
        p = r.center.values[::n]
        prob = r.draw.values[:n]
        raw = dif/r.scale.values[:n]
        gap = np.zeros(m)
        winners = np.zeros_like(pred)
        for g, w in zip(groups, weights, strict=True):
            gap[g] = truth[ix[g]].max()-truth[ix[g]]
            win = (pred[g].max(axis=0)-pred[g]) <= 1.e-7
            winners[g] = w*win/win.sum(axis=0)
        def score(policy):
            return float(policy@gap), float(policy@(gap <= 1.e-7))
        common = {}
        controls = {'uniform': r.uniform.values[::n], 'zero_measurements': r.no_data.values[::n],
                    'center': p, 'same_draw_KRR': winners@prob, 'uniform_draw_KRR': winners.mean(axis=1)}
        for name, policy in controls.items():
            common[name], common[name+'_hit'] = score(policy)
        if study == 'held':
            for name in ('D_nested', 'D_fixed', 'uniform'):
                tab = panels[(panels.policy == name)&(panels.cluster == split)].set_index('group_id')
                ordered = tab.loc[[data.group_id[ix[g[0]]] for g in groups]]
                reg, hit = np.array(weights)@ordered[['regret', 'hit']].values
                if name == 'uniform':
                    np.testing.assert_allclose([reg, hit], score(controls[name]), atol=1e-10, rtol=0.)
                else:
                    common[name], common[name+'_hit'] = reg, hit
        for radius in RADII:
            y = raw/radius
            branches = p[:, None] + s*np.clip(y, -info.cap, info.cap)
            assert branches.min() >= -1.e-12
            for g, w in zip(groups, weights, strict=True):
                np.testing.assert_allclose(branches[g].sum(axis=0), w, atol=1.e-12, rtol=0.)
            loss, hit = score(branches@prob)
            inside = norm <= radius+1.e-10
            excess = loss - radius*info.upper
            assert not inside or excess <= 1.e-10
            result.append(dict(study=study, split=split, radius=radius, min_joint_norm=norm,
                               min_bank_norm=bank, outside_model=int(not inside),
                               over_bound=int(excess > 1.e-10), bound=radius*info.upper,
                               clipped_mass=float(prob@(abs(y) > info.cap)), regret=loss, hit=hit, **common))
    full = pd.DataFrame(result)
    main = full[full.study == 'held']
    summary = main.groupby('radius').mean(numeric_only=True)
    for field in ['over_bound', 'outside_model']:
        summary[field] = main.groupby('radius')[field].sum()
    for name in ('uniform', 'D_nested', 'D_fixed', 'same_draw_KRR', 'zero_measurements'):
        delta = main.regret-main[name]
        summary['wins_vs_'+name] = (delta < -1.e-10).groupby(main.radius).sum()
        summary['losses_vs_'+name] = (delta > 1.e-10).groupby(main.radius).sum()
    for name, tab in [('replay', full), ('replay_held', summary.reset_index())]:
        tab.to_csv(folder/(name+'.csv'), index=False, float_format='%.17g', lineterminator='\n')
    print(summary[['regret', 'hit', 'uniform', 'D_fixed', 'D_nested', 'same_draw_KRR',
                   'outside_model', 'over_bound', 'clipped_mass']].to_string())


if __name__ == '__main__':
    ap = ArgumentParser()
    ap.add_argument('--out', type=Path, required=True)
    with threadpool_limits(limits=1), rdBase.BlockLogs():
        run(ap.parse_args().out)
