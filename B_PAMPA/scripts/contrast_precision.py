"""B102. What precision is useful once the paired references have been selected?"""
import argparse
from pathlib import Path
import hashlib
import json
import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits
import cluster_review as audit
import coverage_challenge as split
import decision_compare as review
import heldout_design as study
import path_readout
import ring_context as ring
import source_swap
import support_design as base

SCHEDULES = ('greedy', 'exchange')
VIEWS = ('full', 'plus_state')
POWER = (0., .25, .5, .75, 1.)
ARMS = [(s, k, p) for s in SCHEDULES for k in VIEWS for p in POWER]
PRIMARY = ('greedy', 'plus_state', 0.)
CONTROLS = [(s, 'full', 1.) for s in SCHEDULES]
PAIRS = [(PRIMARY, c) for c in CONTROLS]
for s in SCHEDULES:
    for p in (0., 1.):
        PAIRS.append(((s, 'plus_state', p), (s, 'full', p)))
    for k in VIEWS:
        PAIRS.append(((s, k, 0.), (s, k, 1.)))
    if s == 'exchange':
        PAIRS += [((s, 'plus_state', 0.), c) for c in CONTROLS]
PAIRS = list(dict.fromkeys(PAIRS))
GRID = review.GRID


def label(arm):
    return '%s_%s_p%g' % arm


def hash_file(p):
    return hashlib.sha256(p.read_bytes().replace(b'\r\n', b'\n')).hexdigest()


def response(d):
    # A tie conveys no direction at any exponent, including zero.
    return np.sign(d[:, None]) * np.abs(d[:, None]) ** np.array(POWER)


def decode(g, q, a, d):
    x = g[np.ix_(q, a)] - g[np.ix_(q, a+1)]
    k = g[np.ix_(a, a)] - g[np.ix_(a+1, a)] - g[np.ix_(a, a+1)] + g[np.ix_(a+1, a+1)]
    # One lower-triangular factor provides each prefix without future responses.
    L = np.linalg.cholesky(k + base.RIDGE*np.eye(len(a)))
    z = np.linalg.solve(L, x.T).T
    obs = np.linalg.solve(L, response(d))
    return np.cumsum(z[:, :, None] * obs[None, :, :], axis=1).transpose(0, 2, 1)


def run_fold(bank, menus, y, fold):
    ix = np.array(fold['test'])
    view = menus.iloc[ix].reset_index(drop=True).copy()
    sizes = menus['size'].to_numpy()
    view['left'] = np.cumsum(sizes[ix])-sizes[ix]
    q = np.flatnonzero(np.repeat(np.isin(np.arange(len(menus)), ix), sizes))
    stack = []
    for key in SCHEDULES:
        left = menus.left.to_numpy()[fold['orders'][key]]
        if np.intersect1d(q, np.r_[left,left+1]).size:
            raise ValueError('Query purchased')
        d = y[left] - y[left+1]
        for v in VIEWS:
            g = bank[v]
            pred = decode(g, q, left, d)
            for n in range(1, 9):
                # A separate direct solve gets only the first n observations.
                a = left[:n]
                r = response(d[:n])
                x = g[:,a] - g[:,a+1]
                direct = x[q] @ np.linalg.solve(x[a] - x[a+1] + base.RIDGE*np.eye(n), r)
                if not np.allclose(pred[:,:,n-1], direct, atol=1e-10, rtol=0):
                    raise ArithmeticError('Prefix solution differs')
            stack.append(pred)
    pred = np.concatenate(stack, axis=1).reshape(len(q), -1)
    regret, hit = base.outcomes(y[q], pred, view)
    return ix, np.stack((regret, hit, regret>=audit.LARGE), axis=-1).reshape(len(ix),len(ARMS),8,3)


def readout(index, name, menus, values, ref, scores, bands, replay, shifts):
    mean = values.mean(axis=0)
    per = np.concatenate([mean, mean.mean(axis=2, keepdims=True)], axis=2)
    weights = {c: review.weights(menus[c], index, j) for j,c in enumerate(review.CLUSTERS)}
    for a,arm in enumerate(ARMS):
        for b,cost in enumerate((*GRID, None)):
            row = dict(target=name, policy=label(arm), order=arm[0], kernel=arm[1], power=arm[2],
                       budget=cost, integrated=cost is None, parents=len(menus))
            for j,metric in enumerate(review.ENDPOINTS):
                row[metric] = per[:,a,b,j].mean()
                if arm in CONTROLS and cost:
                    base_id = ring.BASELINES[CONTROLS.index(arm)]
                    expected = float(ref.loc[(name, base_id, cost)]['control_'+metric])
                    replay.append(dict(target=name, policy=base_id, budget=cost, endpoint=metric,
                                       expected=expected, current=row[metric],
                                       match=abs(row[metric]-expected)<=audit.TOL))
            scores.append(row)
    checks = {}
    for arm,control in PAIRS:
        a, b = ARMS.index(arm), ARMS.index(control)
        required = (arm == PRIMARY and control in CONTROLS)
        tags = [dict(target=name, policy=label(arm), control=label(control), budget=k,
                     integrated=k is None, parents=len(menus), primary_pair=required)
                for k in (*GRID,None)]
        d = per[:,a]-per[:,b]
        stats = {c:review.intervals(tags,d,w,c,bands) for c,w in weights.items()}
        for size, mask in (('all',np.ones(len(menus),bool)),
                           ('binary',menus['size'].eq(2).to_numpy()),
                           ('multi',menus['size'].gt(2).to_numpy())):
            diff = (values[:,:,a,:,0] - values[:,:,b,:,0])[:,mask]
            if diff.shape != (20, int(mask.sum()), 8):
                raise ValueError('Incorrect matched axes')
            shifts.append(dict(target=name, policy=label(arm), control=label(control), menu=size,
                parents=int(mask.sum()), lower=(diff < -audit.TOL).mean(), higher=(diff>audit.TOL).mean(),
                saved=np.maximum(-diff,0).mean(), lost=np.maximum(diff,0).mean(),
                delta=diff.mean(), parents_lower=int((diff.mean(axis=(0,2)) < -audit.TOL).sum()),
                layouts_lower=int((diff.mean(axis=(1,2)) < -audit.TOL).sum())))
        if required:
            p,bk = stats['protocol_id'],stats['backbone_id']
            checks[label(control)] = dict(**p,equal_backbone=bk['equal'],support=bool(
                p['delta'] < -audit.TOL and p['upper'] < 0 and max(p['equal'],bk['equal'])<0))
    return checks


def main(out, threads=1):
    out.mkdir(exist_ok=True,parents=True)
    if any(out.iterdir()) or threads < 1 or study.NBUY != 8 or base.RIDGE != .25 or audit.DRAWS != 5000:
        raise ValueError('Use fresh output and original benchmark')
    plan = dict(primary=label(PRIMARY),controls=[label(x) for x in CONTROLS],
        question='Can direction alone and a site-centered state channel improve the original greedy D-opt readout?',
        selection='Development follow-up motivated by B98 sign and B99 state results on the same studies.',
        rule='Four integrated differences below -1e-7 with negative upper protocol limit and negative equal-cluster effects.',
        powers=POWER, budgets=GRID, methods=[label(x) for x in ARMS], seed=review.SEED,
        contrasts=[[label(x),label(y)] for x,y in PAIRS],inputs=base.ARCHIVE,
        hashes_lf={p.name:hash_file(p) for p in [Path(__file__), Path(ring.__file__)]})
    split.write(out/'plan.json',plan)
    data,_ = base.frozen_inputs()
    ref = path_readout.load_reference()
    scores,bands,replay,shifts = [],[],[],[]
    checks,locks,ready = {},{},{}
    for i,(name,n) in enumerate(base.SOURCES.items()):
        f = data.loc[data.source.eq(name)].reset_index(drop=True)
        menus = base.groups(f,n)
        ids = study.identities(f,menus)
        bank,_ = ring.views(f[source_swap.STRUCTURE])
        frozen = ring.freeze(bank,menus,ids,i,name)
        raw = json.dumps(frozen,sort_keys=True,separators=(',',':')).encode()
        locks[name] = hashlib.sha256(raw).hexdigest()
        ready[name] = i,f,menus,{k:bank[k] for k in VIEWS},raw
    split.write(out/'designs.json',locks)
    for name,(i,f,menus,bank,raw) in ready.items():
        if hashlib.sha256(raw).hexdigest()!=locks[name]:
            raise ValueError('Changed design')
        values = np.full((20,len(menus),len(ARMS),8,3),np.nan)
        for fold in json.loads(raw):
            ix, estimates = run_fold(bank,menus,f.variant_y.to_numpy(float),fold)
            r=fold['rep']-1
            if not np.isnan(values[r,ix]).all():
                raise ValueError('Repeated query')
            values[r,ix]=estimates
        if not np.isfinite(values).all():
            raise ValueError('Incomplete evaluation')
        checks[name]=readout(i,name,menus,values,ref,scores,bands,replay,shifts)
    if len(replay)!=96 or not all(r['match'] for r in replay) or sum(r['primary'] for r in bands)!=4:
        raise ArithmeticError('Incomplete B89 replay or comparison')
    for key,rows in [('metrics',scores),('intervals',bands),('changes',shifts),('replay',replay)]:
        pd.DataFrame(rows).to_csv(out/(key+'.csv'),index=False,lineterminator='\n')
    count=sum(r['support'] for s in checks.values() for r in s.values())
    split.write(out/'status.json',dict(status='OK',checks=checks,passed=count,replays=len(replay),
        prefix_solves=200*2*2*8, sha256_lf={p.name:hash_file(p) for p in sorted(out.iterdir())}))
    print(f'B102 replay=96/96 passed={count}/4',flush=True)


if __name__ == '__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out',type=Path,required=True)
    parser.add_argument('--threads',type=int,default=1)
    args=parser.parse_args()
    with threadpool_limits(limits=args.threads):
        main(args.out,args.threads)
