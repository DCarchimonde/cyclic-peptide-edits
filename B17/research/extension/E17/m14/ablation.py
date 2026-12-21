"""Post hoc matched directional calibration checks. Run python -B ablation.py --raw
to regenerate the realized prefix losses, or omit --raw for the bundled offline run.
Only the directory containing this file is written to.
"""
from pathlib import Path
import argparse
import csv
import hashlib
import sys
import numpy as np
from threadpoolctl import threadpool_limits

OUT = Path(__file__).resolve().parent
R = OUT.parents[1] / 'R13'
sys.path.insert(0, str(R/'src'))
import planner as p
import evaluate as ev
import independent13

SEED, DRAWS, EPS = 92817, 10000, 1e-9
# (unprotected policy key, protected key, skip price, expansion price)
SPECS = [('prefix', 'guard', None, None),
         ('cal', 'cal_guard', 'point_price', 'point_price'),
         ('stress', 'new', 'stress_price', 'stress_price'),
         ('cost_raw', 'cost_only', 'stress_price', None),
         ('gain_raw', 'gain_only', None, 'stress_price')]
COMPARE = [
    ('cal', 'prefix'), ('stress', 'cal'), ('new', 'guard'),
    ('cal_guard', 'guard'), ('new', 'cal_guard'), ('new', 'stress'),
    ('cost_only', 'guard'), ('gain_only', 'guard'), ('new', 'cost_only'),
    ('new', 'gain_only'), ('guard', 'two'), ('new', 'two')]
METRICS = ['delta_regret', 'delta_hit', 'least_gain']
if not __debug__:
    raise RuntimeError('Assertions required. Run without -O.')


def write(name, rows):
    with (OUT/name).open('w', newline='', encoding='utf-8') as f:
        out = csv.DictWriter(f, fieldnames=rows[0], lineterminator='\n')
        out.writeheader()
        out.writerows(rows)


def digest(x):
    return hashlib.sha256(x.astype('<i2').tobytes()).hexdigest()


def optimize(value, levels, count):
    """R13 exact-budget prefix recurrence, vectorized across equal-index steps.

    Repeated groups are separate copies in original order, as in reopt.py.
    Repeated copies can be assigned different actions. Ordered actions are
    skip, pair, then longer prefixes. Exact ties retain the first action.
    A dummy group after a shorter row ends has only one zero-cost action.
    The returned array counts each surviving group/action combination.
    """
    width, g = count.shape
    length = count.sum(axis=1)
    peak = int(max(length))
    cap = 2*peak
    prefix = np.full((width, peak), g, dtype=np.int32)
    rid = np.repeat(np.arange(width), length)
    pos = np.arange(len(rid))-np.repeat(np.cumsum(length)-length, length)
    prefix[rid, pos] = np.repeat(np.tile(np.arange(g), width), count.ravel())
    states = np.full((width, cap+1), -np.inf)
    states[:, 0] = 0.
    memo = np.zeros((peak, width, cap+1), dtype=np.uint8)
    values = np.full((g+1, max(map(len, levels))), -np.inf)
    index = np.zeros_like(values, dtype=np.int32)
    values[-1, 0] = 0.
    start = 0
    for i, sizes in enumerate(levels):
        assert sizes == [0]+list(range(2, len(sizes)+1))
        values[i,:len(sizes)] = value[start:start+len(sizes)]
        index[i,:len(sizes)] = np.arange(start,start+len(sizes))
        start += len(sizes)
    assert start == len(value)
    for step in range(peak):
        score = values[prefix[:,step]]
        next_states = states+score[:,0,None]
        for j in range(1, score.shape[1]):
            cost = j+1
            alt = states[:,:-cost]+score[:,j,None]
            ok = alt > next_states[:,cost:]
            memo[step,:,cost:][ok] = j
            np.maximum(next_states[:,cost:], alt, out=next_states[:,cost:])
        states = next_states
    b = 2*length
    x = np.arange(width)
    val = states[x,b]
    chosen = np.zeros((width,len(value)),dtype=np.int16)
    for step in reversed(range(peak)):
        group = prefix[:,step]
        action = memo[step,x,b].astype(np.int32)
        selected = x[group!=g]
        chosen[selected,index[group[selected],action[selected]]] += 1
        b -= np.where(action==0,0,action+1)
    assert np.all(b==0) and np.allclose(chosen@value, val, atol=2e-12, rtol=0)
    return chosen


def guard_bounds(price, choices, forecasts, size):
    """Certify acceptance over ALL draws or use the direct minimum.

    F_plan(left) - F_pair(right-) lower bounds each CDF contrast on
    [left,right). Both weights and coefficients in the integrand are
    nonnegative. The atom at zero is evaluated directly. The upper grid
    limit covers even a skipped group's loss, not just the pair's.
    """
    grid, low, jump, baseline, candidate = forecasts
    bound = np.empty(len(size))
    for start in range(0, len(size), 256):
        sl = slice(start, start+256)
        v = choices[sl]*price
        x = v @ low
        bound[sl] = (np.minimum(v@jump,0)+np.minimum(x,3*x)@np.diff(grid))/size[sl]
    score = bound.copy()
    # Recheck the anchor exactly. Any undecided bootstrap draw is exact too.
    check = np.unique(np.r_[0, np.flatnonzero(bound <= EPS+1e-11)])
    for row in check:
        idx = np.repeat(np.arange(len(price)), choices[row])
        b,t = baseline[idx],candidate[idx]
        score[row] = p.weighted_min(b,t,price[idx])
        assert score[row]+1e-10 >= bound[row]
        if row == 0:
            assert abs(score[row]-independent13.gain(b,t,price[idx])) < 1e-9
    return score[0], score>EPS, bound, len(check)


def generate(doc, frozen, bootstrap, evidence):
    name = doc['id']
    groups = doc['targets']
    g = len(groups)
    assert [a['ids'] for a in groups] == frozen['groups']
    assert doc['sigma']==frozen['scale']
    table = frozen['actions']
    levels = [[a['reads'] for a in group] for group in table]
    actions = [(i,a) for i,grp in enumerate(table) for a in grp]
    count = np.ones((1,g),dtype=int)
    if bootstrap:
        labels,ix = np.unique(doc['blocks'],return_inverse=True)
        assert len(labels)==39 and name=='ExternalPapp'
        draws = np.random.default_rng(SEED).multinomial(len(labels),np.ones(len(labels))/len(labels),DRAWS)
        count = np.vstack([count,draws[:,ix]])
    size = count.sum(axis=1)
    cost = np.array([a['reads'] for i,a in actions])
    nominal = np.array([a['nominal'] for i,a in actions])
    # Never renumber a group or change its Sobol seed.
    sample = [p.design.sample(h,i,doc['sigma']) for i,h in enumerate(groups)]
    ref = [a[:,:2].min(axis=1) for a in sample]
    baseline = np.stack([ref[i] for i,a in actions])
    candidate = np.stack([sample[i][:,:(a['reads'] or 1)].min(axis=1) for i,a in actions])
    assert candidate.shape[1]==8192
    assert np.max(np.abs((baseline-candidate).mean(axis=1)-nominal))<1e-11
    if bootstrap:
        step = .002
        grid = np.arange(0,max(candidate.max(),baseline.max())+2*step,step)
        assert grid[-1]>candidate.max() and grid[-1]>baseline.max()
        low = np.zeros((len(actions),len(grid)-1))
        for k, (a,b) in enumerate(zip(candidate,baseline)):
            if cost[k]!=2:
                left = np.searchsorted(np.sort(a),grid[:-1],'right')
                right = np.searchsorted(np.sort(b),grid[1:],'left')
                low[k]=(left-right)/len(a)
        jump = (candidate==0).mean(axis=1)-(baseline==0).mean(axis=1)
        forecasts = grid,low,jump,baseline,candidate
    pair = np.zeros((len(size),len(actions)),dtype=np.int16)
    pair[:,cost==2] = count
    plans = {'two':pair}
    for raw,guarded,skip,expand in SPECS:
        price = np.array([1. if a['reads']==2 or not (skip if a['reads']==0 else expand)
                          else a[skip if a['reads']==0 else expand] for i,a in actions])
        assert np.all(price>=0)
        values = nominal*price
        chosen = np.vstack([optimize(values,levels,count[i:i+256])
                            for i in range(0,len(size),256)])
        assert np.all(chosen@cost==2*size)
        # Independently check selected DPs against the locked scalar oracle.
        data = [[dict(reads=a['reads'],objective=v) for a,v in zip(row,vv)]
                for row,vv in zip(table,np.split(values,np.cumsum(list(map(len,table)))[:-1]))]
        offset = np.cumsum([0]+list(map(len,table)))[:-1]
        for row in np.unique(np.linspace(0,len(size)-1,7,dtype=int)):
            ix = np.repeat(np.arange(g),count[row])
            which = p.oracle([data[k] for k in ix],'objective')
            assert np.array_equal(chosen[row],np.bincount(offset[ix]+which,minlength=len(cost)))
        if bootstrap:
            score,accepted,bounds,exact = guard_bounds(price,chosen,forecasts,size)
        else:
            ix = np.flatnonzero(chosen[0])
            score = p.weighted_min(baseline[ix],candidate[ix],price[ix])
            alt = independent13.gain(baseline[ix],candidate[ix],price[ix])
            assert abs(alt-score)<1e-9
            accepted = np.array([score>EPS])
            bounds = None
            exact = 1
        plans[raw] = chosen
        plans[guarded] = np.where(accepted[:,None],chosen,pair)
        assert np.all(plans[guarded]@cost==2*size)
        if raw in frozen['gate']:
            assert abs(score-frozen['gate'][raw]['minimum'])<1e-10
        for key in (raw,guarded):
            if key in frozen['plans']:
                expected = frozen['plans'][key][0]['sets']
                assert expected==[list(range(k)) for k in cost[plans[key][0]>0]]
        if bootstrap and guarded=='new':
            assert digest(plans[guarded])=='50b14b498798bafa67d3a33aff428caeb3fb5e8833e99873a3e0318b892717e2'
        evidence.append(dict(panel=name,unguarded=raw,guarded=guarded,
                             forecast_minimum=score,accepted=int(accepted[0]),
                             resamples=len(size)-1,fallbacks=int((~accepted[1:]).sum()),
                             min_bootstrap_lower_bound='' if bounds is None else min(bounds[1:]),
                             exact_guard_calls=exact,guarded_schedule_sha256=digest(plans[guarded])))
        if bootstrap:
            print(name,guarded,'guard at full roster',score,'lowest bound',min(bounds[1:]),
                  'fallbacks',int((~accepted[1:]).sum()),flush=True)
    return plans, size, [(i,a['reads']) for i,a in actions]


def score_panel(doc, plans, size, actions, saved, full, paired, matched, boot):
    """Compute actual losses only after all allocations have been fixed."""
    name = doc['id']
    s = doc['sigma']
    g = len(doc['targets'])
    rows = [dict(panel=name,group=i+1,reads=n) for i,n in actions]
    if saved is None:
        y = ev.observed(doc)
        losses = np.array([y[i].max()-y[i][:(n or 1)].max() for i,n in actions])
    else:
        losses = np.array([saved[name,i+1,n] for i,n in actions])
    assert np.all(losses>=0)
    cost = np.array([n for i,n in actions])
    for r,loss in zip(rows,losses):
        r['regret']=loss
    locked = ev.read(R/'bench/losses'/f'{name}.csv')
    for m in ('prefix','cal','stress','guard','new','two'):
        published = [float(r['regret']) for r in locked if r['policy']==m]
        assert np.max(np.abs(losses[plans[m][0]>0]-published)) < 1e-12
    condition = (losses==0)
    cuts = np.unique(np.r_[0.,losses/s])
    ecdf = (losses[:,None]/s<=cuts).astype(float)
    # Cache each policy's integral inputs across draws.
    stats = {}
    for m,c in plans.items():
        C = c@ecdf
        stats[m] = (c@losses, C)
        active = c[0]>0
        assert active.sum()==g
        full.append(dict(panel=name,policy=m,groups=g,reads=2*g,
                         skip=int(np.sum(active&(cost==0))),expand=int(np.sum(active&(cost>2))),
                         regret=losses[active].mean(),hits=int(condition[active].sum()),
                         hit_rate=condition[active].mean(),
                         least_vs_two=independent13.gain(losses[plans['two'][0]>0]/s,losses[active]/s)))
    for A,B in COMPARE:
        x = plans[A][0]>0
        y = plans[B][0]>0
        a,b = losses[x],losses[y]
        move = cost[x]-cost[y]
        n_changed = int(np.count_nonzero(move))
        z = (stats[A][1]-stats[B][1])/size[:,None]
        regret = (stats[A][0]-stats[B][0])/size
        delta_hit = z[:,0]
        least = ev.least(z,np.diff(cuts))
        assert abs(least[0]-independent13.gain(b/s,a/s)) < 1e-10
        assert np.max(np.abs(z[:,:-1]@np.diff(cuts)+regret/s))<1e-10
        got = np.maximum(b-a,0)
        lost = np.maximum(a-b,0)
        assert abs(sum(lost-got)/g-regret[0])<1e-11
        rec = dict(panel=name,A=A,B=B,groups=g,groups_changed=n_changed,
                   reads_moved=int(np.maximum(move,0).sum()),
                   smaller=int(sum(a<b)),larger=int(sum(a>b)),
                   changed_but_tied=int(sum((move!=0)&(a==b))),
                   hits_added=int(sum((a==0)&(b>0))),hits_lost=int(sum((a>0)&(b==0))),
                   gross_gain=got.sum(),gross_loss=lost.sum(),
                   delta_regret=regret[0],delta_hit=delta_hit[0],least_gain=least[0])
        assert rec['smaller']+rec['larger']+rec['changed_but_tied']==n_changed
        paired.append(rec)
        for j in np.flatnonzero(move):
            matched.append(dict(panel=name,A=A,B=B,group=j+1,
                                reads_A=cost[x][j],reads_B=cost[y][j],
                                regret_A=a[j],regret_B=b[j],hit_A=int(a[j]==0),hit_B=int(b[j]==0)))
        if name=='ExternalPapp':
            boot[A,B] = np.column_stack([regret,delta_hit,least])
            if (A,B)==('new','two'):
                expected = ev.read(R/'checks/reopt_draws.csv')
                ref = np.array([[float(r[k]) for k in METRICS] for r in expected])
                assert np.max(np.abs(boot[A,B]-ref))<1e-11
                assert np.array_equal(size,np.array([int(r['groups']) for r in expected]))
                print('All 10001 R13 ExternalPapp new-vs-two rows reproduced.',flush=True)
    return rows


def summarize(name, A, B, array, intervals):
    assert array.shape == (DRAWS+1,3)
    for k,v in zip(METRICS,array.T):
        lo,med,hi = np.percentile(v[1:],[2.5,50,97.5])
        intervals.append(dict(panel=name,A=A,B=B,metric=k,estimate=v[0],low=lo,median=med,high=hi,
                              draws=DRAWS,unit='document' if name=='ExternalPapp' else 'target'))


def main(raw):
    ev.verify()
    existing = None if raw else {(r['panel'],int(r['group']),int(r['reads'])):float(r['regret'])
                               for r in ev.read(OUT/'prefix_losses.csv')}
    evidence=[];full=[];paired=[];matched=[];boot={};loss_rows=[]
    panel_files = sorted((R/'bench/input').glob('*.json'),key=lambda f:(f.stem!='ExternalPapp',f.name))
    assert len(panel_files)==29
    for path in panel_files:
        doc = p.load(path)
        frozen = p.load(R/'bench/plans'/path.name)
        plans,size,actions = generate(doc,frozen,doc['id']=='ExternalPapp',evidence)
        loss_rows.extend(score_panel(doc,plans,size,actions,existing,full,paired,matched,boot))
        print('Matched',doc['id'],flush=True)
        # Free the external bootstrap schedules before processing the next panel.
        del plans
    intervals=[];ki_counts=[]
    for A,B in COMPARE:
        summarize('ExternalPapp',A,B,boot[A,B],intervals)
        targets=sorted([r for r in paired if r['panel'].startswith('CHEMBL')
                        and r['A']==A and r['B']==B],key=lambda r:r['panel'])
        assert len(targets)==19
        m = np.array([[row[k] for k in METRICS] for row in targets])
        # A direct least gain is minimized separately within each target.
        # Resample the same whole targets for every policy/metric.
        k = len(targets)
        reps = np.random.default_rng(SEED).multinomial(k,np.ones(k)/k,DRAWS) @ m / k
        summarize('Ki_macro',A,B,np.vstack([m.mean(axis=0),reps]),intervals)
        for field,vals in zip(METRICS,m.T):
            v = -vals if field=='delta_regret' else vals
            ki_counts.append(dict(A=A,B=B,metric=field,win=int(sum(v>1e-11)),tie=int(sum(np.abs(v)<=1e-11)),
                                  loss=int(sum(v< -1e-11)),groups_changed=sum(r['groups_changed'] for r in targets),
                                  reads_moved=sum(r['reads_moved'] for r in targets)))
    if raw:
        write('prefix_losses.csv',loss_rows)
    write('guard_checks.csv',evidence)
    write('policies.csv',full)
    write('contrasts.csv',paired)
    write('changes.csv',matched)
    write('intervals.csv',intervals)
    write('ki_counts.csv',ki_counts)
    for r in intervals:
        if (r['A'],r['B']) in COMPARE[:3]:
            print(r['panel'],r['A'],r['B'],r['metric'],
                  *[round(r[k],6) for k in ('estimate','low','high')])
    print('Verified',len(full),'panel policies and',len(paired),'direct paired contrasts.')


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--raw',action='store_true',help='Rebuild all prefix regrets from R13 source tables.')
    opts = parser.parse_args()
    with threadpool_limits(limits=1):
        main(opts.raw)
