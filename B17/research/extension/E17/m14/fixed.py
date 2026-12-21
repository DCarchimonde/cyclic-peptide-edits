"""Match each ExternalPapp reallocation interval with a fixed-list analogue.

Run after ablation.py. Fixed-list resampling varies the composition of the
evaluation set only. That diagnostic does not enforce a fresh read budget.
"""
import json
import numpy as np
from ablation import R, OUT, ev, SEED, DRAWS, METRICS, COMPARE, write, threadpool_limits


def compare():
    name = 'ExternalPapp'
    d = json.loads((R/'bench/input/ExternalPapp.json').read_text())
    q = json.loads((R/'bench/plans/ExternalPapp.json').read_text())
    labels, codes = np.unique(d['blocks'], return_inverse=True)
    g = len(codes)
    schedules = {m:np.array([len(a) for a in v[0]['sets']])
                 for m,v in q['plans'].items() if m in ('prefix','cal','stress','new','guard','two')}
    changes = [r for r in ev.read(OUT/'changes.csv') if r['panel']==name]
    # Reconstruct the three extra guarded schedules relative to the unit-price guard.
    for m in ('cal_guard','cost_only','gain_only'):
        schedules[m] = schedules['guard'].copy()
        for r in changes:
            if r['A']==m and r['B']=='guard':
                i = int(r['group'])-1
                assert schedules[m][i]==int(r['reads_B'])
                schedules[m][i]=int(r['reads_A'])
        assert sum(schedules[m])==2*g
    outcomes = {(int(r['group'])-1,int(r['reads'])):float(r['regret'])
                for r in ev.read(OUT/'prefix_losses.csv') if r['panel']==name}
    obs = {m:np.array([outcomes[i,n] for i,n in enumerate(v)]) for m,v in schedules.items()}
    prior = {(r['A'],r['B'],k):r for r in ev.read(R/'bench/summary/intervals.csv')
             if r['id']==name and r['unit']=='document'
             for k,v in zip(METRICS,['regret_difference','hit_difference','least_gain'])
             if r['metric']==v}
    fresh = {(r['A'],r['B'],r['metric']):r for r in ev.read(OUT/'intervals.csv') if r['panel']==name}
    w = np.random.default_rng(SEED).multinomial(len(labels),np.ones(len(labels))/len(labels),DRAWS)[:,codes]
    size = w.sum(axis=1)
    mult = np.vstack([np.ones((1,g))/g, w/size[:,None]])
    rows=[]
    for A,B in COMPARE:
        x,y = obs[A],obs[B]
        cuts = np.unique(np.r_[0,x/d['sigma'],y/d['sigma']])
        c = mult@((x[:,None]/d['sigma']<=cuts).astype(float)-(y[:,None]/d['sigma']<=cuts))
        ds = mult@(x-y)
        adv = ev.least(c,np.diff(cuts))
        for k,v in zip(METRICS,[ds,c[:,0],adv]):
            key = (A,B,k)
            r=fresh[key]
            lo,hi = np.percentile(v[1:],[2.5,97.5])
            assert abs(v[0]-float(r['estimate']))<1e-10
            if key in prior:
                for field,z in [('low',lo),('high',hi),('estimate',v[0])]:
                    assert abs(float(prior[key][field])-z)<1e-10
            rows.append(dict(A=A,B=B,metric=k,estimate=r['estimate'],
                             fixed_low=lo,fixed_high=hi,replanned_low=r['low'],replanned_high=r['high'],
                             draws=DRAWS,off_budget_A=int(sum(w@schedules[A]!=2*size)),
                             off_budget_B=int(sum(w@schedules[B]!=2*size)),in_R13=int(key in prior)))
    write('fixed_vs_replanned.csv',rows)
    print('Verified',sum(r['in_R13'] for r in rows),'archived interval rows and',len(rows),'paired estimates.')


if __name__=='__main__':
    with threadpool_limits(limits=1):
        compare()
