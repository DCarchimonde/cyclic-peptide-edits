"""Item 16. Post-evaluation accounting for frozen R13 plans. No planning or refitting."""
from pathlib import Path
import argparse
import csv
import json
import numpy as np
from scipy.special import ndtri
from scipy.stats import qmc
from threadpoolctl import threadpool_limits

HERE = Path(__file__).resolve().parent
DEFAULT = HERE.parents[1] / 'R13' / 'bench'
EPS = 2.e-9
CHECKS = []

def check(a, b):
    err = float(np.max(np.abs(np.asarray(a) - np.asarray(b))))
    if not err < EPS:
        raise AssertionError((err, a, b))
    CHECKS.append(err)

def load(path):
    return json.loads(path.read_text(encoding='utf-8'))

def read(path):
    with path.open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))

def write(path, rows):
    with path.open('w', newline='', encoding='utf-8') as f:
        writer = csv.DictWriter(f, list(rows[0]), lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)

def regen(i, target, scale, k):
    """R13 simulation law; compute paired regrets directly from prefix maxima."""
    n = len(target['ids'])
    L = np.linalg.cholesky(.75*np.asarray(target['K']) + .25*np.eye(n))
    u = qmc.Sobol(n, scramble=True, seed=741+i).random_base2(12)
    z = ndtri(np.clip(u, 1.e-14, 1-1.e-14)) @ L.T
    y = np.vstack((z, -z)) + np.asarray(target['mu'])/scale
    top = y.max(axis=1)
    return top-y[:, :2].max(axis=1), top-y[:, :max(k, 1)].max(axis=1)

def observed(rows, policy, plan, scale):
    take = sorted((r for r in rows if r['policy']==policy), key=lambda r: int(r['group']))
    assert [int(r['group']) for r in take] == list(range(1, len(plan)+1))
    for s, r in zip(plan, take):
        assert float(r['weight']) == 1 and int(r['reads']) == len(s)
    return np.array([float(r['regret'])/scale for r in take])[:, None]

def curves(B, A, b, a, weights):
    """Consolidate all simultaneous jumps, retaining zero separately."""
    g, m = B.shape
    i, j = np.where(B != A)
    cuts = np.r_[0., A[i,j], B[i,j], a[:,0], b[:,0]]
    x, ix = np.unique(cuts, return_inverse=True)
    u, v, p, q = np.split(ix[1:], [len(i), 2*len(i), 2*len(i)+g])
    def step(new, old, w, denom):
        # Aggregate signed masses on shared knots before any integration.
        y = np.bincount(new, weights=w, minlength=len(x)) - np.bincount(old, weights=w, minlength=len(x))
        z = np.cumsum(y, dtype=np.longdouble).astype(float)/denom
        check(z[-1], 0.)
        z[-1] = 0.
        return z
    return x, step(u,v,weights[i],g*m), step(u,v,None,g*m), step(p,q,None,g)

def least(c, dx):
    return float(np.minimum(c[0], 0.) + np.sum(dx*np.minimum(c[:-1], 3*c[:-1])))

def moments(c, dx, mu, k):
    # Each component has the same denominator, including retained Top-two groups.
    exp = float(mu[k>2].sum()/len(k))
    cost = float(-mu[k==0].sum()/len(k))
    assert max(abs(mu[k==2]), default=0.) < EPS
    assert (mu[k==0]<=EPS).all() and (mu[k>2]>=-EPS).all()
    mean = float(np.sum(dx*c[:-1]))
    neg = float(np.sum(dx*np.maximum(0., -c[:-1])))
    hit = float(c[0])
    penalty = min(0., hit)
    lg = least(c, dx)
    check(mean, exp-cost)
    check(lg, mean-2*neg+penalty)
    check(lg, 2*mean-np.sum(dx*np.abs(c[:-1]))+penalty)
    return dict(expansion=exp, skip_cost=cost, mean_gain=mean, neg_area=neg,
                hit_gain=hit, hit_term=penalty, least=lg)

def transition(name, edge, c, d, dx):
    # For f in the same penalty class, inf_f d(f) - inf_f c(f)
    # lies between inf_f (d-c)(f) and sup_f (d-c)(f).
    diff = d-c
    m = float(np.sum(dx*diff[:-1]))
    w = float(np.sum(dx*np.abs(diff[:-1])))
    h = float(diff[0])
    low, high = 2*m-w+min(0.,h), 2*m+w+max(0.,h)
    actual = least(d,dx)-least(c,dx)
    sharp = max(abs(low), abs(high))
    simple = 3*w+abs(h)
    check(low, least(diff, dx))
    check(high, -least(-diff, dx))
    assert low-EPS <= actual <= high+EPS and sharp <= simple+EPS
    return dict(id=name, transition=edge, actual=actual, mean_shift=m, gap_l1=w,
                atom_shift=h, lower=low, upper=high, abs_envelope=sharp,
                coarse_envelope=simple, abs_error=abs(actual),
                unused=sharp-abs(actual), lower_slack=actual-low, upper_slack=high-actual)

def secant_allocation(x, c, d, src, dst):
    """Allocate a nonlinear change using a common secant slope and atom."""
    # min(0,u) secant, with derivative 0 at a zero tie by convention.
    delta = d-c
    beta = np.divide(np.minimum(0.,d)-np.minimum(0.,c), delta,
                     out=(c<0).astype(float), where=(delta!=0))
    assert beta.min() >= -EPS and beta.max() <= 1+EPS
    # Integral of the effective slope on the joint support; zero-jump coefficient beta[0].
    primitive = np.r_[0., np.cumsum(np.diff(x)*(1+2*beta[:-1]))]
    primitive[1:] += beta[0]
    def contrib(B, A, prices):
        i, j = np.where(B != A)
        val = primitive[np.searchsorted(x,B[i,j])] - primitive[np.searchsorted(x,A[i,j])]
        return prices*np.bincount(i, weights=val, minlength=len(B))/B.size
    out = contrib(*dst)-contrib(*src)
    check(out.sum(), least(d,np.diff(x))-least(c,np.diff(x)))
    return out

def influence(b, a):
    """Leave one group out of the recorded, fixed-list contrast; no replanning."""
    x = np.unique(np.r_[0., b[:,0], a[:,0]])
    q = (a<=x).astype(int)-(b<=x).astype(int)
    if len(b) < 2:
        return [float('nan')]
    return [least((q.sum(axis=0)-row)/(len(q)-1), np.diff(x)) for row in q]

def account(root, stem):
    doc = load(root/'input'/(stem+'.json'))
    obj = load(root/'plans'/(stem+'.json'))
    rows = read(root/'losses'/(stem+'.csv'))
    name = doc['id']
    assert stem==name and obj.get('id',name)==name
    scale = doc['sigma']
    assert scale>0 and all(r.get('id',name)==name for r in rows)
    g = len(doc['targets'])
    if 'groups' in obj:
        assert obj['groups']==[t['ids'] for t in doc['targets']]
    def fixed(key):
        parts = obj['plans'][key]
        assert len(parts)==1 and float(parts[0]['weight'])==1
        sets = parts[0]['sets']
        assert len(sets)==g and sum(map(len,sets))==2*g
        return sets
    two, new = fixed('two'), fixed('new')
    assert all(t==[0,1] for t in two)
    k = np.array(list(map(len,new)))
    assert all(s==list(range(j)) and j!=1 and j<=len(t['ids']) for s,j,t in zip(new,k,doc['targets']))
    chosen = [next(v for v in tab if v['reads']==j) for tab,j in zip(obj['actions'], k)]
    assert len(chosen)==g
    w = np.array([v['stress_price'] for v in chosen])
    assert np.all(w>=0) and np.all(np.isfinite(w))
    B, A = (np.stack(z) for z in zip(*(regen(i,t,scale,j) for i,(t,j) in enumerate(zip(doc['targets'],k)))))
    b = observed(rows, 'two',two,scale)
    a = observed(rows, 'new',new,scale)
    assert all(np.isfinite(z).all() and z.min()>=0 for z in [B,A,b,a])
    mu = (B-A).mean(axis=1)
    y = (b-a)[:,0]
    check(mu,[r['nominal'] for r in chosen])
    check(w*mu,[r['stress'] for r in chosen])
    x,P,F,O = curves(B,A,b,a,w)
    dx = np.diff(x)
    stages = {}
    for key,c,means in [('P',P,w*mu), ('F',F,mu), ('O',O,y)]:
        stages[key] = moments(c,dx,means,k)
    p,f,o = (stages[h] for h in 'PFO')
    cert = obj.get('gate',{}).get('new',{})
    if 'returned_minimum' in cert:
        check(p['least'],cert['returned_minimum'])
    if cert.get('accepted') and 'stress' in obj['gate']:
        check(f['least'],obj['gate']['stress']['unpriced_minimum'])
        check(p['mean_gain'],obj['gate']['stress']['weighted_mean'])
    if cert.get('accepted') is False:
        assert (k==2).all()
    archive = root/'summary'/'policies.csv'
    if archive.exists():
        match = [r for r in read(archive) if r['id']==name and r['policy']=='new']
        if match:
            assert len(match)==1
            r = match[0]
            check([o['least'],o['mean_gain'],o['hit_gain']],
                  [float(r['least']),-float(r['del_regret'])/scale,float(r['del_hit'])])
    components = dict(unprice=f['least']-p['least'],
                      expansion_error=o['expansion']-f['expansion'],
                      skip_effect=f['skip_cost']-o['skip_cost'],
                      area_effect=2*(f['neg_area']-o['neg_area']),
                      hit_effect=o['hit_term']-f['hit_term'])
    total = o['least']-p['least']
    check(total,sum(components.values()))
    links = [transition(name,edge,c,d,dx) for edge,c,d in [('P_F',P,F),('F_O',F,O),('P_O',P,O)]]
    prices = np.ones(g)
    uf = secant_allocation(x,P,F,(B,A,w),(B,A,prices))
    fo = secant_allocation(x,F,O,(B,A,prices),(b,a,prices))
    check((uf+fo).sum(),total)
    loo = influence(b,a)
    influence_rows = []
    for i,j in enumerate(k):
        influence_rows.append(dict(id=name, group=i+1, block=(doc.get('blocks') or ['']*g)[i],
            n=len(doc['targets'][i]['ids']), reads=j,
            kind=('skip' if j==0 else 'keep' if j==2 else 'expand'), stress_price=w[i],
            forecast_gain=mu[i], recorded_gain=y[i], recorded_hit_change=int(a[i,0]==0)-int(b[i,0]==0),
            allocated_unprice=uf[i], allocated_F_O=fo[i], allocated_total=fo[i]+uf[i],
            leave_out_least=loo[i], leave_out_change=loo[i]-o['least']))
    peak = int(np.argmax(abs(fo)))
    assert len(links)==3
    summary = dict(id=name, groups=g, skips=int((k==0).sum()), expansions=int((k>2).sum()),
        scale=scale, priced=p['least'], unpriced=f['least'], recorded=o['least'], **components,
        total_shift=total, identity_error=total-sum(components.values()), max_F_O_group=peak+1,
        max_F_O_allocation=fo[peak], loo_min=min(loo), loo_max=max(loo))
    return summary,[dict(id=name,stage=key,**m) for key,m in stages.items()],links,influence_rows

def selftest():
    # Arbitrary finite paired regrets. Includes zero mass at a tolerance knot,
    # an atom-only sign change, coincident ties, zero prices, and null plans.
    import itertools
    rng = np.random.default_rng(1516)
    for it in range(32):
        g = 4
        B,A = rng.integers(0,5,(2,g,6))/4.
        b,a = rng.integers(0,5,(2,g,1))/4.
        if it%8==0: A=B.copy()
        if it%5==0: a=b.copy()
        w = rng.choice([0.,.5,1.,1.75],g)
        x,P,F,O = curves(B,A,b,a,w)
        dx = np.diff(x)
        vals = {}
        for key,C,u,v,t in [('P',P,B,A,w), ('F',F,B,A,np.ones(g)), ('O',O,b,a,np.ones(g))]:
            h = []
            for bits in itertools.product([0,1], repeat=len(x)):
                def score(z):
                    return bits[0]*(z>0) + np.sum(np.clip(z[...,None]-x[:-1],0.,dx)*(1+2*np.array(bits[1:])),axis=-1)
                h.append(((score(u)-score(v))*t[:,None]).mean())
            vals[key] = np.array(h)
            check(min(h), least(C,dx))
        for j,k,c,d in [('P','F',P,F),('F','O',F,O),('P','O',P,O)]:
            res = transition('test',j+'_'+k,c,d,dx)
            check([res['lower'],res['upper']], [min(vals[k]-vals[j]),max(vals[k]-vals[j])])
        secant_allocation(x,F,O,(B,A,np.ones(g)),(b,a,np.ones(g)))
    print('PASS 32 finite stress cases compared with exhaustive penalty-vertex enumeration')

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--bench',type=Path,default=DEFAULT,help='primary bench root, defaults to sibling R13/bench')
    parser.add_argument('--extra',type=Path,action='append',default=[],help='additional bench root, repeatable')
    parser.add_argument('--out',type=Path,default=HERE/'results')
    parser.add_argument('--only',nargs='+',help='subset of panel names')
    args = parser.parse_args()
    selftest()
    all_rows, stages, links, influences = [],[],[],[]
    seen = set()
    for root in [args.bench]+args.extra:
        files = sorted((root/'plans').glob('*.json'))
        if not files: raise ValueError(f'No plans in {root}')
        for p in files:
            if args.only and p.stem not in args.only: continue
            if p.stem in seen: raise ValueError(f'Duplicate panel name {p.stem}')
            seen.add(p.stem)
            row,s,l,h = account(root,p.stem)
            all_rows.append(row)
            stages.extend(s)
            links.extend(l)
            influences.extend(h)
            print('{id:15} G={groups:3} P={priced: .6f} F={unpriced: .6f} O={recorded: .6f} '
                  'unprice={unprice: .6f} expand={expansion_error: .6f} skip={skip_effect: .6f} '
                  'area={area_effect: .6f} hit={hit_effect: .6f}'.format(**row),flush=True)
    assert all_rows and (not args.only or set(args.only)==seen)
    args.out.mkdir(parents=True,exist_ok=True)
    for f,data in [('panels',all_rows),('stages',stages),('bounds',links),('groups',influences)]:
        write(args.out/(f+'.csv'), data)
    print(f'PASS {len(all_rows)} panels, {len(influences)} group rows, {len(links)} transitions, '
          f'{len(CHECKS)} numerical checks, max discrepancy {max(CHECKS):.3g}')
    ki = [r for r in all_rows if r['id'].startswith('CHEMBL')]
    if ki:
        print('Equal-panel mean of',len(ki),'CHEMBL panels (each has its own least-gain minimization)')
        for key in ['priced','unpriced','recorded','unprice','expansion_error','skip_effect','area_effect','hit_effect','total_shift']:
            print(key,format(np.mean([r[key] for r in ki]), '.9f'))
    for edge in ('P_F','F_O','P_O'):
        sub = [r for r in links if r['transition']==edge]
        print(edge,'panel medians of absolute shift, envelope, coarse envelope:',
              *[format(np.median([r[k] for r in sub]), '.8g') for k in ['abs_error','abs_envelope','coarse_envelope']])

if __name__ == '__main__':
    with threadpool_limits(limits=1):
        main()
