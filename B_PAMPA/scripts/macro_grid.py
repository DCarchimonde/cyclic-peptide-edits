"""Post hoc rounding stress on a candidate 1e-8 cm/s linear grid."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import numpy as np

from verify_macro import DEFAULT, FITS, table


def run(base, source, out):
    frozen=base/'results/closure/macro'
    info=json.loads((frozen/'inventory.json').read_text())
    assert hashlib.sha256(source.read_bytes()).hexdigest()==info['source_sha256']
    raw=np.array([float(r['logPeff']) for r in table(source)])
    z=10.**(raw+8)
    grid=np.rint(z).astype(int)
    delta=np.abs(raw-(np.log10(grid)-8))
    assert min(grid)>0 and max(delta)<3e-7
    prior=table(frozen/'prior.csv')
    idx=[int(r['pair_id'][1:])-1 for r in prior]
    y,n=raw[idx],grid[idx]
    lo=np.log10(n-.5)-8
    hi=np.log10(n+.5)-8
    assert np.all((lo<=y)&(y<=hi))
    groups={}
    for i,r in enumerate(prior):
        groups.setdefault(r['group_id'],[]).append(i)
    groups=list(groups.values())
    count=len(groups)
    assert count==239
    checks=dict(archive=len(raw),min_grid=int(grid.min()),max_grid=int(grid.max()),
        max_linear_residual=float(np.max(np.abs(z-grid))),
        max_log_residual=float(max(delta)),observed_distinct=len(set(raw)),
        integer_levels=len(set(grid)),test_distinct=len(set(y)),test_levels=len(set(n)),
        menus_with_adjacent=int(sum(np.any(np.diff(np.sort(n[g]))==1) for g in groups)))
    scores=table(frozen/'scored/scores.csv')
    gains={(r['fit'],int(r['cap']),r['method']):float(r['gain']) for r in scores if float(r['radius'])==0}
    def bounds(c):
        return (c@y/count, c@np.where(c>0,lo,hi)/count, c@np.where(c>0,hi,lo)/count)
    rows=[]
    for fit in FITS:
        p=np.array([float(r[fit+'_p']) for r in prior])
        for rule in ('point','linear_box'):
            # Work only with the purchased values inside each menu.
            decisions={}
            for r in table(frozen/'plans.csv'):
                if r['fit']!=fit:continue
                acquired=set(r['bought'].split())
                mask={i for i,t in enumerate(prior) if t['pair_id'] in acquired}
                assert len(mask)==len(acquired)
                q=p.copy()
                for g in groups:
                    v=[i for i in g if i in mask]
                    if not v:continue
                    best=max(v,key=lambda i:y[i] if rule=='point' else n[i])
                    for i in v:
                        switch=y[best]>y[i] if rule=='point' else n[best]-n[i]>1
                        if switch:
                            q[best]+=p[i]
                            q[i]=0.
                cap=int(r['cap'])
                if rule=='point':
                    assert abs((q-p)@y/count-gains[fit,cap,r['method']])<1e-12
                decisions[cap,r['method']]=q
            for (cap,method),q in decisions.items():
                for ref in ('prior','integrated'):
                    if ref==method:continue
                    other=p if ref=='prior' else decisions[cap,ref]
                    point,lower,upper=bounds(q-other)
                    if rule=='linear_box' and ref=='prior':assert lower>=-1e-12
                    assert lower-1e-12<=point<=upper+1e-12
                    rows.append(dict(fit=fit,rule=rule,cap=cap,method=method,reference=ref,
                        gain=point,lower=lower,upper=upper,changed=sum(not np.array_equal(q[g],p[g]) for g in groups)))
    out.mkdir(exist_ok=True,parents=True)
    (out/'grid_checks.json').write_text(json.dumps(checks,sort_keys=True,indent=2)+'\n')
    with (out/'grid_gains.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader()
        for row in rows:
            w.writerow({k:format(float(v),'.13g') if k in ('gain','lower','upper') else v for k,v in row.items()})
    print(checks)


if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable assertions.')
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('--base',type=Path,default=DEFAULT)
    a.add_argument('--csv',type=Path)
    a.add_argument('--out',type=Path,required=True)
    args=a.parse_args()
    run(args.base,args.csv or args.base/'cache/jm1c02090_si_001.csv',args.out)
