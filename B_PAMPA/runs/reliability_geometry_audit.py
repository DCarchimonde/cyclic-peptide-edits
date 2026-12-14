"""Check the sign and indexing invariances of B114e on frozen structural inputs."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import design_benchmark as bench
import geometric_design as geo
import reliability_design as rd
from threadpoolctl import threadpool_limits
import numpy as np
def main():
    work,_=bench.tasks()
    stats=[]
    for task,_ in work:
        task.frame=task.frame[bench.ss.STRUCTURE].copy()
        features,coefficients=rd.local_alignment(task)
        weight=coefficients['leading']
        i,j,w,_,_,s=rd.weighted_geometry(task,np.ones(len(task.menus),bool))
        val=np.linalg.eigvalsh(s)
        rng=np.random.default_rng(rd.SEED)
        changed=changes=checked=0
        err=0.
        saved=[]
        for r,pos,matched,pool,bb in rd.gate_basis(task,features):
            greedy,order=rd.interpolated_order(r,pos,matched,bb,weight)
            saved.append(pool[order])
            perm=rng.permutation(len(r))
            z=np.outer(*([rng.choice([-1.,1.],size=len(r))]*2))
            R=(r*z)[np.ix_(perm,perm)]
            M=(pos*z)[np.ix_(perm,perm)]
            _,alternate=rd.interpolated_order(R,M,matched[perm],bb[perm],weight)
            changed+=int(not np.array_equal(perm[alternate],order))
            # Directly evaluate every prefix and every eligible one-step replacement of its final purchase.
            for t in range(8):
                ids=greedy[:t]
                eligible=np.flatnonzero(~np.isin(bb,bb[ids]))
                fast=geo.advances(r,pos,ids,eligible)
                combos=np.column_stack([np.tile(ids,(len(eligible),1)),eligible])
                block=np.ix_(ids,ids)
                rr=r[combos[:,:,None],combos[:,None,:]]
                pp=pos[combos[:,:,None],combos[:,None,:]]
                values=np.linalg.slogdet(rr)[1]+np.trace(np.linalg.solve(rr,pp),axis1=1,axis2=2)
                direct=values-(geo.score_set(r,pos,ids) if t else 0.)
                err=max(err,float(np.abs(fast-direct).max()))
                checked+=len(eligible)
                merit=(1.-weight)*direct+weight*matched[eligible]
                if merit.max()-merit[eligible==greedy[t]].item()>1.e-10:
                    raise ArithmeticError('Invalid direct winner')
        import json,hashlib
        known=json.loads(Path('results/reliability_design/leading/schedules.json').read_text())[task.name][rd.LOCAL]
        digest=hashlib.sha256(np.stack(saved).astype('<i4').tobytes()).hexdigest()
        if known!=digest or err>1.e-10:
            raise ArithmeticError('Schedule or increment changed')
        record=dict(target=task.name,schedule_hash=digest,top=float(val[-1]),second=float(val[-2]),
                    gap_fraction=float((val[-1]-val[-2])/val[-1]),direct_checks=int(checked),
                    largest_error=err,changed_after_order_and_sign_permutation=changed)
        print(record,flush=True)
        stats.append(record)
    bench.save(Path('results/reliability_design/geometry_audit.json'),
               dict(seed=rd.SEED,details='One random candidate permutation and pair sign reassignment per fold. Direct logdet and trace for every greedy candidate at each prefix.',records=stats))
with threadpool_limits(limits=1):
    main()
