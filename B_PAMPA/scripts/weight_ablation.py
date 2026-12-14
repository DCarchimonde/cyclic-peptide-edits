"""B124. Mechanism check. Freeze the features, vary only the matching weight."""
from pathlib import Path
import argparse
import numpy as np
import design_benchmark as bench
import reliability_design as rd

PRIMARY='leading_exchange'
GRID=(0.,.1,.2,.3,.4,.5,.6,.7,.8,.9,1.)
PLAN=dict(use_donor=False,grid=GRID,history='After B120 and B122. Development studies only. No change to the frozen method or external predictions.',
    question='How does the same representation behave when only the weight changes?',
    procedure='Recompute corrected unique-neighbor NH contrasts for every arm, reselect and exchange at every weight. Also rerun the continuously weighted order.')
def build(task):
    features,a=rd.local_alignment(task)
    result={}
    for r,pos,score,p,bb in rd.gate_basis(task,features):
        for key,val in [(PRIMARY,a['leading']),*((f'fixed_{round(10*u):02d}',u) for u in GRID)]:
            order=rd.interpolated_order(r,pos,score,bb,val)[1]
            result.setdefault(key,[]).append(p[order])
    return {k:np.stack(v) for k,v in result.items()}
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',required=True,type=Path)
    a=p.parse_args()
    bench.run(a.out,PLAN,build,PRIMARY,module=Path(__file__))
