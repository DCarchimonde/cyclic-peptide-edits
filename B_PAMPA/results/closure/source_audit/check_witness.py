"""Independent readback of pooled MILP witnesses, no solver required."""
from argparse import ArgumentParser
from pathlib import Path
import numpy as np
import pandas as pd
from replay import P,X,Y,grids,predictions
def main(folder):
    vals=pd.read_csv(folder/'witness.csv',float_precision='round_trip',dtype={'variant':str}).set_index('product')
    threshold=pd.read_csv(folder/'thresholds.csv',float_precision='round_trip')
    z=vals.loc[X['product']]
    assert np.array_equal(X.variant.values,z.variant.values)
    np.testing.assert_allclose(z.log10,Y,atol=1.e-13,rtol=0.)
    cols=['leading','greedy','exchange']
    count=0
    for ver in ['drop_mixed','drop_Ly']:
        record=list(grids(ver,cols))
        for cost in [0,2]:
            index=ver+'_cost'+str(cost)
            summary=threshold[(threshold.pool==ver)&(threshold.cost==cost)].set_index('type')
            delta=z[index].to_numpy()
            assert (delta[X[ver]==0]==0.).all()
            m=np.max(abs(delta))
            assert summary.at['relaxation','min_radius_dual']<=m+1e-12
            assert abs(summary.at['witness','solution_radius']-m)<1e-10
            labels=(Y+delta)[:,None]
            estimates=dict.fromkeys(cols,0.)
            for _,p,b,_,ids,M,w in record:
                if cost and b!=cost//2:continue
                estimates[p]+=w*(8 if cost else 1)*predictions(labels,ids,M)[0].item()
            for key,val in estimates.items():assert abs(val-summary.at['witness',key+'_rescored'])<1e-10
            assert estimates['leading']>max(estimates['greedy'],estimates['exchange'])
            print(ver,cost,m,estimates)
            count+=1
    assert count==4
if __name__=='__main__':
    ap=ArgumentParser()
    ap.add_argument('--folder',type=Path,default=P.parent/'results')
    main(ap.parse_args().folder)
