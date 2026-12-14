"""Compare a training-derived decision threshold with full-bank geometry alone."""
from argparse import ArgumentParser
from pathlib import Path
import numpy as np
import pandas as pd
F=Path(__file__).resolve().parents[1]/'results'/'frontier'

def run(out):
    fit=pd.read_csv(F/'calibration'/'fit.csv',float_precision='round_trip').query("family=='hull'")
    assert len(fit)==1 and fit.feature.item()=='bias' and fit.mass.item()==1
    t=fit.threshold.item()
    floor=4*t/(1+t)**2
    d=pd.read_csv(F/'geometry'/'uniform_geometry.csv',dtype={'split':str})
    d=d[(d.scope=='menu')&(d.options==2)].copy()
    z=d.retained_energy_max
    assert z.between(0,1).all()
    d['training_threshold']=t
    d['energy_required']=floor
    d['max_bias']=z/(1+np.sqrt(1-z))**2
    d['impossible']=z<floor
    assert (d.impossible==(d.max_bias<t)).all()
    # Independently computed metadata and dot products in the calendar score audit.
    cal=d[d.arm=='calendar'].copy()
    q=pd.read_csv(F/'margins'/'calendar_span.csv',dtype={'end':str})
    for l,v in [(0.,'fraction_exact_span'),(.25,'fraction_ridge_span')]:
        table=cal[cal.ridge==l].merge(q,left_on=['split','menu'],right_on=['end','group_id'],validate='1:1')
        assert len(table)==10
        np.testing.assert_allclose(table.retained_energy_max,table[v],rtol=0,atol=1.e-12)
        assert (table.impossible==(table.target=='2024_Thorpe')).all()
    print(d.groupby(['arm','ridge']).impossible.agg(['sum','size']))
    print('bias threshold',t,'energy floor',floor,'largest Thorpe upper bound',cal[cal.impossible].max_bias.max())
    out.parent.mkdir(exist_ok=True,parents=True)
    d[['arm','split','menu','ridge','references','retained_energy_max','max_bias','training_threshold',
       'energy_required','impossible']].to_csv(out,index=False,float_format='%.13g')

if __name__=='__main__':
    p=ArgumentParser()
    p.add_argument('--out',type=Path,required=True)
    run(p.parse_args().out)
