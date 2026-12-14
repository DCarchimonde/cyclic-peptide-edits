"""Rebuild projection inputs from the fixed B_PAMPA snapshot with source caches."""
from pathlib import Path
import argparse,json,sys,os,hashlib
import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits
from rdkit import rdBase

def extract(root,dest):
    if dest.exists() and any(dest.iterdir()): raise ValueError('Choose a fresh directory')
    dest.mkdir(exist_ok=True,parents=True)
    sys.path.insert(0,str(root/'scripts'))
    os.chdir(root)
    import reviewed_external as B
    from reviewed_external import S,L
    from budget_joint import calibration
    full=S.check()
    full=full[~full.source.isin(B.EXCLUDE)].reset_index(drop=True)
    assert len(full)==52 and full.cluster.nunique()==8
    L.checked_options(full)
    sigma,n=calibration(L)
    prior=pd.read_csv('results/value/prior/predictions.csv').set_index('pair_id')
    slot=full[['pair_id','cluster','source','backbone','group_id','variant','name']].copy()
    slot['prior']=prior.loc[full.pair_id,'prior'].to_numpy()
    slot['ly_hours']=[{'14c':16,'14d':17,'18c':17,'18d':16,'19c':16,'19d':16}[r.name]
                      if r.source=='2024_Ly' else '' for r in slot.itertuples()]
    slot.to_csv(dest/'slots.csv',index=False,float_format='%.17g',lineterminator='\n')
    gram=L.matrices(full)[0]
    strict=full[~((full.source=='2024_Ly') & full.name.isin(['14c','14d','18c','18d']))]
    small=L.matrices(strict)[0]
    np.testing.assert_allclose(small,gram[np.ix_(strict.index,strict.index)],atol=1e-12,rtol=0)
    assert len(set(zip(full.source,full.variant_smiles)))==len(set(zip(full.source,full.variant)))==46
    assert all(g.variant_smiles.nunique()==1 for _,g in full.groupby(['source','variant']))
    np.savetxt(dest/'gram.csv',gram,fmt='%.17g',delimiter=',')
    dev=json.loads(Path('results/value/budget/checks.json').read_text())
    assert n==dev['binary_calibration_menus']==950 and abs(dev['sigma']-sigma)<1e-12
    (dest/'calibration.json').write_text(json.dumps({'sigma':dev['sigma'],'binary_menus':n},indent=2)+'\n')
    # Outcomes are separate, centered by source. Only within-menu contrasts are used.
    y=S.observed(full)
    ticks=pd.Series(np.rint(y*100).astype(int))
    np.testing.assert_allclose(ticks/100,y,atol=1e-12,rtol=0)
    pd.DataFrame({'pair_id':full.pair_id,'archival_log10':y,'centered_ticks':ticks-ticks.groupby(full.source).transform('first')}).to_csv(dest/'outcomes.csv',index=False,lineterminator='\n')
    paths=['scripts/budget_joint.py','scripts/direct_guarantee.py','scripts/support_design.py',
           'results/value/prior/predictions.csv','results/value/budget/checks.json','results/value/budget/cells.csv',
           'results/value/protected/cells.csv','results/multicentre/lock/inventory.csv','data/raw/ly2024_smiles.csv']
    with (dest/'sources.sha256').open('w',encoding='utf-8',newline='') as f:
        for p in paths:
            f.write(hashlib.sha256(Path(p).read_bytes().replace(b'\r\n',b'\n')).hexdigest()+'  '+p+'\n')
    print('Rebuilt historical and restricted Gram matrices; verified 950-menu development scale.')

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--root',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True)
    a=p.parse_args()
    with rdBase.BlockLogs(),threadpool_limits(1):extract(a.root.resolve(),a.out.resolve())
