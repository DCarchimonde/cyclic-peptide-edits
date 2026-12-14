"""Verify saved tables, exclusions, threshold selections and optional upstream parity."""
import tempfile,sys,argparse,subprocess
from pathlib import Path
import pandas as pd
import numpy as np
from solve import HERE

def check(root):
    results=HERE/'results'
    with tempfile.TemporaryDirectory() as temp:
        for choice in (['offline','upstream'] if root else ['offline']):
            dest=Path(temp)/choice
            cmd=[sys.executable,'-B',str(HERE/'solve.py'),'--out',str(dest)]
            if choice=='upstream':cmd.extend(['--root',str(root)])
            output=subprocess.check_output(cmd,text=True)
            print(output.split('    criterion')[0].strip())
            for p in results.glob('*.csv'):
                src=pd.read_csv(p,keep_default_na=False)
                got=pd.read_csv(dest/p.name,keep_default_na=False)
                pd.testing.assert_frame_equal(src,got,rtol=0,atol=1e-10)
            print(choice,'tables verified',len(list(results.glob('*.csv'))))
    obj=pd.read_csv(results/'cells.csv',keep_default_na=False)
    assert len(obj)==1920
    slots=pd.read_csv(HERE/'inputs'/'slots.csv')
    exc=set(slots.loc[(slots.source=='2024_Ly')&slots.name.isin(['14c','14d','18c','18d']),'pair_id'])
    assert len(exc)==4
    for row in obj[obj.pool!='archive'].itertuples():
        assert not exc.intersection(row.bought.split())
    strict=obj[(obj.pool=='matched_Ly_time')&(obj.radius==0)]
    assert len(strict)==256
    x=pd.read_csv(results/'thresholds.csv')
    x=x[(x.pool=='matched_Ly_time')&(x.target==.02)&(x.radius==0)&(x.criterion=='all_deletions')].set_index('policy')
    assert x['items'].to_dict()=={'direct':26,'safe':31,'complete':31,'exposure':31}
    y=pd.read_csv(results/'ledger_template.csv')
    assert y.eligible_42.sum()==42 and not y[y.eligible_42==0].filter(regex='^mean_|^all_deletions_').to_numpy().any()
    for name in ['safe','exposure','complete']:
        assert (y.all_deletions_direct<=y['all_deletions_'+name]).all()
    assert (y.all_deletions_exposure==y.all_deletions_complete).all()
    print('PASS | 1,920 cells, 4 exclusions, 42 included products and four cost profiles verified')

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--root',type=Path)
    if not __debug__:raise SystemExit('Enable assertions')
    check(p.parse_args().root)
