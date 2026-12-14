"""Descriptive pre-specified source subsets after scoring formula reference transfer."""
from argparse import ArgumentParser
from pathlib import Path
import pandas as pd

SOURCES={
   'LiteFold':('2018_García-Pindado','2021_Wang','2022_Lee'),
   'SWE':('2024_Hekking','2025_Luesch','2026_Cooper')
}


def run(out):
    t=pd.read_csv(out/'sources.csv')
    assert set(t.source)==set(SOURCES['LiteFold']+SOURCES['SWE'])
    keep={'all':tuple(sorted(set(t.source))),**SOURCES,
          'omit_Cooper':tuple(sorted(set(t.source)-{'2026_Cooper'}))}
    result=[]
    for name,keys in keep.items():
        groups=t[t.source.isin(keys)]
        for (radius,policy),g in groups.groupby(['radius','policy']):
            metric=['regret','hit']
            avg=g.groupby('source')[metric].mean().mean()
            end=g[g.pairs==g.pairs.max()][metric].mean()
            result.append((name,len(keys),radius,policy,*avg,*end))
    f=pd.DataFrame(result,columns=['subset','n_sources','radius','policy','mean_regret','mean_hit',
                                   'final_regret','final_hit'])
    f.to_csv(out/'subsets.csv',index=False,float_format='%.12g',lineterminator='\n')
    print(f[(f.radius==2)&(~f.policy.isin(['greedy','exchange']))].to_string(index=False))


if __name__=='__main__':
    parser=ArgumentParser()
    parser.add_argument('--out',type=Path,required=True)
    run(parser.parse_args().out)
