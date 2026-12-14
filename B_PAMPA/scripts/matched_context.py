"""B117. Select a context contrast at matched fingerprint distance."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
from rdkit import Chem
import design_benchmark as bench
from prediction_design import contrasts
from ring_context import context
from query_design import contrast_kernel

PRIMARY='ratio'
PLAN=dict(use_donor=False,
    history='Development after inspection of the best and most common individual contrasts on the two development sets. No target labels or teacher predictions in the algorithm.',
    question='Do pairs contrasting context while matching local chemistry generalize to unseen protocols?',
    policy='Rank reference pairs by squared contrast in direction-averaged context per unit of regularized fingerprint contrast. Break ties by archive order and skip previously purchased backbones.',
    diagnostics='Compare alternative measures of separation, agreement and projection onto query directions, with a range of penalties on fingerprint contrast.')
def select(p,b,score):
    ix=p[np.argsort(-np.round(score,12),kind='stable')]
    first=np.unique(b[ix],return_index=True)[1]
    return ix[np.sort(first)[:8]]

def features(frame):
    z=[context(Chem.MolFromSmiles(row.parent_smiles),row.parent_n_idx) for row in frame.itertuples()]
    nh=np.array([[s[0]=='NH' for s in a] for a in z],float)
    return nh[:,:3]+nh[:,:3:-1]

def build(t):
    b=pd.factorize(t.menus.backbone_id,sort=True)[0]
    starts=t.menus.left.to_numpy()
    out={}
    x=features(t.frame)
    u=np.unique(np.concatenate([p for _,_,p in t.layouts]))
    m=starts[u]
    g=t.gram[:,m]-t.gram[:,m+1]
    h=2*(t.mix[:,m]-t.mix[:,m+1])-g
    diag=lambda a:np.diag(a[m]-a[m+1]).clip(0)
    volume=diag(g)
    height=diag(h)
    for _,test,p in t.layouts:
        ix=np.searchsorted(u,p)
        i,j,w=contrasts(t.menus,test)
        c=(g[i]-g[j])[:,ix]
        d=(h[i]-h[j])[:,ix]
        v=volume[ix]+.25
        l=height[ix]
        inner=w@(c*d)
        length=np.sqrt(w@(c*c))
        power=np.sqrt(w@(d*d))
        term=np.maximum(length*power,1.e-9)
        cosine=inner/term
        agree=w@(np.sign(np.round(c,12))*np.sign(np.round(d,12)))
        f=x[m[ix]]-x[m[ix]+1]
        scores={PRIMARY:l/v,'no_match':l,'matching':-v,'binary':(f*f).sum(1)/v,
                'contrast_agree':l*agree/v, 'weighted_cosine':l*cosine/v,
                'cosine':cosine,'alignment':agree,'coupling':inner,
                'context_per_length':l/np.maximum(length,1.e-6),'cosine_cover':cosine*power,
                'coverage':power/v,'average':(w@abs(d))/v,'magnitude':power,'absolute':w@abs(d)}
        for e in (1,2,3,4):
            scores['inner_'+str(e)]=inner/v**e
            scores['joint_'+str(e)]=l*inner/v**e
            scores['energy_'+str(e)]=l*power/v**e
            scores['match_'+str(e)]=l/v**(e+1)
        for key,s in scores.items():
            out.setdefault(key,[]).append(select(p,b,s))
    return {k:np.stack(v) for k,v in out.items()}

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out',type=Path,required=True)
    args=parser.parse_args()
    bench.run(args.out,PLAN,build,PRIMARY,module=Path(__file__))
