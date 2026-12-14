"""B118. Prioritize a replicated maximal redistribution of neighboring NH counts."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
from rdkit import Chem
import design_benchmark as bench
import geometric_design as geom
from matched_context import features,select
import query_design as query

PRIMARY='supported'
K=8
PLAN=dict(use_donor=False,
    history='Development on the two historical studies after B115 and B117. No target outcomes or predictors in the acquisition function.',
    definition='Use three shells of neighboring NH counts, suppressing duplicate visits on short cycles. Among zero-sum changes, the largest squared norm is 6. Test if a common maximal direction has K distinct reference backbones.',
    policy='If a full panel of maximal redistributions is available in one direction, take the closest matches in the original kernel in that direction. Otherwise use the signed cross-geometry exchange criterion.',
    sensitivity='Ties, availability, matching versus volume, and the spectral exchange fallback.')
def gaps(frame):
    # In a six-unit ring the atom three units away is encountered twice.
    x=features(frame)
    for j,r in enumerate(frame.itertuples()):
        m=Chem.MolFromSmiles(r.parent_smiles)
        ring,=[z for z in m.GetRingInfo().AtomRings() if r.parent_n_idx in z and len(z)>=9]
        n=sum(m.GetAtomWithIdx(k).GetAtomicNum() in (7,8) for k in ring)
        if n<6:raise ValueError('At least six units required')
        if n==6:x[j,0]/=2
    return x

def direction(f):
    good=(f.sum(axis=1)==0)&((f*f).sum(axis=1)==6)
    return np.where(good,np.argmax(abs(f),axis=1),-1)

def support(f,bb):
    z=direction(f)
    n=np.array([len(np.unique(bb[z==j])) for j in range(3)])
    return z,n

def group(t,x,test,p):
    bb=t.menus.backbone_id.to_numpy()[p]
    a=t.menus.left.to_numpy()[p]
    u,v,w=query.query_contrasts(t.menus,test)
    r,c,_=geom.geometry(t.gram,a,u,v)
    z=2*(t.mix[:,a]-t.mix[:,a+1])-(t.gram[:,a]-t.gram[:,a+1])
    h=z[u]-z[v]
    _,b,noise=geom.residual_terms(c,h,w)
    f=x[a]-x[a+1]
    return bb,r,c,h,w,b,noise,f

def special(bb,r,c,h,w,f):
    z,n=support(f,bb)
    g=int(n.argmax())
    e=np.flatnonzero(z==g)
    if n[g]<K:return None
    # Align signs to a positive maximal component.
    s=np.sign(f[e,g])
    v=np.diag(r)[e]
    cols=c[:,e]*s
    center=cols.mean(1)
    y=h[:,e]*s
    cross=(w*center)@cols
    sim=cross/np.maximum(np.sqrt(w@(cols**2)),1.e-9)
    scores={'stable':-v,'diverse':v,'center':sim,'cross':w@(cols*y),'power':w@(cols**2),
            'mean':cross,'least':-(w@(cols**2)),'aligned':w@(np.sign(cols)*np.sign(center)[:,None])}
    return {k:select(e,bb,val) for k,val in scores.items()}

def build(t):
    x=gaps(t.frame)
    out={}
    for tag,test,p in t.layouts:
        bb,r,c,h,w,b,noise,f=group(t,x,test,p)
        sel=special(bb,r,c,h,w,f)
        d,z=np.linalg.eigh(b)
        pos=(z*np.maximum(d,0.))@z.T
        _,fallback=geom.spectral_order(r,b,bb)
        _,res=geom.spectral_order(r,b-noise,bb)
        _,spectral=geom.spectral_order(r,pos,bb)
        variants={'stable','diverse','center','cross','power','mean','least','aligned'}
        methods={PRIMARY if k=='stable' else k:p[fallback if sel is None else sel[k]] for k in sorted(variants)}
        methods.update(residual=p[res if sel is None else sel['stable']],positive=p[spectral if sel is None else sel['stable']])
        for key,a in methods.items():out.setdefault(key,[]).append(a)
    return {k:np.stack(v) for k,v in out.items()}

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out',type=Path,required=True)
    args=parser.parse_args()
    bench.run(args.out,PLAN,build,PRIMARY,module=Path(__file__))
