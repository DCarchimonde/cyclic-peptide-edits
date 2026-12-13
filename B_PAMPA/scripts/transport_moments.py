"""B87. Learn the signed value of one reference contrast for another site decision.

For each transfer direction only opposite-study contrasts are training labels.
No proposal ranks, learned B68 features or target measurements are features.
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd
import sklearn
from sklearn.ensemble import ExtraTreesRegressor
from threadpoolctl import threadpool_limits

import contrast_features as features
import coverage_challenge as split
import policy_features as feat
import policy_history as hist
import source_swap
import support_design as base
import transport_search as search

REPORTS = ("moment_training.csv","moment_status.json")
VIEWS = ("full","change","site","product_r3")
PARAM = dict(n_estimators=64,min_samples_leaf=128,max_features=.65,max_depth=11,
             random_state=860021,n_jobs=1)
SEED = 860019


def indexing(menus,identity):
    size = menus["size"].to_numpy()
    left = menus.left.to_numpy()
    owner,u,v = [],[],[]
    for group,(start,n) in enumerate(zip(left,size,strict=True)):
        i,j = np.triu_indices(n,1)
        u.extend(start+i)
        v.extend(start+j)
        owner.extend([group]*len(i))
    ref = np.flatnonzero((size==2) & identity[2])
    return tuple(np.asarray(x,dtype=int) for x in (owner,u,v,ref,left[ref]))


def representation(grams,u,v,a,b):
    """Reverse either contrast: features stay the same and alignment changes sign."""
    arrays,odd = [],[]
    for name in VIEWS:
        g = grams[name]
        aa,ab,ba,bb = (g[np.ix_(x,y)] for x,y in ((u,a),(u,b),(v,a),(v,b)))
        q = g[u,u]+g[v,v]-2*g[u,v]
        r = g[a,a]+g[b,b]-2*g[a,b]
        # Use an even representation plus oriented interaction coordinates.
        d = (aa+bb)-(ab+ba)
        dq = (aa+ab)-(ba+bb)
        dr = (aa+ba)-(ab+bb)
        den = np.sqrt(np.maximum(q[:,None]*r[None,:],1.e-18))
        arrays.extend(((aa+bb+ab+ba)*.25,np.abs(dq),np.abs(dr),
                       np.broadcast_to(q[:,None],d.shape),np.broadcast_to(r[None,:],d.shape)))
        odd.extend((d,d/den,dq*dr))
    orientation = np.zeros_like(d)
    for h in odd:
        use = (orientation==0) & (np.abs(h)>1.e-9)
        orientation[use] = np.sign(h[use])
    arrays.extend([orientation*h for h in odd])
    x = np.stack([np.round(a,8).astype(np.float32) for a in arrays],axis=2)
    if not np.isfinite(x).all():
        raise ValueError("Nonfinite moment inputs")
    return x,orientation


def structure(frame,menus,ids):
    data = frame[source_swap.STRUCTURE]
    grams = features.kernels(data,base.design_matrix(data))
    owner,u,v,ref,left = indexing(menus,ids)
    sample = (u[:48],v[:48],left[:64],left[:64]+1)
    x,z = representation(grams,*sample)
    for indices in ((1,0,2,3),(0,1,3,2)):
        x2,z2 = representation(grams,*(sample[i] for i in indices))
        if not np.allclose(x,x2,atol=1.e-6,rtol=0) or not np.array_equal(z,-z2):
            raise ValueError("Orientation test failed")
    x,z = representation(grams,u,v,left,left+1)
    return x,z,owner,u,v,ref,left


def legal(menus,ids,clean,owner,ref,z):
    bb = menus.backbone_id.to_numpy()
    p = menus.protocol_id.to_numpy()
    # Query and reference must not share either protocol or backbone.
    legal = clean[:,None] & clean[ref][None,:]
    for keys in (bb,p):
        legal &= keys[:,None]!=keys[ref][None,:]
    for sets in ids[:2]:
        by_token = {}
        for j,group in enumerate(ref):
            for token in sets[group]:
                by_token.setdefault(token,[]).append(j)
        for i,entry in enumerate(sets):
            for tok in entry:
                legal[i,by_token.get(tok,[])] = False
    return legal[owner] & (z!=0)


def fit(origin,other,bank,target_bank):
    frame,menus,ids = origin
    x,z,owner,u,v,ref,left = bank
    clean,purges = hist.eligible(origin,other)
    use = legal(menus,ids,clean,owner,ref,z)
    i,j = np.nonzero(use)
    bb = menus.backbone_id.to_numpy()
    if len(i)<1000 or not clean[owner[i]].all() or not clean[ref[j]].all():
        raise ValueError("Insufficient disjoint donor pairs")
    # Equal total weight per retained donor query parent.
    counts = np.bincount(owner[i],minlength=len(menus))
    weight = 1./counts[owner[i]]
    weight /= weight.mean()
    y = frame.variant_y.to_numpy(dtype=float)
    truth = .5*(y[u[i]]-y[v[i]])*np.sign(y[left[j]]-y[left[j]+1])*z[i,j]
    _,code = np.unique(bb,return_inverse=True)
    # Null flips all within-backbone effects together. Marginal magnitudes survive.
    sign = np.random.default_rng(SEED).choice([-1.,1.],size=int(code.max()+1))
    null = truth*sign[code[owner[i]]]*sign[code[ref[j]]]
    target_x,orient = target_bank[:2]
    if (not np.isfinite(truth).all() or np.array_equal(truth,null)
            or not np.allclose(np.abs(truth),np.abs(null))):
        raise ArithmeticError("Null or donor label integrity failure")
    training = x[i,j]
    result = []
    for label in (truth,null):
        model = ExtraTreesRegressor(**PARAM).fit(training,label,sample_weight=weight)
        pred = model.predict(target_x.reshape(-1,target_x.shape[-1])).reshape(orient.shape)
        result.append(orient*pred)
    row = dict(**purges,eligible=int(clean.sum()),parents=int((counts>0).sum()),examples=len(i),
               feature_count=x.shape[2],reversals=int((truth!=null).sum()),
               target_pairs=orient.size,target_zero_orientation=int((orient==0).sum()))
    return result,row


def path(out,target):
    return out/(target+"_moments_local.npz")


def main(out:Path,threads:int):
    prior = json.loads((out/search.REPORTS[0]).read_bytes())
    if (prior["status"]!="OK" or len(base.SOURCES)!=2 or base.RIDGE!=search.RIDGE or
            source_swap.STRUCTURE!=["pair_id","parent_smiles","variant_smiles","parent_n_idx"]):
        raise ValueError("Changed design inputs")
    frames = feat.load_inputs()
    banks,sha,rows = {},{},[]
    with threadpool_limits(limits=threads):
        for name,(frame,menus,ids) in frames.items():
            banks[name] = structure(frame,menus,ids)
        for name in frames:
            source, = (x for x in frames if x!=name)
            print(f"B87 {source} -> {name} fitting signed and shuffled controls",flush=True)
            (real,null),row = fit(frames[source],frames[name],banks[source],banks[name])
            if not np.isfinite(real).all() or not np.isfinite(null).all():
                raise ArithmeticError("Nonfinite transfer matrix")
            rows.append(dict(target=name,donor=source,**row))
            p = path(out,name)
            np.savez_compressed(p,real=real,null=null,donor=source,target=name,
                                pair_ids=frames[name][0].pair_id.to_numpy(dtype=str))
            sha[name] = split.sha(p)
    pd.DataFrame(rows).to_csv(out/REPORTS[0],index=False)
    result = dict(status="OK",directions=len(rows),examples=sum(r["examples"] for r in rows))
    split.write(out/REPORTS[1],dict(**result,models=PARAM,sklearn=sklearn.__version__,views=VIEWS,
                core_inputs=base.ARCHIVE,null_seed=SEED,hashes=sha,report_sha256=split.sha(out/REPORTS[0]),
                units="Ordered query-contrast and reference examples, highly dependent. Each donor query parent "
                      "has equal total weight. Features are structural. Opposite development study only."))
    print("B_TRANSPORT_MOMENTS_OK directions={directions} examples={examples}".format(**result),flush=True)
    return result
