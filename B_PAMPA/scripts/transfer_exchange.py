"""Seal the new design alongside the two previous B61 arms before unblinding."""
from collections import defaultdict

import numpy as np
import pandas as pd
import blind_transfer as previous
from blind_transfer import GRID,COLS,LOCAL,LOCK
import choice_value as cv
import contrast_features
import coverage_challenge as split
import heldout_design as study
import source_swap
import support_design as base
import target_exchange as ex
from pair_chemistry import write_csv

ARMS = (ex.PRIMARY,"d_opt_binary","d_opt_exchange","robust_choice")


def schedule(grams,starts,bb,queries):
    original = previous.schedule(grams,starts,bb,queries)
    greedy = original["d_opt_binary"]
    # Each panel is a separate deployment, so only the full query is used.
    bank,_ = ex.blocks(grams["full"],starts,[(i,n,"single") for i,n in queries])
    choice = ex.exchange(bank,greedy,bb)
    worlds,w = cv.prepare(grams,starts,queries,base.RIDGE)
    det,_ = cv.exchange(worlds,w,bb,greedy,volume=True)
    return dict(zip(ARMS,(choice,greedy,det,original["robust_choice"]),strict=True))


def seal(out,queries):
    # Every query panel gets its own paired reference experiment. Never
    # choose a donor study or decide to pool targets based on known responses.
    data,_ = base.frozen_inputs()
    connections, matrices, plans = {},{},{}
    for donor,n in base.SOURCES.items():
        frame = data.loc[data.source.eq(donor)].reset_index(drop=True)
        menus = base.groups(frame,n)
        ids = study.identities(frame,menus)
        pool = np.flatnonzero(ids[2] & (menus["size"].to_numpy()==2))
        bb = menus.backbone_id.to_numpy()[pool]
        starts = menus.left.to_numpy()[pool]
        border = len(frame)
        target = pd.DataFrame([r for _,rs in queries for r in rs])
        merged = pd.concat([frame[source_swap.STRUCTURE],target[source_swap.STRUCTURE]],ignore_index=True)
        full = base.design_matrix(merged)
        grams = {k:v for k,v in contrast_features.kernels(merged,full).items() if k in cv.WORLDS}
        matrices[donor] = full,frame
        for panel,rs in queries:
            orders = schedule(grams,starts,bb,[(border,len(rs))])
            key = panel+"|"+donor
            plans[key] = {}
            for method,index in orders.items():
                positions = starts[index]
                paid = np.column_stack((positions,positions+1)).ravel()
                if (len(set(bb[index]))!=8 or len(set(ids[-1][paid]))!=16 or len(set(ids[-2][paid]))!=16):
                    raise ValueError("External design budget violated")
                plans[key][method] = frame.pair_id.to_numpy()[paid].tolist()
            connections[key] = donor,panel,rs,border,{m:starts[ix] for m,ix in orders.items()},len(set(bb))
            border += len(rs)
        del grams
    split.write(out/LOCK,plans)
    fixed = split.sha(out/LOCK)
    rows,registry = [],[]
    for key,(donor,panel,rs,border,orders,banks) in connections.items():
        gram,frame = matrices[donor]
        q = np.arange(border,border+len(rs))
        y = frame.variant_y.to_numpy(float)
        zero = np.zeros((len(gram),1))
        top = defaultdict(list)
        for method,order in orders.items():
            for cost in GRID:
                a = order[:cost//2]
                scores = base.adjust(gram,zero,q,a,a+1,y[a]-y[a+1])[:,0]
                if not np.isfinite(scores).all():
                    raise ValueError("Invalid external score")
                chosen = np.isclose(scores,scores.max(),rtol=0,atol=base.TOL)
                top[cost].append(chosen)
                for r,score,prob in zip(rs,scores,chosen/chosen.sum(),strict=True):
                    rows.append(dict(panel=panel,pair_id=r["pair_id"],donor=donor,
                        policy=method,budget=cost,score=float(score),choice_probability=float(prob)))
        registry.append(dict(panel=panel,donor=donor,options=len(rs),distinct_support_backbones=banks,
            same_final_set=set(orders[ARMS[0]])==set(orders[ARMS[1]]),
            different_top_sets=sum(not np.array_equal(v[0],v[1]) for v in top.values())))
    if fixed!=split.sha(out/LOCK) or len(registry)!=2*len(queries):
        raise ValueError("Changed purchase schedule or missing donor")
    write_csv(out/LOCAL,rows,COLS)
    return registry,dict(orders=fixed,predictions=split.sha(out/LOCAL))


