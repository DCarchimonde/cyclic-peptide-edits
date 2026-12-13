"""B61. Seal predictions on unseen structures, without external measurements.

A prediction file stays local. Only commitments, counts and exclusion reasons
are returned. This is a cross-study transfer test, distinct from selecting
reference pairs inside a wholly new study. No unblinding code is invoked.
"""
from collections import Counter, defaultdict
import csv
import json
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, rdBase
from threadpoolctl import threadpool_limits

import chembl_screen as screen
import choice_value as cv
import contrast_features
import coverage_challenge as split
import external_files as archive
import heldout_design as study
import source_swap
import support_design as base
from pair_chemistry import read_csv, write_csv

REPORTS = ("blind_registry.csv","blind_status.json")
INBOX = ("document","assay","molecule_chembl_id","canonical_smiles")
LOCAL = "blind_predictions_local.csv"
LOCK = "blind_orders_local.json"
COLS = ["panel","pair_id","donor","policy","budget","score","choice_probability"]
PUBLIC = ["panel","donor","options","distinct_support_backbones","same_final_set","different_top_sets"]
ARMS = ("robust_choice","d_opt_binary")
GRID = tuple(range(2,17,2))


def read_private(path):
    # Optional, deliberate input for a new source. Never discover files by glob.
    docs, by = {},defaultdict(dict)
    with path.open(encoding="utf-8-sig",newline="") as f:
        table = csv.DictReader(f)
        if tuple(table.fieldnames or ())!=INBOX:
            raise ValueError("Expected only "+",".join(INBOX))
        for r in table:
            if set(r)!=set(INBOX) or not all(r.values()):
                raise ValueError("Unrecognized field or empty identifier")
            doc = r["document"].lower().strip()
            key = (doc,r["assay"])
            docs[doc] = dict(year=0,doi=doc,pubmed_id="")
            if r["molecule_chembl_id"] in by[key]:
                raise ValueError("Duplicate original ID")
            by[key][r["molecule_chembl_id"]] = r
    if not docs:
        raise ValueError("Empty structural table")
    reports,rows = [],[]
    screen.compare(docs,by,Counter(),reports,rows)
    return rows


def groups(rows,stats):
    by = defaultdict(list)
    for r in rows:
        if r["structure_status"]=="manual_review":
            by[r["group_id"]].append(r)
    if not by:
        return []
    refs = []
    for name,n in (("snapshot",6941),("mirror",7298)):
        ref = [archive._keys(s) for s in archive._reference(name)]
        if len(ref)!=n or any(x is None for x in ref):
            raise ValueError("Incomplete development archive")
        refs.append([set(part) for part in zip(*ref)])
    keep = []
    for label,rs in sorted(by.items()):
        if (len(rs)<2 or len(rs)!=int(rs[0]["options"]) or len({r["parent_smiles"] for r in rs})!=1
                or len({r["pair_id"] for r in rs})!=len(rs)
                or len({r["parent_n_idx"] for r in rs})!=len(rs)):
            raise ValueError("Ambiguous candidate menu")
        graphs = {rs[0]["parent_smiles"],*(r["variant_smiles"] for r in rs)}
        if any(any(archive._overlap(graphs,index)) for index in refs):
            stats["additional_archive_overlap"] += 1
            continue
        keep.append((label,sorted(rs,key=lambda r:r["pair_id"])))
    return keep


def schedule(grams,starts,bb,queries):
    worlds,w = cv.prepare(grams,starts,queries,base.RIDGE)
    robust = cv.greedy(worlds,w,bb,study.NBUY)
    # Same residual-variance baseline and first-maximum tie rule as B28.
    remaining = worlds[0].r - base.RIDGE*np.eye(len(bb))
    ok = np.ones(len(bb),bool)
    det = []
    for _ in range(study.NBUY):
        j = study._choose(np.diag(remaining),bb,ok)
        study._subtract(remaining,j)
        det.append(j)
    return {ARMS[0]:robust,ARMS[1]:np.asarray(det,dtype=int)}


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
            different_top_sets=sum(not np.array_equal(*v) for v in top.values())))
    if fixed!=split.sha(out/LOCK) or len(registry)!=2*len(queries):
        raise ValueError("Changed purchase schedule or missing donor")
    write_csv(out/LOCAL,rows,COLS)
    return registry,dict(orders=fixed,predictions=split.sha(out/LOCAL))


def main(out:Path,threads:int,source=None):
    issues,stats,registry,pins = [],Counter(),[],{}
    if source is None:
        st = json.loads((out/screen.REPORTS[-1]).read_text(encoding="utf-8"))
        file = out/screen.LOCAL
        if split.sha(file)!=st["local_sha256"] or st["labels_unlocked"]:
            raise ValueError("Inconsistent structural screen")
        rows = read_csv(file)
        if st["issues"]:
            issues.append("incomplete_source_search")
    else:
        file = Path(source)
        rows = read_private(file)
    pins["structures"] = split.sha(file)
    with rdBase.BlockLogs(), threadpool_limits(limits=threads):
        queries = groups(rows,stats)
        if queries:
            registry,sealed = seal(out,queries)
            pins.update(sealed)
        else:
            issues.append("no_disjoint_structural_lead")
    write_csv(out/REPORTS[0],registry,PUBLIC)
    result = dict(status="REVIEW" if issues else "OK",sealed_panels=len(queries),donor_runs=len(registry),
                  validated_panels=0,labels_unlocked=False)
    split.write(out/REPORTS[1],dict(**result,issues=issues,counts=dict(stats),hashes=pins,policies=list(ARMS),
        code={p.name:split.sha(p) for p in sorted(Path(__file__).parent.glob("*.py"))},
        source="B58" if source is None else "structural_table",rdkit=rdBase.rdkitVersion,
        rule="Lock all query-specific choices using each donor separately. Each donor is a distinct budget.",
        limits="No protocol clearance, source independence certification or measured outcomes. Manual review required."))
    print("B_BLIND_{status} sealed={sealed_panels} donor_runs={donor_runs} validated=0".format(**result),flush=True)
    return result


if __name__=="__main__":
    import argparse
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--structures",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    a = p.parse_args()
    a.out.mkdir(parents=True,exist_ok=False)
    main(a.out,2,a.structures)
