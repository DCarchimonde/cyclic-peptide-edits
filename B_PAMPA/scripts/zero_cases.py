"""B52. Two separate literature case series using structural updates from zero.

One donor study per run and one shared set of eight pairs per query series
and policy. All predictions precede readout. Literature cases were known
before the analysis, so these are descriptive checks on transport.
"""
from itertools import product
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs, rdBase
from threadpoolctl import threadpool_limits

import equivalent_edits as equiv
import external_ly as ly
import heldout_design as study
import paired_budget as budget
import support_challenge as controls
import support_design as base
import thorpe_panels as thorpe
import thorpe_predict as b41
from pair_chemistry import ROOT, edits_for, eligible

SEED = 2026121352
LY_TRUTH = ROOT / "configs/ly2024_transfer_endpoints.csv"
LY_BLOB = "c95d6a30039097fe672339f00e0eae615aa954cf"
FEATURES = ["pair_id", "parent_smiles", "variant_smiles", "parent_n_idx"]
TRACE, DOPT = "query_trace_binary", "d_opt_binary"
STREAMS = 32
REPORTS = ("zero_effects.csv", "zero_sources.csv", "zero_maps.csv")
LOCAL = ("zero_orders_local.csv", "zero_forecasts_local.csv")


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def ly_panel():
    # read_source has a download fallback. Require its original local B08 file.
    if not ly.SOURCE.is_file():
        raise FileNotFoundError("Restore data/raw/ly2024_smiles.csv from the original B08 run")
    graphs, stamp, _ = ly.read_source()
    rows = []
    for p, options in ly.PANELS.items():
        for c in options:
            if any(eligible(Chem.MolFromSmiles(graphs[k])) for k in (p, c)):
                raise ValueError("Ineligible Ly structure")
            site = edits_for(graphs[c])[0].get(graphs[p])
            if (site is not None) != (c[-1] in "cd"):
                raise ValueError("Unexpected Ly eligibility")
            if site is not None:
                rows.append(dict(group_id=p, pair_id=c, parent_smiles=graphs[p],
                                 variant_smiles=graphs[c], parent_n_idx=site[0]))
    if len(rows) != 6 or len({graphs[r["pair_id"]] for r in rows}) != 6:
        raise ValueError("Expected three distinct Ly binary panels")
    return pd.DataFrame(rows), graphs, stamp


def thorpe_maps(frame):
    # Only the parent-side index enters the kernel. Child-side alternatives
    # with the same parent index must not be counted as extra products.
    _, tab = equiv.expand(frame.assign(split="literature"))
    choices = []
    for row in frame.itertuples(index=False):
        possible = set(tab.loc[tab.pair_id.eq(row.pair_id), "parent_n_idx"])
        if row.parent_n_idx not in possible or len(possible) != row.multiplicity:
            raise ValueError("Thorpe parent mappings disagree with B40")
        choices.append([row.parent_n_idx, *sorted(possible - {row.parent_n_idx})])
    variants = [frame.assign(parent_n_idx=list(ix)) for ix in product(*choices)]
    if len(variants) != 4:
        raise ValueError("Expected four joint Thorpe parent-index assignments")
    return variants


def pool_for(frame, menus, ident, graphs):
    # Compare graph identity without stereochemistry as an added exclusion,
    # plus the B08 chiral whole and backbone linkage criteria.
    whole = set(graphs.values())
    skeleton = {thorpe.stripped(g) for g in whole}
    targets = [{thorpe.keys(g)[1] for g in group} for group in (whole, skeleton)]
    fps = [[ly.fingerprint(g) for g in group] for group in (whole, skeleton)]
    excluded, exact, linked = set(), set(), set()
    maxima = [0., 0.]
    for row in frame.itertuples(index=False):
        for graph in (row.parent_smiles, row.variant_smiles):
            for k, g in enumerate((graph, thorpe.stripped(graph))):
                if thorpe.keys(g)[1] in targets[k]:
                    exact.add(row.backbone_id)
                sim = max(DataStructs.BulkTanimotoSimilarity(ly.fingerprint(g), fps[k]))
                maxima[k] = max(maxima[k], sim)
                if sim >= .80:
                    linked.add(row.backbone_id)
    excluded.update(exact | linked)
    eligible_mask = ident[2] & menus["size"].eq(2).to_numpy()
    pool = np.flatnonzero(eligible_mask & ~menus.backbone_id.isin(excluded).to_numpy())
    n = menus.iloc[pool].backbone_id.nunique()
    if n < study.NBUY:
        raise ValueError("Too few unlinked donor backbones")
    meta = dict(query_backbones=len(skeleton), donor_eligible=int(eligible_mask.sum()),
                flat_match_backbones=len(exact), high_similarity_backbones=len(linked),
                excluded_backbones=len(excluded), pool=len(pool), pool_backbones=n,
                max_molecule_similarity=maxima[0], max_backbone_similarity=maxima[1])
    return pool, meta


def forecast(frame, targets, graphs, tag, idx):
    donors = frame[["source","series_id","split","parent_id","variant_id","group_id",
                    "protocol_id","backbone_id",*FEATURES]].copy()
    # B28 panel validation also checks donor endpoint availability.
    menus = base.groups(frame, base.SOURCES[tag["donor"]])
    ident = study.identities(donors, menus)
    pool, audit = pool_for(donors, menus, ident, graphs)
    start = len(donors)
    size = len(targets[0])
    q = np.arange(start, start+size)
    if size % 2 or any(list(t.group_id) != list(np.repeat(t.group_id.iloc[::2], 2)) for t in targets):
        raise ValueError("Query rows must contain ordered binary pairs")
    structure = pd.concat([donors[FEATURES]] + [t[FEATURES] for t in targets], ignore_index=True)
    gram = base.design_matrix(structure)
    extra = pd.DataFrame(dict(left=q[::2], size=2, backbone_id="query"))
    all_panels = pd.concat([menus[["left","size","backbone_id"]], extra], ignore_index=True)
    mask = np.arange(len(all_panels)) >= len(menus)
    sim = controls.parent_similarity(structure.iloc[:start+size], all_panels)
    zero = np.zeros(start+size)
    bb = menus.backbone_id.to_numpy()
    fixed = {f"random_{k:02}":budget.random_order(pool, bb, np.random.default_rng([SEED,idx,1,k]))
             for k in range(STREAMS)}
    plans, orders = [], []
    for m in range(len(targets)):
        ids = np.r_[np.arange(start), q + size*m]
        current = gram[np.ix_(ids, ids)]
        schedule = study.plans(all_panels, mask, pool, current, zero, sim,
                               np.random.default_rng([SEED,idx,0]))
        chosen = {TRACE:schedule[TRACE], DOPT:schedule[DOPT], **fixed}
        orders.extend(study._checked_orders(menus, mask[:len(menus)], pool, chosen, ident,
                                            dict(**tag, mapping=m)))
        plans.append((ids, chosen))
    # Read the committed donor differences after freezing every mapping and arm.
    starts = menus.left.to_numpy()
    records, mapping_rows = [], []
    reference, defaults = {}, plans[0][1]
    for m, ((ids, choices), target) in enumerate(zip(plans, targets, strict=True)):
        current = gram[np.ix_(ids, ids)]
        for name, order in choices.items():
            left = starts[order]
            measured = frame.iloc[left].variant_y.to_numpy(float) - frame.iloc[left+1].variant_y.to_numpy(float)
            score = base.adjust(current, zero[:,None], q, left, left+1, measured)[:,0]
            if not np.isfinite(score).all():
                raise ValueError("Nonfinite transfer score")
            if not m:
                reference[name] = score
                for j in range(0, size, 2):
                    records.append(dict(**tag, policy=name, parent=target.group_id.iat[j],
                        left=target.pair_id.iat[j], right=target.pair_id.iat[j+1],
                        predicted_gap=float(score[j]-score[j+1])))
            same = np.array_equal(order, defaults[name])
            delta = score[::2]-score[1::2]
            ref = reference[name][::2]-reference[name][1::2]
            def side(v):
                return (v>base.TOL).astype(int)-(v < -base.TOL).astype(int)
            mapping_rows.append(dict(**tag, mapping=m, policy=name, same_order=same,
                max_score_change=float(np.max(np.abs(score-reference[name]))),
                changed_decisions=int((side(delta)!=side(ref)).sum())))
    return records, orders, mapping_rows, dict(**tag, **audit, mappings=len(targets))


def endpoints(case):
    if case == "Thorpe":
        from thorpe_cases import OBS, CASES
        return {(p,c):OBS[c] for p,opts in CASES.items() for c in opts}, "log_Papp"
    raw = LY_TRUTH.read_bytes()
    lf = raw.replace(b"\r\n",b"\n")
    if LY_BLOB not in {hashlib.sha1(b"blob %d\0"%len(b)+b).hexdigest() for b in (lf,lf.replace(b"\n",b"\r\n"))}:
        raise ValueError("Restore the B17 Ly endpoint file")
    ref = pd.read_csv(LY_TRUTH)
    if len(ref)!=6:
        raise ValueError("Incomplete Ly endpoints")
    return {(r.parent,r.candidate):(-r.minus_log10_pe,r.reported_spread)
            for r in ref.itertuples(index=False)}, "log_Pe"


def assess(tab, case):
    truth, endpoint = endpoints(case)
    options = {(r.parent,k) for r in tab.itertuples(index=False) for k in (r.left,r.right)}
    if options != set(truth):
        raise ValueError("Published and predicted option sets differ")
    scored = []
    for (source, parent), g in tab.groupby(["donor","parent"]):
        a, b = g.left.iat[0], g.right.iat[0]
        if g.policy.duplicated().any() or not g.left.eq(a).all() or not g.right.eq(b).all():
            raise ValueError("Inconsistent prediction identities")
        ya, sa = truth[parent,a]
        yb, sb = truth[parent,b]
        gap = round(ya-yb,8)
        if not gap or not np.isfinite([ya,yb,sa,sb]).all():
            raise ValueError("Missing case ranking")
        for name, select, n in ((TRACE,g.policy.eq(TRACE),1),(DOPT,g.policy.eq(DOPT),1),
                                ("random_binary",g.policy.str.startswith("random_"),STREAMS)):
            d = g.loc[select,"predicted_gap"].to_numpy(float)
            if len(d)!=n or not np.isfinite(d).all():
                raise ValueError("Missing case forecast")
            left = np.where(np.abs(d)<=base.TOL,.5,(d>0).astype(float))
            hit = float(left.mean()) if gap>0 else float(1.-left.mean())
            scored.append(dict(publication=case, donor=source, parent=parent, policy=name, streams=n,
                left=a, right=b, endpoint=endpoint, observed_gap=gap, observed_best=a if gap>0 else b,
                ranges_overlap=abs(gap)<=sa+sb, below_both_spreads=abs(gap)<min(sa,sb),
                predicted_gap=d[0] if n==1 else None, left_choice_fraction=left.mean(),
                ties=int(np.count_nonzero(left==.5)), hit=hit, regret=abs(gap)*(1.-hit)))
    return scored


def main(out:Path,threads:int):
    if study.NBUY!=8 or base.RIDGE!=.25 or tuple(base.SOURCES)!=("2020_Townsend","2021_Kelly"):
        raise ValueError("Changed donor protocol")
    data,_ = base.frozen_inputs()
    records, orders, mapping, sources = [], [], [], []
    cases = {"Thorpe":(thorpe_maps(b41.inputs()), thorpe.build()[0])}
    issues, ly_stamp = {}, None
    try:
        panel, molecules, ly_stamp = ly_panel()
        cases["Ly"] = ([panel], molecules)
    except (OSError, ValueError, SystemExit) as exc:
        issues["Ly"] = str(exc)
    with threadpool_limits(limits=threads):
        for j,(case,(targets,graphs)) in enumerate(cases.items()):
            for i,source in enumerate(base.SOURCES):
                tag = dict(publication=case,donor=source)
                frame = data.loc[data.source.eq(source)].reset_index(drop=True)
                rows, bills, maps, meta = forecast(frame,targets,graphs,tag,2*j+i)
                records.extend(rows)
                orders.extend(bills)
                mapping.extend(maps)
                sources.append(meta)
    pd.DataFrame(orders).to_csv(out/LOCAL[0],index=False)
    path = out/LOCAL[1]
    pd.DataFrame(records).to_csv(path,index=False)
    locked = {name:sha(out/name) for name in LOCAL}
    table = pd.read_csv(path,dtype={"parent":str,"left":str,"right":str},float_precision="round_trip")
    results = []
    for case in cases:
        try:
            results.extend(assess(table.loc[table.publication.eq(case)], case))
        except (OSError, ValueError) as exc:
            issues[case] = type(exc).__name__ if isinstance(exc,OSError) else str(exc)
    if sha(path)!=locked[LOCAL[1]]:
        raise ValueError("Forecast file changed at readout")
    pd.DataFrame(results).to_csv(out/REPORTS[0],index=False)
    pd.DataFrame(sources).to_csv(out/REPORTS[1],index=False)
    checks = pd.DataFrame(mapping)
    checks["arm"] = checks.policy.where(~checks.policy.str.startswith("random_"),"random_binary")
    grouped = checks.groupby(["publication","donor","mapping","arm"],as_index=False).agg(
        streams=("policy","size"), same_orders=("same_order","sum"),
        max_score_change=("max_score_change","max"), changed_decisions=("changed_decisions","sum"))
    grouped.to_csv(out/REPORTS[2],index=False)
    ok = not issues and len(results)==30 and len(records)==340 and len(sources)==4
    result = dict(status="OK" if ok else "REVIEW", cases=len({r["parent"] for r in results}),
                  donors=2, rows=len(results), mapping_changes=int(checks.changed_decisions.sum()),
                  target_labels_used_for_prediction=0, validated_panels=0)
    report = dict(**result, issues=issues, seed=SEED, rdkit=rdBase.rdkitVersion,
        doi={"Ly":ly.DOI,"Thorpe":thorpe.DOI}, ly_structure_sha256=ly_stamp, ly_endpoint_blob=LY_BLOB,
        local_sha256=locked, budget="Eight distinct binary panels per policy, donor and query publication.",
        rule="Frozen structural kernel from zero. Average losses over 32 random orders after selecting sites.",
        filtering="Exclude donor backbones containing a flat molecular or stripped match or a chiral "
                  "whole/stripped fingerprint link >= 0.80. Counts include all options of donor parents.",
        mapping="B49 checks all distinct parent-index assignments in Thorpe. Mapping zero is the B41 default. "
                "Recompute acquisition and scores per assignment. Product-side indices do not enter this kernel.",
        scope="Five previously inspected literature panels. No pooling between publications or donors. "
              "Heuristic spread overlap is descriptive. Thorpe shares one provisional backbone.")
    (out/"zero_status.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n",encoding="utf-8")
    print("B_ZERO_CASES_{status} cases={cases} donors=2 mapping_changes={mapping_changes}".format(**result),flush=True)
    return result
