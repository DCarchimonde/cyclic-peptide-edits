"""B_25. Reproduce the six archived comparisons, count physical identities and mask overlaps.

An acquisition block is an independent budget. Canonical isomeric SMILES ignore atom maps
but preserve charge and stereochemistry as recorded. No tautomer or stereo imputation.
"""
from pathlib import Path
import hashlib
import numpy as np
import pandas as pd
from rdkit import Chem
from threadpoolctl import threadpool_limits
import coverage_challenge as split
import support_design as base
import source_swap

FROZEN = {
    "summary":"268e8367c79fd3df5b74ab3c6f68c37fceffa1a680186a85d147e4a85c1b1857",
    "equal_cost":"42e58dc886a9dc051a59b66dfe11c33776f913d6f64a454a971754a539af212c",
    "transfer":"a6cac3bf65a722774b35be05353709aa9e4bcd0684db56cf516fff7a5e9ba6c7",
}


def references():
    refs = {}
    for label, digest in FROZEN.items():
        path = base.ROOT/"coverage_challenge"/("coverage_"+label+".csv")
        normalized = path.read_bytes().replace(b"\r\n",b"\n")
        if digest not in {hashlib.sha256(raw).hexdigest()
                          for raw in (normalized,normalized.replace(b"\n",b"\r\n"))}:
            raise ValueError("Use archived B22–24 files from this release")
        table = pd.read_csv(path)
        for row in table.loc[table.primary.astype(str).eq("True")].itertuples():
            if (row.target,row.stage) in refs or row.budget!=16:
                raise ValueError("Ambiguous primary comparison")
            refs[row.target,row.stage] = row
    if len(refs)!=6:
        raise ValueError("Expected six comparisons")
    return refs


def keys(frame,cache):
    def key(smiles):
        if smiles not in cache:
            mol = Chem.MolFromSmiles(smiles)
            if mol is None:
                raise ValueError("Cannot resolve a frozen graph")
            for atom in mol.GetAtoms():
                atom.SetAtomMapNum(0)
            cache[smiles] = Chem.MolToSmiles(mol,canonical=True,isomericSmiles=True)
        return cache[smiles]
    return frame.parent_smiles.map(key).to_numpy(),frame.variant_smiles.map(key).to_numpy()


def menus_for(frame,panels,cache,foreign):
    parents,variants = keys(frame,cache)
    records = {}
    if frame[["parent_id","variant_id"]].isna().any().any():
        raise ValueError("Missing molecule ID")
    ids = frame.variant_id.astype(str).to_numpy()
    for row in panels.itertuples():
        k = str(row.group_id)
        s = slice(row.left,row.left+row.size)
        if k in records or len(set(parents[s]))!=1 or not frame.group_id.iloc[s].astype(str).eq(k).all():
            raise ValueError("Panel alignment changed")
        parent = parents[row.left]
        records[k] = (tuple(ids[s]),tuple(variants[s]),str(row.parent_id),parent,
                      parent in foreign or not foreign.isdisjoint(variants[s]))
    return records


def audit_block(g,records,audit):
    paid_ids,paid_graphs,protocol_graphs,donors = set(),set(),set(),set()
    slots = 0
    for row in g.loc[g.measured].itertuples():
        ids,graphs,_,parent,_ = records[str(row.group_id)]
        if len(ids)!=row.options:
            raise ValueError("Menu size changed")
        paid_ids.update(ids)
        paid_graphs.update(graphs)
        protocol_graphs.update((row.protocol_id,v) for v in graphs)
        donors.add(parent)
        slots += len(graphs)
    if slots>16 or slots<=0:
        raise ValueError("Invalid budget")
    tag = dict(g.iloc[0][["target","rep","block","policy"]])
    mask = []
    for row in g.itertuples():
        ids,graphs,pid,parent,foreign = records[str(row.group_id)]
        overlap = (not paid_ids.isdisjoint(ids), not paid_graphs.isdisjoint(graphs),
                   pid in paid_ids or parent in paid_graphs, not donors.isdisjoint(graphs),
                   foreign, parent in donors)
        untouched = not row.measured and not any(overlap[:2])
        mask.append([not row.measured and v for v in overlap]+[untouched,untouched and not any(overlap)])
    columns = ("variant_id_seen","variant_graph_seen","parent_graph_or_id_seen",
               "option_was_paid_menu_parent","foreign_series_graph","same_parent_graph",
               "untouched","disjoint")
    flags = pd.DataFrame(mask,index=g.index,columns=columns)
    audit.append(dict(**tag,parents=len(g),bought=int(g.measured.sum()),slots=slots,
                      distinct_ids=len(paid_ids),distinct_graphs=len(paid_graphs),
                      distinct_protocol_graphs=len(protocol_graphs),repeated_slots=slots-len(paid_graphs),
                      unbought=int((~g.measured).sum()),**flags.sum().to_dict()))
    return g.assign(untouched=flags.untouched,disjoint=flags.disjoint)


def paired(source,table,refs,checks,results):
    def arm(policy):
        return table.loc[table.policy.eq(policy)].sort_values(["rep","group_id"]).reset_index(drop=True)
    a,b = arm("cover_gap"),arm("margin_matched")
    fields = ["rep","block","group_id","protocol_id","backbone_id"]
    if (not a[fields].equals(b[fields]) or a.duplicated(["rep","group_id"]).any()
            or len(a)!=20*base.SOURCES[source]):
        raise ValueError("Mismatched purchase frames")
    for stage,other,mode,baseline in (("B22",a,"reuse_residual","direct_only"),
                                      ("B23",b,"reuse_residual","reuse_residual"),
                                      ("B24",a,"cross_protocol","direct_only")):
        ref = refs[source,stage]
        common = ~a.measured & ~other.measured
        for scope,mask in [("original",a.rep.gt(0) if stage=="B23" else ~a.measured),
                           ("common_unbought",common),
                           ("no_purchased_variant",a.untouched & other.untouched),
                           ("graph_disjoint",a.disjoint & other.disjoint)]:
            x,y = a.loc[mask],other.loc[mask]
            row = dict(target=source,stage=stage,scope=scope,primary=scope=="no_purchased_variant",
                       control_policy=ref.control_policy,mode=mode,control_mode=baseline,
                       estimable=bool(len(x)),parents=x.group_id.nunique(),libraries=x.protocol_id.nunique())
            if x.empty:
                if scope=="original":
                    raise ValueError("Empty primary cohort")
                results.append(dict(**row,occurrences=0))
                continue
            loss,control = x["loss_"+mode],y["loss_"+baseline]
            hit,control_hit = x["hit_"+mode],y["hit_"+baseline]
            d = loss-control
            if not np.isfinite(np.stack([d,hit,control_hit])).all():
                raise ValueError("Missing score in paired comparison")
            effect = dict(regret=loss.mean(),control_regret=control.mean(),delta_regret=d.mean(),
                          hit=hit.mean(),control_hit=control_hit.mean(),delta_hit=(hit-control_hit).mean(),
                          occurrences=len(x))
            if scope=="original":
                for field,value in effect.items():
                    expected = getattr(ref,field)
                    checks.append(dict(target=source,stage=stage,metric=field,archived=expected,
                                       replay=value,match=np.isclose(expected,value,rtol=0,atol=1e-7)))
            by_rep = d.groupby(x.rep).mean()
            group = d.groupby(x.protocol_id).agg(["sum","size"])
            omit = (d.sum()-group["sum"])/(len(x)-group["size"]).replace(0,np.nan)
            results.append(dict(**row,**effect,repeats=len(by_rep),lower_repeats=int((by_rep < -1e-7).sum()),
                                library_equal_delta=d.groupby(x.protocol_id).mean().mean(),
                                omit_min=omit.min(),omit_max=omit.max()))


def main(out:Path,threads:int):
    refs = references()
    audit,results,checks,memory = [],[],[],{}
    cache = out/"purchase_replay"
    cache.mkdir(exist_ok=True)
    with threadpool_limits(limits=threads):
        data,archived = base.frozen_inputs()
        raw = pd.read_csv(base.ROOT/"pairs/edits.csv")
        for idx,source in enumerate(base.SOURCES):
            frame = data.loc[data.source.eq(source)].reset_index(drop=True)
            panels = base.groups(frame,base.SOURCES[source])
            other = raw.loc[raw.series_id.ne(frame.series_id.iloc[0])]
            foreign = set().union(*keys(other,memory))
            records = menus_for(frame,panels,memory,foreign)
            priors = frame[list(base.PRIORS)].to_numpy(float)
            y = frame.variant_y.to_numpy(float)
            base.verify_cold(panels,y,priors,archived)
            kernel = base.design_matrix(frame[source_swap.STRUCTURE])
            pieces = []
            for rep in range(1,21):
                part,_ = split.draw(cache,rep,idx,source,panels,kernel,priors[:,1],y)
                for _,g in part.loc[part.budget.eq(16)].groupby(["block","policy"],sort=False):
                    one = audit_block(g,records,audit)
                    if one.policy.iloc[0] in ("cover_gap","margin_matched"):
                        pieces.append(one)
                print(f"B25 {source} {rep}/20",flush=True)
            paired(source,pd.concat(pieces,ignore_index=True),refs,checks,results)
            del kernel
    bills = pd.DataFrame(audit)
    if len(bills)!=1000 or bills.duplicated(["target","rep","block","policy"]).any():
        raise ValueError("Incomplete bill audit")
    bills.to_csv(out/"entity_blocks_local.csv",index=False)
    g = bills.assign(duplicate_block=bills.repeated_slots.gt(0).astype(int)).groupby(["target","policy"])
    costs = g.sum(numeric_only=True).drop(columns=["rep","block"])
    costs["blocks"] = g.size()
    costs["mean_graphs"] = g.distinct_graphs.mean()
    costs["mean_slots"] = g.slots.mean()
    costs.to_csv(out/"entity_costs.csv")
    verified = pd.DataFrame(checks)
    verified.to_csv(out/"entity_replay.csv",index=False)
    effects = pd.DataFrame(results)
    effects.to_csv(out/"entity_effects.csv",index=False)
    count = int(verified.match.sum())
    valid = int(effects.loc[effects.primary,"estimable"].sum())
    status = dict(status="OK" if count==len(verified)==42 and valid==6 else "REVIEW",
                  replay=count,checks=len(verified),primary_estimable=valid,blocks=len(bills),
                  duplicate_blocks=int(bills.repeated_slots.gt(0).sum()),
                  graph_overlap_occurrences=int(bills.variant_graph_seen.sum()),
                  identity="RDKit canonical isomeric SMILES, atom maps removed",
                  budget_unit="independent purchase block",
                  foreign="either endpoint recorded in another series of the frozen edit table")
    split.write(out/"entity_status.json",status)
    print("B_ENTITY_{status} replay={replay}/{checks} duplicate_blocks={duplicate_blocks}".format(**status),flush=True)
    return status

