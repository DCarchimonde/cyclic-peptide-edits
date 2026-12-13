"""B49. Check whether equivalent atom mappings can change the selected product.

All scores use the original frozen B04 models. Rank distinct products once
per panel. No permeability values are needed for the graph or model checks.
"""
from collections import defaultdict
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, rdBase
import torch

from edit_metrics import TOL
from pair_chemistry import EDIT, ROOT, canonical, identity
import support_design as base
import thorpe_predict as b41

PIN = "7235dc7695305510339e88f3650b18dfed4bc0564c7699a3ed8585bbddd422c2"
FIELDS = ["group_id", "pair_id", "parent_smiles", "variant_smiles", "parent_n_idx", "variant_n_idx"]
ROLES = {"train":"fitting", "valid":"epoch_selection", "test":"held_out",
         "literature":"related_retrospective_cases"}
EPS = 1.e-5


def reference():
    path = base.ROOT/"reference_review/thorpe_structure_only.csv"
    lf = path.read_bytes().replace(b"\r\n", b"\n")
    if PIN not in {hashlib.sha256(b).hexdigest() for b in (lf, lf.replace(b"\n", b"\r\n"))}:
        raise ValueError("Restore the archived B41 structure-only predictions")
    ref = pd.read_csv(path, dtype=str).set_index(["parent", "candidate", "model"], verify_integrity=True)
    if len(ref) != 16:
        raise ValueError("Incomplete B41 reference")
    return ref


def rooted(mol, i):
    """Mark a single nucleus so canonical stereo identity includes its orbit."""
    copy = Chem.Mol(mol)
    copy.GetAtomWithIdx(int(i)).SetAtomMapNum(1)
    return canonical(copy)


def graph(smi):
    mol = Chem.MolFromSmiles(smi)
    if mol is None or any(atom.GetAtomMapNum() for atom in mol.GetAtoms()):
        raise ValueError("Expected a valid unmapped molecule")
    return mol


def maps(parent, parent_key, orbits, row):
    child = graph(row.variant_smiles)
    child_key = canonical(child)
    matches = child.GetSubstructMatches(EDIT, uniquify=False, maxMatches=10000)
    if len(matches) >= 10000:
        raise ValueError("Cannot certify complete inverse-edit enumeration")
    pairs = set()
    # A canonical reverse edit alone can discard other parent automorphisms.
    for j, methyl in sorted({(hit[2], hit[3]) for hit in matches}):
        rev = Chem.RWMol(child)
        rev.RemoveAtom(methyl)
        Chem.SanitizeMol(rev)
        if canonical(rev) != parent_key:
            continue
        indices = orbits.get(rooted(rev, j - int(methyl < j)), [])
        if not indices:
            raise ValueError("Inverse edit lacks a rooted parent match")
        for i in indices:
            restored = Chem.RWMol(parent)
            restored.AddBond(i, restored.AddAtom(Chem.Atom(6)), Chem.BondType.SINGLE)
            Chem.SanitizeMol(restored)
            if canonical(restored) != child_key or rooted(restored, i) != rooted(child, j):
                raise ValueError("Edited graph or tagged nitrogen failed the add-back check")
            pairs.add((i, j))
    original = int(row.parent_n_idx), int(row.variant_n_idx)
    if original not in pairs:
        raise ValueError("Original mapping absent from verified graph orbits: " + str(row.pair_id))
    if row.split == "literature" and len({i for i, _ in pairs}) != int(row.multiplicity):
        raise ValueError("Published positional multiplicity disagrees with the graph")
    return sorted(pairs)


def expand(frame):
    census, records = [], []
    for n, (gid, group) in enumerate(frame.groupby("group_id", sort=True), 1):
        if (len(group) < 2 or group.parent_smiles.nunique() != 1 or group.split.nunique() != 1
                or group.variant_smiles.duplicated().any() or group.pair_id.duplicated().any()):
            raise ValueError("Incomplete or duplicate panel")
        parent = graph(group.parent_smiles.iloc[0])
        parent_key = canonical(parent)
        orbits = defaultdict(list)
        for atom in parent.GetAtoms():
            if atom.GetAtomicNum() == 7:
                i = atom.GetIdx()
                orbits[rooted(parent, i)].append(i)
        detail, ambiguous, parent_multi, child_multi = [], 0, 0, 0
        for row in group.itertuples(index=False):
            valid = maps(parent, parent_key, orbits, row)
            ambiguous += int(len(valid) > 1)
            parent_multi += int(len({i for i, _ in valid}) > 1)
            child_multi += int(len({j for _, j in valid}) > 1)
            for i, j in valid:
                detail.append(dict(group_id=gid, pair_id=row.pair_id, split=row.split,
                                   parent_smiles=row.parent_smiles, variant_smiles=row.variant_smiles,
                                   parent_n_idx=i, variant_n_idx=j,
                                   original=(i, j) == (row.parent_n_idx, row.variant_n_idx)))
        census.append(dict(group_id=gid, split=group.split.iloc[0], products=len(group),
                           maps=len(detail), ambiguous_products=ambiguous, ambiguous=ambiguous > 0,
                           multi_parent_sites=parent_multi, multi_child_sites=child_multi))
        if ambiguous:
            records.extend(detail)
        if n % 200 == 0:
            print(f"B49 graph audit {n} panels", flush=True)
    return pd.DataFrame(census), pd.DataFrame(records)


def score(frame, weights, frozen, cache, threads):
    bank = b41.molecule_bank(frame, weights, cache, threads)
    checked, rejected = b41.encoder_eligible(frame, bank, complete=True)
    if len(rejected) or not checked.equals(frame.reset_index(drop=True)):
        raise ValueError("A complete panel could not be encoded across all valid maps")
    for model in b41.HEADS:
        checked[model] = b41.score(checked, bank, frozen/(model + ".pt"))
    return checked


def replay(frame, ref, hashes):
    checks = []
    for row in frame.loc[frame.original].itertuples(index=False):
        for model in b41.HEADS:
            r = ref.loc[(row.group_id, row.pair_id, model)]
            if (r.checkpoint_sha256 != hashes[model] or r.parent_graph != identity(row.parent_smiles)
                    or r.candidate_graph != identity(row.variant_smiles)):
                raise ValueError("Checkpoint or graph differs from B41")
            v, expected = float(getattr(row, model)), float(r.predicted_delta)
            checks.append(dict(parent=row.group_id, candidate=row.pair_id, model=model,
                               archived=expected, observed=v, match=abs(v - expected) <= EPS))
    return checks


def decisions(frame):
    rows = []
    for gid, g in frame.groupby("group_id", sort=True):
        original = g.loc[g.original].set_index("pair_id", verify_integrity=True).sort_index()
        names = original.index.to_numpy()
        if len(names) < 2 or set(names) != set(g.pair_id):
            raise ValueError("Missing canonical option")
        for head in b41.HEADS:
            t = g.groupby("pair_id", sort=True)[head].agg(["mean", "min", "max"]).reindex(names)
            old = original[head].to_numpy(float)
            mean, lo, hi = t.to_numpy(float).T
            spread = float(np.max(hi - lo))
            # Heads without per-site inputs must be invariant up to roundoff.
            if head in ("chem_only", "plain_fusion"):
                if spread > EPS:
                    raise ValueError("Global features changed across equivalent local indices")
                mean = lo = hi = old
            top = lambda x: "|".join(names[x >= x.max() - TOL])
            # Each distinct product can use any one of its valid maps. The
            # extrema give exact top sets without enumerating a Cartesian grid.
            other_lo = np.array([np.delete(lo, i).max() for i in range(len(lo))])
            other_hi = np.array([np.delete(hi, i).max() for i in range(len(hi))])
            possible = "|".join(names[hi >= other_lo - TOL])
            always = "|".join(names[lo >= other_hi - TOL])
            unique = "|".join(names[lo > other_hi + TOL])
            row = dict(group_id=gid, split=g.split.iloc[0], model=head, products=len(t), maps=len(g),
                       canonical_top=top(old), mean_top=top(mean), possible_top=possible,
                       always_top=always, robust_single_top=unique, top_set_varies=possible != always,
                       mean_changes_top=top(old) != top(mean), max_score_range=spread)
            if g.split.iloc[0] == "literature":
                if tuple(names) != b41.PANELS[gid]:
                    raise ValueError("Unexpected Thorpe option order")
                row.update(left=names[0], right=names[1], canonical_margin=old[0] - old[1],
                           mean_margin=mean[0] - mean[1], min_margin=lo[0] - hi[1],
                           max_margin=hi[0] - lo[1])
            rows.append(row)
    return pd.DataFrame(rows)


def summary(census, reviews):
    rows = []
    for split, group in census.groupby("split", sort=True):
        for model in b41.HEADS:
            scored = reviews.loc[reviews.split.eq(split) & reviews.model.eq(model)]
            if set(scored.group_id) != set(group.loc[group.ambiguous, "group_id"]):
                raise ValueError("Incomplete panel coverage for " + model)
            rows.append(dict(split=split, role=ROLES[split], model=model, panels=len(group),
                products=int(group.products.sum()), ambiguous_products=int(group.ambiguous_products.sum()),
                multi_parent_sites=int(group.multi_parent_sites.sum()),
                multi_child_sites=int(group.multi_child_sites.sum()), ambiguous_panels=len(scored),
                top_set_varies=int(scored.top_set_varies.sum()),
                mean_changes_top=int(scored.mean_changes_top.sum()),
                robust_single_among_ambiguous=int(scored.robust_single_top.ne("").sum())))
    return rows


def main(out: Path, threads: int):
    ref = reference()
    frozen, weights = ROOT/"results/model/fitted", ROOT/"cache/weights"
    hashes = b41.checkpoint_digests(frozen)
    b41.verify(weights, fetch=False)
    torch.set_num_threads(threads)
    literature = b41.inputs().assign(split="literature")
    cases, expanded = expand(literature)
    external = score(expanded, weights, frozen, out/"map_thorpe_features_local", threads)
    checks = replay(external, ref, hashes)
    data, _ = base.frozen_inputs()
    base_frame = data[FIELDS + ["split"]].copy()
    if (base_frame.split.isna().any() or not set(base_frame.split) <= {"train", "valid", "test"}
            or base_frame.group_id.nunique() != 1103):
        raise ValueError("Unexpected benchmark splits")
    panels, alternatives = expand(base_frame)
    scored = [external]
    if not alternatives.empty:
        scored.append(score(alternatives, weights, frozen, out/"map_features_local", threads))
    census = pd.concat([panels, cases], ignore_index=True)
    detail = pd.concat(scored, ignore_index=True)
    review = decisions(detail)
    case_results = review.loc[review.split.eq("literature")]
    pd.DataFrame(summary(census, review)).to_csv(out/"map_summary.csv", index=False)
    case_results.to_csv(out/"map_thorpe.csv", index=False)
    pd.DataFrame(checks).to_csv(out/"map_replay.csv", index=False)
    local = {}
    for name, tab in (("census", census), ("panels", review),
                      ("scores", detail.drop(columns=["parent_smiles", "variant_smiles"]))):
        path = out/("map_" + name + "_local.csv.gz")
        tab.to_csv(path, index=False, compression="gzip")
        local[path.name] = b41.digest(path)
    good = sum(int(r["match"]) for r in checks)
    focal = case_results.loc[case_results.group_id.eq("4.5") & case_results.model.eq("chem_site")]
    ok = (good == len(checks) == 16 and len(case_results) == 8 and len(panels) == 1103
          and len(focal) == 1 and len(review) == 4 * int(census.ambiguous.sum()))
    result = dict(status="OK" if ok else "REVIEW", parents=len(panels), cases=len(cases),
                  replay=good, checks=len(checks), ambiguous=int(panels.ambiguous.sum()),
                  thorpe45_sensitive=bool(focal.top_set_varies.iloc[0]) if ok else None)
    meta = dict(**result, reference_sha256=PIN, checkpoints=hashes, rdkit=rdBase.rdkitVersion,
        local_sha256=local, assay_labels_used=0, fitted=0, score_tie_tolerance=TOL, replay_tolerance=EPS,
        mapping="Stereo-canonical match on one tagged nitrogen after methyl removal and after add-back.",
        units="Equal weight per distinct (parent N, product N) index pair within each unique product.",
        rules="Possible top uses any map. Always top includes ties under every map choice. "
              "Robust single top is strictly best under all independent choices. Margins are left minus right.",
        limits="Only ambiguous panels undergo inference. Global heads use canonical scores after numerical "
               "invariance checks. B04 split roles are separate. Results describe mapping sensitivity only.")
    (out/"map_status.json").write_text(json.dumps(meta, indent=2, allow_nan=False)+"\n", encoding="utf-8")
    print("B_EQUIVALENT_{status} replay={replay}/{checks} ambiguous={ambiguous}/{parents} "
          "thorpe45_sensitive={thorpe45_sensitive}".format(**result), flush=True)
    return result
