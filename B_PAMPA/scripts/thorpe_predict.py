"""B41. Freeze the Thorpe structure-only predictions before endpoint evaluation.

Two putative parent panels share one scaffold. Sites leading to the same graph
count as one product. The main alignment is the canonical inverse edit used in
B40. Alternate atom maps and the B12 ordinal checkpoints are diagnostics.
"""
import csv
import hashlib
import io
import json
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from rdkit import Chem, rdBase

from edit_metrics import TOL
from external_ly import checkpoint_digests
from fetch_edit_encoders import verify
from fit_edits import HEADS, eligible as encoder_eligible, molecule_bank, predict_frozen_head
from hosono_panel import b12_source
from pair_chemistry import ROOT, EDIT, canonical, edits_for, identity, write_csv
import thorpe_panels as source

ARCHIVE = ROOT / "results/switch_review"
LOCKS = {"thorpe_graphs.csv": "439b0e53ca6753e348dc7bd60fe49daebb1bcce38deecbeac8ae9c5d57a17926",
         "thorpe_sites.csv": "d9cc9ef3a985e3904f42cdaa651bf2813aa60cbecafdf64a58f7753a593b0906"}
PANELS = {"4.5": ("4.3","4.4"), "5.5": ("5.3","5.4")}
CHECKS = ("chem_site","explicit_edit")
FILES = ("thorpe_structure_only.csv","thorpe_heads.csv","thorpe_paths.csv")
HEAD_COLS = ("parent","candidate","model","outer","ordinal_score","rank","checkpoint_sha256")
PATH_COLS = ("parent","candidate","model","parent_n_idx","variant_n_idx","canonical_mapping","predicted_delta")


def digest(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle,"sha256").hexdigest()


def archive(name):
    lf = (ARCHIVE/name).read_bytes().replace(b"\r\n",b"\n")
    if LOCKS[name] not in {hashlib.sha256(x).hexdigest() for x in (lf,lf.replace(b"\n",b"\r\n"))}:
        raise ValueError("Restore the frozen B40 archive: "+name)
    return list(csv.DictReader(io.StringIO(lf.decode("utf-8-sig"))))


def inputs():
    graphs,sites = source.build()
    old = archive("thorpe_graphs.csv")
    if (source.PANELS!=PANELS or len(graphs)!=6 or len(old)!=6
            or {r["compound"] for r in old}!=set(graphs)):
        raise ValueError("B40 molecule set changed")
    for r in old:
        smi = graphs[r["compound"]]
        if (smi!=r["provisional_isomeric_smiles"] or identity(smi)!=r["graph_id"]
                or canonical(Chem.MolFromSmiles(smi))!=smi):
            raise ValueError("Stereospecific graph identity changed")
    if archive("thorpe_sites.csv")!=[{k:str(v) for k,v in row.items()} for row in sites]:
        raise ValueError("B40 site or atom assignments changed")
    rows = []
    for s in sites:
        p,c = s["parent"],s["variant"]
        i,j = edits_for(graphs[c])[0][graphs[p]][:2]
        if (i,j)!=(s["parent_n_idx"],s["variant_n_idx"]):
            raise ValueError("Edit did not round-trip")
        rows.append(dict(group_id=p,pair_id=c,parent_smiles=graphs[p],variant_smiles=graphs[c],
                         parent_n_idx=i,variant_n_idx=j,equivalent_positions=s["equivalent_positions"],
                         multiplicity=s["multiplicity"]))
    if (len(rows)!=4 or {(r["group_id"],r["pair_id"]) for r in rows}!=
            {(p,c) for p,children in PANELS.items() for c in children}):
        raise ValueError("Need two complete two-product panels")
    return pd.DataFrame(rows).sort_values(["group_id","pair_id"]).reset_index(drop=True)


def all_maps(frame):
    """Reproduce B40's reverse edits without collapsing atom-index ambiguity."""
    records = []
    for row in frame.itertuples(index=False):
        child = Chem.MolFromSmiles(row.variant_smiles)
        mappings = set()
        for _,_,j,methyl,_,_,_ in child.GetSubstructMatches(EDIT):
            mol = Chem.RWMol(child)
            mol.RemoveAtom(methyl)
            parent = mol.GetMol()
            Chem.SanitizeMol(parent)
            if canonical(parent)!=row.parent_smiles:
                continue
            order = json.loads(parent.GetProp("_smilesAtomOutputOrder"))
            i = order.index(j-int(j>methyl))
            restored = Chem.RWMol(Chem.MolFromSmiles(row.parent_smiles))
            restored.AddBond(i,restored.AddAtom(Chem.Atom(6)),Chem.BondType.SINGLE)
            Chem.SanitizeMol(restored)
            if canonical(restored)!=row.variant_smiles:
                raise ValueError("Alternate mapping cannot regenerate the product")
            mappings.add((i,j))
        main_map = (row.parent_n_idx,row.variant_n_idx)
        if main_map not in mappings or len({i for i,_ in mappings})!=row.multiplicity:
            raise ValueError("Unexpected number of distinct parent sites")
        for i,j in sorted(mappings):
            records.append(dict(row._asdict(),parent_n_idx=i,variant_n_idx=j,canonical_mapping=(i,j)==main_map))
    return pd.DataFrame(records)


def score(frame, bank, path):
    values = np.asarray(predict_frozen_head(frame,bank,path),dtype=float)
    if values.shape!=(len(frame),) or not np.isfinite(values).all():
        raise ValueError("Expected one finite prediction per row")
    return values


def alignment_scores(frame,bank,frozen,rows):
    alignments = all_maps(frame)
    checked,rejected = encoder_eligible(alignments,bank)
    if not rejected.empty or len(checked)!=len(alignments):
        raise ValueError("Incomplete atom map encoding")
    primary = {(r["candidate"],r["model"]):r["predicted_delta"] for r in rows}
    result = []
    for head in sorted(HEADS):
        values = score(checked,bank,frozen/(head+".pt"))
        for r,v in zip(checked.itertuples(),values,strict=True):
            if r.canonical_mapping and not np.isclose(v,primary[r.pair_id,head],atol=1e-5,rtol=1e-5):
                raise ValueError("Canonical mapping replay mismatch")
            result.append(dict(parent=r.group_id,candidate=r.pair_id,model=head,
                               parent_n_idx=r.parent_n_idx,variant_n_idx=r.variant_n_idx,
                               canonical_mapping=bool(r.canonical_mapping),predicted_delta=float(v)))
    return result


def rank_scores(frame, bank):
    folder = b12_source(None)
    folds = pd.read_csv(ROOT/"results/model/series_sensitivity/folds.csv",dtype=str)
    ids = sorted(folds.outer.unique())
    train = pd.read_csv(folder/"training.csv",dtype=str).set_index(["head","outer"],verify_integrity=True)
    if len(ids)!=8 or set(train.index)!={(h,k) for h in CHECKS for k in ids}:
        raise ValueError("Incomplete B12 checkpoint manifest")
    results = []
    for h in CHECKS:
        for outer in ids:
            path = folder/"fitted"/outer/(h+".pt")
            meta = torch.load(path,map_location="cpu",weights_only=True)
            if (meta["feature_head"]!=h or meta["score_type"]!="ordinal"
                    or int(meta["selected_epoch"])!=int(train.at[(h,outer),"epoch"])):
                raise ValueError("B12 checkpoint identity differs from its training manifest")
            checkpoint = digest(path)
            values = score(frame,bank,path)
            for parent,group in frame.groupby("group_id",sort=True):
                v = values[group.index]
                if len(v)!=2:
                    raise ValueError("Missing ordinal choice")
                for candidate,x in zip(group.pair_id,v,strict=True):
                    rank = 1.5 if abs(v[0]-v[1])<=TOL else (1.0 if x==max(v) else 2.0)
                    results.append(dict(parent=parent,candidate=candidate,model=h,outer=outer,
                                        ordinal_score=float(x),rank=rank,checkpoint_sha256=checkpoint))
    if len(results)!=64:
        raise ValueError("Incomplete B12 predictions")
    return results


def main(out:Path,threads:int=2):
    out = Path(out)
    out.mkdir(exist_ok=True,parents=True)
    if any((out/file).exists() for file in (*FILES,"thorpe_predict_status.json")):
        raise ValueError("B41 requires fresh prediction paths")
    frame = inputs()
    frozen = ROOT/"results/model/fitted"
    hashes = checkpoint_digests(frozen)
    if set(hashes)!={"chem_only","plain_fusion","chem_site","explicit_edit"}:
        raise ValueError("Expected four frozen B04 heads")
    weights = ROOT/"cache/weights"
    encoders = verify(weights,fetch=False)
    torch.set_num_threads(threads)
    bank = molecule_bank(frame,weights,out/"thorpe_features_local",threads)
    full,rejected = encoder_eligible(frame,bank,complete=True)
    if not rejected.empty or not frame.equals(full):
        rejected.to_csv(out/"thorpe_rejected_local.csv",index=False)
        raise ValueError("Missing or unsupported B41 edge. See thorpe_rejected_local.csv")
    rows = []
    for head in sorted(HEADS):
        values = score(full,bank,frozen/(head+".pt"))
        for r,v in zip(full.itertuples(),values,strict=True):
            rows.append(dict(parent=r.group_id,candidate=r.pair_id,model=head,predicted_delta=float(v),
                parent_graph=identity(r.parent_smiles),candidate_graph=identity(r.variant_smiles),
                equivalent_positions=r.equivalent_positions,multiplicity=r.multiplicity,
                checkpoint_sha256=hashes[head]))
    if len(rows)!=16 or len({(r["model"],r["parent"],r["candidate"]) for r in rows})!=16:
        raise ValueError("Incomplete B04 predictions")
    write_csv(out/FILES[0],sorted(rows,key=lambda r:(r["parent"],r["candidate"],r["model"])))
    diagnostics = {}
    try:
        heads = rank_scores(full,bank)
    except (Exception,SystemExit) as exc:
        heads = []
        diagnostics["B12"] = type(exc).__name__
    try:
        paths = alignment_scores(full,bank,frozen,rows)
    except (Exception,SystemExit) as exc:
        paths = []
        diagnostics["atom_maps"] = type(exc).__name__
    write_csv(out/FILES[1],heads,HEAD_COLS)
    write_csv(out/FILES[2],paths,PATH_COLS)
    result = dict(status="OK",heads=4,edges=4,panels=2,optional_heads=len(heads)//4,
                  b12_status="OK" if heads else "REVIEW",path_status="OK" if paths else "REVIEW",
                  path_maps=len(paths)//4,parent_sites=len({(r["parent"],r["parent_n_idx"]) for r in paths}),
                  assay_labels_used=0,fitted=0,sha256={f:digest(out/f) for f in FILES})
    packet = dict(**result,doi=source.DOI,rdkit=rdBase.rdkitVersion,archive=LOCKS,
                  code_sha256=digest(Path(__file__)),checkpoints=hashes,encoder_sha256=encoders,
                  optional_issues=diagnostics,scope="Retrospective structure-only inference on two related "
                  "panels. Count each product once using the B40 canonical alignment. B12 outputs are ordinal. "
                  "Alternative atom alignments are sensitivity analyses only.")
    (out/"thorpe_predict_status.json").write_text(json.dumps(packet,indent=2,allow_nan=False)+"\n",encoding="utf-8")
    print("B_THORPE_PREDICT_{status} edges={edges} heads={heads} B12={b12_status} "
          "atom_maps={path_status} assay_labels_used=0".format(**result),flush=True)
    return result
