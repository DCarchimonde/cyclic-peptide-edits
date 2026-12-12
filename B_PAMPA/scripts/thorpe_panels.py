"""B40. Provisional, structure-only audit of two related ent-verticilide series.

Source: https://doi.org/10.1039/D4SC02758B, backbone assignments for series 4 and 5.
The stereochemical assignment needs an independent check against the authors'
structures. No permeability values, trained models or downloads enter this audit.
"""
import csv
from collections import defaultdict
from functools import lru_cache
import hashlib
import json
from pathlib import Path

from rdkit import Chem, DataStructs, rdBase
from rdkit.Chem import Descriptors

from audit_pair_series import FP
from pair_chemistry import ROOT, canonical, edits_for, eligible, identity, write_csv

DOI = "10.1039/D4SC02758B"
NH = {"4.5": (1,3,5), "4.3": (1,3), "4.4": (1,5),
      "5.5": (2,4,8), "5.3": (2,8), "5.4": (4,8)}
PANELS = {"4.5": ("4.3","4.4"), "5.5": ("5.3","5.4")}
MIRROR_SHA = "af478487cffd11d79d0554662fccff40d4bdba9377d70d9ea6087a46db33db20"
NHS = Chem.MolFromSmarts("[N;H1;R]-[C;X4;R]-[C;X3;R](=O)")


def molecule(label):
    # Traverse N -> alpha C -> carbonyl. Odd sites carry methyl, even sites pentyl.
    parts = []
    for i in range(1,9):
        parts.append("N"+("1" if i==1 else "")+("" if i in NH[label] else "(C)"))
        parts.append("[C@H](C)" if i%2 else "[C@@H](CCCCC)")
        parts.append("C(=O)" if i<8 else "C1=O")
    mol = Chem.MolFromSmiles("".join(parts))
    if eligible(mol) or [len(r) for r in mol.GetRingInfo().AtomRings()]!=[24]:
        raise ValueError("Expected one fully specified 24-atom ring")
    centers = Chem.FindMolChiralCenters(mol, force=True, includeUnassigned=True)
    if [cip for _,cip in centers]!=["R","S"]*4:
        raise ValueError("Provisional alpha stereochemistry mismatch")
    nitrogen = [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum()==7]
    free = {hit[0] for hit in mol.GetSubstructMatches(NHS)}
    if len(nitrogen)!=8 or free!={nitrogen[i-1] for i in NH[label]}:
        raise ValueError("Backbone NH positions changed")
    if abs(Descriptors.MolWt(mol)-(863.20 if label in PANELS else 877.23))>0.12:
        raise ValueError("Average molecular weight outside the published range")
    return mol,nitrogen


def build():
    compounds = {name:molecule(name) for name in NH}
    graphs = {name:canonical(obj[0]) for name,obj in compounds.items()}
    if len(set(graphs.values()))!=6 or len({edits_for(g)[1] for g in graphs.values()})!=1:
        raise ValueError("Expected six structures sharing one de-NMe backbone")
    sites = []
    for parent,children in PANELS.items():
        mol,nitrogens = compounds[parent]
        by_graph = defaultdict(list)
        for pos in NH[parent]:
            changed = Chem.RWMol(mol)
            changed.AddBond(nitrogens[pos-1],changed.AddAtom(Chem.Atom(6)),Chem.BondType.SINGLE)
            Chem.SanitizeMol(changed)
            by_graph[canonical(changed)].append(pos)
        if (sorted(map(len,by_graph.values()))!=[1,2]
                or set(by_graph)!={graphs[c] for c in children}):
            raise ValueError("Rotational equivalence differs from the assignment")
        for child in children:
            positions = by_graph[graphs[child]]
            literal, = set(NH[parent])-set(NH[child])
            mapping = edits_for(graphs[child])[0].get(graphs[parent])
            if literal not in positions or mapping is None:
                raise ValueError("Not a reversible backbone N-methylation")
            sites.append(dict(parent=parent,variant=child,nominal_position=literal,
                              equivalent_positions="|".join(map(str,positions)),multiplicity=len(positions),
                              parent_n_idx=mapping[0],variant_n_idx=mapping[1],unique_option=True))
    return graphs,sites


@lru_cache(maxsize=32768)
def keys(text):
    mol = Chem.MolFromSmiles(text) if text else None
    if mol is None:
        return None
    return canonical(mol),Chem.MolToSmiles(mol,canonical=True,isomericSmiles=False)


def records(path):
    with path.open(encoding="utf-8-sig",newline="") as f:
        if path.suffix==".jsonl":
            for line in f:
                row = json.loads(line)["row"]
                yield str(row.get("Source") or ""), row.get("SMILES") or ""
        elif path.name=="edits.csv":
            for row in csv.DictReader(f):
                for token in ("parent_smiles","variant_smiles"):
                    yield row["source"],row[token]
        else:
            for row in csv.DictReader(f):
                yield row.get("source") or "",row["smiles"]


def inspect(path,targets,paired=False):
    stereo,plain = defaultdict(set),defaultdict(set)
    related,backs = set(),set()
    refs = [FP.GetFingerprint(Chem.MolFromSmiles(s)) for s in targets.values()]
    shared = edits_for(next(iter(targets.values())))[1]
    skeleton = FP.GetFingerprint(Chem.MolFromSmiles(shared))
    invalid = seen = labeled = 0
    thorpe = False
    for source,text in records(path):
        seen += 1
        labeled += int(bool(source.strip()))
        thorpe |= "thorpe" in source.lower() or DOI.lower() in source.lower()
        item = keys(text)
        if item is None:
            invalid += 1
            continue
        graph,flat = item
        if paired and source not in stereo[graph]:
            fp = FP.GetFingerprint(Chem.MolFromSmiles(graph))
            backbone = stripped(graph)
            if backbone==shared:
                backs.add(source)
            if (max(DataStructs.BulkTanimotoSimilarity(fp,refs))>=0.80
                    or DataStructs.TanimotoSimilarity(skeleton,back_fp(backbone))>=0.80):
                related.add(source)
        stereo[graph].add(source)
        plain[flat].add(source)
    if not stereo:
        raise ValueError("Missing reference structures")
    matches = {}
    for name,graph in targets.items():
        _,flat = keys(graph)
        matches[name] = dict(exact=graph in stereo,no_stereo=flat in plain)
    details = dict(rows=seen,missing_or_invalid=invalid,graphs=len(stereo),source_rows=labeled,
                   thorpe_label_seen=True if thorpe else (False if labeled==seen else None),
                   exact=sum(m["exact"] for m in matches.values()),
                   no_stereo=sum(m["no_stereo"] for m in matches.values()))
    if paired:
        details.update(exact_backbone_sources=sorted(backs),linked_sources=sorted(related|backs))
    return matches,details


@lru_cache(maxsize=12000)
def stripped(graph):
    return edits_for(graph)[1]


@lru_cache(maxsize=12000)
def back_fp(graph):
    return FP.GetFingerprint(Chem.MolFromSmiles(graph))


def main(out:Path,threads:int=2):
    graphs,sites = build()
    paths = dict(snapshot=ROOT/"data/processed/pampa.csv",paired=ROOT/"results/pairs/edits.csv")
    mirror = ROOT/"data/raw/litefold_pampa.jsonl"
    mirror_state = "absent"
    if mirror.is_file():
        mirror_state = "checksum_mismatch"
        if hashlib.sha256(mirror.read_bytes()).hexdigest()==MIRROR_SHA:
            mirror_state = "checked"
            paths["mirror"] = mirror
    rows = {name:dict(compound=name,role="parent" if name in PANELS else "variant",
                      nh_positions="|".join(map(str,NH[name])),mw=Descriptors.MolWt(Chem.MolFromSmiles(g)),
                      graph_id=identity(g),provisional_isomeric_smiles=g)
            for name,g in graphs.items()}
    checks = {}
    for key,path in paths.items():
        flags,checks[key] = inspect(path,graphs,paired=key=="paired")
        for name,r in flags.items():
            rows[name].update({key+"_"+k:v for k,v in r.items()})
    write_csv(out/"thorpe_graphs.csv",rows.values())
    write_csv(out/"thorpe_sites.csv",sites)
    info = dict(status="OK" if not any(x["missing_or_invalid"] for x in checks.values()) else "REVIEW",
                doi=DOI,panels=len(PANELS),unique_edges=len(sites),positional_edits=sum(s["multiplicity"] for s in sites),
                snapshot_exact=checks["snapshot"]["exact"],snapshot_no_stereo=checks["snapshot"]["no_stereo"],
                linked_series=len(checks["paired"]["linked_sources"]),shared_backbones=1,
                mirror=mirror_state,validated_panels=0,assay_labels_used=0)
    (out/"thorpe_status.json").write_text(json.dumps(dict(**info,checks=checks,rdkit=rdBase.rdkitVersion,
        rule="Frozen paired linkage uses whole or stripped fingerprint Tanimoto >= 0.80 or an identical stripped graph.",
        assumption="Odd D-Ala (R), even (S)-2-aminoheptanoyl. Structure and study independence require manual confirmation.",
        scope="Structural screen only. A missing match cannot establish novelty. Molecular weight cannot establish chirality."),
        indent=2,allow_nan=False)+"\n",encoding="utf-8")
    print("B_THORPE_{status} edges={unique_edges} snapshot={snapshot_exact} linked={linked_series} validated=0"
          .format(**info),flush=True)
    return info
