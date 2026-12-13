"""B59. Structure-only feasibility check of two pinned CycDelta manifests.

The original files stay in the local cache. Use only input_smiles, never
pool sources, and never train or evaluate a predictor on these cases.
"""
from collections import defaultdict
from functools import lru_cache
import csv
import hashlib
import io
import json
from pathlib import Path
from urllib.request import Request, urlopen

from rdkit import Chem, rdBase

from pair_chemistry import ROOT, EDIT, canonical, edits_for, eligible, write_csv

COMMIT = "0a686c93f4b10fd3318e39f38893cdc9cbd0a848"
FOLDER = "data/data_split/holdout_split/"
ORIGIN = "https://raw.githubusercontent.com/cyclontx/CycDelta/"+COMMIT+"/"+FOLDER
FILES = {
    "Merz": ("merz_data_our_process_manifest.json",47487,
             "0364445fa033808c1995e5bf18aca832e862817b","method_unverified"),
    "Nielsen": ("nielsen_data_our_process_manifest.json",217542,
                "b8e9eaf7e2210591583dd31120b60899316f95cc","CAPA_only"),
}
CACHE = ROOT/"cache/b59"
SNAPSHOT = "c8bc06e5e2e79e21d4cd252a58c2cc21b108c508"
MIRROR = "af478487cffd11d79d0554662fccff40d4bdba9377d70d9ea6087a46db33db20"
REPORTS = ("external_files.csv","external_screens.csv","external_status.json")
KEYS = ("full","backbone","flat_full","flat_backbone")


def _blob(raw):
    return hashlib.sha1(b"blob %d\0" % len(raw)+raw).hexdigest()


def _manifest(name,length,pin):
    path = CACHE/name
    if path.is_file():
        raw = path.read_bytes()
        if len(raw)!=length or _blob(raw)!=pin:
            raise ValueError("cache_checksum")
        return raw,"cache"
    url = ORIGIN+name
    api = "https://api.github.com/repos/cyclontx/CycDelta/contents/"+FOLDER+name+"?ref="+COMMIT
    for location in (url,api):
        headers = {"Accept":"application/vnd.github.raw+json","User-Agent":"B59-structure-check"}
        try:
            with urlopen(Request(location,headers=headers),timeout=18) as response:
                raw = response.read(length+1)
        except (OSError,ValueError):
            continue
        if len(raw)==length and _blob(raw)==pin:
            path.parent.mkdir(parents=True,exist_ok=True)
            partial = path.with_suffix(".part")
            partial.write_bytes(raw)
            partial.replace(path)
            return raw,"download"
    raise ValueError("download_or_checksum")


def _structures(raw):
    rows = json.loads(raw)["records"]
    if isinstance(rows,dict):
        rows = list(rows.values())
    if not isinstance(rows,list) or not rows:
        raise ValueError("missing_structure_records")
    molecules = [row.get("input_smiles") for row in rows]
    tokens = [s.strip() for s in molecules if isinstance(s,str) and s.strip()]
    return tokens,len(rows)-len(tokens)


def _reference(source):
    if source=="snapshot":
        raw = (ROOT/"data/processed/pampa.csv").read_bytes().replace(b"\r\n",b"\n")
        if SNAPSHOT not in {_blob(raw),_blob(raw.replace(b"\n",b"\r\n"))}:
            raise ValueError("snapshot_checksum")
        rows = csv.reader(io.StringIO(raw.decode("utf-8-sig"),newline=""))
        idx = next(rows).index("smiles")
        return [r[idx] for r in rows]
    path = ROOT/"data/raw/litefold_pampa.jsonl"
    if not path.exists():
        from expanded_sources import MIRROR as source_record
        from fetch_data import fetch
        if source_record["sha256"]!=MIRROR:
            raise ValueError("mirror_checksum")
        fetch(source_record,timeout=24)
    raw = path.read_bytes()
    if hashlib.sha256(raw).hexdigest()!=MIRROR:
        raise ValueError("mirror_checksum")
    return [json.loads(line)["row"]["SMILES"] for line in raw.splitlines() if line.strip()]


@lru_cache(maxsize=20000)
def _keys(text):
    mol = Chem.MolFromSmiles(text)
    if mol is None or not mol.GetNumAtoms():
        return None
    for a in mol.GetAtoms():
        a.SetAtomMapNum(0)
    # Match pair_chemistry.edits_for stripping without enumerating thousands
    # of add-back paths for the reference libraries.
    changes = {match[3] for match in mol.GetSubstructMatches(EDIT)}
    stripped = Chem.RWMol(mol)
    for k in sorted(changes,reverse=True):
        stripped.RemoveAtom(k)
    Chem.SanitizeMol(stripped)
    return (canonical(mol),canonical(stripped),Chem.MolToSmiles(mol,isomericSmiles=False),
            Chem.MolToSmiles(stripped,isomericSmiles=False))


def _overlap(graphs,index):
    return [sum(_keys(g)[i] in ref for g in graphs) for i,ref in enumerate(index)]


def _screen(source,tokens,blank,refs):
    graphs,choices = set(),defaultdict(dict)
    failures = 0
    for text in tokens:
        keys = _keys(text)
        if keys is None:
            failures += 1
        else:
            graphs.add(keys[0])
    usable = {g for g in graphs if not eligible(Chem.MolFromSmiles(g))}
    for variant in sorted(usable):
        links,backbone = edits_for(variant)
        if backbone!=_keys(variant)[1]:
            raise ValueError("backbone_mismatch")
        for parent,edit in links.items():
            if not eligible(Chem.MolFromSmiles(parent)):
                choices[parent][variant] = edit[0]
    panels = {p:set(v) for p,v in choices.items() if len(v)>=2 and len(set(v.values()))>=2}
    observed = {p for p in panels if p in graphs}
    inferred = set(panels)-observed
    row = dict(source=source,smiles_rows=len(tokens),missing_structures=blank,
               invalid_smiles=failures,unique_graphs=len(graphs),eligible_graphs=len(usable),
               reversible_edges=sum(map(len,choices.values())),explicit_parents=len(observed),
               explicit_options=sum(len(panels[p]) for p in observed),
               inferred_only_parents=len(inferred),inferred_only_options=sum(len(panels[p]) for p in inferred))
    for ref in ("snapshot","mirror"):
        matches = _overlap(graphs,refs[ref]) if ref in refs else [None]*4
        row.update({ref+"_"+key+"_hits":n for key,n in zip(KEYS,matches)})
    for kind,parents in (("explicit",observed),("inferred_only",inferred)):
        row[kind+"_disjoint"] = (sum(all(not any(_overlap({p}|panels[p],ref)) for ref in refs.values())
                                     for p in parents) if len(refs)==2 else None)
    return row


def main(out:Path,threads:int):
    issues,refs,files,screens = {},{},{},[]
    with rdBase.BlockLogs():
        for source,count in (("snapshot",6941),("mirror",7298)):
            try:
                texts = _reference(source)
                keys = [_keys(t) for t in texts]
                if len(keys)!=count or any(k is None for k in keys):
                    raise ValueError("reference_incomplete")
                refs[source] = tuple(set(col) for col in zip(*keys))
            except Exception as exc:
                issues[source] = type(exc).__name__
        for source,(filename,length,pin,method) in FILES.items():
            report = dict(source=source,file=filename,method=method,primary_eligible=False,
                          git_blob=pin,bytes_expected=length,retrieval="unavailable",
                          sha256=None,status="REVIEW")
            files[source] = report
            try:
                raw,report["retrieval"] = _manifest(filename,length,pin)
                report["sha256"] = hashlib.sha256(raw).hexdigest()
                tokens,blank = _structures(raw)
                row = _screen(source,tokens,blank,refs)
                screens.append(row)
                if not row["unique_graphs"] or row["invalid_smiles"] or blank:
                    issues[source] = "incomplete_structure_records"
                if source not in issues and len(refs)==2:
                    report["status"] = "OK"
            except Exception as exc:
                issues[source] = str(exc) if str(exc) in ("download_or_checksum","cache_checksum",
                    "missing_structure_records","backbone_mismatch") else type(exc).__name__
    _keys.cache_clear()
    write_csv(out/REPORTS[0],files.values())
    write_csv(out/REPORTS[1],screens,fieldnames=list(screens[0]) if screens else ["source","smiles_rows"])
    result = dict(status="REVIEW" if issues else "OK",manifests=sum(f["status"]=="OK" for f in files.values()),
                  references=len(refs),screens=len(screens),explicit=sum(s["explicit_parents"] for s in screens),
                  inferred_only=sum(s["inferred_only_parents"] for s in screens),validated_panels=0)
    details = dict(**result,issues=issues,rdkit=rdBase.rdkitVersion,commit=COMMIT,base_url=ORIGIN,
        snapshot_blob=SNAPSHOT,mirror_sha256=MIRROR,
        sha256={f:hashlib.sha256((out/f).read_bytes()).hexdigest() for f in REPORTS[:2]},
        scope="Only structural feasibility. Merz assay method unverified. Nielsen uses CAPA. Neither provides "
              "a validated independent PAMPA panel. No model or assay outcome enters the screen.",
        panels="Within each manifest, require distinct products at two or more distinct parent nitrogen "
               "indices after reversible demethylation. Explicit means the parent graph occurs in that manifest. "
               "Inferred-only groups are diagnostic. Protocol consistency remains unknown.",
        matching="Hits count distinct manifest molecules matching a reference with or without stereochemistry "
                 "on either full or N-demethylated structures. Disjoint requires zero hits for every member "
                 "including the parent in both libraries. Similarity and wider scaffold overlaps remain possible.",
        recovery="Keep pinned JSON under cache/b59 with its original file names. Do not redistribute.")
    (out/REPORTS[2]).write_text(json.dumps(details,indent=2,allow_nan=False)+"\n",encoding="utf-8")
    print("B_EXTERNAL_FILES_{status} manifests={manifests}/2 references={references}/2 explicit={explicit} "
          "inferred_only={inferred_only} validated=0".format(**result),flush=True)
    return result
