"""B85. Triage structures in the two independent lookup paths after scoring.

No link by potency, no parsing of assay values, and no exporting raw records.
A structural group is only an invitation to review source and assay provenance.
"""
import csv
import hashlib
import io
import json
from pathlib import Path
import re
import time
from urllib.parse import quote

from rdkit import rdBase

import coverage_challenge as split
import external_files as archive
import pilot_inventory as inv
import source_inventory as book

REPORTS = ("structure_sources.csv","structure_groups.csv","structure_status.json")
FOCUS = "10.1021/acs.jmedchem.4c01956"
FIELDS = ("source","doi","route","sha256","status","rows","blanks","pampa_heading","groups_checked")
MAX_FILES, MAX_ROWS, MAX_BYTES = 12, 3000, 4*1024*1024
SMILES = {"smiles","isomericsmiles","canonicalsmiles","molecularsmiles","structureasmiles",
          "smilesstring","smilescode","compoundsmiles","peptidesmiles","smilesstructure"}
IDENTITY = {"id","compound","compoundid","peptide","peptideid","library","scaffold","name",
            "compoundname","peptidename","series","libraryname","libraryid"}


def select_columns(raw,focus):
    try:
        text = raw.decode("utf-8-sig")
    except UnicodeDecodeError:
        text = raw.decode("cp1252")
    if not text.strip() or "\0" in text:
        raise ValueError("encoding")
    # Accept exactly one named SMILES column. Never infer one from numeric content.
    options = []
    for delim in (",","\t",";"):
        rows = csv.reader(io.StringIO(text,newline=""),delimiter=delim,strict=True)
        try:
            names = next(rows)
        except (StopIteration,csv.Error):
            continue
        key = [re.sub("[^a-z0-9]","",v.lower()) for v in names]
        indices = [i for i,f in enumerate(key) if f in SMILES]
        if 2<=len(key)<=256 and len(indices)==1:
            options.append((rows,key,indices[0]))
    if len(options)!=1:
        raise ValueError("no_unique_smiles_heading")
    rows,key,i = options[0]
    groups = {k:[] for k in ("JF-10c","JT-7")} if focus else {"single_file":[]}
    ids = [j for j,k in enumerate(key) if k in IDENTITY]
    blank = count = 0
    for row in rows:
        if not row:
            continue
        count += 1
        if count>MAX_ROWS or len(row)!=len(key):
            raise ValueError("row_or_width_limit")
        s = row[i].strip()
        if not s:
            blank += 1
            continue
        if len(s)>1800 or not s.isascii() or s[0] in "=+-@" or any(c.isspace() for c in s):
            raise ValueError("nonstandard_smiles")
        if not focus:
            groups["single_file"].append(s)
            continue
        # Focus paper includes older series. Keep only explicitly identified
        # subsets, separately. No guess from row number, stereochemistry or data.
        found = set()
        for j in ids:
            name = row[j].strip().upper().replace("–","-").replace("−","-")
            for part in groups:
                if re.fullmatch(part.upper().replace("-",r"[ _-]?")+r"(?:[ _./-][A-Z0-9_.-]{1,36})?",name):
                    found.add(part)
        if len(found)==1:
            groups[found.pop()].append(s)
    return {k:v for k,v in groups.items() if v},dict(rows=count,blanks=blank,
                pampa_heading=any("pampa" in k or "parallelartificialmembrane" in k for k in key))


def references():
    refs = {}
    for key,n in (("snapshot",6941),("mirror",7298)):
        if key=="mirror" and not (archive.ROOT/"data/raw/litefold_pampa.jsonl").is_file():
            continue
        try:
            items = [archive._keys(s) for s in archive._reference(key)]
            if len(items)==n and all(x is not None for x in items):
                refs[key] = tuple(set(col) for col in zip(*items))
        except Exception:
            continue
    return refs


def files_for_review(out):
    path = out/inv.REPORTS[1]
    status = json.loads((out/inv.REPORTS[3]).read_bytes())
    if not status["matched_pin"] or split.sha(path)!=status["sha256"][path.name]:
        raise ValueError("inventory_unverified")
    with path.open(encoding="utf-8",newline="") as stream:
        rows = [r for r in csv.DictReader(stream) if r["kind"] in ("csv","tsv") and r["scan"]=="metadata_only"]
    return sorted(rows,key=lambda r:(r["doi"]!=FOCUS,int(r["lead"]),r["filename"]))


def read_file(row,stop):
    pmc = row["pmcid"]
    name = row["filename"]
    if (not re.fullmatch(r"PMC[0-9]+",pmc) or not inv.SAFE.fullmatch(name)
            or ".." in name or not name.lower().endswith((".csv",".tsv"))):
        raise ValueError("invalid_filename")
    data = inv.request(inv.BASE+pmc+".1/"+quote(name,safe=""),MAX_BYTES,stop)
    if isinstance(data,str):
        raise ValueError(data)
    md5 = row["manifest_md5"]
    if md5 and hashlib.md5(data,usedforsecurity=False).hexdigest()!=md5:
        raise ValueError("checksum_mismatch")
    return data


def main(out:Path,threads:int):
    rows,summary,issues,coverage = [],[],{},{}
    with rdBase.BlockLogs():
        refs = references()

        def screen(record,parts):
            count = 0
            for label,tokens in parts.items():
                if not tokens:
                    continue
                row = archive._screen(record["source"]+"/"+label,tokens,0,refs)
                row.update(doi=record["doi"],status="structural_triage_only")
                summary.append(row)
                count += 1
            record.update(status="screened" if count else "no_eligible_identifiers",groups_checked=count)

        rec = dict(source="B83",doi=book.DOI,route="tentative_id_links")
        rows.append(rec)
        try:
            import layout_structures
            tokens,coverage = layout_structures.project(out)
            rec.update(rows=len(tokens),blanks=0)
            screen(rec,{"provisional":tokens})
        except Exception as exc:
            rec["status"] = "projection_unavailable"
            issues["workbook"] = type(exc).__name__
        try:
            data = files_for_review(out)
        except Exception as exc:
            data = []
            issues["inventory"] = type(exc).__name__
        stop = time.monotonic()+95
        for i,row in enumerate(data):
            rec = dict(source="B84_"+str(i+1),doi=row["doi"],route=row["filename"])
            rows.append(rec)
            if i>=MAX_FILES or time.monotonic()>=stop:
                rec["status"] = "limit"
                continue
            try:
                raw = read_file(row,stop)
                rec["sha256"] = hashlib.sha256(raw).hexdigest()
                parts,stats = select_columns(raw,row["doi"]==FOCUS)
                rec.update(stats)
                screen(rec,parts)
            except Exception as exc:
                # Avoid raw cell content or RDKit parser messages in diagnostics.
                tag = str(exc)
                rec["status"] = tag if tag in ("invalid_filename","no_unique_smiles_heading","encoding",
                    "row_or_width_limit","nonstandard_smiles","checksum_mismatch","deadline","unavailable_v1",
                    "size_or_response_limit","transport_error","http_error") else type(exc).__name__
    archive._keys.cache_clear()
    for path,fields,items in ((REPORTS[0],FIELDS,rows),(REPORTS[1],list(summary[0]) if summary else ["source"],summary)):
        with (out/path).open("w",encoding="utf-8",newline="") as f:
            w = csv.DictWriter(f,fieldnames=fields)
            w.writeheader()
            w.writerows(items)
    ok = not issues and len(refs)==2 and bool(summary) and all(
        x["unique_graphs"] and not x["invalid_smiles"] for x in summary)
    result = dict(status="OK" if ok else "REVIEW",sources=len(rows),screens=len(summary),
          explicit=sum(r["explicit_parents"] for r in summary),
          inferred_only=sum(r["inferred_only_parents"] for r in summary),
          validated_panels=0,labels_unlocked=False)
    split.write(out/REPORTS[2],dict(**result,reference_lists=sorted(refs),issues=issues,
        matched_ids=coverage,focus=FOCUS,rdkit=rdBase.rdkitVersion,sha256={p:split.sha(out/p) for p in REPORTS[:2]},
        scope="One file at a time. Structural eligibility only. No assay variables evaluated. Only SMILES and "
              "restricted identity columns are projected from delimited tables. The focus study is restricted "
              "to recognized JF-10c and JT-7 identifiers. Other files may contain multiple studies or protocols. "
              "A B83 ID link is tentative. Calibration, duplicate publications, endpoint, actual measured options "
              "and backbone proximity still need checking. Zero recognized groups cannot rule out eligible data.",
        overlap="B59 checks canonical and stereo-stripped graphs before and after demethylation against two "
                "existing lists. Disjointness here is necessary and insufficient for external validation. "
                "No merging across files. Scores and raw structures stay out of the report.",
        limits=dict(files=MAX_FILES,rows=MAX_ROWS,bytes_per_file=MAX_BYTES,lookup_seconds=95)))
    print("B_PILOT_STRUCTURES_{status} screens={screens} explicit={explicit} "
          "inferred={inferred_only} validated=0".format(**result),flush=True)
    return result
