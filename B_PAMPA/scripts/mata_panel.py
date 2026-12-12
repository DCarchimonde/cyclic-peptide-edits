"""B_34. Inspect the locked Fig. S11 workbook layout with assay values masked.

Only approved metadata categories, header identifiers and row-level counts
leave this module. A successful layout check says nothing about eligibility.
"""
from collections import Counter
import hashlib
import io
import json
from pathlib import Path
import posixpath
import re
import unicodedata
import xml.etree.ElementTree as ET
from zipfile import ZipFile

import mata_inventory as source

PIN = {
    "pdf": (9105761,"039a296700c3e9d447a3327e568804b1502b6fa36eb9acbc57693aaf0f9ff39a"),
    "xlsx": (5310659,"212e8c8895bd53f9ba551b2ae8c7ba5182a4e5db40a52056ce65cef340bb4c17"),
}
COLUMNS = {chr(64+i):f"S{i}" for i in range(5,24)}
REPORTS = {
    "mata_panel_columns.csv": ("sheet","figure","cell","label","role","edit_verified","parent_verified"),
    "mata_panel_rows.csv": ("sheet","row","role","left_headers","occupied_slots","numeric_slots",
                            "text_slots","formula_slots","other_slots","empty_slots","hidden"),
    "mata_panel_terms.csv": ("sheet","origin","location","term"),
}
# Presence of a term is evidence for checking the source, never an assay assignment.
PATTERNS = {
    "PAMPA": r"pampa|parallel artificial membrane",
    "permeability": r"permeab",
    "Papp": r"\bp[\s_-]*app\b",
    "Pe": r"\bp[\s_-]*e(?:ff)?\b",
    "log_scale": r"\blog(?:10|\s*p[ea]?)?\b",
    "cm_per_s": r"\bcm\s*(?:/|[.·* ]+)\s*s(?:ec)?(?:\s*\^?\s*-?1)?\b",
    "nm_per_s": r"\bnm\s*/\s*s\b",
    "time": r"\b(?:time|hours?|hrs?|min(?:utes?)?|incubation)\b",
    "temperature": r"\btemp(?:erature)?\b|°\s*c\b",
    "pH": r"\bph(?=\s|\d|$)",
    "buffer": r"\b(?:pbs|hepes|buffer|tris|dmso)\b",
    "donor": r"\bdonor\b",
    "acceptor": r"\b(?:acceptor|receiver)\b",
    "concentration": r"\b(?:conc(?:entration)?|[nμum]m|molar)\b",
    "recovery": r"\brecovery\b",
    "membrane": r"\b(?:membrane|lipid|lecithin)\b",
    "IC50": r"\bic[\s_-]*50\b",
    "binding": r"\bbinding\b|\baffinity\b|\bk[\s_-]*d\b",
    "displacement": r"displacement|mll1",
    "percent": r"%|percent",
    "mean": r"\b(?:mean|average|avg)\b",
    "median": r"\bmedian\b",
    "spread": r"\b(?:s\.?d\.?|sem|std(?:ev)?|standard deviation|standard error)\b",
    "replicate": r"\b(?:rep(?:licate)?s?|repeat(?:s|ed)?|trial|duplicate|triplicate)\b|\bn\s*=",
    "limit": r"\b(?:l?loq|lod|bql|below quantification|detection limit|limit of detection)\b",
    "parent": r"\b(?:parent|reference|control|unmodified|original)\b",
    "linker": r"\blink(?:age|er)s?\b|lactam|head.to.tail",
    "N_methyl": r"\bn[\s-]*me(?:thyl\w*)?\b",
    "sequence": r"\b(?:sequence|compound|cpd|peptide|structure|residue|position)\b",
    "17_delta": r"(?<!\w)17\s*[- ]?\s*(?:δ|∆|delta)(?!\w)",
}
LIMIT_MARK = re.compile(r"(?:[<>≤≥]|\b(?:bql|blq|[lb]?loq|lod|n\.?d\.?|not detected)\b)",re.I)


def norm(value):
    s = unicodedata.normalize("NFKC",value)
    return re.sub(r"\s+"," ",re.sub("[−‐‑–—]","-",s)).strip().casefold()


def categories(text):
    val = norm(text)
    return sorted(k for k,pattern in PATTERNS.items() if re.search(pattern,val))


def verified(kind):
    size,sha = PIN[kind]
    path = source.DATA/source.NAMES[kind]
    if (path.is_symlink() or not path.is_file() or path.stat().st_size!=size
            or path.resolve()!=Path(__file__).resolve().parents[1]/"data/raw/mata_2026"/source.NAMES[kind]):
        raise ValueError("attachment_missing_or_size")
    data = path.read_bytes()
    if hashlib.sha256(data).hexdigest()!=sha:
        raise ValueError("attachment_hash")
    return data


def relation(z,owner,mode):
    folder,name = posixpath.split(owner)
    rel = posixpath.join(folder,"_rels",name+".rels")
    if rel not in z.namelist():
        return {}
    root = ET.fromstring(source.xml(z,rel))
    result = {}
    for item in root:
        if (item.get("TargetMode","Internal")=="Internal"
                and item.get("Type","").endswith("/"+mode)):
            key = item.get("Id")
            target = posixpath.normpath(posixpath.join("/",folder,item.get("Target",""))).lstrip("/")
            if not re.fullmatch(r"xl/(?:worksheets/sheet|charts/chart|drawings/drawing)\d+\.xml",target):
                raise ValueError("unexpected_workbook_link")
            result[key] = target
    return result


def rich(node):
    return "".join(t.text or "" for t in node.findall(".//{*}t"))[:4096]


def slot(cell,shared):
    # Never parse or return a numeric payload, a formula or its cached result.
    if cell.find("{*}f") is not None:
        return "formula",""
    t = cell.get("t","n")
    if t=="inlineStr":
        return "text",rich(cell)
    if cell.find("{*}v") is None:
        return "empty",""
    if t=="s":
        i = cell.findtext("{*}v","")
        if not i.isdigit() or int(i)>=len(shared):
            raise ValueError("shared_string_index")
        return "text",shared[int(i)]
    return ("numeric" if t=="n" else "other"),""


def _analyze(z):
    book = ET.fromstring(source.xml(z,"xl/workbook.xml"))
    sheets = book.findall("{*}sheets/{*}sheet")
    if len(sheets)!=27 or not re.search(r"\bfig(?:ure)?\.?\s*s\s*11\b",sheets[24].get("name",""),re.I):
        raise ValueError("unexpected_sheet_order")
    work = relation(z,"xl/workbook.xml","worksheet")
    shared = []
    if "xl/sharedStrings.xml" in z.namelist():
        for _,e in ET.iterparse(io.BytesIO(source.xml(z,"xl/sharedStrings.xml")),events=("end",)):
            if e.tag.endswith("}si"):
                shared.append(rich(e))
                e.clear()
    terms = set()
    def collect(n,origin,location,text):
        for term in categories(text):
            terms.add((n,origin,location,term))
    rows,cols = [],[]
    labels = {}
    censored_hint = False
    for n in (12,25):
        sheet = sheets[n-1]
        collect(n,"sheet_title","title",sheet.get("name",""))
        part = work[sheet.get(source.REL)]
        root = ET.fromstring(source.xml(z,part))
        # Chart text is categorized only for titles. Cached series are not examined.
        for drawing in relation(z,part,"drawing").values():
            for chart in relation(z,drawing,"chart").values():
                diagram = ET.fromstring(source.xml(z,chart))
                for j,title in enumerate(diagram.findall(".//{*}title"),1):
                    collect(n,"chart_title",posixpath.basename(chart)+"#"+str(j),rich(title))
        for row in root.findall("{*}sheetData/{*}row"):
            r = int(row.get("r","0"))
            if r<=0:
                raise ValueError("row_coordinates")
            counts = Counter()
            left = set()
            occupied = False
            for c in row.findall("{*}c"):
                ref = c.get("r","")
                match = re.fullmatch(r"([A-Z]{1,3})([1-9]\d{0,6})",ref)
                if not match or int(match[2])!=r:
                    raise ValueError("cell_coordinates")
                col = match[1]
                kind,value = slot(c,shared)
                if kind=="empty":
                    continue
                occupied = True
                if n==25 and col in COLUMNS:
                    counts[kind] += 1
                    if r==4:
                        markers = source.markers(value)
                        if [m for m in markers if re.fullmatch(r"S\d+",m)]!=[COLUMNS[col]]:
                            raise ValueError("unexpected_compound_header")
                        labels[col] = COLUMNS[col]
                    elif r>4:
                        # A single worksheet-level flag. A value qualifier is never tied
                        # to any compound or disclosed as a per-compound missingness code.
                        censored_hint |= bool(LIMIT_MARK.search(norm(value)))
                        continue
                if kind=="text":
                    collect(n,"header" if r<=4 else "margin",ref,value)
                    if col in ("A","B","C","D"):
                        left.update(categories(value))
            if n==25 and occupied:
                count = sum(counts.values())
                if count>19:
                    raise ValueError("duplicate_panel_slot")
                rows.append(dict(sheet=25,row=r,role="compound_ids" if r==4 else
                                 ("upper" if r<4 else "candidate_data"),left_headers="|".join(sorted(left)),
                                 occupied_slots=count,numeric_slots=counts["numeric"],text_slots=counts["text"],
                                 formula_slots=counts["formula"],other_slots=counts["other"],empty_slots=19-count,
                                 hidden=row.get("hidden","0") in ("1","true")))
    if labels!=COLUMNS:
        raise ValueError("incomplete_compound_axis")
    for c,s in COLUMNS.items():
        cols.append(dict(sheet=25,figure="S11",cell=c+"4",label=s,role="candidate_header",
                         edit_verified=False,parent_verified=False))
    records = [dict(sheet=n,origin=origin,location=pos,term=tag) for n,origin,pos,tag in sorted(terms)]
    target = {r["term"] for r in records if r["sheet"]==25}
    context = {r["term"] for r in records if r["sheet"]==12}
    candidates = [r for r in rows if r["role"]=="candidate_data" and r["occupied_slots"]]
    return cols,rows,records,dict(
        candidate_columns=len(cols),occupied_rows=len(candidates),
        full_numeric_rows=sum(r["numeric_slots"]==19 for r in candidates),
        pampa_term_sheet25="PAMPA" in target,pampa_term_sheet12="PAMPA" in context,
        assay_terms=sorted(target & {"PAMPA","permeability","Papp","Pe","binding","IC50","displacement"}),
        parent_terms=sorted(target & {"17_delta","parent"}),
        condition_terms=sorted(target & {"temperature","pH","buffer","time","membrane","donor","acceptor","concentration"}),
        unit_terms=sorted(target & {"percent","cm_per_s","nm_per_s","log_scale","concentration"}),
        repeat_terms=sorted(target & {"replicate","mean","median","spread"}),
        qualifier_or_limit_hint=censored_hint or "limit" in target,term_records=len(records))


def main(out:Path,threads:int=1):
    out = Path(out)
    out.mkdir(parents=True,exist_ok=True)
    cols,rows,terms = [],[],[]
    passed = []
    stats = dict(status="REVIEW",candidate_columns=0,validated_panels=0,assay_values_exported=0)
    try:
        for kind in ("pdf","xlsx"):
            data = verified(kind)
            passed.append(kind)
        with ZipFile(io.BytesIO(data)) as z:
            cols,rows,terms,inventory = _analyze(z)
        stats.update(inventory)
        if stats["occupied_rows"]:
            stats["status"] = "OK"
        else:
            stats["issue"] = "no_occupied_rows_below_compound_axis"
    except Exception as exc:
        # Never export an exception containing the workbook's labels or underlying results.
        stats["issue"] = str(exc) if type(exc) is ValueError and str(exc) in {
            "attachment_missing_or_size","attachment_hash","unexpected_sheet_order","unexpected_workbook_link",
            "row_coordinates","cell_coordinates","unexpected_compound_header","incomplete_compound_axis",
            "duplicate_panel_slot","shared_string_index"} else type(exc).__name__
    for (name,fields),content in zip(REPORTS.items(),(cols,rows,terms),strict=True):
        source.save_rows(out/name,fields,content)
    report = dict(**stats,article=source.ARTICLE,doi=source.DOI,verified_files=passed,
                  expected_sha256={k:v[1] for k,v in PIN.items()},axis="sheet 25, Fig. S11, E4:W4",
                  scope="Cell types, positions and approved text categories only. Empty/style-only cells are ignored.",
                  restrictions="Terms are clues. Sheet 12 provides context only. Row counts do not establish replicates.",
                  eligibility="Pending PDF confirmation of shared parent, single edit, assay, units, censoring and replicate design.")
    (out/"mata_panel_status.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n",encoding="utf-8")
    print(f"B_MATA_PANEL_{stats['status']} headers={len(cols)}/19 verified_files={len(passed)}/2 "
          "validated_panels=0",flush=True)
    return stats
