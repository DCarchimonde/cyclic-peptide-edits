"""B_39. Locate PAMPA metadata independently of the S5-S23 time trace.

Use only the digest-locked workbook. No spreadsheet engine, numeric values,
formula output, unrestricted text, compound-to-result mapping or network I/O.
"""
from collections import Counter
import io
import json
from pathlib import Path
import re
import xml.etree.ElementTree as ET
from zipfile import ZipFile

import mata_inventory as source
import mata_panel as masked

HEADERS = ("sheet","location","role","terms","id_hint")
ROWS = ("sheet","row","role","text_slots","numeric_slots","formula_slots","other_slots","id_hints")
PAMPA = re.compile(r"pampa|parallel[\s-]+artificial[\s-]+membrane",re.I)
# An exact, explicitly labelled text token can be a cross-reference. Bare numbers,
# decimals, units, sequences, notes and anything embedded in a sentence stay local.
TOKEN = re.compile(r"(s|compound|cpd|peptide|macrocycle)\.?\s*-?\s*([1-9][0-9]{0,2})")
GREEK = {"α":"alpha","β":"beta","γ":"gamma","δ":"delta"}
TERMS = {"PAMPA","permeability","Papp","Pe","percent","cm_per_s","nm_per_s","log_scale",
         "time","temperature","pH","buffer","donor","acceptor","concentration","recovery",
         "membrane","mean","median","spread","replicate","parent","linker","N_methyl","sequence"}
MAX_ROWS = 400
MAX_HEADERS = 240


def hint(text):
    label = masked.norm(text)
    m = TOKEN.fullmatch(label)
    if m:
        return ("S" if m[1]=="s" else "compound_")+m[2]
    m = re.fullmatch(r"17\s*-?\s*(α|β|γ|δ|alpha|beta|gamma|delta)",label)
    return "compound_17_"+GREEK.get(m[1],m[1]) if m else ""


def cell_rows(z,part,shared):
    for _,row in ET.iterparse(io.BytesIO(source.xml(z,part)),events=("end",)):
        if not row.tag.endswith("}row"):
            continue
        number = int(row.get("r","0"))
        slots = []
        for cell in row.findall("{*}c"):
            ref = cell.get("r","")
            if not source.CELL.fullmatch(ref) or int(ref.lstrip("ABCDEFGHIJKLMNOPQRSTUVWXYZ"))!=number:
                raise ValueError("cell_coordinates")
            kind,text = masked.slot(cell,shared)
            if kind!="empty":
                slots.append((ref,kind,text))
        row.clear()
        if slots:
            yield number,slots


def inspect_sheet(z,n,title,part,shared):
    signals = set()
    headers,rows = [],[]
    keys,groups = set(),set()
    def add(location,role,text,token=""):
        tags = set(masked.categories(text)) & TERMS
        if PAMPA.search(text):
            tags.add("PAMPA")
            signals.add(role)
        groups.update(tags)
        if token:
            keys.add(token)
        if tags or token:
            headers.append(dict(sheet=n,location=location,role=role,
                                terms="|".join(sorted(tags)),id_hint=token))

    add("title","sheet_title",title)
    chart_no = 0
    for drawing in masked.relation(z,part,"drawing").values():
        for chart in masked.relation(z,drawing,"chart").values():
            tree = ET.fromstring(source.xml(z,chart))
            for node in tree.findall(".//{*}title"):
                chart_no += 1
                add("chart_title_"+str(chart_no),"chart_title",masked.rich(node))
    # Use a separate text-only discovery pass. Untitled PAMPA tables may have
    # their assay name inside a worksheet. Never substitute a figure number.
    if n!=12 and not signals:
        if not any(PAMPA.search(text) for _,cells in cell_rows(z,part,shared)
                   for _,kind,text in cells if kind=="text"):
            return None
    for r,cells in cell_rows(z,part,shared):
        counts = Counter(kind for _,kind,_ in cells)
        ids = set()
        for ref,kind,text in cells:
            if kind!="text":
                continue
            token = hint(text)
            if token:
                ids.add(token)
            add(ref,"text_cell",text,token)
        data = counts["numeric"]+counts["formula"]
        role = "identifier_margin" if ids else ("occupied_body" if data else "text_margin")
        rows.append(dict(sheet=n,row=r,role=role,text_slots=counts["text"],numeric_slots=counts["numeric"],
                         formula_slots=counts["formula"],other_slots=counts["other"],id_hints="|".join(sorted(ids))))
    role = ("time_or_conditions_review" if "time" in groups else
            "percent_scale_review" if "percent" in groups else "endpoint_unverified")
    summary = dict(sheet=n,pampa_locations=sorted(signals),terms=sorted(groups),role=role,
                   ids=len(keys),occupied_rows=len(rows),header_cells=len(headers),
                   rows_truncated=len(rows)>MAX_ROWS,headers_truncated=len(headers)>MAX_HEADERS)
    return summary,headers[:MAX_HEADERS],rows[:MAX_ROWS]


def survey(z):
    sheets = ET.fromstring(source.xml(z,"xl/workbook.xml")).findall("{*}sheets/{*}sheet")
    if len(sheets)!=27 or not PAMPA.search(sheets[11].get("name","")):
        raise ValueError("sheet_order")
    links = masked.relation(z,"xl/workbook.xml","worksheet")
    shared = []
    if "xl/sharedStrings.xml" in z.namelist():
        for _,node in ET.iterparse(io.BytesIO(source.xml(z,"xl/sharedStrings.xml")),events=("end",)):
            if node.tag.endswith("}si"):
                shared.append(masked.rich(node))
                node.clear()
    details,headers,rows = [],[],[]
    for n,sheet in enumerate(sheets,1):
        # B34 found time at B4 and 3,000 dense rows on sheet 25 (Fig. S11).
        if n==25:
            continue
        part = links[sheet.get(source.REL)]
        found = inspect_sheet(z,n,sheet.get("name",""),part,shared)
        if found:
            meta,head,body = found
            details.append(meta)
            headers.extend(head)
            rows.extend(body)
    return details,headers,rows


def main(out:Path,threads:int=2):
    out = Path(out)
    out.mkdir(parents=True,exist_ok=True)
    details,headers,rows = [],[],[]
    stats = dict(status="REVIEW",verified=False,pampa_sheets=[],sheet12_rows=0,
                 validated_panels=0,assay_values_exported=0)
    try:
        raw = masked.verified("xlsx")
        stats["verified"] = True
        with ZipFile(io.BytesIO(raw)) as z:
            details,headers,rows = survey(z)
        stats["pampa_sheets"] = [d["sheet"] for d in details if d["pampa_locations"]]
        stats["sheet12_rows"] = next(d["occupied_rows"] for d in details if d["sheet"]==12)
        if 12 in stats["pampa_sheets"] and stats["sheet12_rows"]:
            stats["status"] = "OK"
    except Exception as exc:
        stats["issue"] = type(exc).__name__
    source.save_rows(out/"assay_map_headers.csv",HEADERS,headers)
    source.save_rows(out/"assay_map_rows.csv",ROWS,rows)
    report = dict(**stats,doi=source.DOI,expected_sha256=masked.PIN["xlsx"][1],sheets=details,
                  excluded_sheet=25,reason="B34 time trace. S5-S23 headers alone do not identify PAMPA endpoints.",
                  scope="OK means sheet 12 was mapped. Text tokens can be cross-references. Counts describe layout.",
                  review="Confirm parent identity, ring closure, stereochemistry, one backbone N-methyl edit and "
                         "multiple sites per parent. Establish assay conditions, units, limits and replicates. "
                         "Percent labels do not establish log permeability in cm/s.")
    (out/"assay_map_status.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n",encoding="utf-8")
    print("B_ASSAY_MAP_{status} sheets={pampa_sheets} sheet12_rows={sheet12_rows} validated_panels=0".format(
        **stats),flush=True)
    return stats
