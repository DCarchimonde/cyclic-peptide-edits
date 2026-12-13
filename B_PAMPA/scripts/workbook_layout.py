"""B83. Blinded identifier and header map for the exact B77 workbook.

Only fixed vocabulary, cell addresses and short conventional IDs may leave
the parser. No measurement cells, formulas, chemical structures or drawings
are interpreted. A shared ID is a lead for manual identity review only.
"""
from collections import defaultdict
import csv
import hashlib
import io
import json
from pathlib import Path
import re
import time
from zipfile import ZipFile

import source_inventory as inv

REPORTS = ("layout_headers.csv","layout_ids.csv","layout_status.json")
PIN = "3e9810a4c0b037a30703e1acf812b0a60045f29726e3102a9675bd04a48acd74"
SHEETS = {33:("S",29),5:("M",512),17:("O",16900)}
HEAD = ("sheet_position","cell","merged","markers","id_scan","nearby_markers",
        "first_id_row","last_id_row","recognized_rows")
IDS = ("sheet_position","cell","header","nearby_assay_markers","candidate_id",
       "sheet5_name_count","sheet5_first_cells","sheet17_compound_count","sheet17_first_cells")
KEY = {33:{"peptide","peptide number","peptide id","compound id","compound number"},
       5:{"name"},17:{"compound number","compound id"}}
NEAR = {33:{"PAMPA","Caco-2"},5:{"structure","chemical structure"},
        17:{"smiles","canonical smiles","isomeric smiles"}}
# Never read a numeric value below a generic "name" or structure field.
ADDRESS = re.compile(r"([A-Z])([1-9][0-9]{0,4})")
CODE = re.compile(r"(?:(?:peptide|compound|cpd)\s+)?(?:#\s*)?([1-9][0-9]{0,3})([a-z]?)(?:-(ca|nh2|oh|nme))?",re.I)


def token(raw):
    text = " ".join(raw.strip().split()).replace("–","-").replace("−","-")
    found = CODE.fullmatch(text)
    if found is None or not text.isascii():
        return None
    return found[1]+found[2].lower()+("-"+found[3].upper() if found[3] else "")


def coord(name):
    ref = ADDRESS.fullmatch(name)
    if not ref:
        raise ValueError("cell_address")
    return ref[1],int(ref[2])


def address(at):
    return at[0]+str(at[1])


class Cells:
    """First pass retains enum tags. Second pass inspects only approved ID columns."""
    def __init__(self,sheet,windows=None):
        self.sheet = sheet
        self.windows = windows
        self.merged,self.values,self.need = {},{},defaultdict(list)
        self.kind,self.collect,self.value = None,False,""
        self.size = ""

    def start(self,tag,attrs):
        if tag=="dimension":
            self.size = attrs.get("ref","")
        if tag=="mergeCell":
            key = attrs["ref"]
            start,end = map(coord,key.split(":"))
            self.merged[start] = end
        if tag=="c":
            self.kind,self.value = None,""
            self.at = coord(attrs["r"])
            col,row = self.at
            if col>SHEETS[self.sheet][0] or row>SHEETS[self.sheet][1]:
                raise ValueError("outside_sheet")
            kind = attrs.get("t","n")
            if self.windows is None:
                if row<=inv.HEADER_ROWS and kind in ("s","inlineStr"):
                    self.kind = kind
            elif col in self.windows:
                lo,hi = self.windows[col]
                if lo<=row<=hi and (kind in ("s","inlineStr") or (kind=="n" and self.sheet!=5)):
                    self.kind = kind
        elif tag=="f":
            self.kind = None
            self.value = ""
        self.collect = ((self.kind=="inlineStr" and tag=="t") or
                        (self.kind in ("s","n") and tag=="v"))

    def text(self,part):
        self.value = (self.value+part)[:161]

    def accept(self,at,text):
        result = inv.tags(text) if self.windows is None else token(text)
        if result:
            if at in self.values:
                raise ValueError("duplicate_address")
            self.values[at] = result

    def end(self,tag):
        self.collect = False
        if tag=="c":
            if self.kind=="s":
                if not re.fullmatch(r"[0-9]{1,8}",self.value):
                    raise ValueError("shared_index")
                self.need[int(self.value)].append(self.at)
            elif self.kind=="inlineStr":
                self.accept(self.at,self.value)
            elif self.kind=="n" and re.fullmatch(r"[1-9][0-9]{0,3}",self.value):
                self.accept(self.at,self.value)
            self.kind = None
            self.value = ""


class Shared:
    def __init__(self,cells):
        self.cells = cells
        self.index,self.collect,self.value = -1,False,""

    def start(self,tag,attrs):
        if tag=="si":
            self.index += 1
            self.value = ""
        self.collect = tag=="t" and self.index in self.cells.need

    def text(self,part):
        self.value = (self.value+part)[:161]

    def end(self,tag):
        self.collect = False
        if tag=="si":
            for at in self.cells.need.pop(self.index,()):
                self.cells.accept(at,self.value)
            self.value = ""


def read(z,xml,sheet,deadline,windows=None):
    cells = Cells(sheet,windows)
    inv.stream(z,xml,cells,deadline)
    if cells.size!="A1:"+SHEETS[sheet][0]+str(SHEETS[sheet][1]):
        raise ValueError("unexpected_dimensions")
    if cells.need:
        inv.stream(z,"xl/sharedStrings.xml",Shared(cells),deadline)
        if cells.need:
            raise ValueError("missing_shared_strings")
    return cells


def blocks(h):
    """An ID field needs a unique vertical anchor and a separate assay/structure header."""
    sheet = h.sheet
    anchors = [at for at,tags in h.values.items() if tags & KEY[sheet]]
    accepted = {}
    for at in anchors:
        c,r = at
        end_col,end_row = h.merged.get(at,at)
        if end_col!=c or sum(i==c for i,_ in anchors)!=1:
            continue
        if any(i==c and p!=at for p in h.values for i in [p[0]]):
            continue
        # Avoid accidentally pairing a column with the next table's heading.
        lo = max((i for i,j in anchors if i<c and abs(j-r)<=2),default="@")
        hi = min((i for i,j in anchors if i>c and abs(j-r)<=2),default="Z")
        nearby = set()
        for (i,j),tags in h.values.items():
            if i!=c and lo<i<hi and r-2<=j<=end_row+2:
                if sheet==33 and i<c:
                    continue
                nearby.update(tags & NEAR[sheet])
        if nearby and end_row<SHEETS[sheet][1]:
            accepted[c] = (at,nearby,end_row+1,SHEETS[sheet][1])
    return accepted


def layout(raw):
    # The byte pin fixes the workbook and verifies the B77 shape inventory.
    deadline = time.monotonic()+85.
    headers,lookup,candidates,titles = [],{},[],{}
    with ZipFile(io.BytesIO(raw)) as z:
        book = inv.Index()
        inv.stream(z,"xl/workbook.xml",book,deadline)
        inv.stream(z,"xl/_rels/workbook.xml.rels",book,deadline)
        if len(book.sheets)!=34 or len(book.paths)!=34:
            raise ValueError("unexpected_sheet_count")
        for sheet in SHEETS:
            key,title = book.sheets[sheet-1]
            titles[sheet] = sorted(title)
            xml = book.paths[key]
            h = read(z,xml,sheet,deadline)
            accepted = blocks(h)
            ranges = {c:(lo,hi) for c,(_,_,lo,hi) in accepted.items()}
            found = read(z,xml,sheet,deadline,ranges).values if ranges else {}
            lookup[sheet] = defaultdict(list)
            for at,item in sorted(found.items()):
                anchor,near,_,_ = accepted[at[0]]
                lookup[sheet][item].append(address(at))
                if sheet==33:
                    candidates.append((address(at),address(anchor),"|".join(sorted(near)),item))
            for at,tags in sorted(h.values.items(),key=lambda row:(row[0][1],row[0][0])):
                row = dict(sheet_position=sheet,cell=address(at),markers="|".join(sorted(tags)),
                           merged=address(at)+":"+address(h.merged[at]) if at in h.merged else "",
                           id_scan="skipped" if tags & KEY[sheet] else "")
                if at[0] in accepted:
                    anchor,near,_,_ = accepted[at[0]]
                    if at==anchor:
                        rows = sorted(r for c,r in found if c==at[0])
                        row.update(id_scan="text_only" if sheet==5 else "short_ids",
                                   nearby_markers="|".join(sorted(near)),recognized_rows=len(rows),
                                   first_id_row=rows[0] if rows else "",last_id_row=rows[-1] if rows else "")
                headers.append(row)
    ids = []
    for cell,anchor,terms,item in candidates:
        a,b = lookup[5].get(item,[]),lookup[17].get(item,[])
        ids.append(dict(sheet_position=33,cell=cell,header=anchor,nearby_assay_markers=terms,
                        candidate_id=item,sheet5_name_count=len(a),sheet5_first_cells="|".join(a[:4]),
                        sheet17_compound_count=len(b),sheet17_first_cells="|".join(b[:4])))
    return headers,ids,titles


def main(out:Path,threads:int):
    if threads<1:
        raise ValueError("Expected positive threads")
    rows,ids,titles,issues = [],[],{},[]
    try:
        path = inv.CACHE/inv.FILE
        if path.is_symlink() or inv.CACHE.is_symlink() or path.stat().st_size>inv.MAX_BYTES:
            raise ValueError("unexpected_archive")
        raw = path.read_bytes()
        if hashlib.sha256(raw).hexdigest()!=PIN:
            raise ValueError("unmatched_archive")
        rows,ids,titles = layout(raw)
    except Exception as exc:
        issues.append(type(exc).__name__)
    for name,fields,items in zip(REPORTS[:2],(HEAD,IDS),(rows,ids),strict=True):
        with (out/name).open("w",encoding="utf-8",newline="") as stream:
            writer = csv.DictWriter(stream,fieldnames=fields)
            writer.writeheader()
            writer.writerows(items)
    count = lambda marker:sum(r["sheet_position"]==33 and marker in r["markers"].split("|") for r in rows)
    unique = {r["candidate_id"] for r in ids}
    links = lambda field:len({r["candidate_id"] for r in ids if r[field]})
    result = dict(status="REVIEW" if issues else "OK",pampa_headers=count("PAMPA"),caco_headers=count("Caco-2"),
                  peptide_ids=len(unique),name_links=links("sheet5_name_count"),
                  smiles_id_links=links("sheet17_compound_count"),validated_panels=0,labels_unlocked=False)
    status = dict(**result,doi=inv.DOI,cache_sha256=PIN,issues=issues,title_markers=titles,
        header_rows=inv.HEADER_ROWS,id_occurrences=len(ids),structure_review="manual_required",
        pampa_near_ids=len({r["candidate_id"] for r in ids if "PAMPA" in r["nearby_assay_markers"].split("|")}),
        sha256={f:hashlib.sha256((out/f).read_bytes()).hexdigest() for f in REPORTS[:2]},
        scope="ID coverage only. No assay value, readout presence, formula, chemical graph or drawing is "
              "evaluated. Cell markers and title markers are separate. Coordinates reflect header vocabulary "
              "and proximity, not assignment of observations to an assay. Mixed headers require manual review. "
              "Only short conventional text IDs or small integers beneath explicit peptide/compound headings "
              "are eligible. Sheet 5 generic names accept text only. Missing or repeated headings and unusual "
              "IDs can reduce coverage. The first four matching addresses are shown per reference sheet. "
              "A common short ID may be a collision. No positional edit, protocol or independent study is "
              "established. OK means the pinned local inventory completed.",
        recovery="Keep the original unchanged cache/inventory_77 workbook. Do not open the measurement sheets.")
    (out/REPORTS[2]).write_text(json.dumps(status,indent=2,allow_nan=False)+"\n",encoding="utf-8")
    print("B_LAYOUT_{status} PAMPA={pampa_headers} IDs={peptide_ids} names={name_links} "
          "smiles_ids={smiles_id_links} validated=0".format(**result),flush=True)
    return result
