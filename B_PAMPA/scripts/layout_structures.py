"""Project tentative structures under the B83 mask, entirely offline.

The calling audit must treat ID coincidence as a hypothesis only. There is
no inspection of assay cells, peptide outcomes, formulas or workbook links.
No address, ID or chemical string is written by this module.
"""
from collections import Counter
import csv
import hashlib
import io
import json
from pathlib import Path
import re
import time
from zipfile import ZipFile

import source_inventory as inv
import workbook_layout as layout

LIMIT = 400
MAX_LEN = 4096
CHARS = re.compile(r"[A-Za-z0-9@+\[\]()=#%:/\\.*\-]{8,4096}")


class Ambiguous(Exception):
    pass


class Fields(layout.Cells):
    """Capture literal labels in approved ID columns or text in masked SMILES cells."""
    def __init__(self,sheet,column,start,allowed=None):
        super().__init__(sheet,{column:(start,layout.SHEETS[sheet][1])})
        self.column,self.start_row,self.allowed = column,start,allowed
        self.seen = set()

    def start(self,tag,attrs):
        super().start(tag,attrs)
        if tag=="c":
            col,row = self.at
            if col!=self.column or row<self.start_row:
                return
            if self.allowed is not None and row not in self.allowed:
                self.kind = None
                return
            if self.at in self.seen:
                raise Ambiguous
            self.seen.add(self.at)
            if self.allowed is not None and self.kind not in ("inlineStr","s"):
                self.kind = None
        elif tag=="f" and getattr(self,"at",None) in self.seen:
            raise Ambiguous

    def text(self,part):
        self.value = (self.value+part)[:MAX_LEN+1]

    def accept(self,at,text):
        if at in self.values:
            raise Ambiguous
        if self.allowed is None:
            if len(text)<=160 and layout.token(text):
                self.values[at] = text
        elif CHARS.fullmatch(text) and "C" in text and "N" in text:
            self.values[at] = text


class LiteralStrings(layout.Shared):
    def text(self,part):
        self.value = (self.value+part)[:MAX_LEN+1]


def scan(z,path,cells,deadline):
    inv.stream(z,path,cells,deadline)
    if cells.need:
        inv.stream(z,"xl/sharedStrings.xml",LiteralStrings(cells),deadline)
        if cells.need:
            raise Ambiguous
    return cells.values


def headers(z,path,sheet,deadline):
    h = layout.read(z,path,sheet,deadline)
    found = [at for at,tags in h.values.items() if tags & layout.KEY[sheet]]
    blocks = layout.blocks(h)
    if len(found)!=1 or len(blocks)!=1:
        raise Ambiguous
    key,tags,start,_ = next(iter(blocks.values()))
    col,row = key
    if key!=found[0] or start!=row+1 or len(h.values[key])!=1:
        raise Ambiguous
    used = {col}
    smiles = None
    if sheet==17:
        paired = [at for at,t in h.values.items() if t & layout.NEAR[17]]
        if len(paired)!=1 or h.values[key]!={"compound number"}:
            raise Ambiguous
        smiles,headrow = paired[0]
        if (headrow!=row or smiles==col or len(h.values[paired[0]])!=1
                or sum(c==smiles for c,_ in h.values)!=1):
            raise Ambiguous
        used.add(smiles)
    elif "PAMPA" not in tags or any({"PAMPA","Caco-2"}<=t for t in h.values.values()):
        raise Ambiguous
    if any(end>=row and any(a<=c<=b for c in used)
           for (a,_),(b,end) in h.merged.items()):
        raise Ambiguous
    ids = scan(z,path,Fields(sheet,col,start),deadline)
    return key,ids,smiles


def mask(out):
    status = json.loads((out/layout.REPORTS[2]).read_bytes())
    raw = (out/layout.REPORTS[1]).read_bytes()
    if (status["status"]!="OK" or status["cache_sha256"]!=layout.PIN
            or status["labels_unlocked"] is not False or status["validated_panels"]!=0
            or hashlib.sha256(raw).hexdigest()!=status["sha256"][layout.REPORTS[1]]):
        raise ValueError
    reader = csv.DictReader(io.StringIO(raw.decode("utf-8-sig"),newline=""))
    if tuple(reader.fieldnames or ())!=layout.IDS:
        raise Ambiguous
    rows = list(reader)
    if len(rows)!=status["id_occurrences"] or len(rows)>LIMIT:
        raise Ambiguous
    freq = Counter(r["candidate_id"] for r in rows)
    return [r for r in rows if r["sheet_position"]=="33" and freq[r["candidate_id"]]==1
            and r["sheet17_compound_count"]=="1" and "PAMPA" in r["nearby_assay_markers"].split("|")]


def collect(raw,rows,metrics):
    deadline = time.monotonic()+85.
    with ZipFile(io.BytesIO(raw)) as z:
        book = inv.Index()
        inv.stream(z,"xl/workbook.xml",book,deadline)
        inv.stream(z,"xl/_rels/workbook.xml.rels",book,deadline)
        if len(book.sheets)!=34 or len(book.paths)!=34:
            raise Ambiguous
        paths = {i:book.paths[book.sheets[i-1][0]] for i in (17,33)}
        a,left,_ = headers(z,paths[33],33,deadline)
        b,right,col = headers(z,paths[17],17,deadline)
        counts = [Counter(layout.token(x) for x in values.values()) for values in (left,right)]
        chosen = set()
        for row in rows:
            i,j = layout.coord(row["cell"]),layout.coord(row["sheet17_first_cells"])
            ident = row["candidate_id"]
            if (row["header"]!=layout.address(a) or i[0]!=a[0] or j[0]!=b[0]
                    or i not in left or j not in right or layout.token(left[i])!=ident
                    or layout.token(right[j])!=ident or any(freq[ident]!=1 for freq in counts)):
                raise Ambiguous
            # Reject normalization-only joins, e.g. "peptide 23b" versus "23b".
            if left[i]==right[j] and left[i]==ident:
                if j[1] in chosen:
                    raise Ambiguous
                chosen.add(j[1])
        metrics["exact_links"] = len(chosen)
        if not chosen:
            return []
        if len(chosen)>LIMIT:
            raise Ambiguous
        values = scan(z,paths[17],Fields(17,col,b[1]+1,chosen),deadline)
        if any(c!=col or i not in chosen for c,i in values):
            raise Ambiguous
        unique = Counter(values.values())
        return [s for _,s in sorted(values.items()) if unique[s]==1]


def project(out:Path) -> tuple[list[str],dict[str,int]]:
    """Return tentative structure strings in memory and nonidentifying counts only."""
    metrics = dict(eligible_ids=0,exact_links=0,projected=0,ambiguous=0,unavailable=0,manual_review=1)
    try:
        rows = mask(Path(out))
        metrics["eligible_ids"] = len(rows)
        if not rows:
            return [],metrics
        path = inv.CACHE/inv.FILE
        if path.is_symlink() or inv.CACHE.is_symlink() or path.stat().st_size>inv.MAX_BYTES:
            raise ValueError
        raw = path.read_bytes()
        if hashlib.sha256(raw).hexdigest()!=layout.PIN:
            raise ValueError
        result = collect(raw,rows,metrics)
        metrics["projected"] = len(result)
        return result,metrics
    except Ambiguous:
        metrics["ambiguous"] = 1
    except Exception:
        metrics["unavailable"] = 1
    return [],metrics
