"""B91. Count peptide identifiers under two independent headings on sheet 33.

Only the pinned B77 workbook is eligible. The B83 global column uniqueness
rule excluded both vertically stacked sections. Inspect column A alone, never
read data columns and never use a sheet-wide title to assign an assay.
"""
from collections import Counter, defaultdict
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

REPORTS = ("section_coverage.csv", "section_status.json")
PIN = "3e9810a4c0b037a30703e1acf812b0a60045f29726e3102a9675bd04a48acd74"
SHEET = 33
SECTIONS = ((5, 6, 15), (16, 18, 29))
SLOTS = frozenset(i for _, end, last in SECTIONS for i in range(end+1, last+1))
HEADER = frozenset((1, 5, 16))
COLS = ("section", "heading", "window", "slots", "recognized", "distinct", "repeated",
        "plain_number", "prefixed_number", "modified_code", "named_peptide",
        "excluded_merged", "unrecognized_text", "missing_or_excluded", "pdb_candidates",
        "endpoint_assignment")
# The article's Fig. 6 gives public cyclic peptide identifiers. PDB 9IH9 is
# the linear peptide 6 and cannot establish the structure of a cyclic analog.
STRUCTURES = {"30": "9QDU", "33": "9QBS", "34": "9QBT"}
NUMBER = re.compile(
    r"(?:(?P<prefix>(?:cyclic )?peptide|compound|cpd\.?)\s*[-#]?\s*|#\s*)?"
    r"(?P<number>[1-9][0-9]{0,2})(?P<suffix>[a-z]?)(?P<mod>-(?:ca|nh2|oh|nme))?",
    re.ASCII | re.I,
)
NAMED = {
    "cyclosporin a": "csa", "cyclosporine a": "csa", "csa": "csa",
    "cyclosporin d": "csd", "cyclosporine d": "csd", "csd": "csd",
    "cyclosporin h": "csh", "cyclosporine h": "csh", "csh": "csh",
    "gramicidin s": "gramicidin s", "octreotide": "octreotide",
    "somatostatin": "somatostatin", "oxytocin": "oxytocin",
    "vasopressin": "vasopressin", "valinomycin": "valinomycin",
}


def classify(text):
    if len(text)>48:
        return None
    value = " ".join(text.strip().split()).replace("–","-").replace("−","-")
    if not value.isascii():
        return None
    value = value.lower()
    if value in NAMED:
        return "named_peptide", NAMED[value]
    match = NUMBER.fullmatch(value)
    if not match:
        return None
    suffix = match["suffix"] + (match["mod"] or "")
    kind = ("modified_code" if suffix else
            "prefixed_number" if match["prefix"] or value.startswith("#") else "plain_number")
    return kind, match["number"] + suffix


class PeptideCells:
    """Pass one checks headings. Pass two admits only disjoint identifier slots."""
    def __init__(self, allowed, headings=False):
        self.allowed, self.headings = allowed, headings
        self.kind, self.collect, self.value = None, False, ""
        self.need, self.values, self.merges = defaultdict(list), {}, {}
        self.seen, self.unknown = set(), set()
        self.size = ""

    def start(self, tag, attrs):
        if tag=="dimension":
            self.size = attrs.get("ref","")
        if self.headings and tag=="mergeCell":
            a,b = map(layout.coord,attrs["ref"].split(":"))
            if a[0]=="A":
                if a[1] in self.merges or b[1]<a[1] or b[1]>29:
                    raise ValueError("unexpected_merge")
                self.merges[a[1]] = b
        if tag=="c":
            self.kind, self.value = None, ""
            col, row = layout.coord(attrs["r"])
            if col=="A" and row in self.allowed:
                if row in self.seen:
                    raise ValueError("duplicate_slot")
                self.seen.add(row)
                self.row = row
                kind = attrs.get("t","n")
                if kind in ("s","inlineStr") or (not self.headings and kind=="n"):
                    self.kind = kind
        elif tag=="f":
            # Also drop cached formula outputs, including shared formulas.
            self.kind = None
            self.value = ""
        self.collect = ((self.kind=="inlineStr" and tag=="t") or
                        (self.kind in ("s","n") and tag=="v"))

    def text(self, part):
        self.value = (self.value+part)[:161]

    def accept(self, row, text):
        if self.headings:
            self.values[row] = inv.tags(text)
        elif text.strip():
            code = classify(text)
            if code is None:
                self.unknown.add(row)
            else:
                self.values[row] = code

    def end(self, tag):
        self.collect = False
        if tag=="c":
            if self.kind=="s":
                if not re.fullmatch(r"[0-9]{1,8}", self.value):
                    raise ValueError("bad_shared_index")
                self.need[int(self.value)].append(self.row)
            elif self.kind=="inlineStr":
                self.accept(self.row,self.value)
            elif self.kind=="n" and re.fullmatch(r"[1-9][0-9]{0,2}",self.value):
                self.accept(self.row,self.value)
            self.kind, self.value = None, ""


def scan(z, xml, cells, deadline):
    inv.stream(z,xml,cells,deadline)
    if cells.size!="A1:S29":
        raise ValueError("unexpected_sheet_shape")
    if cells.need:
        inv.stream(z,"xl/sharedStrings.xml",layout.Shared(cells),deadline)
    if cells.need:
        raise ValueError("unresolved_strings")
    return cells


def sections(raw):
    deadline = time.monotonic()+85.
    with ZipFile(io.BytesIO(raw)) as z:
        book = inv.Index()
        inv.stream(z,"xl/workbook.xml",book,deadline)
        inv.stream(z,"xl/_rels/workbook.xml.rels",book,deadline)
        if len(book.sheets)!=34 or len(book.paths)!=34 or len(set(book.paths.values()))!=34:
            raise ValueError("unexpected_sheet_map")
        xml = book.paths[book.sheets[SHEET-1][0]]
        h = scan(z,xml,PeptideCells(HEADER,headings=True),deadline)
        if not {"PAMPA","Caco-2"} <= h.values.get(1,set()):
            raise ValueError("wrong_title")
        for first,end,_ in SECTIONS:
            if h.values.get(first)!={"peptide"} or h.merges.get(first)!=("A",end):
                raise ValueError("unexpected_peptide_header")
        # Exclude merged labels and neighboring captions rather than associating
        # one merged value with several potential entries.
        merged = set()
        for first,(_,end) in h.merges.items():
            merged.update(range(first,end+1))
        ids = scan(z,xml,PeptideCells(SLOTS-merged),deadline)
    rows, unique = [], []
    for section,(first,end,last) in enumerate(SECTIONS,1):
        positions = set(range(end+1,last+1))
        found = [ids.values[i] for i in positions if i in ids.values]
        kinds = Counter(k for k,_ in found)
        names = {n for _,n in found}
        unique.append(names)
        skip = len(positions & merged)
        unparsed = len(positions & ids.unknown)
        rows.append(dict(section=section,heading=f"A{first}:A{end}",window=f"A{end+1}:A{last}",
            slots=len(positions),recognized=len(found),distinct=len(names),repeated=len(found)-len(names),
            plain_number=kinds["plain_number"],prefixed_number=kinds["prefixed_number"],
            modified_code=kinds["modified_code"],named_peptide=kinds["named_peptide"],
            excluded_merged=skip,unrecognized_text=unparsed,
            missing_or_excluded=len(positions)-skip-unparsed-len(found),
            pdb_candidates=len(names & STRUCTURES.keys()),endpoint_assignment="unresolved"))
    return rows, unique


def main(out:Path,threads:int):
    if threads<1:
        raise ValueError("Positive thread count required")
    rows, unique, issues = [], [set(),set()], []
    try:
        path = inv.CACHE/inv.FILE
        if (path.is_symlink() or inv.CACHE.is_symlink() or path.stat().st_size>inv.MAX_BYTES
                or layout.PIN!=PIN):
            raise ValueError("unknown_archive")
        raw = path.read_bytes()
        if hashlib.sha256(raw).hexdigest()!=PIN:
            raise ValueError("incorrect_archive_pin")
        rows, unique = sections(raw)
    except Exception as exc:
        issues.append(type(exc).__name__)
    with (out/REPORTS[0]).open("w",encoding="utf-8",newline="") as f:
        w = csv.DictWriter(f,fieldnames=COLS)
        w.writeheader()
        w.writerows(rows)
    names = unique[0] | unique[1]
    result = dict(status="REVIEW" if issues else "OK",sections=len(rows),
        recognized=sum(r["recognized"] for r in rows),distinct=len(names),
        shared=len(unique[0] & unique[1]),pdb_candidates=len(names & STRUCTURES.keys()),
        validated_panels=0,labels_unlocked=False)
    detail = dict(**result,issues=issues,doi=inv.DOI,expected_cache_sha256=PIN,
        sha256={REPORTS[0]:hashlib.sha256((out/REPORTS[0]).read_bytes()).hexdigest()},
        sheet=SHEET,worksheet_title_markers=["PAMPA","Caco-2"] if rows else [],
        section_assays_verified=0,manual_review=True,linked_to_sheet17=False,
        reference="https://doi.org/10.1038/s41589-026-02237-7",
        public_cyclic_structure_references=["https://www.rcsb.org/structure/"+v for v in STRUCTURES.values()],
        scope="OK means both section masks were audited. The two heading ranges are separate. "
              "Count only short literal identifiers, one to three digit positive integers in the dedicated "
              "peptide column and a fixed vocabulary of peptide names. Merged entries, formula cells and "
              "unrecognized labels are excluded. Empty or excluded slots tell us nothing about measurements. "
              "A shared title cannot distinguish PAMPA from Caco-2. Do not join sheet 17 by number. "
              "No assay fields, outcome coverage, similarity or graph matches were evaluated.",
        identity="Public structure references from Fig. 6 are listed unconditionally. The candidate count "
                 "uses number coincidence only. Exclude the linear 9IH9 complex. Require the chemical drawing, "
                 "stereochemistry, cyclization linker and assay assignment before any identity decision.")
    (out/REPORTS[1]).write_text(json.dumps(detail,indent=2,allow_nan=False)+"\n",encoding="utf-8")
    print("B_SECTIONS_{status} sections={sections}/2 recognized={recognized} distinct={distinct} "
          "shared={shared} pdb_candidates={pdb_candidates} validated=0".format(**result),flush=True)
    return result
