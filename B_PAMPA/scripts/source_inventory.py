"""B77. Blinded workbook inventory. No endpoint extraction or structure export.

Only worksheet ordinals, shape metadata and fixed vocabulary are reportable.
Never evaluate formulas or follow workbook links. Ignore numeric cells entirely.
The archive itself contains outcomes and is kept under the local cache only.
"""
import csv
import hashlib
import io
import json
import os
from pathlib import Path
import re
import tempfile
import time
from urllib.parse import parse_qs, urlsplit
from urllib.request import build_opener, HTTPRedirectHandler, Request
from xml.parsers import expat
from zipfile import ZipFile

REPORTS = ("inventory_sheets.csv","inventory_status.json")
DOI = "10.1038/s41589-026-02237-7"
PENDING = "10.26434/chemrxiv.15002828"
FILE = "41589_2026_2237_MOESM3_ESM.xlsx"
SPRINGER = "https://static-content.springer-cdn.net/esm/art%3A10.1038%2Fs41589-026-02237-7/MediaObjects/"+FILE
VERSION = "PMC13661285.1"
NLM = "https://pmc-oa-opendata.s3.amazonaws.com/"+VERSION+"/"
ROOT = Path(__file__).resolve().parents[1]
CACHE = ROOT/"cache"/"inventory_77"
MAX_BYTES = 32*1024*1024
SECONDS = 85
HEADER_ROWS = 24
COLUMNS = ("sheet_position","dimension","structure_tokens","assay_tokens")
STRUCTURE = frozenset(("smiles","canonical smiles","isomeric smiles","inchi","inchikey","helm",
    "structure","chemical structure","sequence","peptide sequence","amino acid sequence",
    "compound id","peptide id","compound","compound number","peptide","peptide number",
    "analogue","analog","name","n-methylation","n-methyl","nme","building block","linker"))
TERMS = {"PAMPA":r"\bpampa\b|\bparallel artificial membrane (?:permeability|permeation) assay\b",
         "CAPA":r"\bcapa\b|\bchloroalkane penetration assay\b",
         "uptake":r"\buptake\b|\bintracellular accumulation\b",
         "Caco-2":r"\bcaco[ -]?2\b", "MDCK":r"\bmdck\b",
         "permeability":r"\bpermeability\b", "binding":r"\bbinding\b|\baffinity\b"}
ADDRESS = r"[A-Z]{1,3}[1-9][0-9]{0,6}"


class NoRedirect(HTTPRedirectHandler):
    def redirect_request(self,*args,**kwargs):
        return None


def check(deadline):
    if time.monotonic()>=deadline:
        raise TimeoutError


def fetch(url,limit,deadline):
    check(deadline)
    req = Request(url,headers={"User-Agent":"PAMPA-source-inventory/1","Accept-Encoding":"identity"})
    with build_opener(NoRedirect()).open(req,timeout=max(.2,min(12.,deadline-time.monotonic()))) as response:
        if response.status!=200 or response.geturl()!=url:
            raise ValueError
        raw = bytearray()
        while True:
            check(deadline)
            part = response.read1(65536)
            if not part:
                return bytes(raw)
            raw.extend(part)
            if len(raw)>limit:
                raise ValueError


def retrieve(route,deadline):
    if route=="springer":
        return fetch(SPRINGER,MAX_BYTES,deadline)
    # Verify the exact supplementary filename and article DOI via the NLM
    # manifest. Never use a remote URL or path taken from an untrusted file.
    meta = json.loads(fetch(NLM+VERSION+".json",2*1024*1024,deadline))
    if str(meta["doi"]).casefold()!=DOI:
        raise ValueError
    links = [urlsplit(r if isinstance(r,str) else r["url"]) for r in meta["media_urls"]]
    match, = [link for link in links if link.path.rsplit("/",1)[-1]==FILE]
    raw = fetch(NLM+FILE,MAX_BYTES,deadline)
    md5 = parse_qs(match.query).get("md5")
    if md5 and md5[0].lower()!=hashlib.md5(raw,usedforsecurity=False).hexdigest():
        raise ValueError
    return raw


def tags(value):
    text = " ".join(value.casefold().replace("_"," ").replace("–","-").split())
    if not text or len(text)>160:
        return set()
    structural = {k for k in STRUCTURE if k==text}
    return structural | {k for k,pat in TERMS.items() if re.search(pat,text)}


def stream(z,name,observer,deadline):
    """No DTDs, no external entities. The parser only dispatches selected text nodes."""
    xml = expat.ParserCreate(namespace_separator="|")
    def deny(*_):
        raise ValueError
    xml.StartDoctypeDeclHandler = deny
    xml.ExternalEntityRefHandler = deny
    xml.EntityDeclHandler = deny
    def start(q,attrs):
        item = q.rsplit("|",1)[-1]
        observer.start(item,attrs)
        xml.CharacterDataHandler = observer.text if observer.collect else None
    def end(q):
        observer.end(q.rsplit("|",1)[-1])
        xml.CharacterDataHandler = observer.text if observer.collect else None
    xml.StartElementHandler = start
    xml.EndElementHandler = end
    with z.open(name) as f:
        while True:
            check(deadline)
            block = f.read(32768)
            xml.Parse(block,not block)
            if not block:
                break


class Index:
    collect = False
    def __init__(self):
        self.sheets = []
        self.paths = {}

    def start(self,tag,attrs):
        if tag=="Relationship" and attrs.get("Type","").endswith("/worksheet"):
            path = attrs["Target"]
            if path.startswith("/xl/"):
                path = path[1:]
            else:
                path = "xl/"+path
            if (not re.fullmatch(r"xl/worksheets/sheet[0-9]+\.xml",path)
                    or attrs.get("TargetMode","Internal")!="Internal" or attrs["Id"] in self.paths):
                raise ValueError
            self.paths[attrs["Id"]] = path
        if tag=="sheet":
            key, = [v for k,v in attrs.items() if k.endswith("|id")]
            self.sheets.append((key,tags(attrs.get("name",""))))

    def end(self,tag):
        pass


class Headers:
    """Shared-string pointers are metadata. Numeric and formula values are ignored."""
    def __init__(self):
        self.dimension = ""
        self.tokens = set()
        self.refs = set()
        self.kind = None
        self.collect = False
        self.value = ""

    def start(self,tag,attrs):
        if tag=="dimension":
            dim = attrs.get("ref","")
            if re.fullmatch(ADDRESS+"(?::"+ADDRESS+")?",dim):
                self.dimension = dim
        if tag=="c":
            self.kind = None
            self.value = ""
            ref = re.fullmatch(r"[A-Z]{1,3}([1-9][0-9]{0,6})",attrs.get("r",""))
            if ref and int(ref[1])<=HEADER_ROWS and attrs.get("t") in ("s","inlineStr"):
                self.kind = attrs["t"]
        elif tag=="f":
            self.kind = None
        self.collect = (self.kind=="inlineStr" and tag=="t") or (self.kind=="s" and tag=="v")

    def text(self,part):
        self.value = (self.value+part)[:161]

    def end(self,tag):
        self.collect = False
        if tag=="c":
            if self.kind=="inlineStr":
                self.tokens.update(tags(self.value))
            elif self.kind=="s":
                if not re.fullmatch(r"[0-9]{1,8}",self.value):
                    raise ValueError
                self.refs.add(int(self.value))
            self.kind = None


class Shared:
    def __init__(self,need):
        self.need = need
        self.i = -1
        self.collect = False
        self.value = ""

    def start(self,tag,attrs):
        if tag=="si":
            self.i += 1
            self.value = ""
        self.collect = tag=="t" and self.i in self.need

    def text(self,part):
        self.value = (self.value+part)[:161]

    def end(self,tag):
        self.collect = False
        if tag=="si" and self.i in self.need:
            for sheet in self.need.pop(self.i):
                sheet.tokens.update(tags(self.value))


def inventory(raw,deadline):
    with ZipFile(io.BytesIO(raw)) as z:
        parts = z.infolist()
        if (len(parts)>4096 or len(set(z.namelist()))!=len(parts)
                or sum(x.file_size for x in parts)>192*1024*1024
                or any(x.file_size>64*1024*1024 or x.flag_bits & 1 for x in parts)):
            raise ValueError
        book = Index()
        stream(z,"xl/workbook.xml",book,deadline)
        stream(z,"xl/_rels/workbook.xml.rels",book,deadline)
        if (not 1<=len(book.sheets)<=256 or len(book.sheets)!=len(book.paths)
                or {k for k,_ in book.sheets}!=set(book.paths)
                or len(set(book.paths.values()))!=len(book.paths)):
            raise ValueError
        sheets,need = [],{}
        for key,title in book.sheets:
            sheet = Headers()
            sheet.tokens.update(title)
            stream(z,book.paths[key],sheet,deadline)
            sheets.append(sheet)
            for idx in sheet.refs:
                need.setdefault(idx,[]).append(sheet)
        if need:
            stream(z,"xl/sharedStrings.xml",Shared(need),deadline)
        if need:
            raise ValueError
    return [dict(sheet_position=i,dimension=h.dimension,
        structure_tokens="|".join(sorted(h.tokens & STRUCTURE)),
        assay_tokens="|".join(sorted(h.tokens.intersection(TERMS)))) for i,h in enumerate(sheets,1)]


def save(file,raw):
    with tempfile.NamedTemporaryFile(dir=file.parent,delete=False) as tmp:
        path = Path(tmp.name)
        tmp.write(raw)
    try:
        os.replace(path,file)
    finally:
        path.unlink(missing_ok=True)


def obtain(deadline,issues):
    CACHE.mkdir(exist_ok=True,parents=True)
    archive = CACHE/FILE
    lock = CACHE/"source.sha256"
    if archive.is_symlink() or lock.is_symlink() or CACHE.is_symlink():
        raise ValueError
    if archive.exists() or lock.exists():
        if archive.stat().st_size>MAX_BYTES or lock.stat().st_size>96:
            raise ValueError
        raw = archive.read_bytes()
        digest = hashlib.sha256(raw).hexdigest()
        if digest!=lock.read_text(encoding="ascii").strip():
            raise ValueError
        return inventory(raw,deadline),"cache",digest
    for route in ("springer","nlm"):
        try:
            raw = retrieve(route,deadline)
            rows = inventory(raw,deadline)
        except Exception as exc:
            issues.append(route+"_"+type(exc).__name__)
            continue
        digest = hashlib.sha256(raw).hexdigest()
        save(archive,raw)
        save(lock,digest.encode("ascii"))
        return rows,route,digest
    return [],"unavailable",None


def main(out:Path,threads:int):
    if threads<1:
        raise ValueError("Expected a positive thread count")
    issues = []
    try:
        rows,route,digest = obtain(time.monotonic()+SECONDS,issues)
    except Exception as exc:
        issues.append("inventory_"+type(exc).__name__)
        rows,route,digest = [],"unavailable",None
    with (out/REPORTS[0]).open("w",encoding="utf-8",newline="") as f:
        writer = csv.DictWriter(f,fieldnames=COLUMNS)
        writer.writeheader()
        writer.writerows(rows)
    count = lambda term:sum(term in row["assay_tokens"].split("|") for row in rows)
    result = dict(status="OK" if rows else "REVIEW",sheets=len(rows),pampa_sheets=count("PAMPA"),
                  capa_sheets=count("CAPA"),validated_panels=0,labels_unlocked=False)
    status = dict(**result,doi=DOI,pmcid="PMC13661285",filename=FILE,route=route,sha256=digest,
        inventory_sha256=hashlib.sha256((out/REPORTS[0]).read_bytes()).hexdigest(),
        pending_metadata_only=dict(doi=PENDING,verified=False),attempts_with_issues=issues,
        header_rows=HEADER_ROWS,deadline_seconds=SECONDS,maximum_bytes=MAX_BYTES,
        structural_vocabulary=sorted(STRUCTURE),assay_vocabulary=sorted(TERMS),
        scope="Text markers from sheet titles and the first 24 rows only. "
              "An assay marker cannot establish measured coverage or independence. "
              "CAPA and cell uptake cannot substitute for PAMPA. A missing marker is inconclusive. "
              "The first archive hash is a local commitment. No compound values, scores or formulas "
              "were requested from the parser. Keep the workbook private and do not open it for selection.")
    (out/REPORTS[1]).write_text(json.dumps(status,indent=2,allow_nan=False)+"\n",encoding="utf-8")
    print("B_INVENTORY_{status} sheets={sheets} pampa={pampa_sheets} capa={capa_sheets} "
          "validated=0".format(**result),flush=True)
    return result
