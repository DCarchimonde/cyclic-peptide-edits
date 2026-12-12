"""B_27. Optional, blinded inventory of two public Mata et al. attachments.

No shell, browser, credentials, project inputs, spreadsheet engine or PDF renderer.
Source files stay local. This inventory cannot establish panel eligibility.
"""
from collections import Counter
import csv
import hashlib
import io
import json
from pathlib import Path
import posixpath
import re
import tempfile
import time
from urllib.request import build_opener, HTTPRedirectHandler, ProxyHandler, Request
import xml.etree.ElementTree as ET
from zipfile import ZipFile

DOI = "10.1038/s41467-026-71641-3"
ARTICLE = "https://pmc.ncbi.nlm.nih.gov/articles/PMC13243568/"
DATA = Path(__file__).resolve().parents[1]/"data/raw/mata_2026"
NAMES = {"pdf":"41467_2026_71641_MOESM1_ESM.pdf", "xlsx":"41467_2026_71641_MOESM4_ESM.xlsx"}
# The NIH NLM PubMed Central Article Datasets provide public media where permitted.
# https://pmc.ncbi.nlm.nih.gov/tools/pmcaws/ and https://pmc-oa-opendata.s3.amazonaws.com/README.txt
MEDIA = "esm/art%3A10.1038%2Fs41467-026-71641-3/MediaObjects/"
BASES = ("https://pmc-oa-opendata.s3.us-east-1.amazonaws.com/PMC13243568.1/",
         "https://static-content.springer-cdn.net/"+MEDIA,
         "https://media.springernature.com/full/springer-static/"+MEDIA)
MB = 1024*1024
LIMIT = 16*MB
REL = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id"
CELL = re.compile(r"[A-Z]{1,3}[1-9][0-9]{0,6}")
ID = re.compile(r"\bS[\s-]?(?:[5-9]|1[0-9]|2[0-3])\b",re.I)
FIGURE = re.compile(r"\b(?:fig(?:ure)?\.?\s*|supplementary\s+fig(?:ure)?\.?\s*)S?\s*11\b",re.I)


class NoRedirect(HTTPRedirectHandler):
    def redirect_request(self,*args,**kwargs):
        return None


def download(url, path, deadline):
    # Only fixed, anonymous HTTPS destinations. No redirects, cookies or ambient proxy auth.
    if url not in {b+n for b in BASES for n in NAMES.values()}:
        raise ValueError("Unexpected source")
    opener = build_opener(ProxyHandler({}),NoRedirect())
    deadline = min(deadline,time.monotonic()+22)
    request = Request(url,headers={"User-Agent":"PAMPA-source-inventory/1.0","Accept-Encoding":"identity"})
    with opener.open(request, timeout=7) as response:
        if (response.status!=200 or response.geturl()!=url or
                int(response.headers.get("Content-Length",0))>LIMIT or
                response.headers.get_content_type() in {"text/html","text/plain","application/json"}):
            raise ValueError("Unavailable public attachment")
        with path.open("wb") as stream:
            while chunk := response.read(128*1024):
                if time.monotonic()>deadline or stream.tell()+len(chunk)>LIMIT:
                    raise TimeoutError("Attachment transfer limit")
                stream.write(chunk)


def inspect(path,kind):
    if path.is_symlink() or not path.is_file() or not 256*1024<=path.stat().st_size<=LIMIT:
        raise ValueError("Attachment missing or size outside expected range")
    raw = path.read_bytes()
    if kind=="pdf":
        if not raw.startswith(b"%PDF-") or b"%%EOF" not in raw[-4096:]:
            raise ValueError("Invalid PDF container")
    else:
        if not raw.startswith(b"PK\x03\x04"):
            raise ValueError("Not an XLSX container")
        with ZipFile(io.BytesIO(raw)) as z:
            entries = z.infolist()
            if (len(entries)>5000 or len(set(z.namelist()))!=len(entries)
                    or sum(f.file_size for f in entries)>192*MB
                    or any(f.flag_bits & 1 or "vbaproject" in f.filename.lower() for f in entries)
                    or not {"[Content_Types].xml","xl/workbook.xml","xl/_rels/workbook.xml.rels"}.issubset(z.namelist())):
                raise ValueError("Unexpected workbook container")
    return dict(sha256=hashlib.sha256(raw).hexdigest(),bytes=len(raw))


def obtain(kind):
    name = NAMES[kind]
    path = DATA/name
    record = dict(filename=name,ready=False,attempts=[])
    try:
        DATA.mkdir(parents=True,exist_ok=True)
        if path.exists() or path.is_symlink():
            info = inspect(path,kind)
            stamp = DATA/(name+".sha256")
            if stamp.is_file() and stamp.read_text(encoding="ascii").strip()!=info["sha256"]:
                raise ValueError("Cached bytes changed")
            return dict(record,ready=True,origin="existing_local",**info)
        deadline = time.monotonic()+36
        for base in BASES:
            if time.monotonic()>deadline:
                break
            url = base+name
            try:
                with tempfile.TemporaryDirectory(dir=DATA) as temp:
                    incoming = Path(temp)/name
                    download(url,incoming,deadline)
                    info = inspect(incoming,kind)
                    if path.exists():
                        raise FileExistsError("Concurrent file creation")
                    incoming.rename(path)
                    (DATA/(name+".sha256")).write_text(info["sha256"]+"\n",encoding="ascii")
                    return dict(record,ready=True,origin=url,**info)
            except Exception as exc:
                record["attempts"].append(dict(url=url,error=type(exc).__name__,http=getattr(exc,"code",None)))
                if path.exists():
                    break
    except Exception as exc:
        record["local_error"] = type(exc).__name__
    return record


def xml(z,name):
    if z.getinfo(name).file_size>64*MB:
        raise ValueError("XML part too large")
    raw = z.read(name)
    if b"\x00" in raw or re.search(br"<!\s*(DOCTYPE|ENTITY)",raw,re.I):
        raise ValueError("Unexpected XML declaration")
    return raw


def markers(text):
    # Return only controlled categories, never the supplied labels or values.
    tags = set()
    if FIGURE.search(text):
        tags.add("figure_11_candidate")
    if re.search(r"pampa",text,re.I):
        tags.add("PAMPA")
    if re.search(r"permeab",text,re.I):
        tags.add("permeability")
    if re.search(r"\bN[\s\-–]?me(?:thyl\w*)?\b",text,re.I):
        tags.add("N_methyl")
    for match in ID.finditer(text):
        tags.add("S"+re.sub(r"[^0-9]","",match.group()))
    return sorted(tags)


def tags(element):
    return markers("".join(t.text or "" for t in element.findall(".//{*}t"))[:4096])


def cells(z,part,shared):
    # No extraction of members, hyperlink traversal, numeric reads or formula evaluation.
    for _,c in ET.iterparse(io.BytesIO(xml(z,part)),events=("end",)):
        if c.tag.endswith("}row"):
            c.clear()
        if not c.tag.endswith("}c"):
            continue
        coord,kind = c.get("r",""),c.get("t","")
        if CELL.fullmatch(coord) and c.find("{*}f") is None:
            if kind=="s":
                ix = c.findtext("{*}v","")
                if ix.isdigit() and len(ix)<10:
                    yield coord,shared.get(int(ix),())
            elif kind=="inlineStr":
                yield coord,tags(c)
        c.clear()


def inventory(path):
    sheets,index = [],[]
    with ZipFile(path) as z:
        meta = ET.fromstring(xml(z,"[Content_Types].xml"))
        if not any(u.get("PartName")=="/xl/workbook.xml" and
                   u.get("ContentType","").endswith("spreadsheetml.sheet.main+xml") for u in meta):
            raise ValueError("Expected standard macro-free workbook")
        book = ET.fromstring(xml(z,"xl/workbook.xml"))
        links = ET.fromstring(xml(z,"xl/_rels/workbook.xml.rels"))
        mapping = {r.get("Id"):posixpath.normpath(posixpath.join("/xl",r.get("Target",""))).lstrip("/")
                   for r in links if r.get("TargetMode","Internal")=="Internal"
                   and r.get("Type","").endswith("/worksheet")}
        shared = {}
        if "xl/sharedStrings.xml" in z.namelist():
            ix = 0
            for _,s in ET.iterparse(io.BytesIO(xml(z,"xl/sharedStrings.xml")),events=("end",)):
                if s.tag.endswith("}si"):
                    if found := tags(s):
                        shared[ix] = found
                    ix += 1
                    s.clear()
        visited = set()
        for number,sheet in enumerate(book.findall("{*}sheets/{*}sheet"),1):
            part = mapping.get(sheet.get(REL))
            if not part:  # Charts and non-worksheet parts carry no cell table.
                continue
            if (part in visited or not re.fullmatch(r"xl/worksheets/sheet[0-9]+\.xml",part)
                    or number>512):
                raise ValueError("Unexpected worksheet reference")
            visited.add(part)
            # The full title can include numerical results. Only release a figure identifier or tags.
            title = sheet.get("name","")
            label = "|".join(markers(title))
            figure = re.search(r"\bfig(?:ure)?\.?\s*(S?\s*\d{1,3})\b",title,re.I)
            safe_id = ("Fig"+re.sub(r"\s+","",figure[1].upper())) if figure else ""
            counts = Counter()
            for coord,found in cells(z,part,shared):
                for marker in found:
                    counts[marker] += 1
                    if counts[marker]<=6 and len(index)<1200:
                        index.append(dict(sheet=number,cell=coord,marker=marker))
            sheets.append(dict(sheet=number,figure=safe_id,title_tags=label,
                               markers="|".join(sorted(counts)),hits=sum(counts.values())))
    if not sheets:
        raise ValueError("No readable worksheets")
    return sheets,index


def save_rows(path,fields,rows):
    with path.open("w",encoding="utf-8",newline="") as stream:
        writer = csv.DictWriter(stream,fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def main(out: Path, threads: int=1):
    out = Path(out)
    out.mkdir(parents=True,exist_ok=True)
    records = {kind:obtain(kind) for kind in ("xlsx","pdf")}
    sheets, index, problem = [],[],None
    if records["xlsx"]["ready"]:
        try:
            sheets,index = inventory(DATA/NAMES["xlsx"])
        except Exception as exc:
            problem = type(exc).__name__
    save_rows(out/"mata_sheets.csv",["sheet","figure","title_tags","markers","hits"],sheets)
    save_rows(out/"mata_index.csv",["sheet","cell","marker"],index)
    result = dict(status="OK" if sheets and records["pdf"]["ready"] else "REVIEW",
                  pdf=records["pdf"]["ready"],xlsx=records["xlsx"]["ready"],sheets=len(sheets),
                  index_hits=len(index),assay_labels_used=0,validated_panels=0)
    report = dict(**result, optional=True,doi=DOI,article=ARTICLE,
                  attribution="Mata et al., Nature Communications (2026). NIH NLM PubMed Central Article Datasets.",
                  local_directory="B_PAMPA/data/raw/mata_2026",files=records,worksheet_issue=problem,
                  manual="Use the article's Supplementary Information and Source Data links. Keep original filenames.",
                  interpretation="Inventory only. Check Fig. S11 against parent identities, edits and PAMPA protocol. "
                                 "S11 labels can also be compound identifiers. No measurements or original files returned.",
                  scope="First six coordinates per marker per worksheet, up to 1200. Text cells only. "
                        "No PDF content, pictures, macros, formulas or numeric cell values interpreted.")
    (out/"mata_status.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n",encoding="utf-8")
    print("B_MATA_{status} sheets={sheets} index={index_hits} validated_panels=0".format(**result),flush=True)
    return result
