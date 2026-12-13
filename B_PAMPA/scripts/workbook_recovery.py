"""B90. Revisit three fixed PMC supplements without evaluating any endpoints.

Each table or named SMILES column is a separate, provisional structure pool.
Never treat the pooled columns as an experiment or identify a test set here.
"""
from collections import defaultdict
import csv
import hashlib
import io
import json
from pathlib import Path
from queue import Empty, SimpleQueue
import re
from threading import Thread
import time
from urllib.error import HTTPError
from zipfile import ZipFile, ZIP_DEFLATED, ZIP_STORED

from rdkit import rdBase

import external_files as archive
import pilot_structures as prior
import source_inventory as xml


REPORTS = ("recovery_sources.csv", "recovery_sheets.csv", "recovery_groups.csv", "recovery_status.json")
# Exact PMC v1 media basenames and digests from B84 pilot_files.csv plus B85
# structure_sources.csv. The first workbook did not have a B84 SHA-256 digest.
MEDIA = (
    ("26_book", "10.1021/acs.jmedchem.4c01956", "PMC11571107.1", "jm4c01956_si_002.xlsx",
     "73ec38abc406257a39c97d9765ec94aa", None),
    ("26_csv", "10.1021/acs.jmedchem.4c01956", "PMC11571107.1", "jm4c01956_si_003.csv",
     "32b065a34a3e1785e97c017e9606645e", "0509750b1eda05e277aaf341f9619a17b6cedcc04ecdd29d1ac698808d543322"),
    ("27_book", "10.1021/jacs.3c10949", "PMC10885153.1", "ja3c10949_si_002.xlsx",
     "dd9ba3a247795c9027d6a0a8b51f2c87", "fb8da11ed75c97f0457b95ebe71407545af2bdd08390af863efc37584ba5a666"),
)
MIB = 1024 * 1024
HOST = "https://pmc-oa-opendata.s3.amazonaws.com/"
CAP = {"26_book":48*MIB, "26_csv":4*MIB, "27_book":4*MIB}
MAX_TOTAL, MAX_MEMBER = 192*MIB, 64*MIB
NETWORK_WAIT, XML_WAIT = 75, 105
MAX_TOKENS = 8000
ADDR = re.compile(r"([A-Z]{1,3})([1-9][0-9]{0,6})")
# A structure field must contain a literal organic molecule. Disconnected
# compounds are left to B59's eligibility checks. No formulas, names or CX data.
MOLECULE = re.compile(r"[a-zA-Z0-9@+\[\]\\/()%=#:$.*-]{1,2048}")
INFO = ("source","doi","version","file","expected_md5","expected_sha256","status","verified",
        "sha256","bytes","tables","screens")
TABLE = ("source","sheet","column","heading_row","pampa_marker","mdck_marker","literal_count",
         "skipped_text","formulas_ignored","status")


class Stop(Exception):
    """Only safe fixed diagnostic codes may be returned in this exception."""


def obtain(version,filename,limit):
    # B77 requests identity encoding and requires HTTP 200 without redirects.
    # A queue timeout also bounds resolver stalls. Verify digests before parsing.
    end = time.monotonic()+NETWORK_WAIT
    queue = SimpleQueue()

    def load():
        try:
            data = xml.fetch(HOST+version+"/"+filename,limit,end)
        except HTTPError as exc:
            exc.close()
            data = "http_error"
        except TimeoutError:
            data = "network_timeout"
        except ValueError:
            data = "size_or_response_limit"
        except Exception:
            data = "network_error"
        queue.put(data)

    Thread(target=load,daemon=True).start()
    try:
        raw = queue.get(timeout=NETWORK_WAIT)
    except Empty:
        raise Stop("network_timeout") from None
    if isinstance(raw,str):
        raise Stop(raw)
    return raw


class ColumnPass:
    """First pass records fixed header tokens. Second pass visits named columns."""
    def __init__(self,title,columns=None):
        self.tags = set(title)
        self.columns = columns
        self.headings = defaultdict(set)
        self.literal = defaultdict(list)
        self.skipped = defaultdict(int)
        self.formulas = defaultdict(int)
        self.need = defaultdict(list)
        self.seen = set()
        self.kind,self.at,self.collect,self.text_value = None,None,False,""

    def start(self,tag,attrs):
        if tag=="c":
            self.kind,self.at,self.text_value = None,None,""
            match = ADDR.fullmatch(attrs.get("r",""))
            if not match:
                raise Stop("bad_cell_reference")
            col,row = match[1],int(match[2])
            if self.columns is None:
                take = row<=xml.HEADER_ROWS
            else:
                take = col in self.columns and row>self.columns[col]
            if take:
                self.at = col,row
                if attrs.get("t") in ("s","inlineStr"):
                    self.kind = attrs["t"]
                    if self.at in self.seen or len(self.seen)>=50000:
                        raise Stop("cell_index_limit")
                    self.seen.add(self.at)
        elif tag=="f":
            if self.at and self.columns is not None:
                self.formulas[self.at[0]] += 1
            self.kind = None
        self.collect = (self.kind=="inlineStr" and tag=="t") or (self.kind=="s" and tag=="v")

    def text(self,part):
        self.text_value = (self.text_value+part)[:2049]

    def accept(self,at,text):
        col,row = at
        if self.columns is None:
            self.tags.update(xml.tags(text))
            if len(text)<=100 and re.sub("[^a-z0-9]","",text.lower()) in prior.SMILES:
                self.headings[col].add(row)
            return
        s = text.strip()
        if not s:
            return
        if len(text)<=2048 and MOLECULE.fullmatch(s) and re.search("[Cc]",s) and re.search("[Nn]",s):
            self.literal[col].append(s)
        else:
            self.skipped[col] += 1

    def end(self,tag):
        self.collect = False
        if tag=="c":
            if self.kind=="inlineStr":
                self.accept(self.at,self.text_value)
            elif self.kind=="s":
                if not re.fullmatch("[0-9]{1,8}",self.text_value):
                    raise Stop("invalid_string_index")
                self.need[int(self.text_value)].append(self.at)
            self.at,self.kind = None,None


class Strings(xml.Shared):
    def text(self,part):
        self.value = (self.value+part)[:2049]

    def end(self,tag):
        self.collect = False
        if tag=="si":
            for dest in self.need.pop(self.i,()):
                for at in dest.need.pop(self.i):
                    dest.accept(at,self.value)
            self.value = ""


def resolve(z,passes,deadline):
    need = defaultdict(list)
    for item in passes:
        for idx in item.need:
            need[idx].append(item)
    if need:
        xml.stream(z,"xl/sharedStrings.xml",Strings(need),deadline)
    if need:
        raise Stop("missing_string")


def table(src,sheet,col,heading,tags,state,tokens=(),skipped=0,formulas=0):
    return (dict(source=src,sheet=sheet,column=col,heading_row=heading,pampa_marker="PAMPA" in tags,
                 mdck_marker="MDCK" in tags,literal_count=len(tokens),skipped_text=skipped,
                 formulas_ignored=formulas,status=state),tokens)


def workbook(src,raw):
    stop = time.monotonic()+XML_WAIT
    with ZipFile(io.BytesIO(raw)) as z:
        members = z.infolist()
        if (len(members)>4096 or len(set(z.namelist()))!=len(members)
                or sum(i.file_size for i in members)>MAX_TOTAL
                or any(i.file_size>MAX_MEMBER or i.flag_bits & 1
                       or i.compress_type not in (ZIP_DEFLATED,ZIP_STORED) for i in members)):
            raise Stop("archive_limits")
        index = xml.Index()
        xml.stream(z,"xl/workbook.xml",index,stop)
        xml.stream(z,"xl/_rels/workbook.xml.rels",index,stop)
        if (not 1<=len(index.sheets)<=128 or len(index.sheets)!=len(index.paths)
                or {k for k,_ in index.sheets}!=set(index.paths)
                or len(set(index.paths.values()))!=len(index.paths)):
            raise Stop("worksheet_index")
        if src=="27_book" and len(index.sheets)!=5:
            raise Stop("changed_sheet_count")
        headers,bodies = {},{}
        for key,title in index.sheets:
            headers[key] = ColumnPass(title)
            xml.stream(z,index.paths[key],headers[key],stop)
        resolve(z,headers.values(),stop)
        for key,h in headers.items():
            cols = {col:min(rows) for col,rows in h.headings.items() if len(rows)==1}
            if cols:
                bodies[key] = ColumnPass(h.tags,cols)
                xml.stream(z,index.paths[key],bodies[key],stop)
        resolve(z,bodies.values(),stop)
        tables = []
        for pos,(key,_) in enumerate(index.sheets,1):
            h = headers[key]
            if not h.headings:
                tables.append(table(src,pos,"","",h.tags,"no_named_column"))
            for col,rows in sorted(h.headings.items()):
                if len(rows)!=1:
                    tables.append(table(src,pos,col,"",h.tags,"ambiguous_heading"))
                    continue
                body = bodies[key]
                vals = body.literal[col]
                tables.append(table(src,pos,col,min(rows),h.tags,"pending" if vals else "no_literal",
                                    vals,body.skipped[col],body.formulas[col]))
    return tables


def csv_file(src,raw):
    # focus=False selects the one named SMILES column. Nothing is filtered by
    # ID or assay and no inferred series is assigned to these 24 records.
    parts,meta = prior.select_columns(raw,focus=False)
    mols = parts.get("single_file",[])
    if len(mols)!=24 or meta["rows"]!=24 or meta["blanks"] or not meta["pampa_heading"]:
        raise Stop("changed_csv_layout")
    return [table(src,0,"SMILES",1,{"PAMPA"},"pending",mols)]


def audit(entry,refs,sheets,groups):
    src,doi,version,name,md5,pin = entry
    rec = dict(source=src,doi=doi,version=version,file=name,expected_md5=md5,expected_sha256=pin,
               status="pending",verified=False,tables=0,screens=0)
    try:
        raw = obtain(version,name,CAP[src])
        sha = hashlib.sha256(raw).hexdigest()
        rec.update(sha256=sha,bytes=len(raw))
        if (hashlib.md5(raw,usedforsecurity=False).hexdigest()!=md5 or (pin and sha!=pin)):
            raise Stop("digest_mismatch")
        rec["verified"] = True
        rows = csv_file(src,raw) if name.endswith(".csv") else workbook(src,raw)
        rec["tables"] = len(rows)
        count,issues,matched = 0,False,False
        for diag,tokens in rows:
            sheets.append(diag)
            if not tokens:
                issues |= diag["status"] in ("ambiguous_heading","no_literal")
                continue
            count += len(tokens)
            if count>MAX_TOKENS:
                diag["status"] = "structure_limit"
                issues = True
                continue
            source = f"{src}_{diag['sheet']}_{diag['column']}"
            try:
                result = archive._screen(source,tokens,0,refs)
                result.update(doi=doi,provisional=True)
                groups.append(result)
                rec["screens"] += 1
                diag["status"] = "screened" if result["unique_graphs"] else "no_readable_graph"
                issues |= bool(result["invalid_smiles"] or not result["unique_graphs"])
                if diag["sheet"]==4 and diag["pampa_marker"] and result["unique_graphs"]:
                    matched = True
            except Exception:
                diag["status"] = "graph_error"
                issues = True
        if src=="27_book" and not matched:
            raise Stop("sheet4_incomplete")
        rec["status"] = "partial" if issues else ("screened" if rec["screens"] else "no_named_column")
    except Stop as exc:
        rec["status"] = str(exc)
    except Exception as exc:
        # External strings, paths, response text and RDKit diagnostics stay local.
        rec["status"] = type(exc).__name__
    return rec


def main(out:Path,threads:int):
    if threads<1:
        raise ValueError("Expected positive threads")
    sheets,groups,sources = [],[],[]
    with rdBase.BlockLogs():
        refs = prior.references()
        for entry in MEDIA:
            rec = audit(entry,refs,sheets,groups)
            sources.append(rec)
            print(f"B90 {rec['source']} {rec['status']} tables={rec['tables']} screens={rec['screens']}",flush=True)
    archive._keys.cache_clear()
    for path,fields,rows in zip(REPORTS[:3],(INFO,TABLE,list(groups[0]) if groups else ["source"]),
                                (sources,sheets,groups),strict=True):
        with (out/path).open("w",encoding="utf-8",newline="") as f:
            w = csv.DictWriter(f,fieldnames=fields)
            w.writeheader()
            w.writerows(rows)
    done = all(row["status"] in ("screened","no_named_column") for row in sources) and len(refs)==2
    result = dict(status="OK" if done else "REVIEW",verified=sum(row["verified"] for row in sources),
                  workbooks=sum(row["source"].endswith("_book") and bool(row["tables"]) for row in sources),
                  screens=len(groups),explicit=sum(g["explicit_parents"] for g in groups),
                  inferred_only=sum(g["inferred_only_parents"] for g in groups),
                  validated_panels=0,labels_unlocked=False)
    details = dict(**result,reference_lists=sorted(refs),rdkit=rdBase.rdkitVersion,
        files={r["source"]:r["status"] for r in sources},
        limits=dict(bytes_per_file=CAP,max_inflated=MAX_TOTAL,max_member=MAX_MEMBER,
                    network_seconds_each=NETWORK_WAIT,xml_seconds_each=XML_WAIT,
                    projected_limit=MAX_TOKENS,heading_rows=xml.HEADER_ROWS),
        sha256={p:hashlib.sha256((out/p).read_bytes()).hexdigest() for p in REPORTS[:3]},
        scope="Targeted follow-up of B84 and B85. MD5 identifies the PMC v1 supplements from B84. "
              "B90 records the first SHA-256 for the larger workbook. Only named structure fields enter "
              "the reversible edit screen. No formula evaluation or numerical endpoint parsing. A marker "
              "may come from a worksheet title. CSV is a mixed-source structural pool. It has no verified "
              "series or assay assignment. Worksheets and columns are screened separately. Counts across "
              "screens may include duplicate structures and must not be summed as independent evidence. "
              "The same full and N-demethylated overlap checks against both B59 reference lists apply. "
              "Missing or repeated SMILES headings, formulas and filtered text can limit coverage. "
              "No named column is a valid inventory outcome. OK certifies only technical completion. "
              "Do not use these structural leads as validation before reviewing assay and source identity.")
    (out/REPORTS[-1]).write_text(json.dumps(details,indent=2,allow_nan=False)+"\n",encoding="utf-8")
    print("B_RECOVERY_{status} verified={verified}/3 screens={screens} explicit={explicit} "
          "inferred={inferred_only} validated=0".format(**result),flush=True)
    return result
