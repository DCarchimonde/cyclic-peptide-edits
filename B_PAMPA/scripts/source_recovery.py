"""B_30. Recover two open supplements, then build the B_27 blinded text index.

The fixed requests carry only public identifiers. No project inputs, assays,
private host names or proxy configuration are included in the output archive.
"""
import hashlib
import io
import json
from pathlib import Path
import queue
import re
import socket
import ssl
import tempfile
import threading
import time
from urllib.error import HTTPError, URLError
from urllib.parse import parse_qs, urlsplit
from urllib.request import build_opener, getproxies, HTTPSHandler, ProxyHandler, Request
from zipfile import BadZipFile, ZipFile

import mata_inventory as old

# https://europepmc.org/RestfulWebService
# https://pmc-oa-opendata.s3.amazonaws.com/README.txt
PMCID = "PMC13243568"
BUNDLE = "https://www.ebi.ac.uk/europepmc/webservices/rest/"+PMCID+"/supplementaryFiles"
AWS = "https://pmc-oa-opendata.s3.amazonaws.com/"+PMCID+".1/"
METADATA = AWS+PMCID+".1.json"
SOURCES = (AWS, old.BASES[2], old.BASES[1], old.BASES[0])
URLS = {BUNDLE, METADATA} | {prefix+name for prefix in SOURCES for name in old.NAMES.values()}
BUNDLE_MAX = 48*old.MB
MAX_SECONDS = 165


class Failure(Exception):
    """Codes supplied here are fixed strings, never raw response or local data."""


def diagnosis(exc):
    if isinstance(exc,Failure):
        return str(exc)
    if isinstance(exc,HTTPError):
        return "http_"+str(exc.code)
    if isinstance(exc,URLError):
        exc = exc.reason
    for kind,code in ((ssl.SSLCertVerificationError,"certificate_validation"),
                      (ssl.SSLError,"tls"), (socket.gaierror,"dns"),
                      (TimeoutError,"timeout"), (ConnectionRefusedError,"connection_refused"),
                      (ConnectionResetError,"connection_reset"), (BadZipFile,"zip_container"),
                      (PermissionError,"local_permission"), (FileExistsError,"concurrent_write"),
                      (ValueError,"invalid_container_or_metadata")):
        if isinstance(exc,kind):
            return code
    return "transport_or_file_error"


def anonymous_proxy():
    # Respect regular system proxies without harvesting or submitting credentials.
    proxy = getproxies().get("https","")
    if not proxy:
        return {}
    value = proxy if "://" in proxy else "http://"+proxy
    parsed = urlsplit(value)
    if (parsed.scheme not in ("http","https") or not parsed.hostname
            or parsed.username is not None or parsed.password is not None):
        raise Failure("unsupported_or_authenticated_proxy")
    return {"https":value}


def fetch(url,deadline,seconds):
    """Bound even a slow DNS lookup. The worker only reads into memory."""
    if url not in URLS or urlsplit(url).scheme!="https":
        raise Failure("source_not_allowed")
    stop = min(deadline,time.monotonic()+seconds)
    if stop-time.monotonic()<1:
        raise Failure("time_budget")
    limit = BUNDLE_MAX if url==BUNDLE else old.MB if url==METADATA else old.LIMIT
    result = queue.Queue(maxsize=1)

    def worker():
        try:
            opener = build_opener(ProxyHandler(anonymous_proxy()),old.NoRedirect(),
                                  HTTPSHandler(context=ssl.create_default_context()))
            request = Request(url,headers={"User-Agent":"PAMPA-attachment-inventory/2.0",
                                            "Accept-Encoding":"identity"})
            with opener.open(request, timeout=max(1,min(16,stop-time.monotonic()))) as response:
                size = response.headers.get("Content-Length")
                if response.status!=200 or response.geturl()!=url:
                    raise Failure("unexpected_response")
                if size is not None and not (0<int(size)<=limit):
                    raise Failure("size_limit")
                if response.headers.get_content_type() in {"text/html","application/xhtml+xml"}:
                    raise Failure("html_in_place_of_attachment")
                stream = io.BytesIO()
                while True:
                    if time.monotonic()>stop:
                        raise Failure("timeout")
                    part = response.read(128*1024)
                    if not part:
                        break
                    if stream.tell()+len(part)>limit:
                        raise Failure("size_limit")
                    stream.write(part)
                if size is not None and stream.tell()!=int(size):
                    raise Failure("truncated")
                result.put((stream.getvalue(),None))
        except Exception as exc:
            result.put((None,diagnosis(exc)))

    threading.Thread(target=worker,daemon=True).start()
    try:
        raw,error = result.get(timeout=max(0,stop-time.monotonic()))
    except queue.Empty:
        raise Failure("timeout") from None
    if error:
        raise Failure(error)
    return raw


def object_digests(raw):
    # Only read digests from matching media keys. Metadata cannot add request URLs.
    obj = json.loads(raw)
    if str(obj.get("doi","")).lower()!=old.DOI:
        raise Failure("metadata_doi")
    hashes = {}
    for link in obj.get("media_urls",[]):
        if not isinstance(link,str):
            continue
        u = urlsplit(link)
        for kind,name in old.NAMES.items():
            if not u.path.endswith("/"+PMCID+".1/"+name):
                continue
            token = parse_qs(u.query).get("md5",[""])[0].lower()
            if re.fullmatch("[0-9a-f]{32}",token):
                hashes[kind] = token
    return hashes


def member(raw,kind):
    # No extraction by archive paths. Read only named, size-bounded members.
    with ZipFile(io.BytesIO(raw)) as z:
        if len(z.infolist())>1000:
            raise Failure("excess_archive_entries")
        name = old.NAMES[kind]
        names = {name, PMCID+"_"+name, PMCID+"-"+name}
        found = [i for i in z.infolist() if i.filename.rsplit("/",1)[-1] in names]
        if len(found)!=1:
            raise Failure("member_absent_or_ambiguous")
        entry = found[0]
        if entry.flag_bits & 1 or not 0<entry.file_size<=old.LIMIT:
            raise Failure("unexpected_member")
        with z.open(entry) as src:
            payload = src.read(old.LIMIT+1)
        if len(payload)!=entry.file_size:
            raise Failure("truncated")
        return payload


def check(path,kind,official=None):
    verified = old.inspect(path,kind)
    # PMC reports approximately 8.7 MB (PDF) and 5.1 MB (source workbook).
    bounds = (7,11) if kind=="pdf" else (4,7)
    if not bounds[0]*old.MB<=verified["bytes"]<=bounds[1]*old.MB:
        raise Failure("unexpected_article_file_size")
    if official and hashlib.md5(path.read_bytes(),usedforsecurity=False).hexdigest()!=official:
        raise Failure("nih_media_digest")
    if kind=="xlsx":
        old.inventory(path)
    return verified


def acquire(kind,raw,official):
    """Validate before installing, never replace a user's file or digest."""
    name = old.NAMES[kind]
    dest = old.DATA/name
    stamp = old.DATA/(name+".sha256")
    with tempfile.TemporaryDirectory(dir=old.DATA) as temp:
        path = Path(temp)/name
        path.write_bytes(raw)
        info = check(path,kind,official)
        if stamp.exists() or stamp.is_symlink():
            raise Failure("existing_digest_without_file")
        with dest.open("xb") as stream:
            stream.write(raw)
        with stamp.open("x",encoding="ascii") as stream:
            stream.write(info["sha256"]+"\n")
    return info


def recover(entries):
    old.DATA.mkdir(parents=True,exist_ok=True)
    if old.DATA.is_symlink() or old.DATA.resolve()!=Path(__file__).resolve().parents[1]/"data/raw/mata_2026":
        raise Failure("redirected_data_directory")
    pending = []
    for kind,row in entries.items():
        path = old.DATA/row["filename"]
        stamp = old.DATA/(path.name+".sha256")
        try:
            if path.is_symlink() or stamp.is_symlink():
                raise Failure("linked_cache_entry")
            if not path.exists():
                if stamp.exists():
                    raise Failure("existing_digest_without_file")
                pending.append(kind)
                continue
            info = check(path,kind)
            if stamp.exists():
                if (not stamp.is_file() or stamp.stat().st_size>128
                        or stamp.read_text(encoding="ascii").strip()!=info["sha256"]):
                    raise Failure("cache_digest_changed")
            else:
                with stamp.open("x",encoding="ascii") as f:
                    f.write(info["sha256"]+"\n")
            row.update(ready=True,origin="local",**info)
        except Exception as exc:
            row["local_error"] = diagnosis(exc)
    if not pending:
        return
    deadline = time.monotonic()+MAX_SECONDS
    print("B30 trying the public Europe PMC supplement archive",flush=True)
    try:
        raw = fetch(BUNDLE,deadline,55)
    except Exception as exc:
        for kind in pending:
            entries[kind]["attempts"].append(dict(url=BUNDLE,error=diagnosis(exc)))
    else:
        for kind in list(pending):
            try:
                info = acquire(kind,member(raw,kind),None)
                entries[kind].update(ready=True,origin=BUNDLE,**info)
                pending.remove(kind)
            except Exception as exc:
                entries[kind]["attempts"].append(dict(url=BUNDLE,error=diagnosis(exc)))
        del raw
    if not pending:
        return
    hashes = {}
    try:
        hashes = object_digests(fetch(METADATA,deadline,9))
    except Exception as exc:
        for kind in pending:
            entries[kind]["attempts"].append(dict(url=METADATA,error=diagnosis(exc)))
    # Alternate file types so a single failed download cannot exhaust the whole budget.
    for base in SOURCES:
        if not pending:
            break
        print("B30 trying "+urlsplit(base).hostname,flush=True)
        for kind in list(pending):
            row = entries[kind]
            url = base+row["filename"]
            dest = old.DATA/row["filename"]
            if dest.exists() or dest.is_symlink():
                pending.remove(kind)
                row["local_error"] = "inspect_existing_file"
                continue
            try:
                info = acquire(kind,fetch(url,deadline,35),hashes.get(kind))
                row.update(ready=True,origin=url,nih_media_md5_checked=kind in hashes,**info)
                pending.remove(kind)
            except Exception as exc:
                row["attempts"].append(dict(url=url,error=diagnosis(exc)))


def main(out:Path,threads:int=1):
    out = Path(out)
    out.mkdir(parents=True,exist_ok=True)
    entries = {k:dict(filename=old.NAMES[k],ready=False,attempts=[]) for k in ("xlsx","pdf")}
    sheets,index,problem = [],[],None
    try:
        recover(entries)
        if entries["xlsx"]["ready"]:
            sheets,index = old.inventory(old.DATA/old.NAMES["xlsx"])
    except Exception as exc:
        problem = diagnosis(exc)
    old.save_rows(out/"mata_sheets.csv",["sheet","figure","title_tags","markers","hits"],sheets)
    old.save_rows(out/"mata_index.csv",["sheet","cell","marker"],index)
    result = dict(status="OK" if sheets and entries["pdf"]["ready"] else "REVIEW",
                  pdf=entries["pdf"]["ready"],xlsx=entries["xlsx"]["ready"],sheets=len(sheets),
                  index_hits=len(index),assay_labels_used=0,validated_panels=0)
    report = dict(**result,optional=True,doi=old.DOI,article=old.ARTICLE,files=entries,issue=problem,
                  source="Mata et al., Nature Communications (2026). Europe PMC and NIH NLM PMC Article Datasets.",
                  local_directory="B_PAMPA/data/raw/mata_2026",
                  manual="Copy the publisher's Supplementary Information and Source data files to the local "
                         "directory using the exact filenames. Check existing files and stamps before replacing.",
                  scope="An index of text markers and sheet positions. No numeric assay values, original materials "
                        "or full worksheet titles are returned. Source eligibility requires a separate review.")
    (out/"recovery_status.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n",encoding="utf-8")
    print("B_SOURCE_RECOVERY_{status} sheets={sheets} index={index_hits} validated_panels=0".format(**result),
          flush=True)
    return result
