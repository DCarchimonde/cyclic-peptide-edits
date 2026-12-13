"""B84. Inspect public supplement metadata for the exact 85 leads from B78.

No queries by outcome, title, author or compound. Only the fixed PMC bucket
is contacted. Article PDFs, CSVs, structures, nested archives and links are
never opened. Small XLSX candidates get the B77 fixed-vocabulary scan.
Raw manifests and workbooks stay in memory and are not part of any report.
"""
from collections import Counter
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
from urllib.parse import parse_qs, quote, unquote, urlsplit
from zipfile import ZipFile, ZIP_DEFLATED, ZIP_STORED

import source_inventory as inv

REPORTS = ("pilot_articles.csv", "pilot_files.csv", "pilot_headers.csv", "inventory_status_84.json")
PIN = "bbd7ee54ec1654afb4265279c9b6a0d60144ad302f16ef92b063e2682d7fde53"
BASE = "https://pmc-oa-opendata.s3.amazonaws.com/"
LEADS = 85
MIB = 1024 * 1024
MAX_JSON, MAX_BOOK, MAX_INFLATED = 256 * 1024, 4 * MIB, 24 * MIB
MAX_FILES, MAX_BOOKS = 64, 16
MANIFEST_SECONDS, BOOK_SECONDS = 150, 100
EXTENSIONS = {"xlsx", "xls", "csv", "tsv", "sdf", "sdf.gz", "zip", "pdf"}
SAFE = re.compile(r"[A-Za-z0-9_][A-Za-z0-9_. ()+-]{0,179}")
IDENTITY = {"smiles", "canonical smiles", "isomeric smiles", "inchi", "inchikey",
            "helm", "structure", "chemical structure", "sequence", "peptide sequence",
            "amino acid sequence", "compound id", "peptide id", "compound number",
            "peptide number"}
ARTICLE = ("lead", "doi", "pmcid", "b78_supplement", "status", "manifest_sha256",
           "candidates", "skipped_entries", "duplicate_entries")
FILE = ("lead", "doi", "pmcid", "filename", "kind", "manifest_md5", "scan", "sha256",
        "sheets", "pampa_sheets", "joint_sheets")
HEADER = ("lead", "doi", "pmcid", "filename", "sheet_position", "structure_tokens",
          "assay_tokens", "identity_marker", "pampa_marker", "joint_marker")


def pinned_input(runs):
    """Search newest first. Ignore later searches with different DOI rosters."""
    for directory in sorted(runs.glob("panel-experiment_*"), reverse=True):
        if directory.is_symlink() or not directory.is_dir():
            continue
        for name in ("article_leads.csv", "B_return_73.zip"):
            path = directory / name
            try:
                if path.is_symlink() or not path.is_file():
                    continue
                if name.endswith(".zip"):
                    if path.stat().st_size > 8 * MIB:
                        continue
                    with ZipFile(path) as z:
                        if z.namelist().count("article_leads.csv") != 1:
                            continue
                        with z.open("article_leads.csv") as entry:
                            raw = entry.read(16385)
                else:
                    with path.open("rb") as f:
                        raw = f.read(16385)
                if hashlib.sha256(raw).hexdigest() != PIN:
                    continue
                rows = list(csv.DictReader(io.StringIO(raw.decode("utf-8"), newline="")))
                if len(rows) == LEADS and len({r["doi"] for r in rows}) == LEADS:
                    return rows, name
            except Exception:
                continue
    return [], "missing_or_changed"


def request(url, limit, deadline):
    """A finite wait even if the operating system resolver stalls."""
    stop = min(deadline, time.monotonic() + 12)
    answers = SimpleQueue()

    def fetch():
        try:
            result = inv.fetch(url, limit, stop)
        except HTTPError as exc:
            exc.close()
            result = "unavailable_v1" if exc.code in (403, 404, 410) else "http_error"
        except ValueError:
            result = "size_or_response_limit"
        except Exception:
            result = "transport_error"
        answers.put(result)

    inv.check(stop)
    Thread(target=fetch, daemon=True).start()
    try:
        return answers.get(timeout=max(0., stop - time.monotonic()))
    except Empty:
        return "deadline"


def media(meta, prefix, article):
    """Keep safe basenames, never URLs supplied by metadata or arbitrary paths."""
    links = meta.get("media_urls") or []
    if not isinstance(links, list) or len(links) > 2048:
        raise ValueError("media_limit")
    found = {}
    for obj in links:
        try:
            url = urlsplit(obj if isinstance(obj, str) else obj["url"])
            name = unquote(url.path.rsplit("/", 1)[-1], errors="strict")
            kind = "sdf.gz" if name.lower().endswith(".sdf.gz") else name.rsplit(".", 1)[-1].lower()
            if kind not in EXTENSIONS or name.lower() == prefix.lower() + ".pdf":
                continue
            if not SAFE.fullmatch(name) or ".." in name or "." not in name:
                raise ValueError("not_a_local_basename")
            checks = parse_qs(url.query, keep_blank_values=True, max_num_fields=8).get("md5", [])
            if checks and (len(checks) != 1 or not re.fullmatch("[A-Fa-f0-9]{32}", checks[0])):
                raise ValueError("invalid_digest")
            digest = checks[0].lower() if checks else ""
        except (KeyError, TypeError, ValueError, AttributeError):
            article["skipped_entries"] += 1
            continue
        if name in found:
            article["duplicate_entries"] += 1
            if digest != found[name]["manifest_md5"]:
                found[name]["scan"] = "conflicting_metadata"
            continue
        if len(found) >= MAX_FILES:
            article["skipped_entries"] += 1
            continue
        found[name] = dict(lead=article["lead"], doi=article["doi"], pmcid=article["pmcid"],
                           filename=name, kind=kind, manifest_md5=digest,
                           scan="pending" if kind == "xlsx" else "metadata_only")
    return [found[k] for k in sorted(found)]


def manifest(article, deadline):
    prefix = article["pmcid"] + ".1"
    raw = request(BASE + prefix + "/" + prefix + ".json", MAX_JSON, deadline)
    if isinstance(raw, str):
        return raw, []
    article["manifest_sha256"] = hashlib.sha256(raw).hexdigest()
    meta = json.loads(raw)
    if str(meta.get("doi", "")).strip().lower() != article["doi"]:
        return "doi_mismatch", []
    if "pmcid" in meta:
        pmcid = str(meta["pmcid"]).strip().upper().removesuffix(".1").removeprefix("PMC")
        if "PMC" + pmcid != article["pmcid"]:
            return "pmcid_mismatch", []
    if str(meta.get("version", 1)) != "1":
        return "version_mismatch", []
    if str(meta.get("is_retracted", "")).lower() in ("yes", "true", "1"):
        return "retracted", []
    return "matched", media(meta, prefix, article)


def workbooks(files):
    """One candidate per article before seconds. No content-based prioritization."""
    counts, order = Counter(), []
    for item in files:
        if item["scan"] == "pending":
            lead = item["lead"]
            order.append((counts[lead], lead, item["filename"], item))
            counts[lead] += 1
    for _, _, _, item in sorted(order):
        yield item


def inspect(item, deadline):
    prefix = item["pmcid"] + ".1"
    raw = request(BASE + prefix + "/" + quote(item["filename"], safe=""), MAX_BOOK, deadline)
    if isinstance(raw, str):
        return raw, []
    item["sha256"] = hashlib.sha256(raw).hexdigest()
    if item["manifest_md5"] and hashlib.md5(raw, usedforsecurity=False).hexdigest() != item["manifest_md5"]:
        return "md5_mismatch", []
    with ZipFile(io.BytesIO(raw)) as z:
        parts = z.infolist()
        if (len(parts) > 1024 or sum(i.file_size for i in parts) > MAX_INFLATED or
                any(i.compress_type not in (ZIP_STORED, ZIP_DEFLATED) for i in parts)):
            return "archive_limit", []
    # B77 restricts worksheet paths, ignores numeric and formula cells,
    # blocks XML entities and returns only vocabulary hits plus sheet metadata.
    rows = []
    for sheet in inv.inventory(raw, min(deadline, time.monotonic() + 6)):
        identity = bool(set(sheet["structure_tokens"].split("|")) & IDENTITY)
        pampa = "PAMPA" in sheet["assay_tokens"].split("|")
        rows.append(dict(lead=item["lead"], doi=item["doi"], pmcid=item["pmcid"],
                         filename=item["filename"], sheet_position=sheet["sheet_position"],
                         structure_tokens=sheet["structure_tokens"], assay_tokens=sheet["assay_tokens"],
                         identity_marker=identity, pampa_marker=pampa, joint_marker=identity and pampa))
    item.update(sheets=len(rows), pampa_sheets=sum(r["pampa_marker"] for r in rows),
                joint_sheets=sum(r["joint_marker"] for r in rows))
    return "scanned", rows


def main(out: Path, threads: int):
    if threads < 1:
        raise ValueError("Positive threads required")
    leads, source = pinned_input(out.parent)
    articles, files, headers = [], [], []
    deadline = time.monotonic() + MANIFEST_SECONDS
    seen, failures = set(), 0
    for pos, lead in enumerate(leads, 1):
        pmc = lead["pmcid"]
        row = dict(lead=pos, doi=lead["doi"], pmcid=pmc, b78_supplement=lead["has_supplement"],
                   skipped_entries=0, duplicate_entries=0, candidates=0)
        articles.append(row)
        if not re.fullmatch(r"PMC[0-9]+", pmc):
            row["status"] = "no_pmcid"
        elif pmc in seen:
            row["status"] = "duplicate_pmcid"
        elif failures >= 3 or time.monotonic() >= deadline:
            row["status"] = "lookup_stopped"
        else:
            seen.add(pmc)
            try:
                row["status"], items = manifest(row, deadline)
                row["candidates"] = len(items)
                files.extend(items)
            except Exception:
                row["status"] = "manifest_error"
            failures = failures + 1 if row["status"] in ("deadline", "transport_error", "http_error") else 0
    deadline = time.monotonic() + BOOK_SECONDS
    attempts, digests = 0, set()
    for item in workbooks(files):
        digest = item["manifest_md5"]
        if digest and digest in digests:
            item["scan"] = "duplicate_md5"
        elif attempts >= MAX_BOOKS:
            item["scan"] = "sample_limit"
        elif failures >= 3 or time.monotonic() >= deadline:
            item["scan"] = "lookup_stopped"
        else:
            attempts += 1
            try:
                item["scan"], rows = inspect(item, deadline)
                headers.extend(rows)
                if rows and digest:
                    digests.add(digest)
            except Exception:
                item["scan"] = "workbook_error"
            failures = failures + 1 if item["scan"] in ("deadline", "transport_error", "http_error") else 0
    for name, columns, records in zip(REPORTS[:3], (ARTICLE, FILE, HEADER),
                                      (articles, files, headers), strict=True):
        with (out / name).open("w", encoding="utf-8", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=columns)
            writer.writeheader()
            writer.writerows(records)
    coverage = Counter(row["status"] for row in articles)
    scans = Counter(item["scan"] for item in files)
    issues = (not coverage["matched"] or
              set(coverage) - {"matched", "no_pmcid", "unavailable_v1", "retracted"} or
              set(scans) - {"metadata_only", "scanned", "duplicate_md5", "sample_limit", "archive_limit"} or
              any(a["skipped_entries"] for a in articles))
    result = dict(status="REVIEW" if issues else "OK", leads=len(articles), manifests=coverage["matched"],
                  files=len(files), workbooks=scans["scanned"], pampa_sheets=sum(r["pampa_marker"] for r in headers),
                  joint_sheets=sum(r["joint_marker"] for r in headers), labels_unlocked=False, validated_panels=0)
    details = dict(**result, expected_leads=LEADS, input_source=source, expected_sha256=PIN,
                   matched_pin=bool(leads), endpoint=BASE, version=1, article_counts=coverage,
                   file_counts=scans, workbook_attempts=attempts, identity_markers=sorted(IDENTITY),
                   limits=dict(manifest_seconds=MANIFEST_SECONDS, workbook_seconds=BOOK_SECONDS,
                               per_manifest_bytes=MAX_JSON, candidates_per_article=MAX_FILES,
                               workbook_attempts=MAX_BOOKS, archive_bytes=MAX_BOOK,
                               expanded_bytes=MAX_INFLATED, header_rows=inv.HEADER_ROWS),
                   sha256={f: hashlib.sha256((out / f).read_bytes()).hexdigest() for f in REPORTS[:3]},
                   scope="Version 1 only. Unavailable or missing metadata does not rule out other versions "
                         "or publisher supplements. File basenames are leads only. Only small XLSX files "
                         "receive the B77 vocabulary scan, one per article before second choices in B78 order. "
                         "No numerical readouts, raw titles, formulas, structure strings or free text are returned. "
                         "A joint marker means PAMPA and a possible identifier or structure token on the same "
                         "sheet, including sheet-name markers. It does not require adjacent columns. "
                         "No finding establishes measurement coverage, positional edits or independence. "
                         "Review aliases, previous use, experimental provenance, structures and assay protocols "
                         "before any external evaluation. REVIEW here concerns only this optional lookup.")
    (out / REPORTS[3]).write_text(json.dumps(details, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print("B_PILOT_INVENTORY_{status} leads={leads} manifests={manifests} files={files} workbooks={workbooks} "
          "pampa_sheets={pampa_sheets} joint_sheets={joint_sheets} validated=0".format(**result), flush=True)
    return result
