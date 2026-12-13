"""B97. One blinded, byte-pinned follow-up to B90's archive_limits outcome.

Only the workbook index, internal worksheet relationships, worksheets and
needed shared strings are read. Never open images, drawings, external targets,
formulas or embedding payloads. Never return free text from worksheets.
"""
from collections import Counter
from contextlib import contextmanager
import csv
import hashlib
import io
import json
from pathlib import Path
import re
import time
from types import SimpleNamespace
from xml.parsers.expat import ExpatError
from zipfile import BadZipFile, ZipFile, ZIP_DEFLATED, ZIP_STORED

from rdkit import rdBase

import external_files as archive
import pilot_structures as prior
import source_inventory as xml
import workbook_recovery as b90


REPORTS = ("book26_sheets.csv", "book26_groups.csv", "book26_status.json")
DOI = "10.1021/acs.jmedchem.4c01956"
VERSION = "PMC11571107.1"
NAME = "jm4c01956_si_002.xlsx"
SIZE = 16689278
SHA = "0d275e7b1012b47276ca3a007533d3d1c19710456bd8b96fd2e159b8b7902c7a"
MD5 = "73ec38abc406257a39c97d9765ec94aa"
MIB = 1024 * 1024
LIMIT = dict(index_bytes=8*MIB, xml_part_bytes=192*MIB, xml_all_passes_bytes=640*MIB,
             xml_seconds=300, sheets=128, depth=96, elements=16_000_000,
             selected_cells=150_000, cells_per_pass=50_000, literals=8000,
             heading_rows=xml.HEADER_ROWS, network_seconds=b90.NETWORK_WAIT)
INDEX = ("xl/workbook.xml", "xl/_rels/workbook.xml.rels")
WORKSHEET = re.compile(r"xl/worksheets/sheet[0-9]+\.xml")
IDS = prior.IDENTITY | {"compoundnumber", "peptidenumber", "compoundno", "peptideno",
                        "number", "idnumber", "cpd", "cpdid", "cpdno", "sampleid"}
TABLE = b90.TABLE + ("structure_terms", "assay_terms", "id_marker", "drawing_refs",
                     "embedded_refs", "unsupported_strings")
Stop = b90.Stop


def metadata(z):
    """Record each B90 predicate separately, without opening any entry."""
    entries = z.infolist()
    names = Counter(z.namelist())
    sizes = [i.file_size for i in entries]
    stats = dict(entries=len(entries), duplicate_names=sum(v > 1 for v in names.values()),
                 declared_total=sum(sizes), declared_max=max(sizes, default=0),
                 encrypted=sum(bool(i.flag_bits & 1) for i in entries),
                 other_methods=sum(i.compress_type not in (ZIP_DEFLATED, ZIP_STORED) for i in entries),
                 media=sum(n.startswith("xl/media/") and not n.endswith("/") for n in names),
                 image_files=sum(bool(re.fullmatch(
                     r"xl/media/[^/]+\.(?:png|jpe?g|gif|bmp|svg|emf|wmf|tiff?)", n, re.I)) for n in names),
                 drawings=sum(bool(re.fullmatch(r"xl/drawings/drawing\d+\.xml", n)) for n in names),
                 embedded=sum(n.startswith("xl/embeddings/") and not n.endswith("/") for n in names))
    flags = dict(member_count=stats["entries"] > 4096, duplicate_name=stats["duplicate_names"],
                 inflated_sum=stats["declared_total"] > b90.MAX_TOTAL,
                 inflated_member=stats["declared_max"] > b90.MAX_MEMBER,
                 encryption=stats["encrypted"], compression_method=stats["other_methods"])
    stats["b90_triggers"] = [key for key, flag in flags.items() if flag]
    return stats, names


class Parts:
    """Narrow read interface for B77's DTD/entity-denying Expat scanner."""
    def __init__(self, z, names, log):
        self.z, self.names, self.log = z, names, log
        self.deadline = time.monotonic() + LIMIT["xml_seconds"]

    @contextmanager
    def open(self, name):
        if name not in INDEX and name != "xl/sharedStrings.xml" and not WORKSHEET.fullmatch(name):
            raise Stop("disallowed_part")
        if not self.names[name]:
            raise Stop("missing_part")
        if self.names[name] != 1:
            raise Stop("duplicate_selected_part")
        item = self.z.getinfo(name)
        if item.orig_filename != name or item.flag_bits & 1:
            raise Stop("unsafe_selected_part")
        if item.compress_type not in (ZIP_STORED, ZIP_DEFLATED):
            raise Stop("selected_compression_method")
        bound = LIMIT["index_bytes" if name in INDEX else "xml_part_bytes"]
        visits = self.log["visits"]
        entry = dict(part=name, declared=item.file_size, read=0)
        visits.append(entry)
        if item.file_size > bound:
            raise Stop("selected_part_size")
        if self.log["bytes"] + item.file_size > LIMIT["xml_all_passes_bytes"]:
            raise Stop("total_xml_size")
        with self.z.open(item) as handle:
            def read(n):
                xml.check(self.deadline)
                if not 0 < n <= 32768:
                    raise Stop("invalid_read")
                block = handle.read(n)
                entry["read"] += len(block)
                self.log["bytes"] += len(block)
                if entry["read"] > min(bound, item.file_size):
                    raise Stop("selected_inflate_overrun")
                if self.log["bytes"] > LIMIT["xml_all_passes_bytes"]:
                    raise Stop("total_inflate_overrun")
                return block

            yield SimpleNamespace(read=read)
            if entry["read"] != item.file_size:
                raise Stop("selected_length_mismatch")

    def parse(self, name, observer):
        try:
            xml.stream(self, name, Watch(observer, self.log), self.deadline)
        except ExpatError:
            raise Stop("malformed_xml") from None
        except (ValueError, KeyError):
            raise Stop("xml_policy_or_index") from None


class Watch:
    """Bound parser events over all passes, including repeated shared strings."""
    def __init__(self, observer, log):
        self.child, self.log, self.depth = observer, log, 0

    @property
    def collect(self):
        return self.child.collect

    def start(self, tag, attrs):
        self.depth += 1
        self.log["elements"] += 1
        if self.depth > LIMIT["depth"] or self.log["elements"] > LIMIT["elements"]:
            raise Stop("xml_complexity")
        self.child.start(tag, attrs)

    def end(self, tag):
        self.child.end(tag)
        self.depth -= 1

    def text(self, part):
        self.child.text(part)


class Columns(b90.ColumnPass):
    def __init__(self, title, log, columns=None):
        super().__init__(title, columns)
        self.log = log
        self.has_id = False
        self.drawings = self.embeds = 0
        self.unsupported = Counter()

    def start(self, tag, attrs):
        super().start(tag, attrs)
        if tag == "c" and self.at:
            if self.kind:
                self.log["selected_cells"] += 1
                if self.log["selected_cells"] > LIMIT["selected_cells"]:
                    raise Stop("projected_cell_limit")
            elif attrs.get("t") == "str":
                # Excel uses this type for cached formula results.
                self.unsupported[self.at[0]] += 1
        elif tag in ("drawing", "picture", "legacyDrawing", "legacyDrawingHF"):
            self.drawings += 1
        elif tag == "oleObject":
            self.embeds += 1

    def accept(self, at, text):
        if self.columns is None:
            if len(text) <= 100 and re.sub("[^a-z0-9]", "", text.lower()) in IDS:
                self.has_id = True
        elif text.strip()[:1] in ("=", "+", "-", "@"):
            self.skipped[at[0]] += 1
            return
        count = len(self.literal[at[0]]) if self.columns is not None else 0
        super().accept(at, text)
        if self.columns is not None and len(self.literal[at[0]]) > count:
            self.log["literals"] += 1
            if self.log["literals"] > LIMIT["literals"]:
                raise Stop("literal_limit")


def resolve(parts, passes):
    wanted = {}
    for item in passes:
        for idx in item.need:
            wanted.setdefault(idx, []).append(item)
    if wanted:
        parts.parse("xl/sharedStrings.xml", b90.Strings(wanted))
    if wanted:
        raise Stop("missing_shared_string")


def read_tables(parts):
    index = xml.Index()
    for name in INDEX:
        parts.parse(name, index)
    keys = [key for key, _ in index.sheets]
    if (not 1 <= len(keys) <= LIMIT["sheets"] or len(set(keys)) != len(keys)
            or set(keys) != set(index.paths) or len(set(index.paths.values())) != len(keys)):
        raise Stop("worksheet_index")

    headers, bodies = {}, {}
    for key, title in index.sheets:
        headers[key] = Columns(title, parts.log)
        parts.parse(index.paths[key], headers[key])
    resolve(parts, headers.values())
    for key, header in headers.items():
        cols = {col:min(rows) for col, rows in header.headings.items() if len(rows) == 1}
        if cols:
            bodies[key] = Columns(header.tags, parts.log, cols)
            parts.parse(index.paths[key], bodies[key])
    resolve(parts, bodies.values())
    tables = []
    for pos, key in enumerate(keys, 1):
        h = headers[key]
        for col, rows in sorted(h.headings.items()) or [("", set())]:
            tokens, skipped, formulas, unsupported, heading = [], 0, 0, 0, ""
            state = "no_named_column" if not col else "ambiguous_heading"
            if len(rows) == 1:
                body = bodies[key]
                heading = min(rows)
                tokens, skipped = body.literal[col], body.skipped[col]
                formulas, unsupported = body.formulas[col], body.unsupported[col]
                state = "pending" if tokens else "no_literal"
            diag, _ = b90.table("26_book", pos, col, heading, h.tags, state, tokens, skipped, formulas)
            diag.update(structure_terms="|".join(sorted(h.tags & xml.STRUCTURE)),
                        assay_terms="|".join(sorted(h.tags & set(xml.TERMS))),
                        id_marker=h.has_id, drawing_refs=h.drawings, embedded_refs=h.embeds,
                        unsupported_strings=unsupported)
            tables.append((diag, tokens))
    return tables


def audit(log, sheets, groups):
    log["stage"] = "download"
    raw = b90.obtain(VERSION, NAME, SIZE)
    log["received_bytes"] = len(raw)
    if len(raw) != SIZE:
        raise Stop("size_mismatch")
    log["sha256"] = hashlib.sha256(raw).hexdigest()
    log["md5"] = hashlib.md5(raw, usedforsecurity=False).hexdigest()
    if log["sha256"] != SHA or log["md5"] != MD5:
        raise Stop("digest_mismatch")
    log["verified"] = True
    log["stage"] = "central_directory"
    with ZipFile(io.BytesIO(raw)) as z:
        log["archive"], names = metadata(z)
        log["stage"] = "xml"
        tables = read_tables(Parts(z, names, log["xml"]))
    sheets.extend(diag for diag, _ in tables)
    log["stage"] = "screen"
    issues = set()
    refs = None
    for diag, tokens in tables:
        if not tokens:
            if diag["status"] != "no_named_column":
                issues.add(diag["status"])
            continue
        if refs is None:
            refs = prior.references()
            log["reference_lists"] = sorted(refs)
            if set(refs) != {"snapshot", "mirror"}:
                issues.add("reference_missing")
        try:
            group = archive._screen(f"26_book_{diag['sheet']}_{diag['column']}", tokens, 0, refs)
        except Exception:
            diag["status"] = "graph_error"
            issues.add("graph_error")
            continue
        group.update(doi=DOI, provisional=True)
        groups.append(group)
        diag["status"] = "screened"
        if group["invalid_smiles"] or not group["unique_graphs"]:
            diag["status"] = "incomplete_graphs"
            issues.add("incomplete_graphs")
        if diag["skipped_text"] or diag["formulas_ignored"] or diag["unsupported_strings"]:
            issues.add("incomplete_column")
    if issues:
        raise Stop("|".join(sorted(issues)))
    log["stage"] = "complete"
    return "screened" if groups else "no_named_column"


def main(out: Path, threads: int):
    if threads < 1:
        raise ValueError("Expected positive threads")
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    sheets, groups = [], []
    log = dict(doi=DOI, version=VERSION, file=NAME, expected_bytes=SIZE, expected_sha256=SHA, expected_md5=MD5,
               verified=False, limits=LIMIT, reference_lists=[], rdkit=rdBase.rdkitVersion,
               xml=dict(bytes=0, visits=[], selected_cells=0, literals=0, elements=0))
    status = "REVIEW"
    try:
        with rdBase.BlockLogs():
            reason = audit(log, sheets, groups)
        status = "OK"
    except Stop as exc:
        reason = str(exc)
    except BadZipFile:
        reason = "bad_zip_or_crc"
    except TimeoutError:
        reason = "xml_timeout" if log.get("stage") == "xml" else "timeout"
    except Exception as exc:
        reason = type(exc).__name__
    finally:
        archive._keys.cache_clear()
    result = dict(status=status, reason=reason, verified=log["verified"],
                  sheets=len({row["sheet"] for row in sheets}), screens=len(groups),
                  explicit=sum(g["explicit_parents"] for g in groups),
                  inferred_only=sum(g["inferred_only_parents"] for g in groups),
                  validated_panels=0, labels_unlocked=False)
    for name, fields, rows in ((REPORTS[0], TABLE, sheets),
                               (REPORTS[1], list(groups[0]) if groups else ["source"], groups)):
        with (out/name).open("w", encoding="utf-8", newline="") as fp:
            writer = csv.DictWriter(fp, fieldnames=fields)
            writer.writeheader()
            writer.writerows(rows)
    log.update(result)
    log["report_sha256"] = {p:hashlib.sha256((out/p).read_bytes()).hexdigest() for p in REPORTS[:2]}
    log["scope"] = (
        "Only the B90 #26 workbook. No recheck of the CSV or #27. OK marks technical completion. "
        "Markers use sheet titles and fixed words in the first 24 rows. Media, drawings, embedded "
        "objects and ID headings are clues only. They do not establish molecular identities. "
        "A missing named SMILES column does not exclude structures elsewhere. "
        "Each named column is screened separately by reversible single N-methyl edits. "
        "Reference checks cover full and demethylated structures with and without stereo. "
        "Counts can overlap across columns. No assay values, provenance decisions or validation.")
    (out/REPORTS[-1]).write_text(json.dumps(log, indent=2, allow_nan=False)+"\n", encoding="utf-8")
    print("B_BOOK26_{status} reason={reason} verified={verified} sheets={sheets} "
          "screens={screens} explicit={explicit} inferred={inferred_only} validated=0".format(**result),
          flush=True)
    return result
