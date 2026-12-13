"""B58. Project public ChEMBL records to chemical identities only.

Documentation https://chembl.gitbook.io/chembl-interface-documentation/web-services/chembl-data-web-services
The server receives fixed keywords and public IDs returned by this API.
Never follow server-provided links or request endpoint values. Preserve the
full structure ledger locally for a subsequent locked, independent review.
"""
from collections import Counter, defaultdict
import csv
from functools import lru_cache
import hashlib
from http.client import HTTPException
import json
from pathlib import Path
import re
import time
from urllib.error import HTTPError
from urllib.parse import urlencode
from urllib.request import build_opener, HTTPRedirectHandler, Request

from rdkit import Chem, DataStructs, rdBase
from rdkit.Chem import rdFingerprintGenerator

from pair_chemistry import ROOT, EDIT, canonical, edits_for, eligible, identity, write_csv


REPORTS = ("chembl_screen.csv", "chembl_status.json")
LOCAL = "chembl_structures_local.csv"
BASE = "https://www.ebi.ac.uk/chembl/api/data/"
CACHE = ROOT/"cache/chembl_structures_v1"
SNAPSHOT = "c8bc06e5e2e79e21d4cd252a58c2cc21b108c508"
SECONDS, ATTEMPTS = 180, 110
TERMS = ("PAMPA", "parallel artificial membrane", "parallel artificial-membrane")
KNOWN = {"10.1021/acs.jmedchem.3c02162", "10.1039/d4sc02758b", "10.1038/s41467-026-71641-3",
         "10.1038/s41467-023-36978-z"}
FIELDS = {
    "assay": ("assays", ("assay_chembl_id", "document_chembl_id")),
    "document": ("documents", ("document_chembl_id", "doi", "pubmed_id", "year")),
    "activity": ("activities", ("assay_chembl_id", "document_chembl_id", "molecule_chembl_id",
                                "activity_id", "canonical_smiles")),
}
COLUMNS = ["document", "year", "doi", "pmid", "assay", "group_id", "parent_ids", "variant_ids",
           "sites", "options", "structure_status", "max_whole", "max_stripped"]
LOCAL_COLUMNS = COLUMNS + ["pair_id", "parent_smiles", "variant_smiles", "parent_n_idx",
                            "variant_n_idx", "product_ids"]
FP = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048, includeChirality=True)


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


class NoRedirect(HTTPRedirectHandler):
    def redirect_request(self, *args, **kwargs):
        return None


class Client:
    def __init__(self):
        self.deadline = time.monotonic()+SECONDS
        self.calls = self.reused = self.last = 0
        self.opener = build_opener(NoRedirect())
        self.pages = {}
        self.release = None

    def request(self, url):
        if not url.startswith(BASE):
            raise ValueError("Unexpected ChEMBL origin")
        for attempt in range(2):
            delay = max(0., self.last + .45 - time.monotonic())
            if attempt:
                delay = max(delay, 2.)
            if self.calls >= ATTEMPTS or time.monotonic()+delay+1 >= self.deadline:
                raise TimeoutError("Resume from retained pages")
            time.sleep(delay)
            self.calls += 1
            self.last = time.monotonic()
            try:
                req = Request(url, headers={"Accept":"application/json", "User-Agent":"PAMPA-structure-audit/1.0"})
                with self.opener.open(req, timeout=max(1., min(15., self.deadline-self.last))) as reply:
                    if reply.geturl() != url:
                        raise ValueError("Unexpected response URL")
                    raw = reply.read(8000001)
                    if len(raw)>8000000:
                        raise ValueError("Page too large")
                    return json.loads(raw)
            except HTTPError as exc:
                if attempt or exc.code < 500:
                    raise
            except (OSError, HTTPException, json.JSONDecodeError):
                if attempt:
                    raise

    def version(self):
        name = self.request(BASE+"status.json").get("chembl_db_version")
        if not isinstance(name,str) or not re.fullmatch(r"(?i)chembl[_ -]?\d+(?:\.\d+)?",name):
            raise ValueError("Unknown ChEMBL release")
        return name

    def records(self, kind, **filters):
        name, fields = FIELDS[kind]
        offset, expected = 0, None
        while True:
            if time.monotonic() >= self.deadline:
                raise TimeoutError("Resume from retained pages")
            query = urlencode(dict(filters, only=",".join(fields), limit=500, offset=offset))
            url = BASE+kind+".json?"+query
            key = sha((self.release+"|"+url).encode())
            path = CACHE/(key+".json")
            if path.exists():
                data = json.loads(path.read_bytes())
                self.reused += 1
            else:
                data = self.request(url)
            # Discard a nonconforming response wholesale before caching or analysis.
            meta, rows = data["page_meta"], data[name]
            if (not isinstance(rows,list) or any(set(r)!=set(fields) for r in rows)
                    or int(meta["offset"])!=offset or len(rows)>500):
                raise ValueError("Field projection or pagination failed")
            total = int(meta["total_count"])
            if ((expected is not None and expected!=total) or offset+len(rows)>total
                    or (not rows and offset<total)):
                raise ValueError("ChEMBL count changed")
            expected = total
            clean = json.dumps({name:rows, "page_meta":{"offset":offset, "total_count":total}},
                               sort_keys=True, separators=(",",":")).encode()
            self.pages[key] = sha(clean)
            if not path.exists():
                path.parent.mkdir(parents=True, exist_ok=True)
                tmp = path.with_suffix(".tmp")
                tmp.write_bytes(clean)
                tmp.replace(path)
            yield from rows
            offset += len(rows)
            if offset==total:
                return


def chunks(ids, size):
    if any(not re.fullmatch(r"CHEMBL[0-9]+", x) for x in ids):
        raise ValueError("Invalid public ID")
    ordered = sorted(ids, key=lambda s:int(s[6:]), reverse=True)
    for i in range(0,len(ordered),size):
        yield ordered[i:i+size]


def acquire(client, docs, by_assay, stats):
    client.release = client.version()
    assays = {}
    for term in TERMS:
        for row in client.records("assay",description__icontains=term):
            key, doc = row["assay_chembl_id"], row["document_chembl_id"]
            if key and doc and assays.setdefault(key,doc)!=doc:
                raise ValueError("Ambiguous assay source")
    stats["assays_found"] = len(assays)
    if not assays:
        return
    for batch in chunks(set(assays.values()), 70):
        for d in client.records("document",document_chembl_id__in=",".join(batch)):
            key = d["document_chembl_id"]
            if key not in batch:
                raise ValueError("Unexpected publication ID")
            if int(d["year"] or 0)>=2023:
                docs[key] = d
    candidates = {k for k,v in assays.items() if v in docs}
    stats["recent_assays"] = len(candidates)
    print(f"B58 public assays since 2023: {len(candidates)}", flush=True)
    for batch in chunks(candidates, 24):
        # Keep completed batches only. A partial menu can change the task.
        submitted = defaultdict(dict)
        for row in client.records("activity",assay_chembl_id__in=",".join(batch)):
            key, doc = row["assay_chembl_id"], row["document_chembl_id"]
            if key not in batch or assays[key]!=doc:
                raise ValueError("Assay and document mismatch")
            old = submitted[(doc,key)].setdefault(row["activity_id"],row)
            if old!=row:
                raise ValueError("Inconsistent activity ID")
        by_assay.update(submitted)
        stats["assays_queried"] += len(batch)
    if client.release!=client.version():
        raise ValueError("Release changed")


def structural_key(graph):
    mol = Chem.MolFromSmiles(graph)
    if mol is None:
        raise ValueError("Invalid graph")
    return Chem.MolToSmiles(mol, isomericSmiles=False), FP.GetFingerprint(mol)


def de_methyl(mol):
    methyls = {m[3] for m in mol.GetSubstructMatches(EDIT)}
    stripped = Chem.RWMol(mol)
    for idx in sorted(methyls, reverse=True):
        stripped.RemoveAtom(idx)
    Chem.SanitizeMol(stripped)
    return canonical(stripped)


def reference(stats):
    path = ROOT/"data/processed/pampa.csv"
    lf = path.read_bytes().replace(b"\r\n",b"\n")
    if SNAPSHOT not in {hashlib.sha1(b"blob %d\0"%len(x)+x).hexdigest()
                        for x in (lf,lf.replace(b"\n",b"\r\n"))}:
        raise ValueError("Unverified PAMPA archive")
    with path.open(encoding="utf-8-sig",newline="") as stream:
        rows = [r["smiles"] for r in csv.DictReader(stream)]
    if len(rows)!=6941:
        raise ValueError("Incomplete PAMPA snapshot")
    old, back = set(), set()
    for s in set(rows):
        mol = Chem.MolFromSmiles(s)
        if mol is None:
            raise ValueError("Invalid reference structure")
        old.add(canonical(mol))
        back.add(de_methyl(mol))
    stats["snapshot_graphs"] = len(old)
    stats["snapshot_backbones"] = len(back)
    a,b = zip(*(structural_key(g) for g in old))
    c,d = zip(*(structural_key(g) for g in back))
    return set(a)|set(c), list(b), list(d)


def menus(rows, stats):
    graphs = defaultdict(set)
    for r in rows.values():
        s = r["canonical_smiles"]
        if not s or not r["molecule_chembl_id"]:
            stats["missing_structure"] += 1
            continue
        mol = Chem.MolFromSmiles(s)
        reason = eligible(mol)
        if reason:
            stats[reason] += 1
            continue
        graphs[canonical(mol)].add(r["molecule_chembl_id"])
    groups = defaultdict(dict)
    for child in graphs:
        try:
            edits, _ = edits_for(child)
        except (RuntimeError,ValueError,KeyError,IndexError):
            stats["unresolved_edit"] += 1
            continue
        for parent, mapping in edits.items():
            if parent in graphs:
                m = Chem.MolFromSmiles(parent)
                if any(len(r)>=9 and mapping[0] in r for r in m.GetRingInfo().AtomRings()):
                    groups[parent][child] = mapping
    for parent, children in groups.items():
        sites = [x[0] for x in children.values()]
        if len(set(sites))>=2 and len(set(sites))==len(children):
            yield graphs, parent, children


def compare(docs, by_assay, stats, reports, local):
    old = None
    @lru_cache(maxsize=2000)
    def similar(graph, kind):
        flat, fp = structural_key(graph)
        return flat in old[0], float(max(DataStructs.BulkTanimotoSimilarity(fp, old[kind])))

    for (doc,assay), rows in sorted(by_assay.items()):
        if len(rows)<3:
            continue
        stats["three_or_more_records"] += 1
        for ids, parent, choices in menus(rows, stats):
            if old is None:
                old = reference(stats)
            all_graphs = [parent, *sorted(choices)]
            cores = {de_methyl(Chem.MolFromSmiles(g)) for g in all_graphs}
            if len(cores)!=1:
                stats["ambiguous_backbone"] += 1
                continue
            exact, scores = zip(*(similar(g,1) for g in all_graphs))
            stripped, max_back = similar(next(iter(cores)),2)
            paper = docs[doc]
            doi = str(paper["doi"] or "").strip().lower().removeprefix("https://doi.org/")
            reasons = []
            if doi in KNOWN:
                reasons.append("previous_document")
            if not re.fullmatch(r"10\.\d{4,9}/\S+",doi) and not str(paper["pubmed_id"] or "").isdigit():
                reasons.append("missing_source")
            if any(exact):
                reasons.append("shared_graph")
            if stripped:
                reasons.append("shared_backbone")
            if max(max(scores),max_back)>=.80:
                reasons.append("linked_similarity")
            # A manual reviewer must check whether a different assay from this
            # publication was ever inspected and confirm each chemical identity.
            name = identity(doc+"|"+assay+"|"+parent,"screen")
            graph_ids = lambda g: "|".join(sorted(ids[g]))
            entry = dict(document=doc, year=int(paper["year"]), doi=doi,
                         pmid=paper["pubmed_id"], assay=assay, group_id=name,
                         parent_ids=graph_ids(parent), variant_ids=";".join(graph_ids(g) for g in sorted(choices)),
                         sites="|".join(str(choices[g][0]) for g in sorted(choices)), options=len(choices),
                         structure_status="|".join(reasons) if reasons else "manual_review",
                         max_whole=max(scores), max_stripped=max_back)
            reports.append(entry)
            for graph, (pn,vn,_,_) in sorted(choices.items()):
                local.append(dict(**entry, pair_id=identity(name+"|"+graph,"option"),
                                  parent_smiles=parent, variant_smiles=graph,
                                  parent_n_idx=pn, variant_n_idx=vn, product_ids=graph_ids(graph)))


def main(out: Path, threads: int):
    if threads < 1:
        raise ValueError("Positive thread count required")
    client = Client()
    docs, by_assay, stats = {}, {}, Counter()
    reports, local, issues = [], [], []
    try:
        acquire(client, docs, by_assay, stats)
    except Exception as exc:
        # No response text, remote contents, local paths or proxy settings in the report.
        issues.append("request_"+type(exc).__name__+("_"+str(exc.code) if isinstance(exc,HTTPError) else ""))
    try:
        compare(docs, by_assay, stats, reports, local)
    except Exception as exc:
        issues.append("structure_"+type(exc).__name__)
    write_csv(out/REPORTS[0], reports, COLUMNS)
    write_csv(out/LOCAL, local, LOCAL_COLUMNS)
    review = [r for r in reports if r["structure_status"]=="manual_review"]
    result = dict(status="OK" if review and not issues else "REVIEW",
                  sources=len({r["document"] for r in review}), panels=len(review),
                  labels_unlocked=False, validated_panels=0)
    status = dict(**result, issues=issues, release=client.release, endpoint=BASE,
        minimum_year=2023, assay_keywords=list(TERMS), requested_columns=FIELDS,
        requests=client.calls, reused_pages=client.reused, page_count=len(client.pages),
        page_manifest_sha256=sha(json.dumps(client.pages,sort_keys=True).encode()),
        request_limit=ATTEMPTS, request_window_seconds=SECONDS, rdkit=rdBase.rdkitVersion,
        counts=dict(stats), recent_documents=len(docs), complete_assays_with_records=len(by_assay),
        structural_panels=len(reports), excluded_dois=sorted(KNOWN), snapshot_blob=SNAPSHOT,
        report_sha256=sha((out/REPORTS[0]).read_bytes()), local_sha256=sha((out/LOCAL).read_bytes()),
        rule="Same ChEMBL assay and document, stereo-specified parent plus two or more distinct products "
             "from reversible additions at different ring backbone nitrogens. Site indices are zero based. "
             "Exclude flat whole or de-N-methylated matches, and chiral radius-2 Morgan Tanimoto >=0.8, "
             "against the frozen PAMPA snapshot. The known DOI list is a partial exclusion screen.",
        scope="Structure-only discovery. Before any readout verify source history, including prior mirrors, "
              "shared studies and previously inspected panels. Check primary structures, experimental "
              "PAMPA assay type, protocol, direction, units and censoring. Assay keywords can match false "
              "positives. Zero results do not establish the absence of independent experiments. "
              "In case of a partial run, resume from cached projected pages on the same database release.")
    (out/REPORTS[1]).write_text(json.dumps(status, indent=2, allow_nan=False)+"\n", encoding="utf-8")
    print("B_CHEMBL_{status} sources={sources} panels={panels} labels_unlocked=False".format(**result), flush=True)
    return result
