"""B60. Secondary structural feasibility only, NPMMP-DB PAMPA subset.

The upstream CSV also contains outcomes. Verify the complete byte stream,
then project a fixed allowlist. Never cache it automatically, fit a model,
or return raw rows. No NPMMP group enters the primary peptide benchmark.
"""
from collections import Counter, defaultdict
import csv
import hashlib
import io
import json
from pathlib import Path
import re
from urllib.request import Request, urlopen

from rdkit import Chem, rdBase

from chembl_screen import KNOWN
from external_files import KEYS, MIRROR, SNAPSHOT, _blob, _keys, _overlap, _reference
from pair_chemistry import EDIT, ROOT, edits_for, eligible, identity, write_csv


REPORTS = ("npmmp_groups.csv", "npmmp_panels.csv", "npmmp_status.json")
COMMIT = "d6ef4dcaea859b33353048885dab4599de34e541"
REPO = "Macrocycle-Cell-Permeability/NPMMP-DB"
FILE = "Data/csv/PAMPA.csv"
URL = f"https://raw.githubusercontent.com/{REPO}/{COMMIT}/{FILE}"
API = f"https://api.github.com/repos/{REPO}/contents/{FILE}?ref={COMMIT}"
LENGTH, BLOB = 1988136, "79fffee3b6eace50767c668ef3ceb5d4382640eb"
MANUAL = ROOT/"cache/b60/PAMPA.csv"
FIELDS = ("SMILES", "Assay", "Citation", "Source Type", "Source", "Link",
          "Endpoint", "Standardized_Endpoint", "Unit")
REFS = {"snapshot":6941, "mirror":7298}
HITS = [name+"_"+key+"_hits" for name in REFS for key in KEYS]
COMMON = ["group", "citation_key", "doi", "endpoint", "previous_doi", "secondary_only"]
GROUPS = COMMON + ["records", "invalid", "unique_graphs", "eligible_graphs", "edges",
                   "explicit", "inferred_only", "explicit_disjoint", *HITS]
PANELS = COMMON + ["panel", "observed_parent", "options", "parent_records",
                   "product_records", "sites", "all_disjoint", *HITS]


def _download():
    if MANUAL.is_file():
        raw = MANUAL.read_bytes()
        if len(raw) != LENGTH or _blob(raw) != BLOB:
            raise ValueError("manual_checksum")
        return raw, "manual"
    for location in (URL, API):
        try:
            request = Request(location, headers={"Accept":"application/vnd.github.raw+json",
                                                "User-Agent":"B60-structure-check"})
            with urlopen(request, timeout=18) as response:
                raw = response.read(LENGTH+1)
            if len(raw) == LENGTH and _blob(raw) == BLOB:
                return raw, "download"
        except (OSError, ValueError):
            continue
    raise ValueError("download_or_checksum")


def _project(raw, counts):
    rows = csv.reader(io.StringIO(raw.decode("utf-8-sig"), newline=""), strict=True)
    header = next(rows)
    if any(header.count(name) != 1 for name in FIELDS):
        raise ValueError("header")
    indices = [header.index(name) for name in FIELDS]
    for number, row in enumerate(rows, 1):
        if len(row) != len(header):
            raise ValueError("width")
        counts["rows"] += 1
        # Keep the original endpoint and unit apart even after standardization.
        smiles, assay, cite, kind, src, link, endpoint, std, unit = (
            row[i].strip() for i in indices)
        if assay.upper() != "PAMPA" or std not in {"Log Papp", "Log Peff"} or not endpoint:
            counts["other_or_unknown_endpoint"] += 1
            continue
        if not smiles:
            counts["missing_structure"] += 1
            continue
        dois = {v.rstrip(".,").lower() for v in re.findall(
            r"10\.\d{4,9}/[-A-Za-z0-9._;()/:]+", " ".join((cite,src,link)))}
        if len(dois)>1:
            counts["ambiguous_doi"] += 1
            continue
        doi = next(iter(dois), "")
        if cite.casefold() in {"", "na", "n/a", "nan", "none", "null", "-", "unknown"}:
            if not doi:
                counts["missing_citation"] += 1
                continue
            cite = doi
        citation = identity(cite, "cite")
        group = identity(json.dumps([cite, doi, kind, src, std, endpoint, unit]), "group")
        yield (group, citation, doi, std), number, smiles


def _hits(graphs, refs):
    result = {}
    for name in REFS:
        hits = _overlap(graphs, refs[name]) if name in refs else [None]*len(KEYS)
        result.update({name+"_"+key+"_hits":n for key,n in zip(KEYS,hits)})
    return result


def _ring_sites(mol):
    # The amide and both adjacent backbone bonds must belong to the same
    # large ring. An N-methylated acyclic side chain does not qualify.
    rings = [set(r) for r in mol.GetRingInfo().BondRings() if len(r)>=9]
    sites = set()
    for c,_,n,me,alpha,carbonyl,_ in mol.GetSubstructMatches(EDIT):
        bonds = {mol.GetBondBetweenAtoms(i,j).GetIdx()
                 for i,j in ((c,n), (n,alpha), (alpha,carbonyl))}
        if any(bonds <= ring for ring in rings):
            sites.add((n,me))
    return sites


def _screen(key, entries, refs, counts):
    group, citation, doi, std = key
    common = dict(group=group, citation_key=citation, doi=doi, endpoint=std,
                  previous_doi=doi in KNOWN, secondary_only=True)
    ids, choices = defaultdict(list), defaultdict(dict)
    invalid = 0
    for number, smiles in entries:
        try:
            keys = _keys(smiles)
        except (ValueError, RuntimeError):
            keys = None
        if not keys:
            invalid += 1
            continue
        ids[keys[0]].append(number)
    counts["invalid"] += invalid
    usable = 0
    for graph in sorted(ids):
        mol = Chem.MolFromSmiles(graph)
        reason = eligible(mol)
        if reason:
            counts[reason] += 1
            continue
        usable += 1
        sites = _ring_sites(mol)
        if not sites:
            continue
        try:
            links, backbone = edits_for(graph)
        except (RuntimeError, ValueError, IndexError, KeyError):
            counts["unresolved_edit"] += 1
            continue
        for parent, (pn,vn,me,_) in links.items():
            if (vn,me) not in sites or eligible(Chem.MolFromSmiles(parent)):
                continue
            if backbone != _keys(parent)[1] or backbone != _keys(graph)[1]:
                counts["inconsistent_backbone"] += 1
                continue
            choices[parent][graph] = pn
    panels = []
    for parent, products in sorted(choices.items()):
        children = sorted(products)
        if len(children)<2 or len(set(products.values()))!=len(children):
            continue
        hits = _hits([parent, *children], refs)
        disjoint = not any(hits.values()) if len(refs)==len(REFS) else None
        panels.append(dict(**common, panel=identity(group+"|"+parent, "secondary"),
            observed_parent=parent in ids, options=len(children),
            parent_records="|".join(map(str,ids.get(parent, []))),
            product_records=";".join("|".join(map(str,ids[g])) for g in children),
            sites="|".join(str(products[g]) for g in children), all_disjoint=disjoint, **hits))
    observed = [p for p in panels if p["observed_parent"]]
    summary = dict(**common, records=len(entries), invalid=invalid, unique_graphs=len(ids),
        eligible_graphs=usable, edges=sum(map(len,choices.values())), explicit=len(observed),
        inferred_only=len(panels)-len(observed),
        explicit_disjoint=sum(p["all_disjoint"] for p in observed) if len(refs)==len(REFS) else None,
        **_hits(ids, refs))
    return summary, panels


def main(out: Path, threads: int):
    if threads<1:
        raise ValueError("Positive thread count required")
    counts, issues, refs = Counter(), {}, {}
    groups, panels = [], []
    retrieval, digest = "unavailable", None
    with rdBase.BlockLogs():
        try:
            raw, retrieval = _download()
            digest = hashlib.sha256(raw).hexdigest()
            batches = defaultdict(list)
            for key, number, graph in _project(raw,counts):
                batches[key].append((number,graph))
            del raw
            if not batches:
                raise ValueError("no_attributed_records")
            for name, count in REFS.items():
                try:
                    keys = [_keys(s) for s in _reference(name)]
                    if len(keys)!=count or any(k is None for k in keys):
                        raise ValueError("reference_incomplete")
                    refs[name] = tuple(set(col) for col in zip(*keys))
                except Exception as exc:
                    issues[name] = type(exc).__name__
            for key, entries in sorted(batches.items()):
                summary, found = _screen(key,entries,refs,counts)
                groups.append(summary)
                panels.extend(found)
            if not any(g["unique_graphs"] for g in groups):
                issues["structures"] = "no_parseable_graphs"
            if {g["endpoint"] for g in groups} != {"Log Papp", "Log Peff"}:
                issues["endpoints"] = "coverage_incomplete"
            if counts["unresolved_edit"] or counts["inconsistent_backbone"] or counts["invalid"]:
                issues["chemistry"] = "incomplete"
        except Exception as exc:
            safe = {"manual_checksum", "download_or_checksum", "no_attributed_records", "header", "width"}
            issues["screen"] = str(exc) if str(exc) in safe else type(exc).__name__
        finally:
            _keys.cache_clear()
    write_csv(out/REPORTS[0], groups, GROUPS)
    write_csv(out/REPORTS[1], panels, PANELS)
    observed = [p for p in panels if p["observed_parent"]]
    result = dict(status="REVIEW" if issues else "OK", rows=counts["rows"], references=len(refs),
        groups=len(groups), explicit=len(observed), inferred_only=len(panels)-len(observed),
        disjoint=sum(p["all_disjoint"] for p in observed) if len(refs)==len(REFS) else None,
        labels_unlocked=False, validated_panels=0)
    info = dict(**result, issues=issues, counts=dict(counts), retrieval=retrieval,
        rdkit=rdBase.rdkitVersion, url=URL, commit=COMMIT, git_blob=BLOB, expected_bytes=LENGTH,
        source_sha256=digest, snapshot_blob=SNAPSHOT, mirror_sha256=MIRROR, projection=FIELDS,
        report_sha256={name:hashlib.sha256((out/name).read_bytes()).hexdigest() for name in REPORTS[:2]},
        scope="Secondary semipeptidic/nonpeptidic archive only. OK describes screening. No primary "
              "or validated independent panels. The upstream file includes assay values. No outcome "
              "column is selected, cached by this script, exported or used to form groups.",
        grouping="Exact citation (DOI fallback), DOI, source type, source, original endpoint, unit and "
                 "standardized endpoint. Citation text is hashed. Inspect protocols, chemical identity, "
                 "study reuse, units and censoring separately before any validation. A known DOI match "
                 "is an exclusion flag. A missing match cannot establish independence.",
        panels="Require two different reversible products at distinct large-ring backbone N sites. "
               "Observed means the parent occurs in the same group. Inferred groups are diagnostics. "
               "Records are one-based CSV data rows. The pipe separates repeated rows and the "
               "semicolon separates options. "
               "Sites use zero-based RDKit canonical parent indices. Groups may share molecules.",
        overlap="Count unique structures per group or panel. Only observed panels with zero hits for "
                "parent and every option in both references, full and stripped, with and without stereo, "
                "count toward disjoint. No similarity, prior source history or protocol clearance.",
        recovery="If unavailable, save the unchanged CSV from url as cache/b60/PAMPA.csv under B_PAMPA. "
                 "Keep it local and unopened. Do not upload it.")
    (out/REPORTS[2]).write_text(json.dumps(info, indent=2, allow_nan=False)+"\n", encoding="utf-8")
    print("B_NPMMP_{status} groups={groups} explicit={explicit} inferred_only={inferred_only} "
          "disjoint={disjoint} validated=0".format(**result), flush=True)
    return result
