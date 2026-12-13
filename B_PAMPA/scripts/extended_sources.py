"""B72. Search additional ChEMBL wording without accessing assay readouts.

B58/B66 hits are an exclusion registry across *all* years. The B58 client's
projection whitelist also applies to the cellular counter-screen. Raw graphs
stay local. A matching phrase alone cannot establish the assay protocol.
"""
from collections import Counter, defaultdict
from functools import lru_cache
import json
from pathlib import Path
import re
import time
from urllib.error import HTTPError
from urllib.parse import unquote

from rdkit import DataStructs, rdBase

import chembl_screen as c
import external_files as archive
import historical_screen as h
from pair_chemistry import ROOT, write_csv

REPORTS = ("extended_screen.csv", "extended_status.json")
LOCAL = "extended_structures_local.csv"
COLUMNS = [*h.COLUMNS, "terms", "mirror_whole", "mirror_stripped"]
LIMIT, SECONDS = 240, 480
PRIOR_RELEASE, PRIOR_COUNT = "ChEMBL_37", 1831
# Avoid broad queries such as "permeability" or "passive diffusion" alone.
TERMS = (
    "artificial membrane", "artificial-membrane", "artificial lipid membrane",
    "artificial phospholipid membrane", "parallel artificial", "parallel membrane permeability",
    "parallel lipid membrane", "parallel lipid bilayer", "biomimetic membrane permeability",
    "passive diffusion through lipid", "passive diffusion across lipid",
    "passive diffusion across a lipid", "passive diffusion through a lipid",
    "lipid bilayer permeability", "cell-free membrane permeability",
    "cell free membrane permeability", "artificial biomembrane", "phospholipid membrane permeability",
)
# A conservative veto even for mixed descriptions. No free text is retrieved.
CELL = ("caco", "mdck", "cell line", "cell monolayer", "cellular uptake", "cell permeability")
WANG = "10.1016/j.ejmech.2015.04.049"
EXCLUDE_PMID = {"25974856", "37400050", "38417040"}
EXCLUDE_DOC = {"CHEMBL3425496"}
DOI = re.compile(r"10\.\d{4,9}/[-a-z0-9._;()/:]+")


def dois(text):
    """Extract article identifiers including SI URLs and citations in free text."""
    out = set()
    for token in DOI.findall(unquote(str(text or "")).lower()):
        token = token.rstrip(".,;:/")
        token = re.sub(r"(?:[./_-](?:s\d{3,}|suppl(?:ement(?:ary|al)?)?\d*|suppinfo|supporting-information|v\d+))+$",
                       "", token)
        if DOI.fullmatch(token):
            out.add(token)
    return out


def registry(audit):
    raw = (ROOT/"configs/pair_protocols.json").read_bytes()
    records = json.loads(raw)["sources"]
    if not isinstance(records, dict) or not records:
        raise ValueError("protocol_registry")
    # Include secondary publications cited in conditions as well as source URLs.
    configured = set()
    for row in records.values():
        configured.update(dois(json.dumps(row, ensure_ascii=False)))
    if WANG not in configured:
        raise ValueError("protocol_registry")
    audit.update(protocol_sha256=c.sha(raw), protocol_sources=len(records),
                 configured_dois=sorted(configured))
    return configured | {WANG, "10.1021/acs.jcim.2c01573","10.1038/s41597-024-04302-z",
                         "10.1186/s13321-026-01315-1"} | set().union(*(dois(x) for x in h.KNOWN))


def hits(client, terms):
    assays, matches = {}, defaultdict(set)
    for term in terms:
        for row in client.records("assay", description__icontains=term):
            key, doc = row["assay_chembl_id"], row["document_chembl_id"]
            if not key or not doc or assays.setdefault(key, doc) != doc:
                raise ValueError("missing_or_inconsistent_assay_source")
            matches[key].add(term)
    return assays, matches


def documents(client, ids):
    rows = {}
    for batch in c.chunks(ids, 70):
        for row in client.records("document", document_chembl_id__in=",".join(batch)):
            key = row["document_chembl_id"]
            if key not in batch or key in rows:
                raise ValueError("unexpected_document")
            tokens = dois(row["doi"])
            pmid = str(row["pubmed_id"] or "")
            rows[key] = dict(row, doi=next(iter(tokens)) if len(tokens)==1 else "",
                             pubmed_id=pmid if pmid.isdigit() else "", year=int(row["year"] or 0))
    if set(rows) != ids:
        raise ValueError("missing_document")
    return rows


class PreviousCache(c.Client):
    """Never replace missing historical records with a newer live response."""
    def request(self, url):
        raise ValueError("missing_prior_cache")


def acquire(client, stats, audit):
    blocked_dois = registry(audit)
    blocked_pmids = EXCLUDE_PMID.copy()
    client.release = client.version()
    prior, _ = hits(client, c.TERMS)
    if not prior:
        raise ValueError("missing_prior_search")
    previous = documents(client, set(prior.values()))
    if client.release.casefold() == PRIOR_RELEASE.casefold():
        if len(prior) != PRIOR_COUNT:
            raise ValueError("prior_count_changed")
    else:
        old = PreviousCache()
        old.release, old.deadline = PRIOR_RELEASE, client.deadline
        original, _ = hits(old, c.TERMS)
        if len(original) != PRIOR_COUNT:
            raise ValueError("prior_count_changed")
        papers = documents(old, set(original.values()))
        blocked_dois.update(r["doi"] for r in papers.values() if r["doi"])
        blocked_pmids.update(r["pubmed_id"] for r in papers.values() if r["pubmed_id"])
        previous = {**papers, **previous}
        prior = {**original, **prior}
        client.pages.update(old.pages)
        client.reused += old.reused
    stats.update(prior_assays=len(prior), prior_documents=len(previous))
    extra, terms = hits(client, TERMS)
    stats["extended_hits"] = len(extra)
    stats["prior_assay_hits"] = len(extra.keys() & prior.keys())
    for key in extra.keys() & prior.keys():
        if prior[key] != extra[key]:
            raise ValueError("inconsistent_prior_document")
    candidates = {k:d for k,d in extra.items() if k not in prior and k not in EXCLUDE_DOC
                  and d not in previous and d not in EXCLUDE_DOC}
    stats["excluded_document_hits"] = len(extra)-stats["prior_assay_hits"]-len(candidates)
    new = documents(client, set(candidates.values()))
    banned = set(previous) | EXCLUDE_DOC
    # Close aliases transitively, including a second record sharing only a PMID.
    all_docs = {**previous, **new}
    while True:
        before = len(banned), len(blocked_dois), len(blocked_pmids)
        for doc, r in all_docs.items():
            doi, pmid = r["doi"], r["pubmed_id"]
            if doc in banned or doi in blocked_dois or pmid in blocked_pmids:
                banned.add(doc)
                if doi:
                    blocked_dois.add(doi)
                if pmid:
                    blocked_pmids.add(pmid)
        if before == (len(banned), len(blocked_dois), len(blocked_pmids)):
            break
    stats["excluded_alias_hits"] = sum(d in banned for d in candidates.values())
    stats["unresolved_paper_hits"] = sum(d not in banned and (not new[d]["doi"] or new[d]["year"]<=0)
                                           for d in candidates.values())
    assays = {k:d for k,d in candidates.items() if d not in banned and new[d]["doi"] and new[d]["year"]>0}
    veto = set()
    for batch in c.chunks(assays, 70):
        for term in CELL:
            for row in client.records("assay", assay_chembl_id__in=",".join(batch), description__icontains=term):
                key = row["assay_chembl_id"]
                if key not in batch or assays[key] != row["document_chembl_id"]:
                    raise ValueError("cell_filter")
                veto.add(key)
    stats.update(cell_veto=len(veto), eligible_assays=len(assays)-len(veto))
    eligible = assays.keys()-veto
    audit["term_counts"] = {t:dict(hits=sum(t in v for v in terms.values()),
                                    eligible=sum(t in terms[k] for k in eligible)) for t in TERMS}
    audit["excluded_registry_sha256"] = c.sha(json.dumps(
        [sorted(prior), sorted(banned), sorted(blocked_dois), sorted(blocked_pmids)]).encode())
    print(f"B72 extra={len(extra)} eligible={len(eligible)} prior={len(prior)}", flush=True)
    completed = {}
    for batch in c.chunks(eligible, 24):
        rows = defaultdict(dict)
        for row in client.records("activity", assay_chembl_id__in=",".join(batch)):
            key, doc, i = row["assay_chembl_id"], row["document_chembl_id"], row["activity_id"]
            if key not in batch or assays[key]!=doc or i is None or rows[doc,key].setdefault(i,row)!=row:
                raise ValueError("inconsistent_activity")
        completed.update(rows)
        stats["queried_assays"] += len(batch)
    if client.release != client.version():
        raise ValueError("changed_release")
    return new, completed, terms


def check_archives(panels, local, terms, stats):
    # B66 already screens whole and demethylated flat graphs and fingerprints
    # against the snapshot. Repeat exact checks with B59's atom-map removal,
    # and apply the same fingerprint threshold against the LiteFold mirror.
    if not panels:
        return
    if not (ROOT/"data/raw/litefold_pampa.jsonl").is_file():
        raise ValueError("local_mirror_required")
    refs = {}
    for name, n in (("snapshot",6941), ("mirror",7298)):
        keys = [archive._keys(s) for s in archive._reference(name)]
        if len(keys)!=n or any(k is None for k in keys):
            raise ValueError("incomplete_reference")
        refs[name] = tuple(set(part) for part in zip(*keys))
        stats[name+"_rows"] = len(keys)
    banks = [[c.structural_key(g)[1] for g in ref] for ref in refs["mirror"][:2]]

    @lru_cache(maxsize=4096)
    def nearest(g, k):
        fp = c.structural_key(g)[1]
        return float(max(DataStructs.BulkTanimotoSimilarity(fp,banks[k])))

    members = defaultdict(set)
    for r in local:
        members[r["group_id"]].update((r["parent_smiles"],r["variant_smiles"]))
    seen = set()
    for p in panels:
        group = p["group_id"]
        graphs = members[group]
        if len(graphs)!=p["options"]+1 or group in seen:
            raise ValueError("ambiguous_group")
        flags = [] if p["structure_status"] in ("manual_review","inferred_only") else [p["structure_status"]]
        for name, ref in refs.items():
            if any(archive._overlap(graphs,ref)):
                flags.append(name+"_match")
        keys = [archive._keys(g) for g in graphs]
        whole, stripped = [max(nearest(k[i],i) for k in keys) for i in range(2)]
        if max(whole,stripped)>=0.80:
            flags.append("mirror_similarity")
        p.update(terms="|".join(sorted(terms[p["assay"]])), mirror_whole=whole, mirror_stripped=stripped,
                 structure_status="|".join(flags) or p["structure_status"])
        seen.add(group)


def main(out: Path, threads: int):
    if threads < 1:
        raise ValueError("Positive thread count required")
    client = c.Client()
    client.deadline = time.monotonic()+SECONDS
    stats, audit, issues = Counter(), {}, []
    local, panels, chosen = [], [], {}
    previous = c.ATTEMPTS
    stage = "request"
    try:
        c.ATTEMPTS = LIMIT
        docs, completed, terms = acquire(client, stats, audit)
        stage = "structure"
        with rdBase.BlockLogs():
            h.compare(docs, completed, stats, panels, local)
            check_archives(panels, local, terms, stats)
        if stats["unresolved_edit"] or stats["ambiguous_backbone"]:
            issues.append("unresolved_structures")
    except Exception as exc:
        known = {"protocol_registry","missing_prior_search","changed_release","local_mirror_required",
                 "prior_count_changed","missing_prior_cache",
                 "incomplete_reference","inconsistent_activity","missing_document","cell_filter"}
        reason = str(exc) if str(exc) in known else type(exc).__name__
        issues.append(stage+"_"+reason+("_"+str(exc.code) if isinstance(exc,HTTPError) else ""))
    finally:
        c.ATTEMPTS = previous
        archive._keys.cache_clear()
    if issues:
        # Do not let a partially checked or interrupted run release a lead.
        for p in panels:
            p["structure_status"] = "incomplete_review"
    else:
        for tag in ("manual_review","inferred_only"):
            for p in panels:
                if p["structure_status"]==tag:
                    chosen.setdefault(p["source_parent"],p["group_id"])
    by_group = {}
    for p in panels:
        p["counted"] = chosen.get(p["source_parent"])==p["group_id"]
        by_group[p["group_id"]] = p
    for r in local:
        r.update(by_group[r["group_id"]])
    write_csv(out/REPORTS[0], panels, COLUMNS)
    write_csv(out/LOCAL, local, [*COLUMNS,*c.LOCAL_COLUMNS[len(c.COLUMNS):]])
    explicit = [p for p in panels if p["counted"] and p["observed_parent"]]
    result = dict(status="REVIEW" if issues else "OK", search_complete=not issues,
                  sources=len({p["doi"] for p in explicit}), panels=len(explicit),
                  inferred_only=len(chosen)-len(explicit), labels_unlocked=False, validated_panels=0)
    status = dict(**result, **audit, issues=issues, release=client.release, endpoint=c.BASE,
        requests=client.calls, reused_pages=client.reused, request_cap=LIMIT, seconds=SECONDS,
        prior_terms=c.TERMS, prior_release=PRIOR_RELEASE, prior_expected=PRIOR_COUNT,
        keywords=TERMS, cellular_veto=CELL, requested_columns=c.FIELDS,
        excluded_ids=sorted(EXCLUDE_DOC), excluded_pmids=sorted(EXCLUDE_PMID), wang_doi=WANG,
        counts=dict(stats), assay_menus=len(panels), rdkit=rdBase.rdkitVersion,
        snapshot_blob=c.SNAPSHOT, mirror_sha256=archive.MIRROR,
        page_manifest_sha256=c.sha(json.dumps(client.pages,sort_keys=True).encode()),
        report_sha256=c.sha((out/REPORTS[0]).read_bytes()), local_sha256=c.sha((out/LOCAL).read_bytes()),
        scope="Structure leads only. OK includes a complete search with zero eligible leads. "
              "Exclude all B58/B66 keyword documents, protocol DOIs and recognized aliases. "
              "A dated DOI is required. Check other aliases, DOI-less sources, prior exposure, "
              "protocol, actual PAMPA endpoint, compound identity and censoring manually. "
              "Cell keyword vetoes can miss descriptions or exclude mixed assays.",
        rule="Keep assays separate. Count one group per normalized DOI and parent, explicit first. "
             "Inferred-only groups are exploratory. Require no whole or demethylated overlap in "
             "either archive, including stereo-blind matches, and Morgan similarities below 0.80.",
        recovery="Preserve cache/chembl_structures_v1 and the pinned local LiteFold mirror. "
                 "Incomplete requests resume from projected pages on the same release.")
    (out/REPORTS[1]).write_text(json.dumps(status, indent=2, allow_nan=False)+"\n", encoding="utf-8")
    print("B_EXTENDED_{status} search_complete={search_complete} panels={panels} "
          "inferred_only={inferred_only} validated=0".format(**result), flush=True)
    return result
