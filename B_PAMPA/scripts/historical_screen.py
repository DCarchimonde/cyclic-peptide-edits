"""B66. Earlier ChEMBL PAMPA metadata and structure retrieval, without outcomes."""
from collections import Counter, defaultdict
from functools import lru_cache
import json
from pathlib import Path
import re
import time
from urllib.error import HTTPError

from rdkit import Chem, DataStructs, rdBase

import chembl_screen as c
from npmmp_screen import _ring_sites
from pair_chemistry import canonical, edits_for, eligible, identity, write_csv


REPORTS = ("historical_screen.csv", "historical_status.json")
LOCAL = "historical_structures_local.csv"
LIMIT, SECONDS = 400, 600
# The B60 DOI keys plus Wang 2015 from the protocol registry. One additional citation has
# no DOI and zero reversible edges. It still requires manual alias checking.
KNOWN = c.KNOWN | set("""
10.1021/acs.jmedchem.2c00611 10.1016/j.bmcl.2021.127847 10.1016/j.bmc.2020.115818
10.1021/acsmedchemlett.8b00028 10.1021/acs.jmedchem.7b00717 10.1021/acsmedchemlett.0c00061
10.1021/acsmedchemlett.6b00375 10.1021/acs.jmedchem.7b01869 10.1021/acs.jmedchem.8b00619
10.1021/acs.jmedchem.6b00469 10.1016/j.bbamem.2023.184196 10.1021/acs.jmedchem.1c00296
10.1016/j.bmcl.2014.09.081 10.1021/jm200326p 10.1021/acs.jmedchem.0c00956
10.1021/acs.jmedchem.7b00017 10.1021/acs.jmedchem.9b01963 10.1021/acs.jmedchem.9b01169
10.1021/acs.jmedchem.1c00607 10.1016/j.bmcl.2012.02.039 10.1016/j.bmcl.2017.04.008
10.1021/acs.jmedchem.0c00013 10.1016/j.bmcl.2021.128354 10.1002/anie.202206866
10.1021/acs.jnatprod.8b00592 10.4155/fmc.15.78 10.1016/j.bmcl.2016.08.088
10.1021/acs.jmedchem.1c02090 10.1016/j.ejmech.2015.04.049
""".split())
COLUMNS = [*c.COLUMNS, "observed_parent", "source_parent", "counted"]


def acquire(client, docs, completed, counts):
    client.release = client.version()
    assays = {}
    for term in c.TERMS:
        for row in client.records("assay",description__icontains=term):
            key, doc = row["assay_chembl_id"], row["document_chembl_id"]
            if not key or not doc:
                counts["missing_source_link"] += 1
            elif assays.setdefault(key,doc)!=doc:
                raise ValueError("Conflicting documents")
    counts["assays_found"] = len(assays)
    if not assays:
        raise ValueError("Empty metadata search")
    for batch in c.chunks(set(assays.values()),70):
        seen = set()
        for row in client.records("document",document_chembl_id__in=",".join(batch)):
            key = row["document_chembl_id"]
            if key not in batch or key in seen:
                raise ValueError("Unexpected document")
            seen.add(key)
            year = int(row["year"] or 0)
            doi = re.sub(r"^(?:https?://(?:dx\.)?doi\.org/|doi:\s*)","",
                         str(row["doi"] or "").lower().strip()).rstrip(".,")
            if year<=0:
                counts["undated_documents"] += 1
            elif year>=2023:
                counts["recent_documents"] += 1
            elif (doi in KNOWN or key=="CHEMBL3425496" or
                  str(row["pubmed_id"]) in {"37400050","38417040","25974856"}):
                counts["previous_documents"] += 1
            else:
                docs[key] = dict(row,doi=doi,year=year)
        if seen!=set(batch):
            raise ValueError("Incomplete document coverage")
    years = defaultdict(set)
    for key,doc in assays.items():
        if doc in docs:
            years[docs[doc]["year"]].add(key)
    counts["eligible_assays"] = sum(map(len,years.values()))
    for year in sorted(years,reverse=True):
        for batch in c.chunks(years[year],24):
            rows = defaultdict(dict)
            for r in client.records("activity",assay_chembl_id__in=",".join(batch)):
                key,doc,i = r["assay_chembl_id"],r["document_chembl_id"],r["activity_id"]
                if key not in batch or assays[key]!=doc or i is None or rows[doc,key].setdefault(i,r)!=r:
                    raise ValueError("Ambiguous activity")
            completed.update(rows)  # A partially downloaded final batch never forms a menu.
            counts["queried_assays"] += len(batch)
        print(f"B66 through {year} assays={counts['queried_assays']}/{counts['eligible_assays']}",flush=True)
    if client.release!=client.version():
        completed.clear()
        raise ValueError("Release changed")


def menus(rows,counts):
    ids,groups = defaultdict(set),defaultdict(dict)
    for row in rows.values():
        smi,code = row["canonical_smiles"],row["molecule_chembl_id"]
        if not smi or not re.fullmatch(r"CHEMBL[0-9]+",str(code)):
            counts["missing_structure"] += 1
            continue
        mol = Chem.MolFromSmiles(smi)
        reason = eligible(mol)
        if reason:
            counts[reason] += 1
            continue
        ids[canonical(mol)].add(code)
    for child in sorted(ids):
        ring = _ring_sites(Chem.MolFromSmiles(child))
        if not ring:
            continue
        try:
            edits,_ = edits_for(child)
        except (ValueError,RuntimeError,KeyError,IndexError):
            counts["unresolved_edit"] += 1
            continue
        for parent,m in edits.items():
            if (m[1],m[2]) in ring and not eligible(Chem.MolFromSmiles(parent)):
                groups[parent][child] = m
    for parent,options in sorted(groups.items()):
        if len(options)>=2 and len({m[0] for m in options.values()})==len(options):
            yield ids,parent,options


def compare(docs,completed,counts,panels,local):
    old = None
    @lru_cache(maxsize=4096)
    def similarity(graph,k):
        flat,fp = c.structural_key(graph)
        return flat in old[0],float(max(DataStructs.BulkTanimotoSimilarity(fp,old[k])))
    for (doc,assay),rows in sorted(completed.items()):
        if len(rows)<2:
            continue
        paper = docs[doc]
        doi = paper["doi"] if re.fullmatch(r"10\.\d{4,9}/[-a-z0-9._;()/:]+",paper["doi"]) else ""
        for ids,parent,options in menus(rows,counts):
            if old is None:
                old = c.reference(counts)
            children = sorted(options)
            graphs = [parent,*children]
            cores = {c.de_methyl(Chem.MolFromSmiles(g)) for g in graphs}
            if len(cores)!=1:
                counts["ambiguous_backbone"] += 1
                continue
            hits,sim = zip(*(similarity(g,1) for g in graphs))
            back,best = similarity(next(iter(cores)),2)
            observed = parent in ids
            flags = []
            if not doi:
                flags.append("missing_doi")
            if any(hits) or back:
                flags.append("archive_match")
            if max(best,max(sim))>=.80:
                flags.append("linked_similarity")
            tag = "manual_review" if observed else "inferred_only"
            pid = identity((doi or doc)+"|"+parent,"parent")
            gid = identity(doc+"|"+assay+"|"+parent,"prior")
            key = lambda g:"|".join(sorted(ids.get(g,())))
            pmid = str(paper["pubmed_id"] or "")
            info = dict(document=doc,year=paper["year"],doi=doi,pmid=pmid if pmid.isdigit() else "",
                assay=assay,group_id=gid,parent_ids=key(parent),variant_ids=";".join(map(key,children)),
                sites="|".join(str(options[g][0]) for g in children),options=len(children),
                structure_status="|".join(flags) or tag,max_whole=max(sim),max_stripped=best,
                observed_parent=observed,source_parent=pid,counted=False)
            panels.append(info)
            for g in children:
                local.append(dict(**info,pair_id=identity(gid+"|"+g,"option"),parent_smiles=parent,
                    variant_smiles=g,parent_n_idx=options[g][0],variant_n_idx=options[g][1],product_ids=key(g)))


def main(out:Path,threads:int):
    if threads<1:
        raise ValueError("Positive thread count required")
    client = c.Client()
    client.deadline = time.monotonic()+SECONDS
    docs,completed,counts = {},{},Counter()
    panels,local,issues = [],[],[]
    # This sequential stage temporarily extends the B58 transport budget.
    # All projection, release-specific cache keys, retries and origin restrictions are unchanged.
    previous = c.ATTEMPTS
    try:
        c.ATTEMPTS = LIMIT
        acquire(client,docs,completed,counts)
    except Exception as exc:
        issues.append("request_"+type(exc).__name__+("_"+str(exc.code) if isinstance(exc,HTTPError) else ""))
    finally:
        c.ATTEMPTS = previous
    try:
        with rdBase.BlockLogs():
            compare(docs,completed,counts,panels,local)
        if counts["unresolved_edit"] or counts["ambiguous_backbone"]:
            issues.append("unresolved_structures")
    except Exception as exc:
        issues.append("structure_"+type(exc).__name__)
    # Preserve every exact assay separately. Count each source-parent once,
    # preferring the explicit parent. Never merge options across assays.
    chosen = {}
    for tag in ("manual_review","inferred_only"):
        for p in panels:
            if p["structure_status"]==tag:
                chosen.setdefault(p["source_parent"],p["group_id"])
    for p in panels+local:
        p["counted"] = chosen.get(p["source_parent"])==p["group_id"]
    write_csv(out/REPORTS[0],panels,COLUMNS)
    write_csv(out/LOCAL,local,[*COLUMNS,*c.LOCAL_COLUMNS[len(c.COLUMNS):]])
    explicit = [p for p in panels if p["counted"] and p["observed_parent"]]
    result = dict(status="REVIEW" if issues else "OK",search_complete=not issues,
        sources=len({p["doi"] for p in explicit}),panels=len(explicit),inferred_only=len(chosen)-len(explicit),
        labels_unlocked=False,validated_panels=0)
    status = dict(**result,issues=issues,release=client.release,endpoint=c.BASE,maximum_year=2022,
        requests=client.calls,reused_pages=client.reused,request_cap=LIMIT,seconds=SECONDS,
        keywords=list(c.TERMS),excluded_dois=sorted(KNOWN),counts=dict(counts),documents=len(docs),
        snapshot_blob=c.SNAPSHOT,rdkit=rdBase.rdkitVersion,assay_menus=len(panels),
        page_manifest_sha256=c.sha(json.dumps(client.pages,sort_keys=True).encode()),
        report_sha256=c.sha((out/REPORTS[0]).read_bytes()),local_sha256=c.sha((out/LOCAL).read_bytes()),
        scope="Only ChEMBL metadata and structures. Search completion applies to eligible dated keyword matches. "
              "Check B60 citation cite_566b3f9ffbd664b585 without DOI, aliases, prior publications, mirror, "
              "protocol, endpoint and peptide identity before considering a manual lead. No outcomes unlocked.",
        rule="One DOI and parent counted once, separate assays retained. Explicit parent before inferred. "
             "Inferred groups are exploratory only. Require distinct ring N sites and exclude development "
             "snapshot whole/stripped flat matches or chiral fingerprint similarity >=0.8. "
             "Keep cache/chembl_structures_v1 for resuming incomplete queries on the same release.")
    (out/REPORTS[1]).write_text(json.dumps(status,indent=2,allow_nan=False)+"\n",encoding="utf-8")
    print("B_HISTORICAL_{status} search_complete={search_complete} panels={panels} "
          "inferred_only={inferred_only} validated=0".format(**result),flush=True)
    return result
