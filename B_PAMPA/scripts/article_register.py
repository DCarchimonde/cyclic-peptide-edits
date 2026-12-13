"""B78. Independent bibliographic discovery. Do not consume assay observations."""
import csv
import hashlib
import json
from pathlib import Path
import re
import time
from urllib.parse import urlencode
from urllib.request import Request, build_opener, HTTPRedirectHandler

import extended_sources as previous
import source_inventory as inv

REPORTS = ("article_leads.csv","article_status.json")
BASE = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
PEPTIDE = '("cyclic peptide" OR "cyclic peptides" OR "cyclic hexapeptide" OR "macrocyclic peptides" OR "cyclic decapeptide")'
METHYL = '("N-methylation" OR "N-methylated" OR "N-methyl" OR "N-methylations")'
MEMBRANE = '(PAMPA OR "parallel artificial membrane")'
QUERIES = {
    "fulltext": PEPTIDE+" AND "+METHYL+" AND "+MEMBRANE+" AND HAS_SUPPL:y",
    "recent": PEPTIDE+" AND "+METHYL+" AND "+MEMBRANE+" AND FIRST_PDATE:[2023-01-01 TO 2026-12-14]",
    "abstract": '(TITLE_ABS:"cyclic peptide" OR TITLE_ABS:"cyclic peptides" OR TITLE_ABS:"macrocyclic peptides") AND '
                '(TITLE_ABS:"N-methylation" OR TITLE_ABS:"N-methylated") AND TITLE_ABS:permeability',
}
FIELDS = ("doi","pmid","pmcid","year","has_supplement","queries","disposition")
PINNED = {inv.DOI, inv.PENDING, "10.1038/s42004-026-01898-8","10.1002/anie.202500493",
          "10.1002/anie.3948218","10.1021/acs.jmedchem.5c01901"}


class NoRedirect(HTTPRedirectHandler):
    def redirect_request(self,*args,**kwargs):
        return None


def search(term,deadline,ledger):
    cursor = "*"
    seen = set()
    total = None
    for _ in range(6):
        if time.monotonic()>=deadline:
            raise TimeoutError
        args = dict(query=term,resultType="lite",format="json",pageSize=500,cursorMark=cursor)
        url = BASE+"?"+urlencode(args)
        req = Request(url,headers={"Accept":"application/json","User-Agent":"PAMPA-bibliography/1"})
        with build_opener(NoRedirect()).open(req,timeout=15.) as stream:
            raw = stream.read(6_000_001)
            if len(raw)>6_000_000 or stream.geturl()!=url:
                raise ValueError("Unexpected response")
        ledger.append(hashlib.sha256(raw).hexdigest())
        result = json.loads(raw)
        if "error" in result:
            raise ValueError("Bibliographic query error")
        if total is None:
            total = int(result["hitCount"])
        if int(result["hitCount"])!=total:
            raise ValueError("Metadata changed")
        # Use only the bibliographic identifiers and presence of supplements.
        # No titles, abstracts, free text or author names are exported.
        for item in result.get("resultList",{}).get("result",[]):
            key = (item["source"],item["id"])
            if key in seen:
                raise ValueError("Duplicate pagination")
            seen.add(key)
            doi = str(item.get("doi") or "").strip().lower()
            pmid = str(item.get("pmid") or (item["id"] if item["source"]=="MED" else ""))
            pmc = str(item.get("pmcid") or "")
            year = str(item.get("pubYear") or "")
            yield (doi if previous.DOI.fullmatch(doi) else "",pmid if pmid.isdigit() else "",
                   pmc if re.fullmatch(r"PMC\d+",pmc) else "",year if re.fullmatch(r"\d{4}",year) else "",
                   item.get("hasSuppl")=="Y")
        if len(seen)==total:
            return
        cursor = result["nextCursorMark"]
        time.sleep(.5)
    raise ValueError("Bibliography truncated")


def main(out:Path,threads:int):
    if threads<1:
        raise ValueError("Positive threads required")
    errors,ledger,counts,cache = [],[],{},{}
    blocked = previous.registry(cache) | PINNED
    pmids = set(previous.EXCLUDE_PMID)
    deadline = time.monotonic()+90.
    try:
        # Read earlier identifier pages locally. A cache gap is reported
        # explicitly and none of these records then qualifies as screened.
        client = previous.PreviousCache()
        client.release,client.deadline = previous.PRIOR_RELEASE,deadline
        prior,_ = previous.hits(client,previous.c.TERMS)
        if len(prior)!=previous.PRIOR_COUNT:
            raise ValueError("Unrecognized prior")
        papers = previous.documents(client,set(prior.values()))
        blocked.update(r["doi"] for r in papers.values() if r["doi"])
        pmids.update(r["pubmed_id"] for r in papers.values() if r["pubmed_id"])
        cache.update(chembl_prior=len(prior),chembl_documents=len(papers))
    except Exception as exc:
        errors.append("prior_"+type(exc).__name__)
    found = {}
    for name,query in QUERIES.items():
        try:
            records = list(search(query,deadline,ledger))
            counts[name] = len(records)
            for doi,pmid,pmc,year,suppl in records:
                if not doi:
                    counts["unresolved_hits"] = counts.get("unresolved_hits",0)+1
                    continue
                if pmid and pmid in pmids:
                    blocked.add(doi)
                row = found.setdefault(doi,dict(doi=doi,pmid="",pmcid="",year="",has_supplement=False,queries=set()))
                row.update(pmid=pmid or row["pmid"],pmcid=pmc or row["pmcid"],year=year or row["year"],
                           has_supplement=row["has_supplement"] or suppl or name=="fulltext")
                row["queries"].add(name)
        except Exception as exc:
            errors.append(name+"_"+type(exc).__name__)
    kept = sorted([r for doi,r in found.items() if doi not in blocked],
                  key=lambda r:(-len(r["queries"]),-int(r["has_supplement"]),-int(r["year"] or 0),r["doi"]))
    with (out/REPORTS[0]).open("w",encoding="utf-8",newline="") as stream:
        writer = csv.DictWriter(stream,fieldnames=FIELDS)
        writer.writeheader()
        for row in kept:
            writer.writerow(dict(**{**row,"queries":"|".join(sorted(row["queries"]))},
                                 disposition="partial" if errors else "manual_review"))
    result = dict(status="REVIEW" if errors else "OK",leads=len(kept),queries=sum(k in counts for k in QUERIES),
                  labels_unlocked=False,validated_panels=0)
    report = dict(**result,searches=QUERIES,query_counts=counts,issues=errors,cache=cache,
        excluded_seen=len(found)-len(kept),page_hashes=ledger,endpoint=BASE,
        review="Screening leads only. Prior exclusions cover the registered sources and B58/B66 identifier "
               "pages, not every article seen in development. Check B72 and all other aliases, actual assays, "
               "position and stereochemistry, protocol overlap and test eligibility before using any dataset.")
    (out/REPORTS[1]).write_text(json.dumps(report,indent=2,allow_nan=False)+"\n",encoding="utf-8")
    print("B_ARTICLES_{status} queries={queries}/3 doi_leads={leads} validated=0".format(**result),flush=True)
    return result
