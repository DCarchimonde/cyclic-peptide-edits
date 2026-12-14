"""Screen European PMC's PubMed-indexed article records for linked notices.
Store article identifiers and notice links alone. No measured endpoints are used.
"""
from pathlib import Path
import csv, re, urllib.request, urllib.parse, json, time
from concurrent.futures import ThreadPoolExecutor
import argparse, hashlib
URL='https://www.ebi.ac.uk/europepmc/webservices/rest/search'
def candidates(root):
    found={}
    for filename in ['results/multicentre/author_clusters.tsv','audits/discovery/source_review.tsv','audits/external/literature/review.tsv']:
        for r in csv.DictReader((root/filename).open(encoding='utf-8-sig'),delimiter='\t'):
            v=r.get('url',r.get('doi',r.get('id',''))).removeprefix('https://doi.org/').lower()
            if v.startswith('10.') and 'chemrxiv' not in v:found[v]=filename
    found['10.1038/s41467-023-36978-z']='published Hosono'
    return found
def search(ds):
    params=dict(query='SRC:MED AND ('+' OR '.join(f'DOI:"{s}"' for s in ds)+')',format='json',resultType='core',pageSize=50)
    url=URL+'?'+urllib.parse.urlencode(params)
    for i in range(2):
        try:
            with urllib.request.urlopen(url,timeout=25) as f:content=f.read()
            d=json.loads(content)['resultList']['result'];break
        except Exception as e:
            print('lookup failed',ds[0],type(e).__name__,flush=True)
            if i==1:return [[s,'request_error','','','','',url] for s in ds]
    records={r.get('doi','').lower():r for r in d}
    lines=[]
    for doi in ds:
        r=records.get(doi,{})
        names=[k for k in r if 'comment' in k.lower() or 'correct' in k.lower() or 'retract' in k.lower()]
        rel={k:r[k] for k in names}
        if names:print(doi,names,flush=True)
        s='linked_fields_present' if names else 'no_link_field' if r else 'not_found'
        lines.append([doi,s,r.get('pmid',''),r.get('pmcid',''),r.get('firstPublicationDate',''),json.dumps(rel,ensure_ascii=False),url])
    return lines
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--source',type=Path)
    p.add_argument('--out',type=Path,default=Path('notices.tsv'))
    args=p.parse_args()
    ds=sorted(candidates(args.source) if args.source else {r['doi'] for r in csv.DictReader(open(Path(__file__).resolve().parent/'notices.tsv'),delimiter='\t')})
    print(len(ds),'records',flush=True)
    with ThreadPoolExecutor(4) as e:
        parts=e.map(search,[ds[i:i+6] for i in range(0,len(ds),6)])
        with args.out.open('w') as f:
            w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(['doi','status','pmid','pmcid','publication_date','indexed_links','query_url'])
            for batch in parts:w.writerows(batch);f.flush()
