"""Offline-only check of related-article notices in local JATS files.
Usage: python audit_local_links.py PATH [...] --out links.tsv
No network calls or outcome-field parsing. No claim of exhaustive corrections coverage.
"""
import argparse, csv, hashlib, re
from pathlib import Path
from lxml import etree

def audit(paths,out):
    records={}
    parser=etree.XMLParser(no_network=True,resolve_entities=False)
    for p in sorted({p for root in paths for p in root.glob('*.xml')}):
        try:
            doc=etree.parse(str(p),parser)
        except etree.XMLSyntaxError:
            continue
        doc_id=doc.xpath('string(/article/front/article-meta/article-id[@pub-id-type="pmcid"])')
        doi=doc.xpath('string(/article/front/article-meta/article-id[@pub-id-type="doi"])')
        if not re.fullmatch(r'PMC\d+',doc_id) or not doi:continue
        records[(doc_id,doi,hashlib.sha256(p.read_bytes()).hexdigest())]=sorted(
            (e.get("related-article-type",""),e.get('{http://www.w3.org/1999/xlink}href',''))
            for e in doc.xpath('//related-article'))
    with out.open('w',newline='') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n')
        w.writerow(['source','doi','xml_sha256','linked_article_count','types_and_identifiers'])
        for (doc_id,doi,h),links in sorted(records.items()):
            w.writerow(['https://pmc.ncbi.nlm.nih.gov/articles/'+doc_id+'/',doi,h,len(links),'|'.join(a+' '+v for a,v in links)])
    print(len(records),'unique article snapshots')
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('paths',nargs='+',type=Path)
    p.add_argument('--out',type=Path,default=Path('links.tsv'))
    a=p.parse_args()
    audit(a.paths,a.out)
