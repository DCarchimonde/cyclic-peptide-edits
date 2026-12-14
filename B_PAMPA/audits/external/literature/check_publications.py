"""Verify the retrieval ledger and count searchable PAMPA terms, without printing passages."""
import argparse, csv, hashlib, re, subprocess, urllib.request
from pathlib import Path
from xml.etree import ElementTree

MANIFEST = Path(__file__).with_name('publication_manifest.tsv')

def extract(path,kind):
    if kind=='article':
        return ' '.join(ElementTree.parse(path).getroot().itertext())
    return subprocess.run(['pdftotext','-layout',str(path),'-'], check=True, stdout=subprocess.PIPE,
                          stderr=subprocess.DEVNULL).stdout.decode('utf-8',errors='replace')

def screen(path,kind):
    text=extract(path,kind)
    terms = {
        'PAMPA': r'\bPAMPA\b|parallel\s+artificial\s+membrane',
        'Caco2':r'\bCaco[\s‐–-]*2',
        'MDCK':r'\bMDCK',
        'NMe':r'\bN[\s‐–‑-]*methyl|\bNMe\b'
    }
    return [len(re.findall(q,text,re.I)) for q in terms.values()]

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--cache',required=True,type=Path)
    p.add_argument('--out',required=True,type=Path)
    args=p.parse_args()
    args.cache.mkdir(exist_ok=True,parents=True)
    entries=list(csv.DictReader(MANIFEST.open(),delimiter='\t'))
    rows=[]
    for e in entries:
        source=args.cache/e['file']
        if not source.exists():
            with urllib.request.urlopen(urllib.request.Request(e['url'],headers={'User-Agent':'Mozilla/5.0'}),timeout=90) as response:
                payload=response.read()
                if hashlib.sha256(payload).hexdigest()!=e['sha256']:
                    raise ValueError('Check new download of '+e['file'])
                source.write_bytes(payload)
        if hashlib.sha256(source.read_bytes()).hexdigest()!=e['sha256']:
            raise ValueError('Check cached copy of '+e['file'])
        rows.append([e['id'],e['kind'],*screen(source,e['kind'])])
    with args.out.open('w',newline='') as handle:
        w=csv.writer(handle,delimiter='\t',lineterminator='\n')
        w.writerow(['id','kind','PAMPA_mentions','Caco2_mentions','MDCK_mentions','NMe_mentions'])
        w.writerows(rows)

if __name__=='__main__':
    main()
