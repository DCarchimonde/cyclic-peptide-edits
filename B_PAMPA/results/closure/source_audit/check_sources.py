"""Verify pinned sources and compare the independently transcribed Ly entries."""
import csv,hashlib,re,subprocess
from xml.etree import ElementTree as ET
from argparse import ArgumentParser
from pathlib import Path
from urllib.request import urlopen

P=Path(__file__).resolve().parent/'inputs'

def read(path):
    with path.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))

def verify(cache,download):
    with (P/'Ly_source_hashes.tsv').open() as f:items=list(csv.DictReader(f,delimiter='\t'))
    for row in items:
        target=cache/row['name']
        if download and not target.exists():
            target.parent.mkdir(exist_ok=True,parents=True)
            with urlopen(row['url'],timeout=90) as f:bits=f.read()
            assert hashlib.sha256(bits).hexdigest()==row['sha256']
            target.write_bytes(bits)
        assert hashlib.sha256(target.read_bytes()).hexdigest()==row['sha256'],target
    tab=ET.parse(cache/items[0]['name'])
    article={}
    for tr in tab.findall('.//table-wrap//tr'):
        cells=[''.join(c.itertext()).strip() for c in tr.findall('td')]
        if cells and cells[0] in [str(z)+n for z in (14,18,19) for n in 'acd']:
            article[cells[0]]=tuple(map(float,cells[-1].split('±')))
    methods=[' '.join(''.join(p.itertext()).split()) for p in tab.findall('.//p')]
    assert any('17 h' in p and 'triplicates' in p and 'PAMPA' in p for p in methods)
    author={r['Compound #']:tuple(map(float,r['PAMPA -LogPe'].split('+'))) for r in read(cache/items[2]['name'])}
    rows=read(P/'ly_candidates.csv')+read(P/'ly_parent_context.csv')
    for r in rows:
        assert article[r['name']]==(float(r['article_mean']),float(r['article_pm']))
        assert author[r['name']]==(float(r['CSV_mean']),float(r['CSV_pm']))
    text=subprocess.check_output(['pdftotext','-layout','-f','7','-l','7',str(cache/items[1]['name']),'-'],text=True)
    assert '16h (57600 s)' in text and '17h (61200 s)' in text and 'Table S3' in text
    print('Ly sources checked. Nine article rows and nine author CSV rows agree with transcriptions.')
    print('S3 contains image tables. Compare their rows manually on PDF p. 7. No row-level OCR assumption.')
if __name__=='__main__':
    a=ArgumentParser()
    a.add_argument('cache',type=Path)
    a.add_argument('--download',action='store_true')
    args=a.parse_args()
    verify(args.cache,args.download)
