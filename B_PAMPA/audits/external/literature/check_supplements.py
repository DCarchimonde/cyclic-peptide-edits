"""Scan supporting information text and project CSV tables onto supplied SMILES only."""
import argparse, csv, hashlib, re, subprocess, sys, urllib.request
from collections import Counter, defaultdict
from pathlib import Path
from rdkit import Chem, RDLogger

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--scripts',required=True,type=Path,help='Directory containing pair_chemistry.py')
    p.add_argument('--cache',required=True,type=Path)
    p.add_argument('--out',required=True,type=Path)
    a=p.parse_args()
    sys.path.insert(0,str(a.scripts))
    from pair_chemistry import canonical,edits_for,eligible
    RDLogger.DisableLog('rdApp.*')
    a.cache.mkdir(parents=True,exist_ok=True)
    with Path(__file__).with_name('si_manifest.tsv').open() as inp,a.out.open('w',newline='') as out:
        writer=csv.writer(out,delimiter='\t',lineterminator='\n')
        writer.writerow(['file','PAMPA_mentions_pdf','MDCK_mentions_pdf','Caco_mentions_pdf','eligible_graphs','no_macrocycle','unspecified_stereo','other_excluded','parents_with_two_or_more_distinct_products'])
        for e in csv.DictReader(inp,delimiter='\t'):
            file=a.cache/e['file']
            if not file.exists():
                with urllib.request.urlopen(e['url'],timeout=100) as response:
                    payload=response.read()
                if hashlib.sha256(payload).hexdigest()!=e['sha256']:
                    raise ValueError('Review changed download '+e['file'])
                file.write_bytes(payload)
            if hashlib.sha256(file.read_bytes()).hexdigest()!=e['sha256']:
                raise ValueError('Review cached file '+e['file'])
            if file.suffix=='.pdf':
                text=subprocess.run(['pdftotext','-layout',str(file),'-'],check=True,stdout=subprocess.PIPE,stderr=subprocess.DEVNULL).stdout.decode('utf8',errors='replace')
                writer.writerow([file.name,*[len(re.findall(s,text,re.I)) for s in ['PAMPA|parallel artificial membrane','MDCK','Caco']],*['']*5])
                continue
            menu=defaultdict(set)
            graphs=set()
            fails=Counter()
            with file.open(encoding='utf-8-sig',errors='replace',newline='') as f:
                r=csv.reader(f)
                hd=[i.lower() for i in next(r)]
                if 'smiles' not in hd:
                    writer.writerow([file.name,*['']*8])
                    continue
                k=hd.index('smiles')
                for row in r:
                    if len(row)<=k or not row[k]:
                        continue
                    m=Chem.MolFromSmiles(row[k])
                    reason=eligible(m)
                    if reason:
                        fails[reason]+=1
                        continue
                    g=canonical(m)
                    graphs.add(g)
                    for parent in edits_for(g)[0]:
                        menu[parent].add(g)
            ring=fails['missing_macrocycle']
            stereo=fails['unspecified_stereochemistry']
            writer.writerow([file.name,'','','',len(graphs),ring,stereo,sum(fails.values())-ring-stereo,sum(len(v)>=2 for v in menu.values())])

if __name__=='__main__':
    main()
