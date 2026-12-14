"""Verify the 2007 PAMPA availability flags and analogue-ID sets. Requires Poppler."""
import argparse
from collections import defaultdict
import hashlib
import json
from pathlib import Path
import re
import subprocess
from urllib.request import urlopen
import xml.etree.ElementTree as ET

SOURCE = 'https://ndownloader.figshare.com/files/4670890'
PIN = '000d347a2fc21a49d2ec28b3cc60633833b4b46bfcc8662915bf735fdb07aab4'


def verify(content):
    if hashlib.sha256(content).hexdigest()!=PIN:
        raise ValueError('SI changed')
    # Use font weight to recover the analogue sets. Plain text loses every site.
    xml = subprocess.run(['pdftohtml','-xml','-stdout','-f','5','-l','5','-',''],
                         input=content,check=True,capture_output=True).stdout
    groups = defaultdict(list)
    for el in ET.fromstring(xml).iter('text'):
        top, left = int(el.attrib['top']), int(el.attrib['left'])
        if 858 <= top <= 1080 and 230 <= left < 340:
            groups[top].append((left,''.join(el.itertext()).strip(),el.find('b') is not None))
    masks = {}
    for i,(_,entries) in enumerate(sorted(groups.items()),1):
        if ''.join(x[1] for x in sorted(entries)) != 'c(-GRGDfL-)':
            raise ValueError('Analogue column extraction')
        masks[i] = frozenset(''.join(x[1] for x in entries if x[2]))
    if len(masks)!=8 or len(set(masks.values()))!=8 or len(set.union(set(),*masks.values()))!=3:
        raise ValueError('Analogue font extraction')
    options = {i:[j for j,b in masks.items() if a<b and len(b-a)==1] for i,a in masks.items()}
    menus = {str(i):v for i,v in options.items() if len(v)>=2}
    text = subprocess.run(['pdftotext','-f','19','-l','19','-layout','-','-'],
                          input=content,check=True,capture_output=True).stdout.decode()
    table = text.split('Table 9.')[1].split('References')[0]
    if 'PAMPA' not in table or 'ND -not detected' not in table:
        raise ValueError('Expected Table 9 with ND legend')
    labels = re.findall(r'^\s*RGD([1-8])\s+(ND)\s*$',table,re.M)
    if sorted(int(i) for i,_ in labels)!=list(range(1,9)):
        raise ValueError('Table 9 flags changed')
    return dict(doi='10.1021/jm701044r',source=SOURCE,sha256=PIN,
                structures='S5 Table 1',assay='S19 Table 9 PAMPA',parent_to_variants=menus,
                peptides=8,peptides_not_detected=len(labels),quantitatively_comparable_groups=0)


if __name__=='__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--pdf',type=Path)
    cli.add_argument('--out',type=Path,required=True)
    args = cli.parse_args()
    data = args.pdf.read_bytes() if args.pdf else urlopen(SOURCE,timeout=60).read()
    result = verify(data)
    args.out.parent.mkdir(parents=True,exist_ok=True)
    args.out.write_text(json.dumps(result,indent=2)+'\n')
