"""Check the Kaneda labels against the 2018 ACS supplement and article Fig. 4."""
from argparse import ArgumentParser
from pathlib import Path
from hashlib import sha256
from math import log10
import json
import re
import subprocess
from urllib.request import urlopen
from rdkit import Chem
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

URL = 'https://ndownloader.figshare.com/files/10728775'
PDF = 'b0cc5606552c6a22b59bc0cd6a379bb43d7b7d99c5632a385ef4d32f0d7f46c5'
MIRROR = 'af478487cffd11d79d0554662fccff40d4bdba9377d70d9ea6087a46db33db20'
MOTIF = Chem.MolFromSmarts('[N;R]-[CH;R](-[CH2]-c1ccccc1)-[C;R](=O)-[N;R]-[CH2;R]-[C;R](=O)')

def check(test, name):
    if not test:
        raise ValueError(name)

def run(raw, pdf):
    data = pdf.read_bytes() if pdf else urlopen(URL,timeout=90).read()
    check(sha256(data).hexdigest()==PDF,'Unexpected ACS file')
    check(sha256(raw.read_bytes()).hexdigest()==MIRROR,'Unexpected CycPeptMPDB mirror')
    txt = subprocess.run(['pdftotext','-layout','-','-'],input=data,stdout=subprocess.PIPE,check=True)
    pages = txt.stdout.decode('utf-8').split('\f')
    check('Table S1' in pages[5] and '10-6 cm/sec' in pages[5] and 'pH 7.4' in pages[5],'PAMPA table')
    check('Drug Discovery' in pages[18] and 'PAMPA' in pages[18],'assay')
    headings = [('Peptide 15.',17,'C47H75N5NaO10'),('[Gly4]-Odoamide (16)',9,'C45H71N5NaO10'),
                ('[D-Phe3]-Odoamide (17)',10,'C45H71N5NaO10')]
    for name, page, formula in headings:
        check(name in pages[page], name)
        hit = re.search(r'calcd\s+for\s+(C\w+)',pages[page].split(name,1)[1])
        check(hit and hit[1]==formula, name+' sodium adduct')
    values = {str(i.split()[0]):float(i.split()[-1]) for i in pages[5].splitlines()
              if re.match(r'^\s*(?:1[5-7])\s+',i)}
    check(values=={'15':12.4,'16':3.8},'Table S1 rows')
    rows = {}
    with raw.open(encoding='utf8') as inp:
        for line in inp:
            r = json.loads(line)['row']
            if str(r['ID']) in ('2282','2287','2288'):
                rows[str(r['ID'])] = r
    result=[]
    # Assign identities using the published position descriptions at Fig. 4 and the SI headings.
    for key, label, position, expected in [('2282','1a',(0,0),'1a'),('2287','15',(0,1),'16'),('2288','16',(1,0),'17')]:
        row=rows[key]
        check(row['Source']=='2018_Kaneda' and row['Original_Name_in_Source_Literature']=='compound.'+label,'source IDs')
        mol=Chem.MolFromSmiles(row['SMILES'])
        ring=max(map(len,mol.GetRingInfo().AtomRings()))
        match,=mol.GetSubstructMatches(MOTIF)
        nh=tuple(mol.GetAtomWithIdx(j).GetTotalNumHs() for j in match if mol.GetAtomWithIdx(j).GetAtomicNum()==7)
        check(ring==26 and position==nh,'ring or nitrogen assignments')
        check(CalcMolFormula(mol)==('C46H73N5O10' if key=='2282' else 'C45H71N5O10'),'composition')
        if key=='2282':continue
        check(round(log10(values[label])-6,2)==float(row['PAMPA']),'printed label conversion')
        result.append(dict(id=key,database_name=label,database_log=float(row['PAMPA']),ring=ring,
                           structure_matches=expected,author_table_for_structure=values.get(expected)))
    print(json.dumps(dict(rows=result,offered_pair_eligible=False),indent=2))

if __name__=='__main__':
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('mirror',type=Path)
    ap.add_argument('--pdf',type=Path,help='Unmodified ACS supplementary PDF, downloaded in memory if omitted')
    args=ap.parse_args()
    run(args.mirror,args.pdf)
