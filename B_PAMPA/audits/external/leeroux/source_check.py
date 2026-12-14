"""Reconcile the three legacy panels with published data. No model fitting or scoring."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import re
import subprocess
import sys
from urllib.request import urlopen

from rdkit import Chem

PINS = {
    'jm0c00013_si_001.csv': ('https://ndownloader.figshare.com/files/23553449',
                             '7bd671b6bc0b4647e7e4f4fb6a458ef1129f637201f64c342a8cce059df66ccd'),
    'jm0c00013_si_002.pdf': ('https://ndownloader.figshare.com/files/23553452',
                             '66acf8d12b7d4554bb8f85b850cee9479b5abd58248729a22543bc8ed6907eb5'),
    'Buckton.pdf': ('https://unsworks.unsw.edu.au/server/api/core/bitstreams/6d3a66f9-bfd7-4c07-b952-de527edcacc5/content',
                    '7acbbb1d4e559293303df693705848bed1a947f1e8c303f7e27a3d5f598ab82a'),
    'Lee_review.jpg': ('https://pmc-oa-opendata.s3.amazonaws.com/PMC8229464.1/marinedrugs-19-00311-g004.jpg',
                       '8cb8c6fb33b0d3772a1f60155fe1b14514c6578c37be7a6b9fb99c455aec2a84')
}
# Fig. 3.15, manual assignments of the highlighted sites. Last column transcribes
# the one-decimal display in Marine Drugs Fig. 4, a secondary cross-check.
LEE = {2289:(4,'parent',3.0),2290:(47,'Asn',5.4),2291:(51,'Lys',6.0),
       2292:(50,'Phe',5.1),2293:(49,'Tyr',5.2),2294:(48,'Ser',4.8)}
LR = {2471:(5,2471,'parent'),2488:(22,2471,'Leu'),2490:(24,2471,'Ala'),
      2499:(33,2499,'parent'),2502:(36,2499,'Leu'),2504:(38,2499,'D-Ala')}
SIDE = {'Asn':'CC(=O)N','Lys':'CCCCN','Phe':'Cc1ccccc1','Tyr':'Cc1ccc(O)cc1','Ser':'CO',
        'Leu':'CC(C)C','Ala':'[CH3]','D-Ala':'[CH3]'}

def check(condition,reason):
    if not condition:
        raise ValueError(reason)

def extract(f,*args):
    return subprocess.run(['pdftotext',*args,'-layout',str(f),'-'],check=True,
                          stdout=subprocess.PIPE,stderr=subprocess.DEVNULL).stdout

def inputs(cache):
    cache.mkdir(exist_ok=True,parents=True)
    for name,(url,pin) in PINS.items():
        f=cache/name
        if not f.exists():
            with urlopen(url,timeout=120) as stream:
                f.write_bytes(stream.read())
        # UNSW generates a cover page on each download. Compare the chapter
        # text from the publication list through Fig. 3.15 across downloads.
        x=extract(f,'-f','129','-l','156') if name=='Buckton.pdf' else f.read_bytes()
        check(hashlib.sha256(x).hexdigest()==pin, 'Source changed or Poppler extraction differs: '+name)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--root',required=True,type=Path,help='B_PAMPA repository root')
    p.add_argument('--cache',required=True,type=Path)
    p.add_argument('--out',required=True,type=Path)
    a=p.parse_args()
    sys.path.insert(0,str(a.root/'scripts'))
    from pair_chemistry import canonical, edits_for
    def key(s):
        return canonical(Chem.MolFromSmiles(s))
    inputs(a.cache)
    mirror=a.root/'data/raw/litefold_pampa.jsonl'
    check(hashlib.sha256(mirror.read_bytes()).hexdigest()=='af478487cffd11d79d0554662fccff40d4bdba9377d70d9ea6087a46db33db20','Check mirror')
    with mirror.open() as f:
        db={int(r['ID']):r for ln in f if (r:=json.loads(ln)['row'])['Source'] in ['2018_Lee','2020_Le Roux']}
    with (a.root/'data/processed/pampa.csv').open() as f:
        snap={int(r['record_id'].split(':')[-1]):r for r in csv.DictReader(f) if r['source'] in ['2018_Lee','2020_Le Roux']}
    text=extract(a.cache/'Buckton.pdf','-f','129','-l','156').decode()
    check('e24063' in text and 'Leo L. H.' in text and 'Figure 3.15 Structures' in text,'Buckton chapter')
    last=next(pg for pg in text.split('\f') if 'Figure 3.15 Structures' in pg)
    means={int(n):(float(x),float(se)) for n,x,se in re.findall(r'^\s*(4|4[789]|5[01])\s+(\d+\.\d+)\s*±\s*(\d+\.\d+)',last,re.M)}
    check(set(means)=={4,47,48,49,50,51},'Buckton Figure 3.15 rows')
    with (a.cache/'jm0c00013_si_001.csv').open(newline='') as f:
        lr={int(r['Cpd Nr']):r for r in csv.DictReader(f)}
    pdf=extract(a.cache/'jm0c00013_si_002.pdf','-f','7','-l','15').decode()
    table=pdf.split('Supplementary Table T7.')[1].split('S 10')[0]
    t7={int(n):s for n,s in re.findall(r'^\s*(\d+)\s+(O=C\S+)',table,re.M)}
    check(set(lr)==set(t7)==set(range(1,48)),'Le Roux T7')
    check('Procedure for PAMPA assay' in pdf,'Le Roux S15')
    t2=pdf.split('Supplementary Table T2.')[1].split('All 3D-PSA')[0]
    for n in [5,22,24]:
        v=re.search(r'^\s*'+str(n)+r'\s+(\d\.\d)',t2,re.M)
        check(v and v[1]==lr[n]['PAMPA -LogPe'],'Le Roux T2')
    mismatches=[]
    for n,row in lr.items():
        check(key(t7[n])==key(row['Smiles']),'Le Roux T7 vs CSV')
        if key(row['Smiles'])!=key(db[2466+n]['SMILES']):
            mismatches.append(n)
    check(mismatches==[39,43],'Review Le Roux non-panel differences')
    results=[]
    for idx in sorted(set(LR)|set(LEE)):
        r=db[idx]
        dg=key(r['SMILES'])
        val=float(r['PAMPA'])
        check(dg==key(snap[idx]['smiles']) and val==float(snap[idx]['target']),f'Snapshot mismatch: {idx}')
        check(not r['Detection_Limit_1'] and not r['Detection_Limit_2'],f'Bound flag: {idx}')
        if idx in LR:
            n,parent,site=LR[idx]
            check(r['Original_Name_in_Source_Literature']==f'nr.{n}',f'Name {idx}')
            x=float(lr[n]['PAMPA -LogPe'])
            se=display=''
            unit='-log10 Pe in cm/s'
            z=-x
            check(val==z,f'Le Roux label {idx}')
        else:
            n,site,display=LEE[idx]
            parent=2289
            x,se=means[n]
            unit='Papp in 1e-6 cm/s'
            z=math.log10(x)-6
            check(round(math.log10(display)-6,2)==val,f'Lee display {idx}')
            check([v for _,v in Chem.FindMolChiralCenters(Chem.MolFromSmiles(dg))]==['S']*5,'Lee stereochemistry')
        if idx!=parent:
            pg=key(db[parent]['SMILES'])
            hit=edits_for(dg)[0][pg]
            # Confirm that the N carrying the extra methyl belongs to the stated side chain.
            mol=Chem.MolFromSmiles(dg)
            q=Chem.MolFromSmarts('N([CH3])-[CH](-'+SIDE[site]+')-C(=O)')
            matches=[h for h in mol.GetSubstructMatches(q) if h[0]==hit[1] and h[1]==hit[2]]
            check(bool(matches),f'Site mismatch {idx}')
            cip=mol.GetAtomWithIdx(matches[0][2]).GetProp('_CIPCode')
            check(cip==('R' if site=='D-Ala' else 'S'),f'Stereochemistry {idx}')
        results.append([idx,parent,r['Original_Name_in_Source_Literature'],n,site,unit,x,se,display,
                        f'{z:.6f}',val,f'{val-z:.6f}'])
    for parent in (2289,2471,2499):
        rows=[r for r in results if r[1]==parent and r[0]!=parent]
        check([r[0] for r in sorted(rows,key=lambda r:float(r[9]))]==
              [r[0] for r in sorted(rows,key=lambda r:r[10])],'Changed rank')
    with a.out.open('w',newline='') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n')
        w.writerow(['id','parent_id','database_name','thesis_or_si_number','added_site','source_scale','mean_or_value','SEM','review_display','source_log10','database_log10','database_minus_source'])
        w.writerows(results)
    print('12 rows checked. Le Roux stereochemistry conflicts outside the selected panels:',mismatches)

if __name__=='__main__':
    main()
