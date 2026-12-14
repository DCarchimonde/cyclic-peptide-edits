"""Audit published Barlow PAMPA rows. Input graphs are read only."""
import argparse
from hashlib import sha256
from pathlib import Path
import json
from math import log10
import re
import subprocess
from urllib.request import urlopen
from rdkit import Chem
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

MIRROR = 'af478487cffd11d79d0554662fccff40d4bdba9377d70d9ea6087a46db33db20'
SI = ('https://ndownloader.figshare.com/files/23992142',
      '6197e01918c55f9bccb1765d52e09bd8821174eb2c8d474c74b70b1306d74116')
PAPER = ('https://researchmgt.monash.edu/ws/portalfiles/portal/670445915/319509223-oa.pdf',
         '6955f087c1e41f281c33cb3c5248bb1b70e06fc3a858e30fae12991a92bc740a')
# S2 and article Figure 1, numbered from Ile in peptide order.
# Fields: CycPeptMPDB ID, Papp in microunits, SEM, N-methyl positions.
TARGET = {2:(2395,1.0,0.2,[4]), 3:(2396,5.5,0.2,[2,4]),
          7:(2400,3.6,0.2,[2,3]), 8:(2401,4.9,0.6,[3,4]), 9:(2402,5.4,0.2,[1,4])}

def check(ok, thing):
    if not ok:
        raise ValueError(thing)

def pages(local, spec):
    url, expected = spec
    data = local.read_bytes() if local else urlopen(url,timeout=90).read()
    check(sha256(data).hexdigest()==expected, 'Source hash '+url)
    text = subprocess.run(['pdftotext','-layout','-','-'], input=data,
                          stdout=subprocess.PIPE, check=True).stdout.decode('utf8')
    return text.split('\f')

def stereo(a,g,m):
    # Relative PDF page coordinates (right/down). For both drawings the
    # methyl bond points away and H points forward. Priorities are alpha
    # carbon, ethyl, methyl, hydrogen. Invert the planar reading.
    area = (g[0]-a[0])*(m[1]-a[1]) - (g[1]-a[1])*(m[0]-a[0])
    check(abs(area)>0, 'degenerate drawing')
    return 'S' if area>0 else 'R'

def inspect(mol):
    cycle, = mol.GetRingInfo().AtomRings()
    check(len(cycle)==17, 'ring size')
    atom = mol.GetAtomWithIdx
    # Locate the only residue with a branched side chain at beta.
    ile = mol.GetSubstructMatches(Chem.MolFromSmarts('[N;R]-[CH;R]-[CH;!R](-[CH3])-[CH2]-[CH3]'))
    (n,alpha,beta,*_), = ile
    i = cycle.index(n)
    r = cycle[i:]+cycle[:i]
    if r[1]!=alpha:
        r = r[:1]+r[:0:-1]
    check(r[1]==alpha, 'orientation')
    offsets = [j for j,z in enumerate(r) if atom(z).GetAtomicNum()==7]
    check(offsets==[0,3,6,9,12], 'residue spacing')
    anchors = [r[j] for j in offsets]
    for j in offsets:
        check(any(b.GetBondTypeAsDouble()==2 and b.GetOtherAtom(atom(r[j-1])).GetAtomicNum()==8
                  for b in atom(r[j-1]).GetBonds()), 'amide')
    leucines=mol.GetSubstructMatches(Chem.MolFromSmarts('[N;R]-[CH;R]-[CH2;!R]-[CH](-[CH3])-[CH3]'))
    check({p[0] for p in leucines}==set(anchors[1:4]), 'Leu positions')
    check(all(atom(r[i]).GetTotalNumHs()==2 for i in (13,14,15)), 'linker')
    sites=[]
    for pos,z in enumerate(anchors,1):
        outside=[a for a in atom(z).GetNeighbors() if a.GetIdx() not in cycle]
        if outside:
            check(len(outside)==1 and outside[0].GetAtomicNum()==6 and outside[0].GetTotalNumHs()==3,'N-Me')
            sites.append(pos)
    cip = dict(Chem.FindMolChiralCenters(mol, force=True, includeUnassigned=True))
    check(cip=={z:'S' for z in [beta,*[r[k+1] for k in offsets[:4]]]}, 'database stereocentres')
    return sites,cip[beta]

def run(args):
    check(sha256(args.mirror.read_bytes()).hexdigest()==MIRROR,'mirror')
    article=pages(args.article,PAPER)
    si=pages(args.si,SI)
    check('PAMPA permeability' in article[2] and 'Figure 3.' in article[5], 'figures')
    check('Supplementary Table S2.' in si[2] and '10-6 cm/s' in si[2], 'S2')
    check('standard error of the mean' in si[4] and '3 independent experiments' in si[4],'uncertainty')
    check('Pion Stirwell PAMPA' in si[9] and 'Caco-2 Assay' in si[9],'assay sections')
    # Figure 3 left and right, also Figure 1. Coordinates transcribed
    # relative to beta from the two page drawings.
    drawing=[stereo((0,54),(-46,-26),(46,-26)),stereo((46,27),(0,-53),(-46,27))]
    check(drawing==['S','R'],'drawing assignments')
    rows={}
    with args.mirror.open(encoding='utf8') as handle:
        for line in handle:
            r=json.loads(line)['row']
            if r['Source']=='2020_Barlow':
                rows[int(r['ID'])]=r
    checks=[]
    for j,(mid,y,sem,expected) in TARGET.items():
        # S2 entries wrap at the structure cell. Match only the last three columns.
        segment=re.split(r'(?m)^\s*'+str(j)+r'\s+',si[2],maxsplit=1)[1]
        segment=re.split(r'(?m)^\s*'+str(j+1)+r'\s+',segment,maxsplit=1)[0]
        found=re.findall(r'(\d+\.\d+)\s*±\s*(\d+\.\d+)\s+(\d+)%',segment)
        check(len(found)==1 and tuple(map(float,found[0]))==(y,sem,100), 'S2 row '+str(j))
        check(f'compound {j}.' in si[9+j],'characterization')
        row=rows[mid]
        check(row['Original_Name_in_Source_Literature']==f'No.{j}','record')
        check(not any(row.get(k) for k in ['Detection_Limit_1','Detection_Limit_2']),'boundary')
        db=float(row['PAMPA'])
        check(round(log10(y)-6,2)==db,'log Papp')
        mol=Chem.MolFromSmiles(row['SMILES'])
        formula=CalcMolFormula(mol)
        check(formula==('C29H53N5O5' if j==2 else 'C30H55N5O5'),'MS formula')
        sites,beta=inspect(mol)
        check(sites==expected,'positions')
        checks.append(dict(compound=j,record=mid,methyl_positions=sites,formula=formula,
                           papp_micro_cm_s=y,sem=sem,log_cm_s=round(log10(y)-6,7),
                           database=db,beta_in_mirror=beta))
    print(json.dumps(dict(rows=checks,figure_3_beta_assignments=drawing,
                          same_pampa=True,exact_beta_stereo_resolved=False),indent=2))

if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('mirror',type=Path)
    a.add_argument('--si',type=Path)
    a.add_argument('--article',type=Path)
    run(a.parse_args())
