"""Cross-publication label stability on the one exact shared PAMPA backbone.
Uses only archived measurements. Inputs and printed mean transcriptions in README.md.
"""
import argparse, csv, io, hashlib, json, itertools, math, statistics, urllib.request, zipfile
from pathlib import Path
from rdkit import Chem, rdBase
import openpyxl

PMC='https://pmc-oa-opendata.s3.amazonaws.com/'
PINS={
    'litefold.jsonl':('https://huggingface.co/datasets/LiteFold/CycPepMPDB/resolve/0a897997d32c66c1570490d77b15ffbc4abf3410/tables/peptide_cycpeptmpdb_CycPeptMPDB_Peptide_Assay_PAMPA.csv.jsonl','af478487cffd11d79d0554662fccff40d4bdba9377d70d9ea6087a46db33db20'),
    'ghosh.zip':(PMC+'PMC10539501.1/41467_2023_41748_MOESM4_ESM.zip','ae39df49f5787f944707a23f46682aa2953bc531c465477065714804b3eff8f8'),
    'ghosh_si.pdf':(PMC+'PMC10539501.1/41467_2023_41748_MOESM1_ESM.pdf','8b4663287a03caa2d2f9c7b65619baf51849b5a4ce93e41c5e8dbe19ddb280a1'),
    'hosono_figure.jpg':(PMC+'PMC10023679.1/41467_2023_36978_Fig2_HTML.jpg','c8a427bc57ad700cb94c17d71f180c63d3a611c29f43fdb60644cadbff1cc7ae')
}
H='2020_Hosono'
G='2023_Ghosh'
W='2015_Wang'
# Hosono 2023 (NOT the older preprint-based archive), numbers printed above
# Fig. 2c bars in 10^-6 cm/s. Ghosh Table S2 uses the same reported scale.
H23={'CP1':0.7,'MP1':1.7,'MP2':1.0,'MP3':0.6,'MP4':2.5,'MP5':1.7}
GS2={'10':2.5,'10g':2.8,'10h':9.1,'10i':3.2,'10j':4.6,'10k':6.1}
# Cross-check the matching graph IDs against Hosono Fig. 2a,b and Ghosh Table S1.
EXPECTED={'CP1':'10','MP1':'10j','MP2':'10k','MP3':'10g','MP4':'10h','MP5':'10i'}
PARENT='CP1'
def read(name,args):
    url,sha=PINS[name]
    path=args.inputs/name
    if path.is_file(): b=path.read_bytes()
    elif args.download:
        with urllib.request.urlopen(url,timeout=180) as response:b=response.read(120000000)
    else:raise FileNotFoundError(path)
    if hashlib.sha256(b).hexdigest()!=sha:raise RuntimeError('Input version changed '+name)
    return b
def retrieve_graphs(mirror):
    out={H:{},G:{},W:{}}
    for line in mirror.splitlines():
        row=json.loads(line)['row']
        src,code=row['Source'],row['Original_Name_in_Source_Literature']
        if src not in out or (src==H and code not in H23) or (src==G and code not in GS2):continue
        m=Chem.MolFromSmiles(row['SMILES'])
        for a in m.GetAtoms():a.SetAtomMapNum(0)
        if any(x.specified==Chem.StereoSpecified.Unspecified for x in Chem.FindPotentialStereo(m)):
            if src==W:continue
            raise ValueError(code)
        key=Chem.MolToSmiles(m,canonical=True,isomericSmiles=True)
        if key in out[src]:raise ValueError(src+' duplicate graph')
        out[src][key]=row
    if set(out[H])!=set(out[G]) or len(out[G])!=6 or len(set(out[G])&set(out[W]))!=4:
        raise RuntimeError('Unexpected overlap')
    return out

def compare(a,b):
    keys=sorted((set(a)&set(b))-{PARENT})
    def winner(x):return [k for k in keys if x[k]==max(x[i] for i in keys)]
    same,opposed,tied=[],[],[]
    for i,j in itertools.combinations(keys,2):
        product=(a[i]-a[j])*(b[i]-b[j])
        (same if product>0 else opposed if product<0 else tied).append([i,j])
    return dict(shared_sites=keys,leader_a=winner(a),leader_b=winner(b),
                concordant=len(same),discordant=len(opposed),tied_in_either=len(tied),
                discordant_pairs=opposed,tied_pairs=tied,
                parent_relative_sign_equal=sum((a[k]-a[PARENT])*(b[k]-b[PARENT])>0 for k in keys))
def run(args):
    inputs={name:read(name,args) for name in PINS}
    out=retrieve_graphs(inputs['litefold.jsonl'])
    z=zipfile.ZipFile(io.BytesIO(inputs['ghosh.zip']))
    ws=openpyxl.load_workbook(io.BytesIO(z.read('Source Data/Main text_source data/Fig4 Source Data.xlsx')),data_only=True)['Fig4 b']
    if ws['A1'].value!='Pe (x10^-6 cm/s)' or tuple(ws.cell(3,j).value for j in range(2,6))!=('set1','set2','set3','Avg'):raise RuntimeError('Sheet changed')
    source={str(ws.cell(i,1).value):i for i in [4,12,13,14,15,16]}
    values={'Hosono_2023_Fig2c':H23,'Ghosh_workbook_means':{},'Ghosh_reported_Avg':{},'Ghosh_S2':{},'Wang_archive_log10':{},'Hosono_preprint_archive_log10':{}}
    rows=[]; repeats={};avg_diff=[]
    for graph,r in out[H].items():
        h=r['Original_Name_in_Source_Literature']
        g=out[G][graph]['Original_Name_in_Source_Literature']
        if EXPECTED[h]!=g:raise RuntimeError('Wrong positional assignment')
        i=source[g]
        vals=[float(ws.cell(i,j).value) for j in range(2,5)]
        if not all(math.isfinite(v) and v>0 for v in vals):raise ValueError(g)
        avg=float(ws.cell(i,5).value)
        mean=statistics.mean(vals)
        if not math.isclose(avg,mean,rel_tol=1e-6):avg_diff.append(g)
        repeats[h]=vals
        values['Ghosh_workbook_means'][h]=mean
        values['Ghosh_reported_Avg'][h]=avg
        values['Ghosh_S2'][h]=GS2[g]
        values['Hosono_preprint_archive_log10'][h]=float(r['PAMPA'])
        w=out[W].get(graph,{})
        if w:values['Wang_archive_log10'][h]=float(w['PAMPA'])
        rows.append(dict(hosono=h,ghosh=g,wang=w.get('Original_Name_in_Source_Literature',''),graph_sha256=hashlib.sha256(graph.encode()).hexdigest(),hosono_2023_fig2c=H23[h],ghosh_sheet_row=i,ghosh_set1=vals[0],ghosh_set2=vals[1],ghosh_set3=vals[2],ghosh_mean=mean,ghosh_Avg=avg,ghosh_table_S2=GS2[g],hosono_preprint_archive_log10=r['PAMPA'],wang_archive_log10=w.get('PAMPA','')))
    comparisons={}
    for a,b in itertools.combinations(values,2):comparisons[a+' vs '+b]=compare(values[a],values[b])
    compare_HG=compare(H23,values['Ghosh_workbook_means'])
    winner,=compare_HG['leader_a']
    others=sorted(set(H23)-{PARENT,winner})
    def lead(x):return x[winner]>max(x[k] for k in others)
    sets=[{k:r[i] for k,r in repeats.items()} for i in range(3)]
    leave_one_out=[{k:statistics.mean(r[:i]+r[i+1:]) for k,r in repeats.items()} for i in range(3)]
    sites=sorted(set(H23)-{PARENT})
    mixed=[dict(zip(sites,vs)) for vs in itertools.product(*(repeats[k] for k in sites))]
    result=dict(rdkit=rdBase.rdkitVersion,source_urls_and_sha256=PINS,backbones=1,
                interpretation='descriptive label stability on reused graphs only',mismatched_Avg=sorted(avg_diff),
                primary=compare_HG,ghosh_sensitivity=dict(leader=winner,matched_column_wins=sum(map(lead,sets)),matched_column_count=len(sets),leave_one_column_out_wins=sum(map(lead,leave_one_out)),leave_one_column_out_count=len(leave_one_out),mixed_wins=sum(map(lead,mixed)),mixed_combinations=len(mixed)),all_comparisons=comparisons)
    args.out.mkdir(parents=True,exist_ok=True)
    with (args.out/'paired_measurements.tsv').open('w') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n')
        writer.writeheader();writer.writerows(sorted(rows,key=lambda x:x['hosono']))
    (args.out/'stability.json').write_text(json.dumps(result,indent=2)+'\n')
    print(result['primary'],result['ghosh_sensitivity'],comparisons['Ghosh_workbook_means vs Wang_archive_log10'])
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--inputs',type=Path,default=Path('inputs'));p.add_argument('--out',type=Path,default=Path('results'));p.add_argument('--download',action='store_true')
    run(p.parse_args())
