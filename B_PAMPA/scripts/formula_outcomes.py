"""Extract and verify units after the formula plans have been fixed, for local use."""
import argparse
import json
import numpy as np
import pandas as pd
from pathlib import Path
from rdkit import Chem
from formula_decision import digest,SHA
from external_menus import point
from pair_chemistry import ROOT,canonical,eligible
from public_source_recheck import FILES

def checked(s):
    m=Chem.MolFromSmiles(s)
    assert not eligible(m)
    return canonical(m)

def read(metadata,lite,swe,store,audit):
    assert digest(metadata)==SHA
    x=pd.read_csv(metadata)
    from hashlib import sha256
    for file,key in [(lite,'litefold.jsonl'),(swe,'swe.csv')]:
        assert sha256(file.read_bytes()).hexdigest()==FILES[key][1]
    required=set(x.pair_id)
    rows={}
    with lite.open() as handle:
        for line in handle:
            r=json.loads(line)['row']
            name='p_'+str(r['ID'])
            if name not in required:continue
            assert name not in rows and point(r)=='point'
            assert not r['Detection_Limit_1'] and not r['Detection_Limit_2']
            rows[name]=(r['Source'],float(r['PAMPA']),checked(r['SMILES']))
    assert len(rows)==22
    table=pd.read_csv(swe,dtype=str,keep_default_na=False)
    matches={'10.1021/jacs.6c01490':('2026_Cooper','Peff',''),
             '10.1021/acs.jmedchem.3c02206':('2024_Hekking','Peff','10^-6 cm/s'),
             'WO2025085756A1':('2025_Luesch','Papp','10^-6 cm/s')}
    precision={}
    for q in table.itertuples():
        name='p_'+q.ID
        if name not in required:continue
        source,endpoint,unit=matches[q.Source]
        assert q.Assay=='PAMPA' and q.Unit==unit and q.Endpoint==endpoint
        assert q.Standardized_Endpoint=='Log '+endpoint and float(q.Value)==float(q.No_symbol_Value)>0.
        score=float(q.Standardized_Value)
        difference=abs((np.log10(float(q.Value))-6)-score)
        assert difference<1.e-8
        precision[source]=max(float(difference),precision.get(source,0.))
        assert name not in rows
        rows[name]=(source,score,checked(q.SMILES))
    assert set(rows)==required
    for r in x.itertuples():
        src,value,graph=rows[r.pair_id]
        assert r.source==src and r.variant_smiles==graph and -10<value<-4
    output=x[['pair_id']].assign(y=[rows[k][1] for k in x.pair_id])
    output.to_csv(store,index=False,float_format='%.12g')
    summary=dict(checked_ids_and_structures=len(rows),n_mirror=22,n_swe=18,
                 max_abs_log10_micro_identity=precision,missing_raw_unit='2026_Cooper',
                 endpoints_sha256=digest(store),structural_sha256=SHA)
    audit.write_text(json.dumps(summary,indent=2)+'\n')
    print(summary)

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--metadata',type=Path,required=True)
    parser.add_argument('--outcomes',type=Path,required=True)
    parser.add_argument('--audit',type=Path,required=True)
    parser.add_argument('--lite',type=Path,default=ROOT/'data/raw/litefold_pampa.jsonl')
    parser.add_argument('--swe',type=Path,default=ROOT/'cache/swePAMPA.csv')
    args=parser.parse_args()
    if not __debug__:raise RuntimeError('Enable assertions')
    read(args.metadata,args.lite,args.swe,args.outcomes,args.audit)
