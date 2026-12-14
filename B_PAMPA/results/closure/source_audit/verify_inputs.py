"""Crosscheck the local dispersion transcription against the pinned project tables."""
from pathlib import Path
import hashlib
from argparse import ArgumentParser
from xml.etree import ElementTree as ET
import json
import pandas as pd
import numpy as np
from replay import X,Y,T,N,P
from uncertainty import U
def main(root):
    for line in (P/'upstream.sha256').read_text().splitlines():
        digest,filename=line.split('  ',1)
        assert hashlib.sha256((root/filename).read_bytes()).hexdigest()==digest,filename
    obs=pd.read_csv(root/'results/source_match/lexact_records.csv').set_index('record')
    barlow={str(d['record']):d for d in json.loads((root/'audits/external/barlow/barlow_check.json').read_text())['rows']}
    lee=pd.read_csv(root/'audits/external/leeroux/record_check.tsv',sep='\t').set_index('id')
    wang=pd.read_csv(root/'configs/wang2015_pampa.csv').set_index('record_id')
    table=ET.parse(root/'cache/PMC11348715.1.xml').find('.//table-wrap[@id="tab1"]')
    rows=[[''.join(c.itertext()).strip() for c in row] for row in table.iter('tr')]
    thorpe={r[0].split()[0]:[float(x.replace('−','-')) for x in r[5].split('±')] for r in rows[1:] if '±' in r[5]}
    n=0
    for (src,id_),row in U.iterrows():
        if src=='2015_Marelli':continue
        if src=='2023_LExact':
            r=obs.loc[int(id_)]
            check=[-r.source_minus_logPe,r.source_plusminus]
        elif src=='2018_Lee':
            r=lee.loc[int(id_)]
            check=[r.mean_or_value,r.SEM]
        elif src=='2015_Wang':
            r=wang.loc['CycPeptMPDB_record:'+id_]
            check=[r.pampa_log10_cm_s,r.reported_sem_log10]
        elif src=='2024_Thorpe':check=thorpe[id_]
        elif src=='2024_Ly':
            name=X.loc[(X.source==src)&(X.variant==id_),'name'].item()
            check=[-T.at[name,'S3_mean'],T.at[name,'S3_std']]
        elif src=='2020_Barlow':
            r=barlow[id_]
            check=[r['papp_micro_cm_s'],r['sem']]
        else:raise AssertionError(src)
        np.testing.assert_allclose([row.raw_center,row.raw_scale],check,atol=1.e-12,rtol=0)
        n+=1
    assert n==34
    print('Confirmed 34 dispersion rows. Four Marelli rows are manual transcriptions from the published table.')
if __name__=='__main__':
    p=ArgumentParser()
    p.add_argument('project',type=Path)
    main(p.parse_args().project)
