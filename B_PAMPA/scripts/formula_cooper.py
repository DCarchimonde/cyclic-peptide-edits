"""Resolve the missing SWE unit against Cooper et al. Table S2 and Figure S12."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from urllib.request import urlopen
import json
import math
import re
import fitz
import pandas as pd
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
URL='https://api.figshare.com/v2/file/download/63775486'
PDF='bf6a499da85b250bf95b66a1ef2b0a99c327597ec2719f59d61f099f1bbd5bc6'
SWE='349f1bccff2b00f0534d54ddbdcaa4239c54b2224192366c62cf708258be69dc'


def variation(table,matched,z):
    """Check filtered wells and compare rankings only within shared experiments."""
    assert 'Table S3.' in table
    raw=table.split()
    sd={label:float(s) for label,_,s in matched}
    wells={}
    errmean=[];errsd=[];cv=[];ranges=[]
    for r in z.itertuples():
        label=r.Original_ID
        pos=raw.index(label)
        # Original table order is seven experiments, with two columns each.
        values=[float(v)*1.e6 if v!='-' else np.nan for v in raw[pos+1:pos+15]]
        W=np.array(values).reshape(7,2)
        valid=W[np.isfinite(W)]
        assert len(valid)>=2 and min(valid)>0.
        assert float(raw[pos+15])==float(r.Value)
        errmean.append(abs(np.mean(valid)-float(r.Value)))
        errsd.append(abs(np.std(valid,ddof=1)-sd[label]))
        cv.append(np.std(valid,ddof=1)/np.mean(valid))
        ranges.append(np.ptp(np.log10(valid)))
        wells[label]=W
    assert max(errmean)<.005 and max(errsd)<.0005
    counts=[int(np.isfinite(v).sum()) for v in wells.values()]
    runs=[int(np.isfinite(v).any(axis=1).sum()) for v in wells.values()]
    records=[]
    for group,x in z.groupby('group_id'):
        W=np.stack([wells[t] for t in x.Original_ID])
        consensus=np.argmax(x.Value.astype(float).values)
        matched_runs=np.isfinite(W).any(axis=2).all(axis=0)
        common=np.nanmean(W[:,matched_runs,:],axis=2)
        matched_wells=np.isfinite(W).all(axis=0)
        well_wins=W[:,matched_wells].argmax(axis=0)
        # Ignore cross-experiment identity of well numbers in the primary check.
        assert common.shape[1]>=1 and len(well_wins)>=1
        records.append(dict(group_id=group,n=len(x),shared_experiments=int(matched_runs.sum()),
            shared_winner_matches=int((common.argmax(axis=0)==consensus).sum()),
            shared_well_columns=int(matched_wells.sum()),
            well_winner_matches=int((well_wins==consensus).sum()),
            prior_matches_summary=bool(np.argmax(x.kernel.values)==consensus)))
    return dict(filtered_table='Table S3, page 48',options=len(z),
        n_valid_wells=sum(counts),valid_well_range=[min(counts),max(counts)],
        available_experiment_range=[min(runs),max(runs)],
        one_experiment_only=runs.count(1),max_abs_mean_rounding=float(max(errmean)),
        max_abs_sd_rounding=float(max(errsd)),median_filtered_well_cv=float(np.median(cv)),
        min_filtered_well_cv=float(min(cv)),max_filtered_well_cv=float(max(cv)),
        well_log_ranges_above_010=sum(bool(t>.10) for t in ranges),
        well_log_ranges_above_002=sum(bool(t>.02) for t in ranges),
        menus=records)


def run(a):
    if a.pdf.is_file():raw=a.pdf.read_bytes()
    elif a.download:
        with urlopen(URL,timeout=120) as f:raw=f.read()
    else:raise FileNotFoundError('Supply the supplement or add --download')
    assert sha256(raw).hexdigest()==PDF and sha256(a.swe.read_bytes()).hexdigest()==SWE
    with fitz.open(stream=raw,filetype='pdf') as doc:
        p,q,r,table=[doc[i].get_text() for i in (44,45,46,47)]
    assert 'Table S2.' in p and 'Figure S12.' in r
    assert 'Permeability Rate (Pe, x 10-6 cm/s)' in ' '.join(r.split())
    body=p.split('Table S2.')[-1]+'\n'+q
    matched=re.findall(r'(?m)^([13][a-z]?)\s*\n([0-9]+\.[0-9]+)\s*\n([0-9]+\.[0-9]+)',body)
    measurements={code:float(mean) for code,mean,_ in matched}
    assert len(measurements)==len(matched)
    req=pd.read_csv(a.manifest).query('source=="2026_Cooper"')
    x=pd.read_csv(a.swe,dtype=str,keep_default_na=False)
    x=x[x.Source=='10.1021/jacs.6c01490'].copy()
    x=x.assign(pair_id='p_'+x.ID)
    z=req.merge(x,on='pair_id',validate='1:1')
    assert len(z)==len(req)==z.Original_ID.nunique()==12
    assert z.Unit.eq('').all() and z.Source.eq('10.1021/jacs.6c01490').all()
    err=max(abs(float(row.Value)-measurements[row.Original_ID]) for row in z.itertuples())
    logerr=max(abs(float(row.Standardized_Value)-math.log10(measurements[row.Original_ID]*1.e-6))
               for row in z.itertuples())
    assert err==0 and logerr<5.e-10
    evidence=dict(supplement='10.1021/jacs.6c01490.s001',url=URL,sha256=PDF,
                  means='Table S2, pages 45 and 46',scale='Figure S12, page 47',
                  raw_unit='10^-6 cm/s',archive_unit_blank=True,verified_records=len(z),
                  max_mean_error=err,max_log_error=logerr,variability=variation(table,matched,z))
    a.out.write_text(json.dumps(evidence,indent=2)+'\n')
    print(evidence)


if __name__=='__main__':
    p=ArgumentParser()
    p.add_argument('--pdf',type=Path,default=ROOT/'cache/ja6c01490_si_001.pdf')
    p.add_argument('--swe',type=Path,default=ROOT/'cache/swePAMPA.csv')
    p.add_argument('--manifest',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--download',action='store_true')
    if not __debug__:raise RuntimeError('Enable assertions')
    run(p.parse_args())
