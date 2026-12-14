"""Can an improved decision from one readout be reused on another? Retrospective only."""
import argparse
from itertools import combinations, permutations
import json
from urllib.request import urlopen
import pandas as pd
import budget_joint as bj
from direct_guarantee import protected
import multicentre_lock as L
from rdkit import Chem
from formula_cooper import URL, PDF, SWE
from threadpoolctl import threadpool_limits
import fitz, numpy as np
from scipy.spatial.distance import cdist
from pathlib import Path
from hashlib import sha256


def tables(raw):
    """Recognize four mantissa digits and the exponent from the pinned S4 figure.
    Use S3 in this same supplement as a font reference, excluding the tested glyph.
    Pixels are read at their original resolution. No screenshot or raw table is saved.
    """
    with fitz.open(stream=raw,filetype='pdf') as doc:
        tokens=doc[47].get_text().split()
        start=tokens.index('Theophylline')
        names=tokens[start:start+74*17:17]
        assert names[3:25]==['1']+['1'+chr(i+97) for i in range(21)]
        assert names[32:51]==['3']+['3'+chr(i+97) for i in range(18)]
        cells=np.array([[float(k) if k!='-' else np.nan for k in tokens[j+1:j+15]]
                        for j in range(start,start+74*17,17)])
        ID,=doc[48].get_images()
        pix=fitz.Pixmap(doc,ID[0])
        pixels=np.frombuffer(pix.samples,dtype=np.uint8).reshape(pix.height,pix.width,pix.n)
        assert pixels.shape==(1218,2434,3)
    anchors=[131,206,281,356,431,505,579,654,729,804,879,954,1029,1102,1176]
    digs=[]; vals=[]; keys=[]
    for i in [*range(3,25),*range(32,51)]:
        for j in range(14):
            x=anchors[j]+2
            y=32+16*i+5
            im=pixels[y:y+8,x:anchors[j+1]-1,1].astype(float)
            diff=im[0,0]-im
            ink=diff/max(1,diff.max())
            if ink.sum()<10:
                assert np.isnan(cells[i,j])
                continue
            dig0=np.argmax(ink.max(axis=0)>.4)
            n=dig0
            digs.extend([ink[:,n+h:n+h+6].ravel() for h in [0,9,15,21,42]])
            z=f'{cells[i,j]:.3e}'
            vals.extend(z[0]+z[2:5]+z[-1] if z!='nan' else 'xxxxx')
            keys.append((i,j))
    digs=np.stack(digs)
    vals=np.array(vals)
    D=cdist(digs,digs)
    np.fill_diagonal(D,np.inf)
    nearest=np.stack([D[:,vals==str(k)].min(axis=1) for k in range(10)],axis=1)
    p=nearest.argmin(axis=1)
    raw=np.full_like(cells,np.nan)
    for ii,(i,j) in enumerate(keys):
        s=''.join(map(str,p[ii*5:ii*5+5]))
        v=float(s[0]+'.'+s[1:4]+'e-'+s[-1])
        raw[i,j]=v
    # Visually checked at the original source. S3 has no exponent -05 for training.
    # Restrict the only manual exponent correction to the unique flagged glyph.
    flag=np.where(nearest.min(axis=1)>1.)[0]
    assert [(names[keys[j//5][0]],keys[j//5][1]+1,j%5) for j in flag]==[('3',8,4)]
    assert np.isclose(raw[names.index('3'),7],2.904e-6,atol=0,rtol=1.e-12)
    raw[names.index('3'),7] *= 10
    chosen=[*range(3,25),*range(32,51)]
    old=cells[chosen,:]; new=raw[chosen,:]
    mask=np.isfinite(old)
    assert np.isfinite(new[mask]).all()
    delta=np.abs(new[mask]-old[mask])/10**(np.floor(np.log10(old[mask]))-3)
    assert delta.max()<.500001
    # Selected mean/SD pairs printed on S4 were transcribed separately to verify OCR.
    # Only a digest of the 41 pairs is distributed. Use 10^-6 cm/s and two decimals.
    means=np.nanmean(new,axis=1)*1.e6
    sds=np.nanstd(new,axis=1,ddof=1)*1.e6
    # S4 prints 1.96 for 3j. Its two displayed wells average to 1.955.
    means[chosen.index(names.index('3j'))]=np.round(means[chosen.index(names.index('3j'))]+1.e-10,2)
    check=' '.join('%.2f %.2f'%(m,s) for m,s in zip(means,sds))
    # Compound 3 has SD 11.0961 from rounded cells, printed 11.09.
    # Perturbing its least precise cell within rounding permits the printed SD.
    i3=chosen.index(names.index('3'))
    assert 11.095<sds[i3]<11.097
    trial=new[i3].copy()
    trial[7]-=4.99e-9
    assert round(float(np.nanstd(trial,ddof=1)*1.e6),2)==11.09
    assert round(float(np.nanmean(trial)*1.e6),2)==6.43
    assert check.count('6.43 11.10')==1
    shown=check.replace('6.43 11.10','6.43 11.09')
    assert sha256(shown.encode()).hexdigest()=='8098958fda8b1b6a638ee7d63a8f88d29e0c08305f27d3d3b95e76af5c4079e4'
    stats=dict(retained=int(mask.sum()),unfiltered=int(np.isfinite(new).sum()),
               source_rows=len(chosen),max_S3_S4_rounding_in_last_digit=float(delta.max()),
               S4_displayed_digest=sha256(shown.encode()).hexdigest(),
               manual_exponent_corrections=1,rounding_sensitive_SD='3',
               SD_from_rounded_cells=float(sds[i3]))
    return names,dict(S4=raw.reshape(74,7,2),S3=cells.reshape(74,7,2)),stats

RADS=(0.,.01,.05,.1,.2)

def pinned(path,expected):
    assert sha256(path.read_bytes().replace(b'\r\n',b'\n')).hexdigest()==expected
    return path

def methyl(root):
    value=root/'results/value'
    match=pinned(value/'external/results/paired_measurements.tsv',
                 'd56042a608d32c0532d4e6e37e88f89590ac3510e343f7737603b76891a36a27')
    read=pd.read_csv(match,sep='\t').set_index('hosono')
    inv=pd.read_csv(pinned(root/'results/multicentre/lock/inventory.csv',
                 'e5ec264dbb78ddf0795bd9059357a2bab0470b79bc4af3dbf773671d2c9d169c'))
    inv=inv.query('source=="2020_Hosono" and parent_name=="CP1"').set_index('name')
    ids=['MP%d'%i for i in range(1,6)]
    assert sorted(inv.index)==ids
    # Get the same stereospecified parent only. No Wang outcomes enter the score.
    pp=pd.read_csv(pinned(root/'results/pairs/edits.csv',
              'c0b6183aef1a646bb5dd8eb80d1f1211b15176b7f58ef2271703aa2f68c51a24'),
              usecols=['source','parent_id','parent_smiles'])
    parent,=pp.loc[pp.parent_id.eq('mol_'+read.at['CP1','graph_sha256'][:18]),'parent_smiles'].unique()
    assert sha256(parent.encode()).hexdigest()==read.at['CP1','graph_sha256']
    # Verify the five anchors by recovering the known graphs.
    q=inv.loc[ids].assign(parent_smiles=parent)
    variants=[]
    for label,r in q.iterrows():
        m=Chem.RWMol(Chem.MolFromSmiles(parent))
        k=m.AddAtom(Chem.Atom(6))
        m.AddBond(int(r.parent_n_idx),k,Chem.BondType.SINGLE)
        Chem.SanitizeMol(m)
        assert sha256(Chem.MolToSmiles(m).encode()).hexdigest()==read.at[label,'graph_sha256']
        variants.append(Chem.MolToSmiles(m))
    overlaps=L.separation(L.bank_data(),q.assign(variant_smiles=variants))
    assert not any(overlaps.values())
    coefs=json.loads(pinned(value/'prior/check.json',
            'd772a2fdfd5ebe7aed6e447f6122de7e17cc74288b2e9ba792b4f4c1e80c6982').read_text())
    assert coefs['primal_fit']=='kernel_counts'
    coeff=np.array(coefs['weights_distance_1_2_3'])
    nh=np.array([L.state(r)[1][::-1] for r in q.itertuples()])
    mu=nh@coeff
    f=read.loc[ids]
    arr=f[['ghosh_set1','ghosh_set2','ghosh_set3']].values
    np.testing.assert_allclose(arr.mean(axis=1),f.ghosh_mean,rtol=0,atol=1.e-12)
    hg={'Hosono':np.log10(f.hosono_2023_fig2c.to_numpy())-6,
        'Ghosh':np.log10(arr.mean(axis=1))-6}
    wang=f.wang_archive_log10.to_numpy()
    common=np.where(np.isfinite(wang))[0]
    assert list(common)==[0,2,3]
    scenarios=[('methyl_5',np.arange(5),hg),
               ('methyl_3',common,dict(**hg,Wang=wang)),
               ('Ghosh_set',np.arange(5),{'set%d'%(j+1):np.log10(arr[:,j])-6 for j in range(3)})]
    rows=[]
    for case,ix,values in scenarios:
        for a,b in permutations(values,2):
            rows.extend(evaluate(case,'CP1','reported',a,b,values[a][ix],values[b][ix],mu[ix],'NH'))
    return rows,dict(labels=ids,counts=nh.tolist(),scores=mu.tolist(),training_overlap=overlaps)

def evaluate(case,menu,table,a,b,x,y,scores=None,model=None):
    n=len(x)
    assert np.isfinite([x,y]).all()
    priors={'uniform':np.ones(n)/n}
    if scores is not None:priors[model]=bj.probs(scores)
    for name,p in priors.items():
        for k in range(2,n+1):
            for S in combinations(range(n),k):
                i=np.array(S)
                read=np.full(n,np.nan)
                read[i]=x[i]
                # Discrepancy allowing an unknown additive shift in log units.
                radius=np.ptp(y[i]-x[i])/2.
                for e in RADS:
                    q,lo=protected(p,read,e)
                    unread=np.isnan(read)
                    assert (p[unread]==q[unread]).all()
                    g=(q-p)@x
                    transfer=(q-p)@y
                    assert g+1.e-12>=lo>=0
                    covered=radius<=e+1.e-12
                    assert (not covered) or transfer>=lo-5.e-12
                    # A second, independent computation of the new distribution.
                    qq=p.copy()
                    j=i[x[i].argmax()]
                    for h in i:
                        if x[h]+e<x[j]-e:
                            qq[j]+=p[h]; qq[h]=0.
                    assert np.abs(qq-q).max()<1.e-12
                    yield dict(case=case,menu=menu,table=table,read=a,test=b,k=k,n=n,prior=name,
                               r=e,decision_gain=g,repeat_gain=transfer,
                               prior_regret=(y.max()-y)@p,repeat_regret=(y.max()-y)@q,
                               conditional_bound=lo,shift_radius=radius,covered=int(covered),
                               negative=int(transfer< -1.e-12),positive=int(transfer>1.e-12),
                               zero=int(abs(transfer)<=1.e-12),changed=int(g>1.e-12))

def assays(w):
    finite=np.isfinite(w)
    ids=np.where(finite.any(axis=2).all(axis=0))[0]
    return {str(j+1):np.log10(np.nanmean(w[:,j,:],axis=1)) for j in ids}

def between(case,menu,t,w,mu=None):
    data=assays(w)
    for a,b in permutations(data,2):
        yield from evaluate(case,menu,t,a,b,data[a],data[b],mu,'kernel')

def compare_filter(names,tabs):
    """Independent binary sign calculation and filter-only control at zero radius."""
    lookup={}
    uncertainty={}
    for t,tab in dict(**tabs,mask_only=np.where(np.isnan(tabs['S3']),np.nan,tabs['S4'])).items():
        records={}
        unresolved=0
        for series,idx in [('1',range(3,25)),('3',range(32,51))]:
            for i,j in combinations(idx,2):
                eligible=[a for a in range(7) if np.isfinite(tab[i,a]).any() and np.isfinite(tab[j,a]).any()]
                for a,b in combinations(eligible,2):
                    def gap(run):
                        return np.nanmean(tab[i,run])-np.nanmean(tab[j,run])
                    assert gap(a)*gap(b)!=0
                    if t=='S4':
                        # S4 prints four significant digits per finite reading.
                        bound=lambda w: np.nanmean(0.5*10**(np.floor(np.log10(w))-3))
                        for run in (a,b):
                            if abs(gap(run))<=bound(tab[i,run])+bound(tab[j,run]):
                                unresolved+=1
                    rec=(series,names[i],names[j],a+1,b+1)
                    records[rec]=int(gap(a)*gap(b)<0)
        lookup[t]=records
        uncertainty[t]=unresolved
    assert uncertainty['S4']==0
    assert lookup['mask_only']==lookup['S3']
    assert set(lookup['S3']).issubset(lookup['S4'])
    counts=[]; influence=[]
    for series in ['1','3','both']:
        entries=[k for k in lookup['S3'] if k[0]==series or series=='both']
        def summary(keys):
            return dict(series=series,pairs=len(set(k[1:3] for k in keys)),
                  run_pairs=len(set(k[3:] for k in keys)),comparisons=len(keys),
                  S4_only=sum(lookup['S4'][k] and not lookup['S3'][k] for k in keys),
                  S3_only=sum(lookup['S3'][k] and not lookup['S4'][k] for k in keys),
                  stable_on_both=sum(not lookup['S3'][k] and not lookup['S4'][k] for k in keys),
                  reversal_on_both=sum(lookup['S3'][k] and lookup['S4'][k] for k in keys),
                  unfiltered=sum(lookup['S4'][k] for k in keys),filtered=sum(lookup['S3'][k] for k in keys))
        counts.append(summary(entries))
        if series=='both':
            for role,rng in [('assay',slice(3,5)),('compound',slice(1,3))]:
                for q in sorted(set(val for k in entries for val in k[rng])):
                    z=summary([k for k in entries if q not in k[rng]])
                    influence.append(dict(omit_type=role,omit=q,**z))
    return pd.DataFrame(counts),pd.DataFrame(influence)


def cooper(root,args):
    x=root/'results/value/formula/frozen/manifest.csv'
    q=pd.read_csv(pinned(x,'6a211b13cbd47992eefec46922d30e489fc441a0e86c645bee6ea073ecf87964'))
    q=q[q.source=='2026_Cooper']
    assert sha256(args.swe.read_bytes()).hexdigest()==SWE
    z=pd.read_csv(args.swe,dtype=str,usecols=['ID','Source','Original_ID'])
    z=z[z.Source=='10.1021/jacs.6c01490']
    z=q.merge(z.assign(pair_id='p_'+z.ID),on='pair_id',validate='1:1')
    assert len(z)==z.Original_ID.nunique()==12
    if args.pdf.is_file():raw=args.pdf.read_bytes()
    elif args.download:
        with urlopen(URL,timeout=120) as response:raw=response.read()
    else:raise FileNotFoundError('Supply the Cooper SI or specify --download')
    assert sha256(raw).hexdigest()==PDF
    names,tabs,stats=tables(raw)
    rows=[]
    for t,tab in tabs.items():
        selected=tab[[names.index(label) for label in z.Original_ID]]
        stats[t+'_formula_wells']=int(np.isfinite(selected).sum())
        runs=[]
        for group,g in z.groupby('group_id'):
            w=tab[[names.index(label) for label in g.Original_ID]]
            mu=g.kernel.to_numpy()
            rows.extend(between('formula_runs',group,t,w,mu))
            runs.append(len(assays(w)))
            for j in np.where(np.isfinite(w).all(axis=(0,2)))[0]:
                for a,b in permutations([0,1],2):
                    rows.extend(evaluate('formula_wells',group,t,f'{j+1}.{a+1}',f'{j+1}.{b+1}',
                                         np.log10(w[:,j,a]),np.log10(w[:,j,b]),mu,'kernel'))
            for i,j in combinations(range(len(w)),2):
                rows.extend(between('formula_pairs',group+f'_{i}_{j}',t,w[[i,j]],mu[[i,j]]))
        stats[t+'_formula_shared_runs']=runs
        for series,idx in [('1',range(3,25)),('3',range(32,51))]:
            for i,j in combinations(idx,2):
                rows.extend(between('series_'+series,names[i]+'_'+names[j],t,tab[[i,j]]))
    assert stats['S3_formula_wells']==34
    return rows,stats,compare_filter(names,tabs)

def run(args):
    a,m=methyl(args.root)
    b,c,(counts,influence)=cooper(args.root,args)
    d=pd.DataFrame(a+b)
    assert abs(d.prior_regret-d.repeat_regret-d.repeat_gain).max()<1.e-12
    assert (d.negative+d.positive+d.zero==1).all()
    assert d[d.covered==1].negative.sum()==0
    stats=dict(NH=m,Cooper=c,comparisons=len(d),nonnegative_if_covered=True)
    args.out.mkdir(parents=True,exist_ok=True)
    def write(name,df):
        df.to_csv(args.out/(name+'.csv'),index=False,float_format='%.12g',lineterminator='\n')
    def summary(frame,keys):
        return frame.groupby(keys,as_index=False).agg(menus=('menu','nunique'),decisions=('menu','size'),
               prior_regret=('prior_regret','mean'),repeat_regret=('repeat_regret','mean'),
               decision_gain=('decision_gain','mean'),repeat_gain=('repeat_gain','mean'),
               conditional_bound=('conditional_bound','mean'),positive=('positive','sum'),
               zero=('zero','sum'),negative=('negative','sum'),changed=('changed','sum'),
               covered=('covered','sum'),median_shift_radius=('shift_radius','median'))
    keys=['case','table','n','prior','k','r']
    write('summary',summary(d,keys))
    write('directions',summary(d[~d['case'].str.startswith('series_')],keys+['menu','read','test']))
    # Use the same ordered comparisons on both Cooper tables.
    idx=['case','menu','read','test','k','n','prior','r']
    pairs=d[d.table.isin(['S3','S4'])].copy()
    both=pairs.groupby(idx).table.transform('nunique')==2
    common=pairs[both]
    # Present cases either way, even if no pairs remain for a given method.
    write('matched',summary(common,keys))
    for row in counts.itertuples():
        z=common[common['case'].str.startswith('series_') & common.r.eq(0)]
        if row.series!='both':z=z[z['case'].eq('series_'+row.series)]
        assert len(z)==4*row.comparisons
        assert z[z.table=='S3'].negative.sum()==2*row.filtered
        assert z[z.table=='S4'].negative.sum()==2*row.unfiltered
    write('filter_reversals',counts)
    write('filter_omissions',influence)
    stats['same_reversals_using_S3_mask_with_S4_precision']=True
    stats['S4_unresolved_orderings_at_printed_precision']=0
    # Fixed common sample. A direction carries the same weight as every other direction.
    binary=common[common['case'].str.startswith('series_')].copy()
    binary['case']='both_series'
    pooled=summary(binary,keys)
    assert pooled.decisions.eq(142).all()
    write('matched_pool',pooled)
    # Alternative equal weighting by binary contrast instead of ordered runs.
    data=d[d['case'].str.startswith('series_')]
    pc=data.groupby(keys+['menu'],as_index=False).agg(
         decision_gain=('decision_gain','mean'),repeat_gain=('repeat_gain','mean'),
         fraction_harm=('negative','mean'),fraction_help=('positive','mean'))
    tw=pc.groupby(keys,as_index=False).agg(unique_pairs=('menu','size'),
         decision_gain=('decision_gain','mean'),repeat_gain=('repeat_gain','mean'),
         fraction_harm=('fraction_harm','mean'),fraction_help=('fraction_help','mean'))
    write('series_weighting',tw)
    (args.out/'checks.json').write_text(json.dumps(stats,indent=2,sort_keys=True)+'\n')
    print(json.dumps(stats))

if __name__=='__main__':
    if not __debug__: raise RuntimeError('Keep assertions enabled')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--root',type=Path,default=Path(__file__).resolve().parents[1])
    p.add_argument('--pdf',type=Path)
    p.add_argument('--swe',type=Path)
    p.add_argument('--download',action='store_true')
    p.add_argument('--out',type=Path,required=True)
    args=p.parse_args()
    if args.swe is None:args.swe=args.root/'cache/swePAMPA.csv'
    if args.pdf is None:args.pdf=args.root/'cache/ja6c01490_si_001.pdf'
    with threadpool_limits(1):
        run(args)
