"""Recheck older B58/B66 and wider PubChem/ChEMBL terms and the Zhang archive.
Run with B_PAMPA/scripts on PYTHONPATH. Only structures and public identifiers
enter the analysis. Files in --cache are transient, reports are aggregate.
"""
import argparse
from collections import Counter, defaultdict
import csv
from functools import lru_cache
import gzip
import hashlib
import io
import json
from pathlib import Path
import re
import time
from urllib.parse import urlencode
from urllib.request import urlopen

from rdkit import Chem, rdBase

from external_files import _keys, _reference
from npmmp_screen import _ring_sites
from pair_chemistry import canonical, edits_for, eligible, write_csv

EBI = 'https://www.ebi.ac.uk/chembl/api/data/'
FTP = 'https://ftp.ncbi.nlm.nih.gov/pubchem/Bioassay/Extras/bioassays.tsv.gz'
ES = 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=pcassay&term=PAMPA&retmax=9999&retmode=json'
PUG = 'https://pubchem.ncbi.nlm.nih.gov/rest/pug/'
TERMS = ('PAMPA', 'artificial membrane', 'artificial-membrane', 'passive permeability',
         'parallel artificial', 'passive diffusion', 'artificial lipid',
         'artificial bilayer', 'artificial phospholipid')
PRIOR = re.compile('PAMPA|parallel artificial[ -]membrane', re.I)
TITLE = re.compile('PAMPA|artificial.?membrane|artificial lipid|passive permeability|parallel artificial', re.I)
RELATED = re.compile(r'passive|permea|PAM|parallel|artificial|diffus|logp\s*e|membrane|transport', re.I)
AF = 'assay_chembl_id,document_chembl_id,activity_id,molecule_chembl_id,canonical_smiles'
MF = 'assay_chembl_id,document_chembl_id,description'
YBASE = ('https://raw.githubusercontent.com/YUZhang-utu/Macro_permeability/'
         'e3ed43c624b95924f6b49d791aabeebfd8d323fb/data/')
ARCHIVES = {
    'swe.csv': ('https://swemacrocycledb.com/download_file_pampa/',
                '349f1bccff2b00f0534d54ddbdcaa4239c54b2224192366c62cf708258be69dc'),
    'PAMPA_data.csv': (YBASE+'PAMPA_data.csv',
                       '1bf8c86497458189fdf08707110dde1994d7afa6ad6d71579eff4ff85bf2c335'),
    'external_dataset.csv': (YBASE+'external_dataset.csv',
                             '732668dcdbbaba04020c415a3b8abe7fb8c400b24c1bc9d66b0244553c578268')
}


def check(ok, why):
    if not ok:
        raise ValueError(why)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def digest(rows):
    body = json.dumps(sorted(rows), sort_keys=True, separators=(',', ':'))
    return sha(body.encode())


def get(url, path=None):
    if path and path.is_file():
        return path.read_bytes()
    for attempt in range(4):
        try:
            with urlopen(url, timeout=90) as response:
                raw = response.read()
            break
        except OSError:
            if attempt == 3:
                raise
            time.sleep(2**attempt)
    if path:
        tmp = path.with_suffix('.tmp')
        tmp.write_bytes(raw)
        tmp.replace(path)
    time.sleep(.4)
    return raw


def pages(cache, resource, name, fields, **kwargs):
    start = 0
    total = None
    while True:
        key = resource+'_'+name.replace(' ', '_')+'_'+str(start)+'.json'
        args = urlencode(dict(**kwargs, only=fields, limit=500, offset=start))
        result = json.loads(get(EBI+resource+'.json?'+args, cache/key))
        rows = result[{'assay':'assays', 'activity':'activities'}[resource]]
        meta = result['page_meta']
        check(meta['offset'] == start and total in (None, meta['total_count']), 'EBI page changed')
        total = meta['total_count']
        check(all(set(r)==set(fields.split(',')) for r in rows), 'Projection mismatch')
        yield from rows
        start += len(rows)
        if start == total:
            return
        check(rows and start < total, 'Truncated EBI page')


def discover(cache, report):
    ftp = get(FTP, cache/'bioassays.tsv.gz')
    e = json.loads(get(ES, cache/'pc_ids.json'))['esearchresult']
    wanted = set(e['idlist'])
    check(len(wanted) == int(e['count']), 'ESearch truncated')
    rows = csv.reader(io.TextIOWrapper(gzip.GzipFile(fileobj=io.BytesIO(ftp)), encoding='utf8'),
                      delimiter='\t', quoting=csv.QUOTE_NONE)
    h = next(rows)
    check([h[i] for i in (0,1,4,5,19)] ==
          ['AID','BioAssay Name','Source Name','Source ID','Number of Tested CIDs'], 'PubChem schema')
    selected, other, pc, names = set(), set(), {}, {}
    found = set()
    title_count = 0
    related_count = 0
    nonchem = Counter()
    for row in rows:
        aid, title, src, key = (row[i] for i in (0,1,4,5))
        hit = bool(TITLE.search(title))
        if aid in wanted:
            found.add(aid)
        elif not hit:
            continue
        title_count += hit
        related_count += not hit
        if src == 'ChEMBL':
            if hit:
                selected.add(key)
            elif RELATED.search(title):
                other.add(key)
            names[key] = title
        elif int(row[19] or 0) > 0 and (hit or RELATED.search(title)):
            pc[aid] = int(row[19])
        else:
            nonchem[src] += 1
    check(found == wanted, 'Missing AIDs in FTP index')
    assays = {}
    for t in TERMS:
        for x in pages(cache,'assay',t,MF,description__icontains=t):
            k = x['assay_chembl_id']
            check(x == assays.setdefault(k, x), 'ChEMBL assay changed')
            names[k] = x['description']
    check(selected <= set(assays), 'PubChem has new ChEMBL aliases')
    core = {k for k in selected if PRIOR.search(names[k])}
    check(core == {k for k in assays if PRIOR.search(names[k])}, 'ChEMBL prior terms changed')
    groups = {'prior_terms':core, 'broader_title':selected-core,
              'ebi_extra':set(assays)-selected, 'pubchem_related':other-set(assays)}
    report['discovery'] = dict(ftp_url=FTP,ftp_sha256=sha(ftp),esearch_url=ES,
        esearch_ids=len(wanted),esearch_ids_sha256=digest(wanted),title_hits=title_count,
        additional_esearch_ids=related_count,additional_non_chembl_skipped=dict(nonchem),
        chembl_terms=TERMS,chembl_groups={k:len(v) for k,v in groups.items()})
    return groups, pc, names


def load_ebi(cache, groups):
    seen = set()
    for group, ids in groups.items():
        keys = sorted(ids)
        for i in range(0, len(keys), 45):
            sub = keys[i:i+45]
            check(all(re.fullmatch(r'CHEMBL\d+', x) for x in sub), 'Bad ChEMBL ID')
            arg = ','.join(sub)
            name = 'batch'+sha(arg.encode())[:16]
            batch = defaultdict(list)
            for r in pages(cache,'activity',name,AF,assay_chembl_id__in=arg):
                a, d, n = (r[k] for k in ('assay_chembl_id','document_chembl_id','activity_id'))
                check(a in sub and n and n not in seen, 'Repeated activity or unexpected assay')
                seen.add(n)
                batch[a].append((n,d,r['molecule_chembl_id'],r['canonical_smiles']))
            check(set(batch)==set(sub), 'Missing ChEMBL activity rows')
            for k in sub:
                check(len({x[1] for x in batch[k]})==1, 'Assay source ambiguity')
                yield group, k, batch[k]


def load_pc(cache, pc):
    for aid,n in sorted(pc.items(), key=lambda it:int(it[0])):
        check(aid.isdigit(), 'AID')
        path = cache/f'pc_{aid}_cid.txt'
        ids = get(PUG+f'assay/aid/{aid}/cids/TXT',path).decode().strip().splitlines()
        check(len(ids)==len(set(ids))==n and all(x.isdigit() for x in ids), 'PubChem CID count')
        result = []
        for i in range(0,len(ids),195):
            arg = ','.join(ids[i:i+195])
            raw = get(PUG+'compound/cid/'+arg+'/property/SMILES/CSV',cache/f'pc_{aid}_{i}.csv')
            rows = list(csv.DictReader(io.StringIO(raw.decode())))
            check(len(rows)==len(ids[i:i+195]) and {r['CID'] for r in rows}==set(ids[i:i+195])
                  and all(set(r)=={'CID','SMILES'} for r in rows), 'PubChem SMILES projection')
            result.extend((r['CID'],'',r['CID'],r['SMILES']) for r in rows)
        yield 'pubchem_non_chembl', 'AID'+aid, result


def guanidine_only(m):
    # Sensitivity check for unspecified terminal C=NH in guanidine.
    for x in Chem.FindPotentialStereo(m):
        if x.specified != Chem.StereoSpecified.Unspecified:
            continue
        if x.type != Chem.StereoType.Bond_Double:
            return False
        b = m.GetBondWithIdx(x.centeredOn)
        a, n = sorted((b.GetBeginAtom(), b.GetEndAtom()), key=lambda t:t.GetAtomicNum())
        if not (a.GetAtomicNum()==6 and n.GetAtomicNum()==7 and n.GetDegree()==1
                and n.GetTotalNumHs()==1 and a.GetDegree()==3
                and all(j.GetAtomicNum()==7 for j in a.GetNeighbors())):
            return False
    return True


def valid(m, mode):
    reason = eligible(m)
    if reason == 'unspecified_stereochemistry':
        return mode=='flat' or (mode=='guanidine' and guanidine_only(m))
    return not reason


@lru_cache(maxsize=40000)
def graphs(text):
    if not text:
        return ('', '', '')
    m = Chem.MolFromSmiles(text)
    if m is None or not m.GetNumAtoms() or not any(len(r)>=9 for r in m.GetRingInfo().AtomRings()):
        return ('', '', '')
    g = canonical(m)
    strict = g if valid(m,'strict') else ''
    guan = strict or (g if valid(m,'guanidine') else '')
    flat = max(Chem.GetMolFrags(m,asMols=True),key=lambda f:f.GetNumHeavyAtoms())
    Chem.RemoveStereochemistry(flat)
    return strict, guan, canonical(flat) if valid(flat,'flat') else ''


@lru_cache(maxsize=30000)
def links(g):
    m = Chem.MolFromSmiles(g)
    ring = _ring_sites(m)
    if not ring:
        return ()
    candidates,_ = edits_for(g)
    return tuple((p,e[0]) for p,e in candidates.items() if (e[1],e[2]) in ring)


def panels(smis, mode):
    ix = ('strict','guanidine','flat').index(mode)
    gs = {graphs(s)[ix] for s in smis} - {''}
    opts = defaultdict(dict)
    for child in gs:
        for parent,site in links(child):
            opts[parent][child] = site
    sets = {p:set(v) for p,v in opts.items()
            if len(set(v.values()))>=2 and valid(Chem.MolFromSmiles(p),mode)}
    attrs = {'eligible_graphs':len(gs),'editable':sum(bool(links(g)) for g in gs),
             'panels':len(sets),'observed_parents':len(set(sets)&gs),
             'backbones':len({_keys(p)[1] for p in sets})}
    return attrs,sets


def pinned(name,cache):
    url,pin = ARCHIVES[name]
    file = cache/name
    b = file.read_bytes() if file.exists() else get(url)
    check(sha(b)==pin, 'Source changed '+name)
    delimiter = '\t' if name=='PAMPA_data.csv' else ','
    source = csv.reader(io.StringIO(b.decode('utf-8-sig')),delimiter=delimiter)
    i = next(source).index('SMILES1' if delimiter=='\t' else 'SMILES')
    return [row[i] for row in source]


def archives(cache, report):
    refs = {}
    for name in ('snapshot','mirror','swe'):
        texts = pinned('swe.csv',cache) if name=='swe' else _reference(name)
        refs[name] = list(map(set,zip(*filter(None,map(_keys,texts)))))
    union = [set.union(*x) for x in zip(*refs.values())]
    refs['union'] = union
    report['reference_order'] = ['full','backbone','no_stereo_full','no_stereo_backbone']
    report['archives'] = ARCHIVES
    report['zhang'] = {}
    for file in ('PAMPA_data.csv','external_dataset.csv'):
        smis = pinned(file,cache)
        keys = {k[0]:k for s in smis if (k:=_keys(s))}
        check(all(_keys(s) for s in smis), 'Malformed structure in '+file)
        overlap = {name:[sum(k[i] in r for k in keys.values()) for i,r in enumerate(lib)]
                   for name,lib in refs.items()}
        stats = dict(rows=len(smis),unique_graphs=len(keys),overlap=overlap)
        for key,i in (('unmatched_graphs',0),('unmatched_backbones',1),('unmatched_flat_backbones',3)):
            remaining = [s for s,k in keys.items() if k[i] not in union[i]]
            stats[key] = dict(graphs=len(remaining),strict=panels(remaining,'strict')[0],
                              flat=panels(remaining,'flat')[0])
        if file=='external_dataset.csv':
            stats['all'] = {m:panels(smis,m)[0] for m in ('strict','flat')}
        report['zhang'][file] = stats
    return refs


def classify(a, title):
    if a.startswith('AID'):
        return 'PubChem'
    if re.search(r'caco.?2', title,re.I):
        return 'Caco2'
    if 'RRCK' in title.upper():
        return 'RRCK'
    if PRIOR.search(title):
        return 'PAMPA'
    return 'review'


def annotation(cache, ids):
    names = ','.join(sorted(ids))
    query = urlencode(dict(document_chembl_id__in=names,only='document_chembl_id,year,doi,pubmed_id,title',limit=100))
    docs = json.loads(get(EBI+'document.json?'+query,cache/('docs_'+sha(names.encode())[:16]+'.json')))
    mapping = {d['document_chembl_id']:d['doi'] for d in docs['documents']}
    check(set(mapping)==ids, 'Missing DOI metadata')
    return mapping



def check_guanidine(cache,records):
    # Unit fields are used solely to distinguish the macrocyclic records
    # from the controls. No response, comment or censoring relation is requested.
    fields = 'assay_chembl_id,activity_id,type,units,standard_type,standard_units'
    qs = urlencode(dict(assay_chembl_id='CHEMBL902035',only=fields,limit=100))
    data = json.loads(get(EBI+'activity.json?'+qs,cache/'metadata.json'))
    rows = data['activities']
    check(all(set(r)==set(fields.split(',')) and r['assay_chembl_id']=='CHEMBL902035'
              for r in rows), 'Unit projection')
    units = {r['activity_id']:r['standard_units'] for r in rows}
    check(len(units)==len(records) and set(units)=={r[0] for r in records},'Unit metadata mismatch')
    subset = [n for n,_,_,s in records if graphs(s)[1]]
    return dict(assay='CHEMBL902035',activity_rows=len(records),macrocycle_rows=len(subset),
                with_standard_units=sum(bool(units[n]) for n in subset),
                projection_sha256=digest(list(units.items())))


def replay(cache, inventory):
    groups,pc,names,pins = defaultdict(set),{},{},{}
    with inventory.open() as handle:
        for r in csv.DictReader(handle):
            a = r['assay']
            check(a not in pins,'Duplicate assay')
            pins[a] = r['sha256']
            if a.startswith('AID'):
                pc[a[3:]] = int(r['records'])
            else:
                groups[r['group']].add(a)
                if max(int(r[t+'_panels']) for t in ('strict','guanidine','flat')):
                    names[a] = ''
    check(all(re.fullmatch(r'CHEMBL[0-9]+',k) for k in names),'Unexpected ChEMBL ID')
    arg = ','.join(sorted(names))
    for r in pages(cache,'assay','replay_'+sha(arg.encode())[:16],MF,assay_chembl_id__in=arg):
        names[r['assay_chembl_id']] = r['description']
    check(all(names.values()),'Missing assay names')
    return groups,pc,names,pins


def report_all(cache,inventory):
    check(json.loads(get(EBI+'status.json'))['chembl_db_version']=='ChEMBL_37', 'Check ChEMBL release')
    report = dict(rdkit=rdBase.rdkitVersion,chembl_release='ChEMBL_37')
    if inventory:
        groups,pc,names,pins = replay(cache,inventory)
        report['inventory_sha256'] = sha(inventory.read_bytes())
    else:
        groups,pc,names = discover(cache,report)
    rows = list(load_ebi(cache,groups))+list(load_pc(cache,pc))
    check(json.loads(get(EBI+'status.json'))['chembl_db_version']=='ChEMBL_37', 'ChEMBL release changed')
    print('Assay queries complete',len(rows),flush=True)
    manifests, details, pooled = [], [], []
    counts = defaultdict(Counter)
    refs = archives(cache,report)
    print('Archive check complete',flush=True)
    for group,a,raw in rows:
        s = [x[-1] for x in raw]
        d = raw[0][1]
        if a.startswith('AID'):
            pooled.extend(s)
        row = dict(group=group,assay=a,document=d,records=len(raw),missing=sum(not x for x in s),
                   sha256=digest(raw))
        if inventory:
            check(row['sha256']==pins[a], 'Changed projected records for '+a)
        if a=='CHEMBL902035':
            report['guanidine_quality'] = check_guanidine(cache,raw)
        counts[group].update(assays=1,records=len(raw),missing=row['missing'])
        for mode in ('strict','guanidine','flat'):
            metrics, options = panels(s,mode)
            row[mode+'_panels'] = metrics['panels']
            counts[group].update({mode+'_panels':metrics['panels'],
                                  mode+'_assays':int(bool(options))})
            if not options:
                continue
            idx = 3 if mode=='flat' else 1
            cores = {_keys(p)[idx] for p in options}
            assay = classify(a,names.get(a,''))
            detail = dict(group=group,assay=a,document=d,endpoint=assay,mode=mode,
                          records=len(raw),**metrics)
            detail.update({k+'_backbone_hits':len(cores & r[idx]) for k,r in refs.items()})
            details.append(detail)
        manifests.append(row)
    dois = annotation(cache,{x['document'] for x in details if x['document']})
    for x in details:
        x['doi'] = dois.get(x['document'],'')
    report['counts'] = dict(counts)
    report['pubchem_pooled_diagnostic'] = {m:panels(pooled,m)[0] for m in ('strict','flat')}
    return report,manifests,details


if __name__=='__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--cache',type=Path,required=True)
    cli.add_argument('--out',type=Path,required=True)
    cli.add_argument('--inventory',type=Path,help='Replay published selection with per-assay hash checks')
    args = cli.parse_args()
    args.cache.mkdir(parents=True,exist_ok=True)
    args.out.mkdir(parents=True,exist_ok=True)
    with rdBase.BlockLogs():
        data,manifest,summary = report_all(args.cache,args.inventory)
    write_csv(args.out/'assay_inventory.csv',manifest)
    write_csv(args.out/'panel_sources.csv',summary)
    (args.out/'database_status.json').write_text(json.dumps(data,indent=2,sort_keys=True)+'\n')
