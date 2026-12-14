"""Structure and author overlaps with the previous PAMPA inventories."""
from plan import *
import csv
from formula_screen import signatures, thorpe
from check_rzepiela_authors import key,TARGETS,PIN
from public_source_recheck import FILES
from rdkit import RDLogger
import xml.etree.ElementTree as ET
import urllib.request

def main(cache,out):
    RDLogger.DisableLog('rdApp.*')
    cache.mkdir(parents=True,exist_ok=True)
    xml=cache/'mort.xml'
    specs={
      'lite':(ROOT/'data/raw/litefold_pampa.jsonl',*FILES['litefold.jsonl']),
      'swe':(ROOT/'cache/swePAMPA.csv',*FILES['swe.csv']),
      'npmmp':(ROOT/'cache/b60/PAMPA.csv',*FILES['npmmp.csv']),
      'ly':(ROOT/'data/raw/ly2024_smiles.csv','https://pmc-oa-opendata.s3.amazonaws.com/PMC10946398.1/jm3c02162_si_002.csv','d3e60e89e5d527cb0cf7514e42cba7983f4a70ca11db549c26619c19933c772c'),
      'golosov':(ROOT/'cache/jm0c01505_si_002.csv','https://api.figshare.com/v2/file/download/26619818','aeb695671126b0d3ec0901e278d6d9e22ef279597f4b1f895bd9b090afa3b986'),
      'rzepiela':(ROOT/'cache/jm1c02090_si_001.csv','https://api.figshare.com/v2/file/download/36375526','4c75af7cbace883dfb0bc0106fc68df99dddb765f37a88938721548982445cad'),
      'xml':(xml,'https://pmc-oa-opendata.s3.amazonaws.com/PMC13173399.1/PMC13173399.1.xml','21b999e16f19c16395f024a63fb8b168f460cfcaf98e329199d16dfd0fa85c13')}
    tests={s for g in json.loads((BASE/'lock.json').read_text())['groups'] for r in g['smiles'] for s in signatures(r)}
    assert len(tests)==20
    pools={'thorpe':list(thorpe()[0].values()),
           'cycpept':list(pd.read_csv(ROOT/'data/processed/pampa.csv',usecols=['smiles']).smiles)}
    for name,(p,url,h) in specs.items():
        if not p.exists():
            p=cache/p.name
            if not p.exists():
                b=urllib.request.urlopen(url,timeout=160).read()
                assert hashlib.sha256(b).hexdigest()==h,(name,url)
                p.write_bytes(b)
        assert sha(p)==h,(p,sha(p))
        if name=='xml':continue
        if name=='lite':
            pools[name]=[json.loads(s)['row']['SMILES'] for s in p.read_text().splitlines()]
        else:
            col='SMILES String' if name=='golosov' else 'SMILES'
            pools[name]=list(pd.read_csv(p,usecols=[col])[col])
    author_keys={key(n.findtext('surname'),n.findtext('given-names')) for n in ET.parse(xml).findall('.//article-meta/contrib-group/contrib/name')}
    assert len(author_keys)==9
    src=ROOT/'results/value/formula/formula_authors.csv'
    assert fd.digest(src)==PIN
    relevant=[r for r in csv.DictReader(src.open()) if r['role']=='historical' or r['source'] in TARGETS]
    output=dict(author_matches=[r['source'] for r in relevant if author_keys.intersection(r['keys'].split())],author_lists=len(relevant),checks={})
    for tag,seq in pools.items():
        uniq=set(seq)
        hits=[signatures(s) for s in sorted(uniq)]
        testcount=sum(bool(tests.intersection(q)) for q in hits)
        output['checks'][tag]=dict(rows=len(seq),unique_strings=len(uniq),matched_strings=testcount,unreadable=sum(not t for t in hits))
        print(tag,output['checks'][tag],flush=True)
    out.write_text(json.dumps(output,indent=2,sort_keys=True)+'\n')
    print(output['author_matches'])
if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('--cache',type=Path,required=True);a.add_argument('--out',type=Path,required=True)
    arg=a.parse_args()
    main(arg.cache,arg.out)
