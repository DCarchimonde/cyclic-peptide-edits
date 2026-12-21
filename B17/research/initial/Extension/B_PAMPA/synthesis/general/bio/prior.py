"""Independent chemistry overlap audit on held-out products without labels."""
from lock_bio import *
from lock_site import aq
from historical import oldkeys
from fit import names,more,load_src,check

def audit(cache,external,transfer,retention,out):
    P.RDLogger.DisableLog('rdApp.*');check(external)
    old=oldkeys(retention,transfer)
    for src in names+list(more)+['aq']:
        if src=='aq':
            data=aq(external,transfer)[0];path=SYN/'advance/positions/frozen/aq.json'
        else:
            data=load_src(src,external);path=SYN/'advance/calibration/frozen'/(src+'.json')
        old.update(Chem.MolToSmiles(Chem.MolFromSmiles(data[i][0]),False)
                   for g in json.loads(path.read_text()) for i in g['idx'])
    allkeys={}
    for src in DB:
        r=rowset(src,cache)
        for mode in ('scaffold','formula'):
            tr,cal,g,meta=roster(r,mode)
            allkeys[src+'_'+mode]=set(k for family in g for k,i in family)
    main={k:v for k,v in allkeys.items() if k.endswith('_scaffold')}
    q=dict(legacy_keys=len(old),legacy_match={k:len(v&old) for k,v in allkeys.items()},
           primary_unique=len(set.union(*main.values())),
           either_unique=len(set.union(*allkeys.values())),
           intersections={a+'__'+b:len(allkeys[a]&allkeys[b]) for a,b in combinations(allkeys,2)})
    print(q['primary_unique'],q['legacy_match'])
    P.save(out,q)
if __name__=='__main__':
    a=argparse.ArgumentParser()
    for k in ('cache','external','transfer','retention','out'):a.add_argument('--'+k,required=True,type=Path)
    audit(**vars(a.parse_args()))
