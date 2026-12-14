from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import urllib.request,json,sys,hashlib,csv,time
from io import StringIO
base=Path(__file__).resolve().parent
sha="420b550eca799be282a69c5cd7c2911a1593cbfa"
ids=['0390','0391','0186','0383','0382','0063']
def read(key):
    return list(csv.DictReader(StringIO(key.read_text(encoding='utf-8-sig')),delimiter='\t'))
def fetch(folder):
    folder.mkdir(exist_ok=True,parents=True)
    def get(name):
        src,suf=name
        url=f'https://raw.githubusercontent.com/michaelwitting/RepoRT/{sha}/processed_data/{src}/{src}_{suf}.tsv'
        path=folder/(src+'_'+suf+'.tsv')
        if not path.is_file():
            for i in range(3):
                try:
                    x=urllib.request.urlopen(url,timeout=40).read()
                    if len(x)<20: raise ValueError('Missing content')
                    path.write_bytes(x);break
                except Exception as exc:
                    if i==2:raise exc
                    time.sleep(i+1)
        return path.name,hashlib.sha256(path.read_bytes()).hexdigest()
    with ThreadPoolExecutor(5) as pool:
        return dict(pool.map(get,[(i,s) for i in ids for s in ('rtdata_isomeric_success','info')]))
if __name__=='__main__':
    path=Path(sys.argv[1])
    hashes=fetch(path)
    print(hashes)
    for i in ids:
        t=read(path/(i+'_rtdata_isomeric_success.tsv')); print(i,len(t),list(t[0]))
        rows=read(path/(i+'_info.tsv'))
        print(list(rows[0].keys()))
