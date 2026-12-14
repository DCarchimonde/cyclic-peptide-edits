"""Verify downloaded source material using source_hashes.tsv. No labels are emitted."""
from pathlib import Path
import argparse, csv, hashlib, urllib.request

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--registry',type=Path,default=Path(__file__).with_name('source_hashes.tsv'))
    parser.add_argument('--cache',type=Path,default=Path('.'))
    parser.add_argument('--download',action='store_true',help='Retrieve missing sources after matching their registered DOI')
    parser.add_argument('--doi',type=str,action='append',help='Verify a particular DOI. Can be repeated.')
    args=parser.parse_args()
    checked,skipped,errors=0,0,[]
    allowed={s.lower() for s in args.doi or []}
    if args.download:args.cache.mkdir(exist_ok=True,parents=True)
    with args.registry.open(encoding='utf-8') as fh:
        for r in csv.DictReader(fh,delimiter='\t'):
            if allowed and r['doi'].lower() not in allowed:continue
            if not r['sha256']:skipped+=1;continue
            if Path(r['file']).name!=r['file']:raise ValueError('Invalid file name')
            path=args.cache/r['file']
            try:
                if path.is_file():data=path.read_bytes()
                elif args.download:
                    with urllib.request.urlopen(r['url'],timeout=120) as response:data=response.read()
                else:raise FileNotFoundError(path.name)
                if len(data)!=int(r['bytes']) or hashlib.sha256(data).hexdigest()!=r['sha256']:
                    raise ValueError("source bytes differ from recorded hash")
                if not path.exists():path.write_bytes(data)
                checked+=1
            except (ValueError,OSError) as exc:errors.append((path.name,str(exc)))
    print('verified',checked,'online-only',skipped,'failed',len(errors))
    if errors or not checked:raise SystemExit(str(errors) if errors else 'No source bytes matched filter')
if __name__=='__main__':main()
