"""Offline integrity check for the historical exclusion file. Standard library only."""
from pathlib import Path
from hashlib import sha256
import json,re
if not __debug__:raise RuntimeError("Run without -O.")
d=Path(__file__).resolve().parent
z=json.loads((d/'audit.json').read_text(encoding='utf-8'))
b=(d/'old.txt').read_bytes()
assert sha256(b).hexdigest()==z['old_sha256']=='d87c3c17db67b8a1a6bc597194811ac0e8e7c7697923d7eb6ff8b2fe666b216a'
ls=b.splitlines(keepends=True)
assert ls==sorted(set(ls))
assert len(ls)==27163==z['unique']==sum(i['added'] for i in z['coverage'])
assert all(re.fullmatch(b'[a-f0-9]{64}\\n',v) for v in ls)
assert not any(v['unparsed_or_empty'] for v in z['coverage'])
assert z['legacy']==13601 and z['bio_tests']==1274
print('PASS',len(ls),'distinct historical exclusion hashes')
