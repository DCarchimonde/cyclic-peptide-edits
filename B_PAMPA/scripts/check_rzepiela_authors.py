"""Offline comparison of published author names to archived author/inventor keys."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import re
import unicodedata

AUTHORS=(('Rzepiela','Anna'),('Viarengo-Baker','Lauren'),('Tatarskii','Victor'),
         ('Kombarov','Roman'),('Whitty','Adrian'))
TARGETS={'2018_García-Pindado','2021_Wang','2022_Lee','2024_Hekking','2025_Luesch','2026_Cooper'}
PIN='276a4920a3217d34ecff5592e87bdaf8ada8b396f0b9a0c74f1aa057fc7f53f4'


def norm(text):
    token=unicodedata.normalize('NFKD',text).encode('ascii','ignore').decode().lower().strip()
    return re.sub('[^a-z]','',token.replace('froehlich','frohlich'))


def key(surname,given):
    value=norm(surname)+'_'+norm(given)[0]
    return hashlib.sha256(value.encode()).hexdigest()[:16]


def run(roster):
    if hashlib.sha256(roster.read_bytes().replace(b'\r\n',b'\n')).hexdigest()!=PIN:
        raise ValueError('Wrong formula-study author roster')
    with roster.open(encoding='utf-8-sig') as handle:
        rows=list(csv.DictReader(handle))
    # The 2020 preprint and 2023 article each contribute one author list for Hosono.
    selected=[row for row in rows if row['role']=='historical' or row['source'] in TARGETS]
    names={key(a,b) for a,b in AUTHORS}
    hits=[row['source'] for row in selected if names.intersection(row['keys'].split())]
    assert len(selected)==25 and len(names)==5 and {r['source'] for r in selected}>=TARGETS
    # Check additional common forms of the hyphenated and transliterated names separately.
    aliases={key(a,'Lauren') for a in ['Viarengo','Baker']}|{key(a,'Victor') for a in ['Tatarsky','Tatarski','Tatarskiy']}
    return dict(source_doi='10.1021/acs.jmedchem.1c02090',author_keys=sorted(names),
                historical_sources=18,additional_sources=6,author_lists=len(selected),
                matched_sources=hits,alternate_name_matches=[r['source'] for r in selected
                    if aliases.intersection(r['keys'].split())],roster_sha256=PIN)


if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('--roster',type=Path,required=True)
    args=a.parse_args()
    print(json.dumps(run(args.roster),indent=2))
