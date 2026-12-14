"""Check existing structures in public PAMPA archives without reading response numbers.

Run with the repository's scripts on PYTHONPATH. No normalized endpoints are
used in selection. Put the five source files listed below in --inputs, or use
--download for transient in-memory retrieval. Output excludes raw records.
"""
import argparse
import csv
import hashlib
import io
import json
import re
import time
import urllib.request
from collections import Counter, defaultdict
from functools import lru_cache
from pathlib import Path
from zipfile import ZipFile

from rdkit import Chem, rdBase
from pair_chemistry import EDIT, canonical, edits_for, eligible, identity, write_csv

FILES = {
    'litefold.jsonl': (
        'https://huggingface.co/datasets/LiteFold/CycPepMPDB/resolve/0a897997d32c66c1570490d77b15ffbc4abf3410/tables/peptide_cycpeptmpdb_CycPeptMPDB_Peptide_Assay_PAMPA.csv.jsonl',
        'af478487cffd11d79d0554662fccff40d4bdba9377d70d9ea6087a46db33db20'),
    'npmmp.csv': (
        'https://raw.githubusercontent.com/Macrocycle-Cell-Permeability/NPMMP-DB/d6ef4dcaea859b33353048885dab4599de34e541/Data/csv/PAMPA.csv',
        '5f23a50103e6d43c9a5cea35b9c96df85207dbccbb0ea115d2664e9eb8af5732'),
    'swe.csv': (
        'https://swemacrocycledb.com/download_file_pampa/',
        '349f1bccff2b00f0534d54ddbdcaa4239c54b2224192366c62cf708258be69dc'),
    'aio.zip': (
        'https://zenodo.org/api/records/23486930/files/data.zip/content',
        '3c844fe22e303900e1991325d04498b7ff253ed0a083edf46b20be22495773d1'),
    'wn.csv': (
        'https://raw.githubusercontent.com/masterwhook/membrane-permeability-predictions/cd5726cee48297fd785629ecfd2cc4a0968152fc/data/Combined_Data_Set_1-4.csv',
        '08c8862cce6556715de946efc9a9bed61859fc7f6e142089bbfe19ce3f6bfbaa')
}
AIO = 'data/permeability_data/dataset/'
THORPE = 'd4sc02758b'
N_FIELDS = ('Citation', 'Link', 'Source Type', 'Source', 'Assay', 'SMILES',
            'Unit', 'Endpoint', 'Standardized_Endpoint')


def get(name, args):
    url, digest = FILES[name]
    f = args.inputs / name
    if f.is_file():
        payload = f.read_bytes()
    elif args.download:
        choices = [url, url, url]
        if name == 'aio.zip':
            choices[1] = 'https://zenodo.org/records/23486930/files/data.zip?download=1'
        for attempt, location in enumerate(choices):
            try:
                request = urllib.request.Request(location, headers={'User-Agent':'PAMPA-archive-audit/1.0'})
                with urllib.request.urlopen(request, timeout=300) as response:
                    payload = response.read(80000000)
                break
            except OSError:
                if attempt == len(choices) - 1:
                    raise
                time.sleep(3 * (attempt + 1))
    else:
        raise FileNotFoundError(f)
    if hashlib.sha256(payload).hexdigest() != digest:
        raise ValueError('Source revision differs from the pinned input: ' + name)
    return payload


def projected(raw, keep):
    csvreader = csv.reader(io.StringIO(raw.decode('utf-8-sig'), newline=''), strict=True)
    header = next(csvreader)
    if any(header.count(x) != 1 for x in keep):
        raise ValueError('Unexpected CSV header')
    idx = [header.index(x) for x in keep]
    for row in csvreader:
        if len(row) != len(header):
            raise ValueError('Unexpected CSV width')
        yield {k: row[i].strip() for k, i in zip(keep, idx)}


@lru_cache(maxsize=None)
def canon(smiles):
    mol = Chem.MolFromSmiles(smiles) if smiles else None
    return canonical(mol) if mol is not None else ''


@lru_cache(maxsize=None)
def structures(graph, allow_unassigned=False):
    mol = Chem.MolFromSmiles(graph) if graph else None
    reason = eligible(mol)
    if reason and not (allow_unassigned and reason == 'unspecified_stereochemistry'):
        return reason, (), ''
    edits, backbone = edits_for(graph)
    # Require the amide C-N, N-alpha C, and alpha C-carbonyl C bonds to
    # share a macrocycle. Excludes N-methylation on noncyclic appendages.
    rings = [set(x) for x in mol.GetRingInfo().BondRings() if len(x) >= 9]
    sites = set()
    for c, _, n, me, alpha, co, _ in mol.GetSubstructMatches(EDIT):
        bonds = {mol.GetBondBetweenAtoms(i, j).GetIdx()
                 for i, j in ((c, n), (n, alpha), (alpha, co))}
        if any(bonds <= ring for ring in rings):
            sites.add((n, me))
    return '', tuple((p, fix[0]) for p, fix in edits.items()
                     if (fix[1], fix[2]) in sites), backbone


def reference(args):
    by_cyc, barlow = set(), {}
    stream = io.BytesIO(get('litefold.jsonl', args))
    for n, line in enumerate(stream, 1):
        r = json.loads(line)['row']
        c = canon(r['SMILES'])
        if c:
            by_cyc.add(c)
            if r['Source'] == '2020_Barlow':
                barlow[r['Original_Name_in_Source_Literature'].removeprefix('No.')] = c
    old = list(projected(get('npmmp.csv', args), N_FIELDS))
    by_n = {canon(r['SMILES']) for r in old} - {''}
    return by_cyc, by_n, barlow, dict(cyc_rows=n, cyc_unique=len(by_cyc),
                                       npmmp_rows=len(old), npmmp_unique=len(by_n))


def label(row):
    link = row['Link']
    if '10.' in link:
        return link[link.index('10.'):].strip().lower()
    if re.search(r'/(WO\d+[A-Z]\d)\.pdf$', link):
        return link.rsplit('/', 1)[-1].split('.')[0]
    return link or row['Citation']


def sensitivity(records, refs):
    # Overinclusive diagnostic. Ignore stereo and pool all papers and endpoints.
    # Any extra hit needs source-level inspection, never scoring.
    pool, new, choices = set(), set(), defaultdict(dict)
    for row in records:
        g = canon(row['SMILES'])
        if not g:
            continue
        plain = Chem.MolToSmiles(Chem.MolFromSmiles(g), isomericSmiles=False)
        pool.add(plain)
        if g not in refs:
            new.add(plain)
    for g in sorted(pool):
        for parent, site in structures(g, allow_unassigned=True)[1]:
            choices[parent][g] = site
    hits = [parent for parent, variants in choices.items()
            if len(set(variants.values())) >= 2 and (set(variants) & new or parent in new)]
    return dict(explicit=sum(parent in pool for parent in hits),
                inferred_only=sum(parent not in pool for parent in hits))


def inspect_npmmp(name, raw, refs):
    records = list(projected(raw, N_FIELDS))
    groups, delta, labels, reasons = defaultdict(set), Counter(), {}, Counter()
    for row in records:
        if row['Assay'].upper() != 'PAMPA':
            raise ValueError('Unexpected assay')
        g = canon(row['SMILES'])
        key = tuple(row[k] for k in N_FIELDS if k != 'SMILES')
        labels[key] = label(row)
        if g and g not in refs:
            delta[key] += 1
        reason, _, _ = structures(g)
        if reason:
            reasons[reason] += 1
        else:
            groups[key].add(g)
    result = Counter(explicit=0, inferred_only=0, touches_unmatched_explicit=0,
                     touches_unmatched_inferred_only=0)
    audit = []
    for key in sorted(set(groups) | set(delta)):
        pool = groups[key]
        dev = defaultdict(dict)
        for g in sorted(pool):
            for parent, pos in structures(g)[1]:
                dev[parent][g] = pos
        menus = []
        for parent, v in dev.items():
            if len(set(v.values())) < 2:
                continue
            category = 'explicit' if parent in pool else 'inferred_only'
            result[category] += 1
            if set(v) - refs or (parent in pool and parent not in refs):
                result['touches_unmatched_' + category] += 1
                menus.append((category, len(v)))
        if delta[key]:
            audit.append(dict(archive=name, paper=labels[key], citation=key[0],
                              endpoint=key[-2], unit=key[-3], unmatched_rows=delta[key],
                              explicit_with_unmatched=sum(t == 'explicit' for t, _ in menus),
                              inferred_with_unmatched=sum(t == 'inferred_only' for t, _ in menus),
                              disposition=('prior_Thorpe' if menus and THORPE in labels[key]
                                           else 'review' if menus else 'no_new_menu')))
    return dict(rows=len(records), unmatched_rows=sum(delta.values()),
                unmatched_protocol_groups=len(delta), exclusions=dict(reasons),
                pooled_connectivity_touching_unmatched=sensitivity(records, refs),
                **result), audit


def inspect_total(raw, cyc, npmmp):
    counts = Counter()
    pools = defaultdict(set)
    for row in projected(raw, ('source', 'SMILES')):
        g = canon(row['SMILES'])
        src = row['source']
        if not g:
            counts[src + '_invalid'] += 1
            continue
        flag = 'overlap' if g in cyc or g in npmmp else 'unmatched'
        counts[src + '_' + flag] += 1
        if src == 'npmmp' and not structures(g)[0]:
            pools[src].add(g)
    # Unstratified check for missed structures, never used as validation.
    options = defaultdict(set)
    for g in pools['npmmp']:
        for parent, _ in structures(g)[1]:
            options[parent].add(g)
    refs = cyc | npmmp
    n = sum(len(v) > 1 and bool(v - refs or (p in pools['npmmp'] and p not in refs))
            for p, v in options.items())
    return dict(rows=sum(counts.values()), **counts, npmmp_candidate_menus_touching_unmatched=n)


def inspect_wn(raw, refs, barlow):
    # Check only presence, never magnitude, of a PAMPA field in this mixed table.
    wanted = ('Set', 'Set_title', 'SMILES', 'ln_Papp_PAMPA')
    measured = defaultdict(dict)
    all_set1 = {}
    counts = Counter()
    for r in projected(raw, wanted):
        k, code = r['Set'], r['Set_title']
        g = canon(r['SMILES'])
        if k == '1':
            all_set1[code] = g
        counts[k, 'rows'] += 1
        if r['ln_Papp_PAMPA'].lower() in {'', 'nan', 'na', 'n/a', '-'}:
            continue
        counts[k, 'populated'] += 1
        if g in refs:
            counts[k, 'overlap'] += 1
        if not structures(g)[0]:
            measured[k][g] = code
    sets, candidates = [], []
    for k in sorted({key for key, _ in counts}):
        pool = measured[k]
        choices = defaultdict(dict)
        for g in pool:
            for parent, site in structures(g)[1]:
                choices[parent][g] = site
        for parent, options in sorted(choices.items()):
            if len(set(options.values())) < 2:
                continue
            observed = parent in pool
            counts[k, 'explicit' if observed else 'inferred_only'] += 1
            if observed and not ({parent} | set(options)) & refs:
                candidates.append(dict(subset=k, parent=pool[parent],
                                       variants=sorted(pool[g] for g in options)))
        sets.append(dict(subset=k, **{f: counts[k, f] for f in
                         ('rows', 'populated', 'overlap', 'explicit', 'inferred_only')}))
    def constitution(g):
        return Chem.MolToSmiles(Chem.MolFromSmiles(g), isomericSmiles=False)
    same = [i for i in map(str, range(1, 10))
            if constitution(all_set1[i]) == constitution(barlow[i])]
    diff = [i for i in same if all_set1[i] != barlow[i]]
    return dict(subsets=sets, explicit_no_exact_overlap=candidates,
                set1_first_nine_connectivity_matches_Barlow=same,
                matching_indices_with_stereo_mismatch=diff)


def run(args):
    cyc, npmmp, barlow, refs = reference(args)
    with ZipFile(io.BytesIO(get('aio.zip', args))) as z:
        aio = inspect_total(z.read(AIO + 'pampa_total.csv'), cyc, npmmp)
        intermediate, a = inspect_npmmp('AIO_NPMMP', z.read(AIO + 'NPMMP_PAMPA.csv'), cyc | npmmp)
    current, b = inspect_npmmp('NPMMP_June_2026', get('swe.csv', args), cyc | npmmp)
    wn = inspect_wn(get('wn.csv', args), cyc | npmmp, barlow)
    status = dict(rdkit=rdBase.rdkitVersion, reference=refs, aio_processed=aio,
                  aio_raw_npmmp=intermediate, june_npmmp=current, williams_noonan=wn,
                  sources={k: dict(url=url, sha256=sha) for k,(url,sha) in FILES.items()})
    args.out.mkdir(parents=True, exist_ok=True)
    write_csv(args.out / 'public_source_delta.csv', a + b)
    (args.out / 'public_source_status.json').write_text(json.dumps(status, indent=2) + '\n')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--inputs', type=Path, default=Path('cache/public_source_recheck'))
    parser.add_argument('--download', action='store_true', help='Fetch missing inputs into memory')
    parser.add_argument('--out', type=Path, default=Path('results/public_source_recheck'))
    run(parser.parse_args())
