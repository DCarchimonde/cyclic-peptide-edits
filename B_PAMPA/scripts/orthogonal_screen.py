"""Retrospective assay-separated feasibility screen. Run with B_PAMPA/scripts on PYTHONPATH.
No numerical measurements, model scores, ranks or imputation are used. A counted
panel has >=2 observed products differing by the position of one amide N-methyl.
The parent may be latent. This is an upper bound before assay protocol checks.
"""
from collections import Counter, defaultdict
from argparse import ArgumentParser
import csv
from functools import lru_cache
import hashlib
import io
import re
import subprocess
import json
from pathlib import Path
import zipfile
from urllib.request import urlopen
from rdkit import Chem, rdBase
from pair_chemistry import edits_for, eligible, identity, write_csv
from public_source_recheck import structures
from external_files import _keys

PEP_URL = 'https://raw.githubusercontent.com/Chemit797/PepADMET-Dataset/b353216c2896f079321483ca5da09fe599c7bb6a/'
PINS = {
    'pep_CycPeptMPDB_Peptide_All.csv': (PEP_URL+'cycpeptmpdb/CycPeptMPDB_Peptide_All.csv',
                                     '54e2be28199c0c3a8d6d0923192161d418eca8efd5c9b804e9bceae2faa52e51'),
    'pep_nc-CPP.csv': (PEP_URL+'pepland/nc-CPP.csv',
                       'f8da9e9cc0debff854a0ee23a2184310abc4cce86516893099bb9f938b52c16c'),
    'pep_caco2_unified_new.csv': (PEP_URL+'caco2_out/caco2_unified_new.csv',
                                  'f1e62ab9ea07b5da2ffcf4b3cdafbbfe75b8836983e803eee798b7356b5b634f'),
    'aioperm.zip': ('https://zenodo.org/api/records/23486930/files/data.zip/content',
                    '3c844fe22e303900e1991325d04498b7ff253ed0a083edf46b20be22495773d1'),
    'caco_2.csv': ('https://swemacrocycledb.com/download_file_caco_2/',
                   '42ede53e989ba3714d7311331a30bfd6da4288cfcfe4fc542914cd2610e916f2'),
    'mdck.csv': ('https://swemacrocycledb.com/download_file_mdck/',
                 '2b13985137e63461ff26bee04205925f0cff482772f478de22dcc4247d0694e4'),
    'rrck.csv': ('https://swemacrocycledb.com/download_file_rrck/',
                 'c4e37b7538edc13e6fd23cc659c608791810b7ce3c922ec5b1bac96aa4b314a4'),
}
PRIMARY = {
    'jm4c01956_si_003.csv': '10.1021/acs.jmedchem.4c01956.s003',
    'jm5c00253_si_002.csv': '10.1021/acs.jmedchem.5c00253.s002',
    'jm5c01901_si_002.csv': '10.1021/acs.jmedchem.5c01901.s002',
    'jm6c00830_si_001.csv': '10.1021/acs.jmedchem.6c00830.s001',
}
PINS.update({
    'jm4c01956_si_003.csv': ('https://ndownloader.figshare.com/files/50002066',
                             '0509750b1eda05e277aaf341f9619a17b6cedcc04ecdd29d1ac698808d543322'),
    'jm5c00253_si_002.csv': ('https://ndownloader.figshare.com/files/57192224',
                             'c6ec9e1e8dee67cc7172e0fed5b8cf7df42094f0de910b906795ab58850adcc9'),
    'jm5c01901_si_002.csv': ('https://ndownloader.figshare.com/files/59378691',
                             '69f5f8d18a41b8cf16ad5179306b76f123feef2ab15e7e3d36977aae194028bf'),
    'jm6c00830_si_001.csv': ('https://ndownloader.figshare.com/files/65764396',
                             'c17631839118eaf715cee059d39d13ad499948cdd0d3f5393bea3a23d22da938'),
    'hewSI.pdf': ('https://ndownloader.figshare.com/files/3849409',
                  'da0b0ca7a4395e29b551ec63c8041df52cde5de2af6170bde4cbfe4d17a50235'),
})
NPM_URL = ('https://raw.githubusercontent.com/Macrocycle-Cell-Permeability/NPMMP-DB/'
           'd6ef4dcaea859b33353048885dab4599de34e541/Data/csv/')
PINS.update({
    'old_Caco-2.csv': (NPM_URL + 'Caco-2.csv',
                     '8a69ac4b68434439c8c44bc8d3f2e639285e1198a3144a449dbadc927e87b434'),
    'old_Caco-2_cp.csv': (NPM_URL + 'Caco-2_cp.csv',
                     '300948cc2073d32e2f8543334b55f436cb7022edbb9a7b7348061e1ca4d5e65d'),
    'old_MDCK.csv': (NPM_URL + 'MDCK.csv',
                     '607207d9e60233184ce44377d86d472c68df3a349304570c0f5b59527b49e3f1'),
    'old_RRCK.csv': (NPM_URL + 'RRCK.csv',
                     'c47748cb85fa26508186194dccedc6d8c57ed6bb46a02a4cefdf1d7b8e59d6ed'),
})
RAW = 'data/permeability_data/dataset/CycPeptMPDB_Peptide_All.csv'
RAW_SHA = '54e2be28199c0c3a8d6d0923192161d418eca8efd5c9b804e9bceae2faa52e51'
# Sorted (source, smiles) pairs from the project's processed 6,941-row table.
PRIOR_PAIRS_SHA = 'd258c9db6efea6215f88205db6a2c242b72a7274617a2e4f2d86a9b23b9e2ee4'
DEV = {'2020_Townsend', '2021_Kelly'}
AXES = ['graph', 'backbone', 'flat_graph', 'flat_backbone']
ASSAYS = ['Caco2', 'MDCK', 'RRCK']


def check(content, expected):
    if hashlib.sha256(content).hexdigest() != expected:
        raise ValueError('Input changed. Inspect release before re-screening.')
    return content


def inputs(base, name):
    url, pin = PINS[name]
    path = base / name
    if not path.exists():
        path.parent.mkdir(exist_ok=True, parents=True)
        with urlopen(url, timeout=120) as response:
            path.write_bytes(check(response.read(), pin))
    return check(path.read_bytes(), pin)


def read(content):
    return csv.DictReader(io.StringIO(content.decode('utf-8-sig')))


def present(cell):
    return cell.strip().lower() not in {'', 'na', 'n/a', 'none', 'nan', '-', '/', 'null'}


@lru_cache(None)
def graph(smiles):
    result = _keys(smiles)
    if result is None:
        return 'invalid_smiles', None
    return eligible(Chem.MolFromSmiles(result[0])), result[0]


@lru_cache(None)
def links(g):
    reason, mapping, backbone = structures(g)
    if reason or _keys(g)[1] != backbone:
        raise ValueError('Backbone mismatch')
    return {p: idx for p, idx in mapping if not graph(p)[0]}


def pepland_audit(base, raw):
    # Exact parent-dataset matches are stronger evidence of reuse than similarity.
    if inputs(base, 'pep_CycPeptMPDB_Peptide_All.csv') != raw:
        raise ValueError('PepADMET and AIO-Perm disagree on CycPeptMPDB')
    axes = ['PAMPA'] + ASSAYS
    original, secondary = {}, {}
    for dest, content in [(original, raw), (secondary, inputs(base, 'pep_nc-CPP.csv'))]:
        for assay in axes:
            dest[assay] = set()
        for r in read(content):
            for assay in axes:
                if present(r[assay]):
                    dest[assay].add((r['Source'], r['SMILES']))
    unified = [r['SMILES'] for r in read(inputs(base, 'pep_caco2_unified_new.csv')) if present(r['Caco2'])]
    missing = set(unified) - {smiles for source, smiles in original['Caco2']}
    result = {'pepland_source_smiles': {a:len(secondary[a]) for a in axes},
              'pepland_not_in_cycpeptmpdb': {a:len(secondary[a]-original[a]) for a in axes},
              'unified_caco2_smiles_rows': len(unified), 'unified_caco2_smiles_not_in_cycpeptmpdb':len(missing)}
    if missing or any(result['pepland_not_in_cycpeptmpdb'].values()):
        raise ValueError('Additional data require screening')
    return result


def primary_supplements(base, raw):
    # Use all published graph rows within each file for a deliberately
    # permissive upper bound. No assay value or assay presence is needed.
    extra = []
    for name, doi in PRIMARY.items():
        reader = csv.DictReader(io.StringIO(inputs(base, name).decode('utf-8-sig', errors='replace')))
        column, = [c for c in reader.fieldnames if c.strip().upper() in {'SMILE', 'SMILES'}]
        headers = [c for c in reader.fieldnames if re.search(r'caco|mdck|rrck|pampa', c, re.I)]
        rows = [r[column] or '' for r in reader]
        molecules = set()
        for smiles in rows:
            reason, g = graph(smiles)
            if not reason:
                molecules.add(g)
        choices = defaultdict(set)
        for g in sorted(molecules):
            for parent, position in links(g).items():
                choices[parent].add(position)
        n = sum(len(sites) >= 2 for sites in choices.values())
        if n:
            raise ValueError('A primary file has new candidate panels. Disaggregate by assay first.')
        extra.append(dict(doi=doi, assay_columns=headers, all_rows=len(rows),
                          eligible_unique=len(molecules), panels_upper_bound=n))
    # The original table IDs occur in the first column. Retain only IDs.
    pdf = inputs(base, 'hewSI.pdf')
    page = subprocess.run(['pdftotext', '-layout', '-f', '65', '-l', '65', '-', '-'],
                          input=pdf, check=True, capture_output=True).stdout.decode()
    ids = re.findall(r'^[ ]{0,25}([146](?:[.]\d)?)[ ]', page, re.M)
    archive_ids = [r['Original_Name_in_Source_Literature'].removeprefix('cpd.') for r in read(raw)
                   if r['Source'] == '2015_Hewitt' and present(r['Caco2'])]
    if len(ids) != 18 or sorted(ids) != sorted(archive_ids):
        raise ValueError('Hewitt paper compound IDs do not match')
    return dict(all_rows_per_source=extra,
                hewitt=dict(doi='10.1021/ja508766b.s001', table='S8', assay='Caco2',
                            matched_compound_ids=len(ids)))


NPM_COLS = ('Source', 'Citation', 'Endpoint', 'Standardized_Endpoint', 'Unit')


def npm_keys(row):
    return tuple(row[k].strip() for k in NPM_COLS)


def npm_recheck(base):
    def papp(name):
        return [r for r in read(inputs(base, name)) if r['Endpoint'].strip().startswith('Papp')]

    def signatures(rows):
        return {(npm_keys(r), r['SMILES'].strip()) for r in rows}

    result = {}
    for name, previous in [('caco_2.csv', ['old_Caco-2.csv', 'old_Caco-2_cp.csv']),
                           ('mdck.csv', ['old_MDCK.csv']), ('rrck.csv', ['old_RRCK.csv'])]:
        rows = papp(name)
        covered = signatures(rows)
        old = {}
        for other in previous:
            prior = signatures(papp(other))
            if prior - covered:
                raise ValueError('Additional NPMMP-DB data require screening')
            old[other] = dict(source_endpoint_graph_signatures=len(prior), absent_from_current=0)
        # Even if all stereochemical information is discarded in a diagnostic,
        # do any extra source-specific position pairs appear? Never use these
        # flattened pairs in the main counts or for scoring.
        sensitivity = {}
        for mode in ['original', 'standardized', 'flat_standardized']:
            choices = defaultdict(set)
            seen = set()
            for r in rows:
                smiles = r['SMILES' if mode == 'original' else 'Standardise_SMILES']
                reason, g = graph(smiles)
                if reason and not (mode == 'flat_standardized' and reason == 'unspecified_stereochemistry'):
                    continue
                if mode == 'flat_standardized':
                    g = Chem.MolToSmiles(Chem.MolFromSmiles(g), isomericSmiles=False)
                source = npm_keys(r)
                if (source, g) in seen:
                    continue
                seen.add((source, g))
                if mode == 'flat_standardized':
                    edges = {p: e[0] for p, e in edits_for(g)[0].items()}
                else:
                    edges = links(g)
                for parent, site in edges.items():
                    choices[source, parent].add(site)
            sensitivity[mode] = dict(Counter(key[0] for (key, parent), sites in choices.items()
                                             if len(sites) >= 2))
        result[name] = dict(prior_coverage=old, panels_by_source=sensitivity)
    return result


def screen(base, out, old):
    out.mkdir(exist_ok=True, parents=True)
    groups = defaultdict(list)
    pampa = defaultdict(list)
    inactive = Counter()
    with zipfile.ZipFile(io.BytesIO(inputs(base, 'aioperm.zip'))) as z:
        raw = check(z.read(RAW), RAW_SHA)
    secondary = pepland_audit(base, raw)
    primary = primary_supplements(base, raw)
    prior_pairs = []
    for r in read(raw):
        if present(r['PAMPA']):
            pampa['current'].append(r['SMILES'])
            if r['Version'] == '1.0':
                prior_pairs.append((r['Source'], r['SMILES']))
                pampa['prior'].append(r['SMILES'])
                if r['Source'] in DEV:
                    pampa['development'].append(r['SMILES'])
        for assay in ASSAYS:
            if present(r[assay]):
                key = ('CycPeptMPDB', assay, r['Source'], '', '', '', '')
                groups[key].append((r['ID'], r['SMILES']))
    check(json.dumps(sorted(prior_pairs), separators=(',', ':')).encode(), PRIOR_PAIRS_SHA)
    if old is not None:
        expected = [(r['source'], r['smiles']) for r in read(old.read_bytes())]
        if sorted(expected) != sorted(prior_pairs):
            raise ValueError('Local reference differs from CycPeptMPDB v1.0')
    for name, assay in zip(['caco_2.csv', 'mdck.csv', 'rrck.csv'], ASSAYS):
        for r in read(inputs(base, name)):
            if r['Assay'].replace('-', '').lower() != assay.lower():
                raise ValueError('Unexpected assay')
            if not r['Endpoint'].strip().startswith('Papp'):
                inactive[assay] += 1
                continue
            key = ('NPMMPD', assay) + npm_keys(r)
            groups[key].append((r['ID'], r['SMILES']))
    refs = {}
    for name, tokens in sorted(pampa.items()):
        refs[name] = [set() for _ in AXES]
        for s in sorted(set(tokens)):
            keys = _keys(s)
            if keys is None:
                raise ValueError('Invalid reference graph')
            for idx, value in enumerate(keys):
                refs[name][idx].add(value)
    summaries, panels = [], []
    for key, rows in sorted(groups.items()):
        info = dict(zip(['archive', 'assay', 'source', 'citation', 'endpoint', 'standardized_endpoint', 'unit'], key))
        graph_ids, choices, failures = defaultdict(set), defaultdict(dict), Counter()
        for rid, smiles in rows:
            failure, g = graph(smiles)
            if failure:
                failures[failure] += 1
                continue
            graph_ids[g].add(rid)
        for g in sorted(graph_ids):
            for p, position in links(g).items():
                choices[p][g] = position
        matched, binary, explicit = [], set(), set()
        for p, choices_for_p in sorted(choices.items()):
            if len(choices_for_p) < 2 or len(set(choices_for_p.values())) < 2:
                continue
            variants = sorted(choices_for_p)
            keys = [_keys(g) for g in variants]
            backbone = _keys(p)[1]
            assert all(k[1] == backbone for k in keys)
            if len(variants) == 2:
                binary.add(backbone)
            if p in graph_ids:
                explicit.add(backbone)
            overlaps = {name + '_' + axis: sum(k[i] in ref[i] for k in keys)
                        for name, ref in refs.items() for i, axis in enumerate(AXES)}
            item = dict(**info, parent=identity(p), backbone=identity(backbone, 'bb'),
                        observed=int(p in graph_ids), options=len(variants),
                        parent_ids='|'.join(sorted(graph_ids.get(p, set()))),
                        option_ids='|'.join('+'.join(sorted(graph_ids[g])) for g in variants),
                        option_graphs='|'.join(identity(g) for g in variants), **overlaps)
            matched.append(item)
            panels.append(item)
        summaries.append(dict(**info, rows=len(rows), rejected_rows=sum(failures.values()),
                              reasons=json.dumps(dict(failures), sort_keys=True), eligible_unique=len(graph_ids),
                              panels=len(matched), parent_observed=sum(x['observed'] for x in matched),
                              binary=sum(x['options'] == 2 for x in matched),
                              backbones=len(set(x['backbone'] for x in matched)),
                              binary_backbones=len(binary), explicit_backbones=len(explicit),
                              novel_vs_prior=len(set(x['backbone'] for x in matched if not x['prior_backbone'])),
                              novel_vs_current=len(set(x['backbone'] for x in matched if not x['current_backbone']))))
    # Across archives, count identical structural menu signatures only once.
    # This does not merge assays, pool outcomes, or declare source independence.
    by_assay = []
    for assay in ASSAYS:
        sub = [x for x in panels if x['assay'] == assay]
        selected = [s for s in summaries if s['assay'] == assay]
        by_assay.append(dict(assay=assay, groups=len(selected), groups_with_panels=sum(s['panels']>0 for s in selected),
                             unique_panel_signatures=len(set((x['parent'],x['option_graphs']) for x in sub)),
                             unique_backbones=len(set(x['backbone'] for x in sub)),
                             max_backbones_in_group=max(s['backbones'] for s in selected),
                             max_binary_backbones_in_group=max(s['binary_backbones'] for s in selected),
                             novel_vs_prior=len(set(x['backbone'] for x in sub if not x['prior_backbone'])),
                             novel_vs_current=len(set(x['backbone'] for x in sub if not x['current_backbone'])),
                             novel_vs_current_flat=len(set(x['backbone'] for x in sub if not x['current_flat_backbone']))))
    meta = dict(sources=PINS, raw_member=RAW, raw_sha256=RAW_SHA, prior_source_smiles_sha256=PRIOR_PAIRS_SHA,
                rdkit=rdBase.rdkitVersion, excluded_non_papp_npmmpd=dict(inactive),
                pampa_reference_rows={k:len(v) for k,v in pampa.items()},
                primary=primary, pepadmet=secondary, npmmpd=npm_recheck(base), assays=by_assay)
    write_csv(out / 'orthogonal_sources.csv', summaries)
    write_csv(out / 'orthogonal_panels.csv', panels)
    (out / 'orthogonal_screen.json').write_text(json.dumps(meta, indent=2, sort_keys=True)+'\n')
    print(json.dumps(by_assay, indent=2))


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--cache', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--prior', type=Path, help='Optional processed pampa.csv for independent verification')
    args = parser.parse_args()
    with rdBase.BlockLogs():
        screen(args.cache, args.out, args.prior)
