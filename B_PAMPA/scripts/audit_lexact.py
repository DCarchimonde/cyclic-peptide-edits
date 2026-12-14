"""Independent post-lock reconciliation of the 14 L'Exact records in B120.

Run with --root B_PAMPA --pdf l_exact_marion_PhD_2023.pdf --out audit.
Needs PyMuPDF, NumPy and RDKit. Nothing is downloaded or fitted.
PDF page numbers count the cover. The script writes no structure strings.
"""
import argparse
import csv
from decimal import Decimal
from hashlib import sha256
import json
from pathlib import Path
import re

import fitz
import numpy as np
from rdkit import Chem, rdBase

URL = 'https://usherbrooke.scholaris.ca/server/api/core/bitstreams/90ef1b64-e206-4fda-a0b3-f77c3f4206ae/content'
ARTICLE = '10.1016/j.bbamem.2023.184196'
LOCK = '3a931e69d76bae15d8ff113fbf87c55ab5a3eaee'
HASH = dict(pdf='ad34b6b8c237450d1a3b842e51d514e7b81e92ba2e4f8978c3392ed7f7b05bac',
            options='ef06e555a77382efb7d69c3415c24055169c1e679045a0f4e71508d786bb01d1',
            pampa='5f23a50103e6d43c9a5cea35b9c96df85207dbccbb0ea115d2664e9eb8af5732')
DEC = r'(\d+(?:\.\d+)?)'


def require(ok, message):
    if not ok:
        raise ValueError(message)


def read_csv(path):
    with path.open(encoding='utf-8-sig', newline='') as stream:
        return list(csv.DictReader(stream))


def unique(items, name):
    values = list(items)
    require(len(values) == 1, f'Expected one {name}, found {len(values)}')
    return values[0]


def measure(raw):
    match = re.fullmatch(DEC + r'\s*±\s*' + DEC, raw.strip())
    require(match is not None, 'Unexpected censoring, bound or value syntax')
    return tuple(map(Decimal, match.groups()))


def get_table(pdf):
    """Use physical row alignment in Supplementary Table 1, printed p. 83."""
    page = pdf[93]
    require('PAMPA -log(Pe)' in page.get_text(), 'Source scale changed')
    words = page.get_text('words')
    rows = {}
    for x, y, _, _, ml, *_ in words:
        if not re.fullmatch(r'ML\d+', ml) or x > 130:
            continue
        # ML index and sequence use fonts with slightly different baselines.
        nearby = sorted((w[0], w[4]) for w in words
                        if 130 <= w[0] < 285 and abs(w[1] - y) < 2.6)
        pieces = [token for _, token in nearby]
        require(len(pieces) >= 4 and ml not in rows, 'Malformed row ' + ml)
        rows[ml] = (''.join(pieces[:-3]).lower(), ' '.join(pieces[-3:]))
    require(len(rows) == 58, 'Source row count changed')
    return rows


def graph_key(mol):
    """Read the four existing residues in the source's direction, as drawn in Fig. 6.

    Start at the C4 linker nitrogen bonded to a carbonyl. Follow the ring
    through carbonyl, alpha carbon, then nitrogen. Classify the side chain
    from the actual off-ring component. No measurement or source ID enters.
    """
    ring = set(unique((a for a in mol.GetRingInfo().AtomRings() if len(a) == 17),
                      '17-membered ring'))
    atoms = list(mol.GetAtoms())
    z = lambda i: atoms[i].GetAtomicNum()
    neighbors = lambda i: {a.GetIdx() for a in atoms[i].GetNeighbors()}
    require(len(ring) == 17, 'Ring size')
    def carbonyl(i):
        return z(i) == 6 and any(z(j) == 8 and mol.GetBondBetweenAtoms(i, j)
                                .GetBondTypeAsDouble() == 2 for j in neighbors(i))
    # The first nitrogen is connected to both a methylene and an amide carbon.
    current = unique((i for i in ring if z(i) == 7 and
                      any(carbonyl(j) for j in neighbors(i)) and
                      any(z(j) == 6 and atoms[j].GetTotalNumHs() == 2
                          for j in neighbors(i) & ring)), 'linker anchor')
    anchor = current
    prev = None
    path = []
    for step in range(17):
        path.append(current)
        choices = (neighbors(current) & ring) - {prev}
        if step == 0:
            choices = [j for j in choices if carbonyl(j)]
        prev, current = current, unique(choices, 'ring continuation')
    require(set(path) == ring and current == anchor, 'Broken ring')
    require(all(z(i) == 6 and atoms[i].GetTotalNumHs() == 2 for i in path[13:]),
            'C4 spacer')
    cip = dict(Chem.FindMolChiralCenters(mol, includeUnassigned=True))
    require(len(cip) == 4, 'Chiral centre count')
    fragments = {'Cc1ccccc1':'phe', 'Cc1ccc(O)cc1':'tyr', 'CC(C)C':'leu', 'C':'ala'}
    names = []
    for j in range(1, 13, 3):
        co, alpha, n = path[j:j+3]
        require(carbonyl(co) and z(alpha) == 6 and z(n) == 7 and
                cip[alpha] == 'S', 'Unexpected constitution or stereochemistry')
        first = unique(neighbors(alpha) - ring, 'side-chain root')
        stack, part = [first], set()
        while stack:
            atom = stack.pop()
            part.add(atom)
            stack.extend(neighbors(atom) - ring - part)
        fragment = Chem.MolFragmentToSmiles(mol, sorted(part), rootedAtAtom=first)
        nm = neighbors(n) - ring
        if nm:
            methyl = unique(nm, 'N substituent')
            require(z(methyl) == 6 and atoms[methyl].GetTotalNumHs() == 3, 'N substituent')
        names.append(fragments[fragment] + ('(nme)' if nm else ''))
    return '-'.join(names + ['c4'])


def runs(mask, min_size=1):
    indices = np.flatnonzero(mask)
    return [g for g in np.split(indices, np.where(np.diff(indices) != 1)[0]+1)
            if len(g) >= min_size]


def pixels(pdf, page):
    image = unique(pdf[page-1].get_images(), 'embedded plot')
    pix = fitz.Pixmap(pdf, image[0])
    if image[1]:
        pix = fitz.Pixmap(pix, fitz.Pixmap(pdf, image[1]))
    return np.frombuffer(pix.samples, dtype=np.uint8).reshape(pix.height, pix.width, pix.n).astype(int)


def figure_checks(pdf):
    """Digitized figures are independent graphical checks on the same data.

    Page 95 is rasterized. ML06 is the orange bar. The ten green bars are
    ML46 to ML55 in numerical order, verified visually. The other three
    selected structures appear in Fig. 6 on page 79.
    """
    img = pixels(pdf, 95)
    require(img.shape == (453, 1275, 4), 'Supplementary Figure 1A scale')
    red, green, blue, alpha = img.transpose(2, 0, 1)
    dark = (img[:, :, :3].max(axis=2) < 100) & (alpha > 120)
    ticks = [g.mean() for g in runs(dark[:352, 89])]
    require(len(ticks) == 6, 'Supplementary Figure 1A ticks')
    scale = np.polyfit(ticks, np.arange(10, 4, -1), 1)
    supp = {}
    for labels, mask in [(['ML06'], (red-green > 50) & (green-blue > 15)),
                         (['ML'+str(i) for i in range(46, 56)],
                          (green-red > 50) & (green-blue > 15))]:
        cols = runs(mask.sum(axis=0) > 30, min_size=12)
        for ml, group in zip(labels, cols, strict=True):
            y = np.flatnonzero(mask[:, group].sum(axis=1) > len(group)/2)[0]
            # Border centre is one pixel above the first full colour row.
            supp[ml] = round(float(np.polyval(scale, y-1)), 3)
    # Page 78 has vector centre lines for the eleven rows of Fig. 5.
    paths = pdf[77].get_drawings()
    axis = unique((path['items'] for path in paths if len(path['items']) == 6), 'Fig. 5 axis')
    ticks = [line[1].x for line in axis[1:]]
    scale = np.polyfit(ticks, np.arange(5, 10), 1)
    centres = sorted((r.y0, r.x0) for r in (p['rect'] for p in paths)
                     if r.width < .01 and 6.0 < r.height < 6.2)
    fig5 = {ml:round(float(np.polyval(scale, x)), 3)
            for ml, (y, x) in zip(supp, centres, strict=True)}
    # Fig. 3, page 76, places ML03 and ML06 on the third and sixth rows.
    a = pixels(pdf, 76)
    require(a.shape == (463, 860, 3), 'Fig. 3 scale')
    ticks = [g.mean() for g in runs(a[400, :, 0] < 140)]
    scale = np.polyfit(ticks, np.arange(5, 11), 1)
    red, green, blue = a.transpose(2, 0, 1)
    orange = (red-blue > 55) & (red-green > 20)
    rows = runs(orange.sum(axis=1) > 20, min_size=5)
    require(len(rows) == 24, 'Fig. 3 bar count')
    fig3 = {}
    for i in (3, 6):
        y = int(rows[i-1].mean())
        left, right = runs(orange[y], min_size=6)
        x = (left[-1] + right[0]) / 2
        fig3[f'ML{i:02d}'] = round(float(np.polyval(scale, x)), 3)
    # Fig. 6 gives readable text values. Keep its differences from Table 1.
    fig6 = {ml:(m, e) for ml, m, e in re.findall(
        r'(ML\d+)\s*:\s*-\s*log\(Pe\)\s*=\s*' + DEC + r'\s*±\s*' + DEC,
        pdf[78].get_text())}
    require(set(fig6) == {'ML03', 'ML42', 'ML43'}, 'Fig. 6 labels')
    return fig3, fig5, fig6, supp


def run(root, pdf_path, out):
    inputs = dict(pdf=pdf_path, options=root/'results/transfer_freeze/options.csv',
                  pampa=root/'cache/b60/PAMPA.csv')
    for name, path in inputs.items():
        require(sha256(path.read_bytes()).hexdigest() == HASH[name], f'Changed {name} file')
    options = read_csv(inputs['options'])
    records = read_csv(inputs['pampa'])
    selected = {}
    for o in options:
        for role in ('parent', 'variant'):
            i = int(o[role+'_record'])
            key = o[role+'_id']
            require(selected.setdefault(i, key) == key, 'Record linked to multiple IDs')
    require(len(selected) == len(set(selected.values())) == 14, 'Check frozen records')
    with fitz.open(pdf_path) as pdf:
        table = get_table(pdf)
        f3, f5, f6, supp = figure_checks(pdf)
    source = [(i, r) for i, r in enumerate(records, 1) if r['Source'] == ARTICLE]
    require(len(source) == len(table) and {r['Original_ID'] for _, r in source} == set(table),
            'Database and source identifier sets differ')
    rows = []
    for i, key in sorted(selected.items()):
        row = records[i-1]
        require(row['Source'] == ARTICLE and row['Assay'] == 'PAMPA', 'Provenance mismatch')
        require(row['Endpoint'] == 'Minus_Log Peff' and
                row['Standardized_Endpoint'] == 'Log Peff', 'Endpoint mismatch')
        raw, std = [Chem.MolFromSmiles(row[k]) for k in ('SMILES','Standardise_SMILES')]
        require(Chem.MolToSmiles(raw) == Chem.MolToSmiles(std) and
                Chem.MolToInchiKey(raw) == row['InchiKey'], 'Raw graph mismatch')
        sequence = graph_key(raw)
        require(sequence == graph_key(std), 'Standardised graph mismatch')
        ml = unique((k for k, (seq, _) in table.items() if sequence == seq), 'table identity')
        require(ml == row['Original_ID'], f'Graph-linked ID mismatch at {i}')
        mean, spread = measure(table[ml][1])
        db_mean, db_spread = measure(row['Value'])
        value = Decimal(row['Standardized_Value'])
        require((mean, spread) == (db_mean, db_spread) and value == -mean, f'Value mismatch {ml}')
        fig_mean, fig_pm = f6.get(ml, ('', ''))
        delta = Decimal(fig_mean)-mean if fig_mean else ''
        rows.append(dict(record=i, frozen_id=key, npmmp_id=row['ID'], original_id=row['Original_ID'],
                         graph_match_ml=ml, stereo_centres_S=4, source_minus_logPe=mean,
                         source_plusminus=spread, npmmp_minus_logPe=db_mean, npmmp_plusminus=db_spread,
                         npmmp_logPe=value, standardized_error=value+mean, censor_mark=False,
                         fig3_est=f3.get(ml, ''), fig5_est=f5.get(ml, ''), supp_fig1A_est=supp.get(ml, ''),
                         fig6_minus_logPe=fig_mean, fig6_plusminus=fig_pm,
                         fig6_minus_table=delta))
    require(len({r['graph_match_ml'] for r in rows}) == len(rows), 'Repeated source identity')
    require(set(supp) | set(f6) == {r['graph_match_ml'] for r in rows}, 'Missing figure overlap')
    checks = {}
    for col in ('fig3_est', 'fig5_est', 'supp_fig1A_est'):
        diffs = [abs(r[col]-float(r['source_minus_logPe'])) for r in rows if r[col] != '']
        checks[col] = dict(count=len(diffs), max_abs_error=round(max(diffs), 3))
    result = dict(locked_commit=LOCK, sha256=HASH, source_pdf=URL,
                  thesis='https://hdl.handle.net/11143/20348', pdf_page=94, printed_page=83,
                  article_doi=ARTICLE, dataset_doi='10.6084/m9.figshare.26964259.v1',
                  source_ID_set_matches=True, source_ID_count=len(table),
                  selected_distinct_records=len(rows), graph_identified_and_value_matched=len(rows),
                  database_sign_errors=0, censor_marks=0, numerical_detection_limit=None,
                  detection_limit_note='No numerical PAMPA LOD identified in thesis methods or Table S1.',
                  plusminus_note='Source notation retained. No SD or SE interpretation imposed.',
                  figure_checks=checks,
                  exact_figure6_labels=sorted(f6), figure6_mean_disagreements=[
                      r['graph_match_ml'] for r in rows if r['fig6_minus_table'] not in ('', 0)],
                  versions=dict(rdkit=rdBase.rdkitVersion, numpy=np.__version__, pymupdf=fitz.VersionBind))
    out.mkdir(parents=True, exist_ok=True)
    with (out/'lexact_records.csv').open('w', newline='', encoding='utf-8') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    (out/'lexact_checks.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ('root', 'pdf', 'out'):
        parser.add_argument('--'+arg, type=Path, required=True)
    opts = parser.parse_args()
    run(opts.root, opts.pdf, opts.out)
