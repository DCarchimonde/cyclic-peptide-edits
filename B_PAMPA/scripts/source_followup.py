"""Classify B97 omissions and link the six frozen B65 panels to NPMMP IDs.

All new checks use the pinned original supplements. No outcome field is
selected for scoring. Run from B_PAMPA. See results/source_followup/README.md.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
from pathlib import Path
import re
from zipfile import ZipFile

from rdkit import Chem, rdBase

import external_files
import npmmp_screen
import secondary_seal
import workbook_26 as book
from pair_chemistry import EDIT, edits_for


class JTStrings(book.Columns):
    """Read only the named structure column in worksheet six."""

    def __init__(self, log):
        super().__init__(set(), log, {"X": 1})
        self.missing = []

    def accept(self, at, text):
        if text.strip().lower() == "n/a":
            self.missing.append(at[1])
        super().accept(at, text)


def jt_review(raw: bytes) -> dict:
    if len(raw) != book.SIZE or hashlib.sha256(raw).hexdigest() != book.SHA:
        raise ValueError("Wrong workbook version")
    log = dict(bytes=0, visits=[], selected_cells=0, literals=0, elements=0)
    with ZipFile(io.BytesIO(raw)) as z:
        info, names = book.metadata(z)
        reader = book.Parts(z, names, log)
        jt = JTStrings(log)
        reader.parse("xl/worksheets/sheet6.xml", jt)
        book.resolve(reader, [jt])
    molecules = [Chem.MolFromSmiles(s) for s in jt.literal["X"]]
    if (any(m is None for m in molecules) or len(molecules) != 186 or
            sorted(jt.missing) != [20, 48] or jt.skipped["X"] != 2):
        raise ValueError("JT-7 coverage disagrees with B97")
    return dict(doi=book.DOI, sha256=book.SHA, b90_triggers=info["b90_triggers"],
                sheet=6, column="X", named_missing_cells=["X20", "X48"],
                missing_marker="n/a", available_strings=len(molecules),
                rows_with_target_motif=sum(m.HasSubstructMatch(EDIT) for m in molecules))


def secondary_review(raw: bytes) -> dict:
    if hashlib.sha256(raw).hexdigest() != secondary_seal.SOURCE_SHA:
        raise ValueError("Wrong NPMMP version")
    reader = csv.reader(io.StringIO(raw.decode("utf-8-sig"), newline=""), strict=True)
    header = next(reader)
    fields = ("Source", "Original_ID", "SMILES", "Assay", "Endpoint",
              "Standardized_Endpoint", "Description")
    cols = [header.index(field) for field in fields]
    records, protocols = {}, set()
    for i, row in enumerate(reader, 1):
        doi, name, smi, assay, original, standard, description = (row[j].strip() for j in cols)
        if doi != secondary_seal.DOI:
            continue
        if ((assay, original, standard) != ("PAMPA", "Minus_Log Peff", "Log Peff") or
                not re.fullmatch(r"ML[0-9]+", name)):
            raise ValueError("Unexpected endpoint or name")
        protocols.add(description)
        records[i] = name, external_files._keys(smi)[0]
    menus, selected, backbones = [], set(), set()
    for panel, (parent, children, sites) in sorted(secondary_seal.PANELS.items()):
        p_name, p_graph = records[int(parent)]
        selected.add(p_graph)
        names = []
        for child, site in zip(children.split(";"), sites.split("|"), strict=True):
            name, graph = records[int(child)]
            links, backbone = edits_for(graph)
            pn, vn, methyl, _ = links[p_graph]
            if (pn != int(site) or
                    (vn, methyl) not in npmmp_screen._ring_sites(Chem.MolFromSmiles(graph))):
                raise ValueError("Change disagrees with sealed panel")
            backbones.add(backbone)
            names.append(name)
            selected.add(graph)
        menus.append(dict(panel=panel, parent=p_name, variants=names))
    return dict(doi=secondary_seal.DOI, sha256=secondary_seal.SOURCE_SHA,
                rows=len(records), unique_ids=len({n for n, g in records.values()}),
                unique_graphs=len({g for n, g in records.values()}),
                description_count=len(protocols), original_endpoint="Minus_Log Peff",
                standardized_endpoint="Log Peff", panels=menus, panel_graphs=len(selected),
                panel_backbones=len(backbones),
                ml102_in_panels=any(n == "ML102" and g in selected for n, g in records.values()))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--workbook", type=Path, help="Pinned local PMC workbook")
    parser.add_argument("--npmmp", type=Path, help="Pinned local NPMMP PAMPA CSV")
    args = parser.parse_args()
    workbook = (args.workbook.read_bytes() if args.workbook else
                book.b90.obtain(book.VERSION, book.NAME, book.SIZE))
    npmmp = args.npmmp.read_bytes() if args.npmmp else npmmp_screen._download()[0]
    result = dict(rdkit=rdBase.rdkitVersion, workbook=jt_review(workbook),
                  secondary=secondary_review(npmmp), outcomes_scored=0)
    args.out.mkdir(exist_ok=True, parents=True)
    with (args.out / "source_checks.json").open("x", encoding="utf-8", newline="\n") as f:
        json.dump(result, f, indent=2, allow_nan=False)
        f.write("\n")
    print("Source checks complete")


if __name__ == "__main__":
    main()
