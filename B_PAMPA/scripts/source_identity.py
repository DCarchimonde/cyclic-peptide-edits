"""Resolve the two B91 assay headings and cross-reference the Ghosh panel."""
import argparse
import csv
import hashlib
import io
import json
from pathlib import Path
import time
from zipfile import ZipFile

from rdkit import rdBase
import external_files as ref
import source_inventory as inv
import workbook_recovery as recovery
import workbook_sections as sections


class HeadingCheck(sections.PeptideCells):
    # Only the title and two panel headings can assign the assay sections.
    expected = {1: "Fig. S21 Membrane permeability measured by PAMPA (a) and Caco-2 (b).",
                4: "Panel a", 15: "Panel b"}

    def accept(self, row, text):
        self.values[row] = text.strip() == self.expected[row]


def review_sections(raw):
    if hashlib.sha256(raw).hexdigest() != sections.PIN:
        raise ValueError("B91 source changed")
    _, groups = sections.sections(raw)
    with ZipFile(io.BytesIO(raw)) as z:
        obs = HeadingCheck(HeadingCheck.expected, headings=True)
        sections.scan(z, "xl/worksheets/sheet33.xml", obs, time.monotonic() + 85.)
    if set(obs.values) != set(obs.expected) or not all(obs.values.values()):
        raise ValueError("Panel headings changed")
    return dict(doi=inv.DOI, workbook_sha256=sections.PIN, sheet=33,
                headings=["A1", "A4", "A15"], panel_a_PAMPA=sorted(groups[0]),
                panel_b_Caco2=sorted(groups[1]))


def overlap(snapshot, mirror):
    raw = snapshot.read_bytes().replace(b"\r\n", b"\n")
    if ref.SNAPSHOT not in {ref._blob(raw), ref._blob(raw.replace(b"\n", b"\r\n"))}:
        raise ValueError("Snapshot changed")
    old = {}
    for record in csv.DictReader(io.StringIO(raw.decode("utf-8-sig"), newline="")):
        if record["source"] in {"2020_Hosono", "2015_Wang"}:
            key = ref._keys(record["smiles"])[0]
            old.setdefault(key, []).append(record["record_id"])
    raw = mirror.read_bytes()
    if hashlib.sha256(raw).hexdigest() != ref.MIRROR:
        raise ValueError("Mirror changed")
    maps = {"2023_Ghosh": {}, "2020_Hosono": {}, "2015_Wang": {}}
    panel = {"10", "10g", "10h", "10i", "10j", "10k"}
    for line in raw.splitlines():
        row = json.loads(line)["row"]
        src, name = row["Source"], row["Original_Name_in_Source_Literature"]
        if src not in maps or (src == "2023_Ghosh" and name not in panel):
            continue
        graph = ref._keys(row["SMILES"])[0]
        maps[src].setdefault(graph, []).append(name)
    result = []
    for graph, names in maps["2023_Ghosh"].items():
        for name in names:
            result.append(dict(ghosh=name, hosono=maps["2020_Hosono"].get(graph, []),
                               wang=maps["2015_Wang"].get(graph, []),
                               snapshot_records=sorted(old.get(graph, []))))
    if len(result) != len(panel) or {r["ghosh"] for r in result} != panel:
        raise ValueError("Incomplete compound roster")
    return dict(snapshot_blob=ref.SNAPSHOT, mirror_sha256=ref.MIRROR,
                exact_stereo_links=sorted(result, key=lambda row: row["ghosh"]))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--book91", type=Path, help="Local B91 workbook")
    parser.add_argument("--data", type=Path, default=ref.ROOT / "data")
    args = parser.parse_args()
    shared = overlap(args.data / "processed/pampa.csv", args.data / "raw/litefold_pampa.jsonl")
    raw = (args.book91.read_bytes() if args.book91 else
           recovery.obtain(inv.VERSION, inv.FILE, inv.MAX_BYTES))
    result = dict(rdkit=rdBase.rdkitVersion, assay_sections=review_sections(raw),
                  overlap=shared, outcomes_scored=0)
    args.out.mkdir(parents=True, exist_ok=True)
    with (args.out / "source_identity.json").open("x", encoding="utf-8", newline="\n") as f:
        json.dump(result, f, indent=2, allow_nan=False)
        f.write("\n")
    print("Source identity checks complete")


if __name__ == "__main__":
    main()
