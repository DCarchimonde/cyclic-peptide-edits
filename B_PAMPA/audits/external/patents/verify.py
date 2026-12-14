"""Audit previously published source metadata. No permeability results are exported."""
import argparse
import ast
import csv
import hashlib
import itertools
import json
import os
import re
import subprocess
import unicodedata
import urllib.request
from collections import Counter
from decimal import Decimal
from pathlib import Path
from xml.etree import ElementTree as ET
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
SOURCES = json.loads((HERE / "manifest.json").read_text())
DOC = next(r for r in SOURCES if r["key"] == "Salveson2024SI")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def download(record, cache):
    file = cache / (record["key"] + Path(record["url"]).suffix)
    if not file.exists():
        with urllib.request.urlopen(record["url"], timeout=120) as response:
            buf = response.read()
        require(hashlib.sha256(buf).hexdigest() == record["sha256"], "Unexpected hash for " + file.name)
        file.write_bytes(buf)
    require(hashlib.sha256(file.read_bytes()).hexdigest() == record["sha256"], "Hash mismatch " + file.name)
    return file


def check_documents(cache):
    import fitz
    for source in SOURCES:
        file = download(source, cache)
        if file.suffix == ".pdf":
            with fitz.open(file) as pdf:
                pages = [unicodedata.normalize("NFKC", p.get_text("text")) for p in pdf]
            hits = [i for i,t in enumerate(pages,1) if re.search(r"P\s*A\s*M\s*P\s*A", t, re.I)]
            observed = (len(pages), sum(bool(t.strip()) for t in pages), hits)
            expected = (source["pages"], source["pages_with_text"], source["pampa_pages"])
            require(observed == expected, "Text extraction changed for " + file.name)
        print("verified", file.name)


def crosscheck(path):
    # These 12 identifiers are the 12 published Table 3 rows in their original order.
    # Lower-case l is printed as 1 in the Google Patents transcription. Preserve chirality.
    rows = [
        "a L L p l F", "BHF ML L p Ml F", "BHF l BHF p l F", "Ma l L p l F",
        "A L L P Ml F", "a l l p ML F", "Ma L BHF p l F", "A L BHF P ML F",
        "BHF L l P L F", "BHF l L p l F", "BHF L l p l F", "BHF L L P l F",
    ]
    notation = dict(a="dA", L="L", l="dL", ML="meL", Ml="Me_dL", P="P", p="dP",
                    BHF="bHph", Ma="Me_dA", A="A", F="F")
    reference, counts = {}, Counter()
    with path.open(newline="") as handle:
        for r in csv.DictReader(handle):
            counts[r["source"]] += 1
            if r["source"] == "2020_Townsend":
                key = tuple(ast.literal_eval(r["sequence"]))
                reference.setdefault(key, []).append(r["record_id"])
    matched = []
    for i, row in enumerate(rows, 1):
        ids = reference.get(tuple(notation[t] for t in row.split()), [])
        require(len(ids) == 1, f"Expected exactly one match for Table 3 no. {i}")
        matched.append(ids[0])
    return dict(US11001609B2_Table3_to_reference=matched,
                reference_counts={k:counts[k] for k in ("2020_Townsend","2020_Hosono","2013_CHUGAI")})


def read_mass_panels(cache):
    # Only the analytical LCMS panels are passed to OCR. Figure S12 is never requested.
    doc = ZipFile(download(DOC, cache))
    rels = {x.get("Id"): x.get("Target") for x in ET.fromstring(doc.read("word/_rels/document.xml.rels"))}
    root = ET.fromstring(doc.read("word/document.xml"))
    sample, pair, records = "", [], []
    for p in root.findall(".//{*}body/{*}p"):
        text = "".join(p.itertext())
        if re.search(r"^Analytical [UH]PLC and LCMS mass spectrum of ", text):
            sample, pair = text.split(" of ")[-1].strip(), []
        if not sample:
            continue
        for blip in p.findall(".//{*}blip"):
            name = rels[blip.get("{http://schemas.openxmlformats.org/officeDocument/2006/relationships}embed")]
            pair.append(name)
            if len(pair) != 2:
                continue
            raw = doc.read("word/" + name)
            output = subprocess.run(["tesseract","stdin","stdout","--psm","11"], input=raw, check=True,
                stdout=subprocess.PIPE, stderr=subprocess.DEVNULL,
                env={**os.environ, "OMP_THREAD_LIMIT": "1"}).stdout.decode()
            match = re.search(r"(?i)(?:calc\w*|exact|expected)\W*(?:mass?)?\W*(\d{3,4}\.\d+)", output)
            require(match, "Check calculated mass manually for " + sample)
            records.append(dict(sample=sample, backbone=re.match("[a-z]+", sample)[0],
                                mass=match[1], drawing=pair[0], spectrum=pair[1]))
            sample = ""
            break
    return records


def check_pairs(records):
    require(len(records) == len({r["sample"] for r in records}) == 76, "Expected 76 distinct IDs")
    same = [(x,y) for x,y in itertools.combinations(records,2)
            if x["backbone"] == y["backbone"] and "linear" not in (x["sample"] + y["sample"]).lower()]
    hits = [[x["sample"],y["sample"]] for x,y in same
            if abs(Decimal(x["mass"]) - Decimal(y["mass"])) <= Decimal("0.01")]
    return dict(total_entries=len(records), same_backbone_code_cyclic_pairs=len(same),
                same_backbone_code_and_mass_pairs=hits)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--reference",type=Path,help="B_PAMPA/data/processed/pampa.csv")
    parser.add_argument("--check-files",action="store_true")
    parser.add_argument("--ocr",action="store_true")
    parser.add_argument("--cache",type=Path,default=HERE/"cache")
    args=parser.parse_args()
    if args.ocr or args.check_files:
        args.cache.mkdir(parents=True,exist_ok=True)
    if args.check_files:
        check_documents(args.cache)
    with (HERE/"salveson_lcms.tsv").open(newline="") as handle:
        rows = list(csv.DictReader(handle,delimiter="\t"))
    if args.ocr:
        repeated = read_mass_panels(args.cache)
        require(repeated == rows,"Review OCR or source changes against salveson_lcms.tsv")
    result = check_pairs(rows)
    if args.reference:
        result.update(crosscheck(args.reference))
    print(json.dumps(result,indent=2))


if __name__ == "__main__":
    main()
