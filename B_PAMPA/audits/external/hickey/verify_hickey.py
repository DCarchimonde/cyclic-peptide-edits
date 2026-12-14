"""Verify the Hickey 12/13/14 PAMPA panel from the ACS supporting PDF."""

import argparse
import csv
import hashlib
import io
import json
import re
import subprocess
import sys
from decimal import Decimal
from pathlib import Path
from urllib.request import Request, urlopen
from xml.etree import ElementTree as ET

from rdkit import Chem, rdBase
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

DOI = "10.1021/acs.jmedchem.6b00222"
URLS = {
    "SI": "https://ndownloader.figshare.com/files/5286466",
    "database_paper": "https://pmc-oa-opendata.s3.amazonaws.com/PMC10091415.1/PMC10091415.1.xml",
    "mirror": "https://huggingface.co/datasets/LiteFold/CycPepMPDB/resolve/0a897997d32c66c1570490d77b15ffbc4abf3410/tables/peptide_cycpeptmpdb_CycPeptMPDB_Peptide_Assay_PAMPA.csv.jsonl",
}
PINS = {
    "SI": "c0e944975ab8ac6c64b03b8de4dd3429ef18c1a37cf7ce52e5251813346cc7cc",
    "database_paper": "40c66d758d87034d1524e4c4a028ff96fe0c2e7b0b985071fa329d2ebbb1b7ff",
    "mirror": "af478487cffd11d79d0554662fccff40d4bdba9377d70d9ea6087a46db33db20",
    "snapshot": "7993ebce90c21d5542e65ac3a6a62aab5b83b712d3d6ebed1bdeec21f3307f9f",
}
NAMES = {12: "c*[PLLGF]", 13: "c*[PLL-Sar-F]", 14: "c*[PLLG-MePhe]"}
IDS = {12: "1832", 13: "1833", 14: "1834"}


def read(key, file=None):
    if file is None:
        req = Request(URLS[key], headers={"User-Agent": "Hickey-article-audit/1"})
        with urlopen(req, timeout=90) as r:
            data = r.read(50000000)
    else:
        data = file.read_bytes()
    if hashlib.sha256(data).hexdigest() != PINS[key]:
        if key != "snapshot":
            raise ValueError("Unexpected revision: " + key)
        normalized = data.replace(b"\r\n", b"\n")
        if PINS[key] not in {
            hashlib.sha256(b).hexdigest() for b in (normalized, normalized.replace(b"\n", b"\r\n"))
        }:
            raise ValueError("Snapshot differs from reference")
    return data


def pages(pdf, start, stop):
    raw = subprocess.run(
        ["pdftotext", "-layout", "-enc", "UTF-8", "-f", str(start), "-l", str(stop), "-", "-"],
        input=pdf,
        check=True,
        capture_output=True,
    ).stdout.decode("utf-8")
    return raw.replace("\uf06d", "µ").replace("μ", "µ")


def si_values(pdf):
    section = pages(pdf, 19, 20).split("Aqueous solubility protocol")[0]
    normalized = " ".join(section.split())
    needles = (
        "PAMPA methodology",
        "Supplementary Table 14.",
        "PAMPA (-Log Pe)",
        "recovery (%)",
        "10 µM",
        "1.8% (w/v) of lecithin in dodecane",
        "10 mM, pH 7.4",
        "R.T.",
        "16 h; 150 rpm",
        "0.1%",
        "PBS",
    )
    if any(item not in normalized for item in needles):
        raise ValueError("Review SI protocol or column headings")
    rows = {}
    for no, name in NAMES.items():
        ref = " ".join(pages(pdf, no + 1, no + 1).split())
        if not (
            f"Supplementary Table {no - 4}:" in ref
            and f"for {no}, {name}a" in ref
            and "thiophenol ring-opened" in ref
        ):
            raise ValueError("Wrong ring-opened compound")
        if f"Compound {no}" not in pages(pdf, no + 33, no + 33):
            raise ValueError("Inspect compound drawing on the original page")
        pattern = (
            r"^\s*" + re.escape(name) + r"a\s+" + str(no) + r"\s+([0-9]+\.[0-9]+)\s+([0-9]+\.[0-9]+)\s*$"
        )
        ((value, recovery),) = re.findall(pattern, section, re.MULTILINE)
        rows[no] = (Decimal(value), Decimal(recovery))
    return rows


def check_unit(raw):
    paragraphs = [" ".join("".join(p.itertext()).split()) for p in ET.fromstring(raw).findall(".//p")]
    # Paired values in the database paper establish the logarithm base and reference unit.
    normalized = [p.replace("−", "-").replace("–", "-").replace(" ", "") for p in paragraphs]
    if not any("-6.00(1.0×10-6cm/s)" in p for p in normalized):
        raise ValueError("Verify the CycPeptMPDB log convention")


def from_drawing(no):
    # Transcription of SI S45-S47, clockwise from the Pro nitrogen.
    # The two linker carbons carry CH2-S-Ph and C(O)NH-tBu, respectively.
    gly_n = "N(C)" if no == 13 else "N"
    phe_n = "N(C)" if no == 14 else "N"
    smi = (
        "N12CCC[C@H]1C(=O)N[C@@H](CC(C)C)C(=O)N[C@@H](CC(C)C)C(=O)"
        + gly_n
        + "CC(=O)"
        + phe_n
        + "[C@@H](Cc1ccccc1)C(=O)N[C@@H](CSc1ccccc1)[C@H]2C(=O)NC(C)(C)C"
    )
    return Chem.MolFromSmiles(smi)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", type=Path, default=Path.cwd(), help="B_PAMPA directory")
    parser.add_argument("--si", type=Path, help="Optional local jm6b00222_si_001.pdf")
    parser.add_argument("--db-paper", type=Path, help="Optional local PMC10091415.1.xml")
    parser.add_argument("--mirror", type=Path, help="Override the project mirror path")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    sys.path.insert(0, str((args.root / "scripts").resolve()))
    import pair_chemistry as pc
    from public_source_recheck import structures

    measurements = si_values(read("SI", args.si))
    check_unit(read("database_paper", args.db_paper))
    raw = args.mirror or args.root / "data/raw/litefold_pampa.jsonl"
    mirror = {}
    for l in read("mirror", raw if raw.is_file() else None).splitlines():
        r = json.loads(l)["row"]
        if r["ID"] in IDS.values():
            if r["ID"] in mirror:
                raise ValueError("Duplicated mirror ID")
            mirror[r["ID"]] = r
    data = read("snapshot", args.root / "data/processed/pampa.csv")
    old = {
        r["record_id"].split(":")[-1]: r for r in csv.DictReader(io.StringIO(data.decode("utf-8-sig")))
    }
    graphs = {n: pc.canonical(from_drawing(n)) for n in NAMES}
    rows = []
    for n, rid in IDS.items():
        m = mirror[rid]
        s = old[rid]
        minuslog, recovery = measurements[n]
        if (
            m["Source"] != s["source"]
            or m["Source"] != "2016_Hickey"
            or m["Original_Name_in_Source_Literature"] != f"{NAMES[n]} ({n})"
        ):
            raise ValueError("Source or compound identity mismatch")
        if not (
            -minuslog == Decimal(m["PAMPA"]) == Decimal(s["target"])
            and Decimal(m["R_PAMAP"]) == recovery
            and s["endpoint"] == "PAMPA_log10_cm_per_s"
            and s["label_relation"] == "eq"
            and not any((s["detection_limit_notes"], m["Detection_Limit_1"], m["Detection_Limit_2"]))
        ):
            raise ValueError("Check sign, recovery or censoring")
        g = graphs[n]
        if any(pc.canonical(Chem.MolFromSmiles(sm)) != g for sm in (m["SMILES"], s["smiles"])):
            raise ValueError("Published structure differs from database")
        error, links, core = structures(g)
        if error or core != graphs[12] or (n == 12 and links):
            raise ValueError("Unexpected backbone")
        site = None
        if n != 12:
            ((parent, site),) = links
            if parent != graphs[12]:
                raise ValueError("Unexpected common parent")
        rows.append(
            {
                "compound": n,
                "sequence": NAMES[n],
                "CycPeptMPDB_id": rid,
                "SI_drawing_page": f"S{n + 33}",
                "formula": CalcMolFormula(from_drawing(n)),
                "graph": pc.identity(g),
                "parent_n_zero_based": site,
                "SI_minus_log_Pe": str(minuslog),
                "SI_recovery_percent": str(recovery),
                "database_log10_Pe_cm_per_s": str(-minuslog),
                "relation": s["label_relation"],
            }
        )
    if rows[1]["parent_n_zero_based"] == rows[2]["parent_n_zero_based"]:
        raise ValueError("Repeated methylation site")
    gap = measurements[14][0] - measurements[13][0]
    result = {
        "publication_doi": DOI,
        "SI_doi": DOI + ".s001",
        "sources": URLS,
        "sha256": PINS,
        "method_page": "S19",
        "table": "Supplementary Table 14, S19-S20",
        "rdkit": rdBase.rdkitVersion,
        "drawing_check": "Manual transcription of S45-S47 matches canonical isomeric graphs in both archives.",
        "conditions": "One protocol in S19 covers Table 14. Plate and batch IDs are not supplied.",
        "unit_basis": "SI reports minus log Pe. CycPeptMPDB defines the decimal log relative to cm/s.",
        "higher_permeability": 13 if gap > 0 else 14 if gap < 0 else None,
        "log10_gap_13_minus_14": str(gap),
        "Pe_ratio_from_rounded_points": round(10 ** float(gap), 5),
        "records": rows,
    }
    with args.out.open("x", encoding="utf-8") as f:
        json.dump(result, f, indent=2)
        f.write("\n")


if __name__ == "__main__":
    main()
