"""Follow up three known sources after the structure screen.

Verify publication and database field conventions. No outcome magnitudes,
rankings or fitted predictions are written to the report.
"""

import argparse
import csv
import hashlib
import io
import json
import math
import re
import statistics
import sys
from collections import defaultdict
from pathlib import Path
from urllib.request import Request, urlopen
from xml.etree import ElementTree as ET
from zipfile import ZipFile

import openpyxl
from rdkit import Chem

from screening import checked

SOURCES = {
    "thorpe": (
        "https://pmc-oa-opendata.s3.amazonaws.com/PMC11348715.1/PMC11348715.1.xml",
        "4c238c2059e8735fc5ecdb0b0e37b9da589ebdea6be7b2731d2183e5c6d2d350",
    ),
    "ghsource.zip": (
        "https://pmc-oa-opendata.s3.amazonaws.com/PMC10539501.1/41467_2023_41748_MOESM4_ESM.zip",
        "ae39df49f5787f944707a23f46682aa2953bc531c465477065714804b3eff8f8",
    ),
    "patUS4": (
        "https://patents.justia.com/patent/9409952",
        "acb3a6d74e4f85f42e35881d7e57f6fcb73b62dfcbe33e2420c6a9021be0026c",
    ),
}


def fetch(key, folder):
    url, pin = SOURCES[key]
    if folder and (folder / key).is_file():
        blob = (folder / key).read_bytes()
    else:
        with urlopen(Request(url, headers={"User-Agent": "Study-structure-audit/1"}), timeout=50) as r:
            blob = r.read(4000000)
    if hashlib.sha256(blob).hexdigest() != pin:
        raise ValueError("Source changed: " + key)
    return blob


def thorpe(june, folder):
    import pair_chemistry as pc

    root = ET.fromstring(fetch("thorpe", folder))
    rows = [
        ["".join(cell.itertext()).strip() for cell in row]
        for row in root.findall('.//table-wrap[@id="tab1"]//tr')
    ]
    if re.sub(r"\s+", "", rows[0][5]) != "logPapp":
        raise ValueError("Wrong table header")
    selected = {"1.4": "MC-4668", "1.2": "MC-4666", "1.3": "MC-4667"}
    table = {r[0].split(" ")[0]: r for r in rows if r[0].split(" ")[0] in selected}
    if len(table) != 3 or any(r[-1] != "4/4" or "±" not in r[5] for r in table.values()):
        raise ValueError("Table 1 mismatch")
    raw = checked(june, "june").decode("utf-8-sig")
    selected_rows = {
        r["Original_ID"]: r for r in csv.DictReader(io.StringIO(raw)) if r["ID"] in selected.values()
    }
    graphs = {}
    for name, rid in selected.items():
        r = selected_rows[name]
        if (
            r["ID"] != rid
            or "d4sc02758b" not in r["Link"].lower()
            or r["Endpoint"].strip() != "Minus_Log Papp"
            or r["Standardized_Endpoint"].strip() != "Log Papp"
        ):
            raise ValueError("Thorpe metadata mismatch")
        mean, sd = [float(t.replace("−", "-")) for t in table[name][5].split("±")]
        if not sd > 0 or not all(
            math.isclose(float(r[k]), mean, abs_tol=1e-8)
            for k in ("Value", "Standardized_Value", "No_symbol_Value")
        ):
            raise ValueError("Check reported sign convention")
        graphs[name] = pc.canonical(Chem.MolFromSmiles(r["SMILES"]))
    stripped = {pc.edits_for(g)[1] for g in graphs.values()}
    parent = Chem.MolFromSmiles(graphs["1.4"])
    options = defaultdict(list)
    for (n,) in parent.GetSubstructMatches(Chem.MolFromSmarts("[N;H1;R]")):
        changed = Chem.RWMol(parent)
        changed.AddBond(n, changed.AddAtom(Chem.Atom(6)), Chem.BondType.SINGLE)
        Chem.SanitizeMol(changed)
        (name,) = [label for label, g in graphs.items() if g == pc.canonical(changed)]
        options[name].append(n)
    if (
        len(stripped) != 1
        or set(options) != {"1.2", "1.3"}
        or sorted(map(len, options.values())) != [1, 2]
    ):
        raise ValueError("Thorpe equivalence mismatch")
    return {
        "doi": "10.1039/d4sc02758b",
        "table": 1,
        "records": selected,
        "canonical_parent": pc.identity(graphs["1.4"]),
        "backbone": pc.identity(stripped.pop(), "core"),
        "parent_n_indices_zero_based": dict(options),
        "ester_count": 4,
        "amide_count": 4,
        "reported_log_papp_means_with_sd": True,
        "censor_markers": False,
        "raw_endpoint_label": "Minus_Log Papp",
        "all_three_value_fields_equal_printed_log_papp": True,
    }


def ghosh(folder):
    filename = "Source Data/Main text_source data/Fig4 Source Data.xlsx"
    with ZipFile(io.BytesIO(fetch("ghsource.zip", folder))) as z:
        book = openpyxl.load_workbook(io.BytesIO(z.read(filename)), data_only=True)
    sheet = book["Fig4 b"]
    if [sheet[f"{c}3"].value for c in "BCDEF"] != ["set1", "set2", "set3", "Avg", "SEM"] or sheet[
        "A1"
    ].value != "Pe (x10^-6 cm/s)":
        raise ValueError("Pe worksheet heading changed")
    selected = {"10": 4, "10g": 12, "10h": 13, "10i": 14, "10j": 15, "10k": 16}
    unequal = []
    for label, i in selected.items():
        if str(sheet[f"A{i}"].value) != label:
            raise ValueError("Wrong row")
        entries = [sheet[f"{c}{i}"].value for c in "BCDEF"]
        if not all(type(x) in (int, float) and math.isfinite(x) and x > 0 for x in entries):
            raise ValueError("Missing, censored or nonpositive entry")
        if not math.isclose(statistics.mean(entries[:3]), entries[3], rel_tol=1e-6):
            unequal.append(label)
    return {
        "doi": "10.1038/s41467-023-41748-y",
        "workbook": filename,
        "sheet": "Fig4 b",
        "endpoint": "Pe (x10^-6 cm/s)",
        "rows": selected,
        "replicates": "B:D",
        "reported_average": "E",
        "reported_sem": "F",
        "all_numeric_and_positive": True,
        "explicit_censor_markers": False,
        "reported_average_differs_from_arithmetic_mean_rtol_1e_6": unequal,
    }


def chugai(mirror, folder):
    s = fetch("patUS4", folder).decode()
    tables = re.findall(r"<table\b.*?</table>", s, re.DOTALL | re.IGNORECASE)
    (seq,) = [t for t in tables if "TABLE 11-1<" in t]
    (assay,) = [t for t in tables if "iPAMPA Pe" in t and "TABLE 11-5" in t]
    names = set(re.findall(r"DP-\d+", assay))
    targets = {"DP-701", "DP-702"}
    point = set()
    for row in re.findall(r"<row.*?</row>", assay, re.DOTALL | re.IGNORECASE):
        if not any(name in row for name in targets):
            continue
        label, value = re.sub(r"<.*?>", "", row).split()
        if math.isfinite(float(value.replace("−", "-"))):
            point.add(label)
    if point != targets:
        raise ValueError("Missing point measurement")
    seqs = defaultdict(tuple)
    for row in re.findall(r"<row.*?</row>", seq, re.DOTALL | re.IGNORECASE):
        fields = re.sub(r"<.*?>", "", row).split()
        if fields and fields[0] in names:
            seqs[fields[0]] += tuple(fields[3:])
    if set(seqs) != names:
        raise ValueError("Incomplete ID match")
    sites = {}
    # Read left to right from the concatenated parts in Table 11-1.
    # The original column headers use a different, descending register.
    expected = ("D-Val", "Leu", "Thr", "MeAla", "Phe", "MeLeu", "Phe", "Asp", "pip")
    for name in sorted(targets):
        tokens = seqs[name]
        idx = tokens.index("MePhe")
        if tokens[:idx] + ("Phe",) + tokens[idx + 1 :] != expected:
            raise ValueError("Unexpected DP sequence")
        sites[name] = idx + 1
    if expected in seqs.values():
        raise ValueError("Parent found in patent table")
    subset = set()
    for line in checked(mirror, "lite").splitlines():
        row = json.loads(line)["row"]
        if row["Source"] == "2013_CHUGAI":
            subset.add(row["Original_Name_in_Source_Literature"])
    extras = names - subset
    # Diagnostic on the literal patent tokens, including five additional IDs.
    # Wrapped tokens, ambiguous abbreviations and typos may mask additional matches.
    by_parent = defaultdict(lambda: defaultdict(list))
    for name, tokens in sorted(seqs.items()):
        for i, tok in enumerate(tokens):
            clean = re.sub(r"^((?:D-|b-|g-)?)Me(?=[A-Z])", r"\1", tok)
            if clean != tok:
                p = tokens[:i] + (clean,) + tokens[i + 1 :]
                by_parent[p][tokens].append(name)
    groups = [
        sorted(n for nameset in g.values() for n in nameset) for g in by_parent.values() if len(g) >= 2
    ]
    return {
        "patent_family": "WO2013100132A1",
        "english_version": "US9409952B2",
        "sequence_table": "11-1",
        "pampa_table": "11-5",
        "endpoint": "iPAMPA Pe",
        "positions_in_concatenated_sequence_one_based": sites,
        "explicit_censor_markers": False,
        "common_parent_in_pampa_table": False,
        "same_protocol_reported": True,
        "plate_assignment_confirmed": False,
        "patent_ids": len(names),
        "mirror_ids": len(subset),
        "names_not_in_mirror": sorted(extras),
        "literal_sequence_diagnostic_groups": groups,
    }


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--root", type=Path, default=Path.cwd())
    p.add_argument("--june", type=Path)
    p.add_argument("--local", type=Path, help="Folder of optional source copies keyed by SOURCES")
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    sys.path.insert(0, str((a.root / "scripts").resolve()))
    results = {
        "source_pins": SOURCES,
        "thorpe": thorpe(a.june or a.root / "cache/public_source_recheck/swe.csv", a.local),
        "ghosh": ghosh(a.local),
        "chugai": chugai(a.root / "data/raw/litefold_pampa.jsonl", a.local),
    }
    with a.out.open("x", encoding="utf-8") as f:
        json.dump(results, f, indent=2)
        f.write("\n")


if __name__ == "__main__":
    main()
