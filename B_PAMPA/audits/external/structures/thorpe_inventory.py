"""Enumerate the products in Thorpe et al., Fig. 2B using structure only."""

import argparse
import csv
import io
import json
import sys
from collections import defaultdict
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import Descriptors

from screening import checked, write_table

# Manual transcription checked against Fig. 2B. M = NMe, H = NH, O = ester O.
# Entries give figure position 1 through 8, followed by printed MW.
FIGURE = "https://pmc-oa-opendata.s3.amazonaws.com/PMC11348715.1/d4sc02758b-f2.jpg"
SHA256 = "bda8ef23743db0756dde15b26585598816331e307a84bbc461d531489f14148f"
ROWS = {
    "ent-vert": ("MOMOMOMO", 853.11),
    "1.1": ("MOHOMOMO", 839.08),
    "1.2": ("MOHOHOMO", 825.05),
    "1.3": ("MOHOMOHO", 825.05),
    "1.4": ("MOHOHOHO", 811.03),
    "1.5": ("HOHOHOHO", 797.00),
    "2.1": ("MOMHMOMO", 851.56),
    "2.2": ("MOMHMHMO", 851.14),
    "2.3": ("MOMHMOMH", 851.14),
    "2.4": ("MHMHMOMH", 850.16),
    "2.5": ("MHMHMHMH", 849.17),
    "3.1": ("MOMMMOMO", 866.15),
    "3.2": ("MOMMMMMO", 879.19),
    "3.3": ("MOMMMOMM", 879.19),
    "3.4": ("MMMMMOMM", 892.24),
    "3.5": ("MMMMMMMM", 905.28),
    "4.1": ("MMMMMMMM", 905.28),
    "4.2": ("HMMMMMMM", 891.25),
    "4.3": ("HMHMMMMM", 877.23),
    "4.4": ("HMMMHMMM", 877.23),
    "4.5": ("HMHMHMMM", 863.20),
    "4.6": ("HMHMHMHM", 849.17),
    "5.1": ("MMMMMMMM", 905.28),
    "5.2": ("MHMMMMMM", 891.25),
    "5.3": ("MHMMMMMH", 877.23),
    "5.4": ("MMMHMMMH", 877.23),
    "5.5": ("MHMHMMMH", 863.20),
    "5.6": ("MHMHMHMH", 849.17),
}


def make(pattern, pc):
    # Fig. 2A numbers the ring opposite to traversal N -> C-alpha -> C(O).
    units = []
    for k in (1, 8, 7, 6, 5, 4, 3, 2):
        x = pattern[k - 1]
        units.append(("O" if x == "O" else "N") + ("1" if k == 1 else "") + ("(C)" if x == "M" else ""))
        units.append("[C@H](C)" if k % 2 else "[C@@H](CCCCC)")
        units.append("C(=O)" if k != 2 else "C1=O")
    mol = Chem.MolFromSmiles("".join(units))
    centers = [x[1] for x in Chem.FindMolChiralCenters(mol, includeUnassigned=True)]
    if (
        pc.eligible(mol)
        or centers != ["R", "S"] * 4
        or [len(r) for r in mol.GetRingInfo().AtomRings()] != [24]
    ):
        raise ValueError("Check backbone stereochemistry")
    return pc.canonical(mol)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--root", type=Path, default=Path.cwd())
    p.add_argument("--june", type=Path)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    sys.path.insert(0, str((a.root / "scripts").resolve()))
    import pair_chemistry as pc
    import thorpe_panels as b40

    source = a.june or a.root / "cache/public_source_recheck/swe.csv"
    archive = {
        r["Original_ID"]: pc.canonical(Chem.MolFromSmiles(r["SMILES"]))
        for r in csv.DictReader(io.StringIO(checked(source, "june").decode("utf-8-sig")))
        if "d4sc02758b" in r["Link"].lower()
    }
    graphs = {name: make(pat, pc) for name, (pat, _) in ROWS.items()}
    if len(archive) != 7 or not all(graphs[n] == g for n, g in archive.items()):
        raise ValueError("NPMMP cross-check failed")
    prior = b40.build()[0]
    if len(prior) != 6 or not all(graphs[n] == g for n, g in prior.items()):
        raise ValueError("B40 cross-check failed")
    aliases = defaultdict(list)
    for n, g in graphs.items():
        aliases[g].append(n)

    def labels(g):
        return "|".join(aliases.get(g, []))

    menus = defaultdict(dict)
    cores = {}
    for g in aliases:
        edits, cores[g] = pc.edits_for(g)
        for par, edit in edits.items():
            menus[par][g] = edit[0]
    report = []
    for name, (pattern, mass) in ROWS.items():
        g = graphs[name]
        molecular_weight = round(Descriptors.MolWt(Chem.MolFromSmiles(g)), 2)
        options = sorted(labels(x) for x in menus.get(g, {}))
        report.append(
            {
                "compound": name,
                "figure_positions": pattern,
                "compound_id": pc.identity(g),
                "core_id": pc.identity(cores[g], "core"),
                "ester_count": pattern.count("O"),
                "NMe_count": pattern.count("M"),
                "figure_MW": mass,
                "rdkit_MW": molecular_weight,
                "MW_discrepancy": abs(mass - molecular_weight) > 0.05,
                "npmmp_graph_match": name in archive,
                "options": len(options),
                "products": ";".join(options),
            }
        )
    multi = {
        labels(g) or pc.identity(g): sorted(labels(x) for x in v) for g, v in menus.items() if len(v) > 1
    }
    singles = {
        labels(g): labels(next(iter(v))) for g, v in menus.items() if len(v) == 1 and g in aliases
    }
    if any(len(set(v.values())) != len(v) for v in menus.values()):
        raise ValueError("Nonunique site mapping")
    status = {
        "doi": "10.1039/d4sc02758b",
        "figure": FIGURE,
        "figure_sha256": SHA256,
        "figure_rows": len(ROWS),
        "distinct_graphs": len(aliases),
        "distinct_cores": len(set(cores.values())),
        "duplicate_labels": [v for v in aliases.values() if len(v) > 1],
        "menus": multi,
        "observed_menus": sorted(labels(g) for g in aliases if len(menus.get(g, {})) > 1),
        "observed_menu_cores": len({cores[g] for g in aliases if len(menus.get(g, {})) > 1}),
        "distinct_inferred_product_pairs": len(
            {frozenset(v) for g, v in menus.items() if len(v) > 1 and g not in aliases}
        ),
        "B40_exact_matches": sorted(prior),
        "inferred_only_menus": sum(g not in aliases and len(v) > 1 for g, v in menus.items()),
        "observed_single_options": singles,
        "MW_flags": [r["compound"] for r in report if r["MW_discrepancy"]],
        "NPMMP_exact_matches": sorted(archive),
    }
    a.out.mkdir(parents=True, exist_ok=True)
    write_table(a.out, "thorpe_positions.csv", report)
    with (a.out / "thorpe_inventory.json").open("x", encoding="utf-8") as f:
        json.dump(status, f, indent=2)
        f.write("\n")


if __name__ == "__main__":
    main()
