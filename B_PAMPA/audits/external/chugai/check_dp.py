"""Reconcile two archived records against patent tables. No new structures are generated."""
import argparse
import ast
import csv
import hashlib
import json
import math
import re
from pathlib import Path
from urllib.request import Request, urlopen
from xml.etree import ElementTree as ET

from rdkit import Chem
from rdkit.Chem import Descriptors, rdMolDescriptors

US = ("https://patents.justia.com/patent/9409952",
      "acb3a6d74e4f85f42e35881d7e57f6fcb73b62dfcbe33e2420c6a9021be0026c")
EP = ("https://patentimages.storage.googleapis.com/56/91/10/6bd88e89d6acb8/EP3974563A1.pdf",
      "dd43c692c0119113b84415e1a6d24c5355deb24bd3ea4e1be8c5e42b54915842")
LITE = ("https://huggingface.co/datasets/LiteFold/CycPepMPDB/resolve/0a897997d32c66c1570490d77b15ffbc4abf3410/"
        "tables/peptide_cycpeptmpdb_CycPeptMPDB_Peptide_Assay_PAMPA.csv.jsonl",
        "af478487cffd11d79d0554662fccff40d4bdba9377d70d9ea6087a46db33db20")
# EP3974563A1, PDF pp.580 and 771, visual transcription. Sites are 1-based from D-Val.
EP_PAIR = {"DP-701": ("666", [4, 6, 7], 3.1e-5), "DP-702": ("667", [4, 5, 6], 2.5e-5)}
MONOMER = {"D-Val":"dV", "Leu":"L", "Thr":"T", "MeAla":"meA", "Phe":"F",
           "MeLeu":"meL", "MePhe":"meF", "Asp":"D", "pip":"-pip"}


def require(ok, detail):
    if not ok:
        raise ValueError(detail)


def read(path, source):
    url, digest = source
    if path.is_file():
        content = path.read_bytes()
    else:
        with urlopen(Request(url, headers={"User-Agent":"Study-structure-audit/1"}), timeout=100) as r:
            content = r.read()
    require(hashlib.sha256(content).hexdigest() == digest, f"Check source version {path}")
    return content


def tables(text):
    parts = re.findall(r"<table\b.*?</table>", text, flags=re.I|re.S)

    def cells(key):
        (table,) = [t for t in parts if "TABLE " + key + "<" in t]
        for r in re.findall(r"<row.*?</row>", table, flags=re.I|re.S):
            if "mw<" in r or "DP-701<" in r or "DP-702<" in r:
                yield [v.text or "" for v in ET.fromstring(r).findall("entry")]

    seq = {k:[] for k in EP_PAIR}
    for row in cells("11-1"):
        if row[1] == "mw":
            header = row[3:]
        else:
            require(row[1:3] == ["1016.3","8.6"] and len(row[3:]) == len(header), "MW or columns")
            seq[row[0]].extend((col, word) for col,word in zip(header,row[3:]) if word)
    values = {r[-2]:float(r[-1].replace("−","-")) for r in cells("11-5")}
    return seq, values


def graph(mol, sites):
    # Read the 25-membered ring in N-to-C sequence order, starting after the Asp side-chain carbonyl.
    ring = list(max(mol.GetRingInfo().AtomRings(), key=len))
    at = mol.GetAtomWithIdx
    require(len(ring) == 25, "Macrocycle size")
    (ch2,) = [i for i in ring if at(i).GetTotalNumHs() == 2]
    if at(ring[(ring.index(ch2)+1)%25]).GetTotalNumHs() != 0:
        ring.reverse()
    first = (ring.index(ch2)+2)%25
    ring = ring[first:]+ring[:first]
    require("".join(at(i).GetSymbol() for i in ring) == "NCC"*8+"C", "Backbone order")
    require(all(mol.GetBondBetweenAtoms(i,j).GetBondTypeAsDouble() == 1
                for i,j in zip(ring,ring[1:]+ring[:1])), "Ring bond order")

    def branch(i):
        roots = [a.GetIdx() for a in at(i).GetNeighbors() if a.GetIdx() not in ring]
        if not roots:
            return "", None
        (root,) = roots
        seen, queue = set(ring), [i]
        while queue:
            for a in at(queue.pop()).GetNeighbors():
                if a.GetIdx() not in seen:
                    seen.add(a.GetIdx())
                    queue.append(a.GetIdx())
        fragment = Chem.MolFragmentToSmiles(mol,sorted(seen-set(ring)),rootedAtAtom=root)
        if mol.GetBondBetweenAtoms(i,root).GetBondTypeAsDouble() == 2:
            fragment = "=" + fragment
        return fragment, root

    arms, anchors = zip(*(branch(i) for i in ring))
    require(arms[1:23:3] == ("C(C)C","CC(C)C","C(C)O","C","Cc1ccccc1",
                             "CC(C)C","Cc1ccccc1","C(=O)N1CCCCC1"), "Side chains or Asp cap")
    require(arms[2:21:3] == ("=O",)*7 and arms[23:] == ("","=O"), "Carbonyl placement")
    require(arms[0:22:3] == tuple("C" if i in sites else "" for i in range(1,9)), "NMe positions")
    cip = dict(Chem.FindMolChiralCenters(mol, includeUnassigned=True, useLegacyImplementation=False))
    require(len(cip) == 9 and "".join(cip.get(i,"?") for i in ring[1:23:3]) == "RSSSSSSS"
            and cip.get(anchors[7]) == "R", "Stereochemistry")
    require(rdMolDescriptors.CalcMolFormula(mol) == "C54H81N9O10" and
            round(Descriptors.MolWt(mol),1) == 1016.3, "Formula or average molecular weight")
    return Chem.MolToInchiKey(mol)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("project",type=Path,help="Path to B_PAMPA")
    parser.add_argument("--us",type=Path,default=Path("US9409952B2.html"))
    parser.add_argument("--ep",type=Path,default=Path("EP3974563A1.pdf"))
    args = parser.parse_args()
    read(args.ep, EP)  # fixes the version of the two visually reviewed images
    seq, pe = tables(read(args.us,US).decode())
    raw = read(args.project/"data/raw/litefold_pampa.jsonl",LITE)
    by_id = {r["ID"]:r for line in raw.splitlines() if (r:=json.loads(line)["row"])["ID"] in ("666","667")}
    with (args.project/"data/processed/pampa.csv").open() as f:
        project = {r["molecule_id"]:r for r in csv.DictReader(f)}
    out = {}
    for dp,(ident,sites,ep_pe) in EP_PAIR.items():
        a,b = by_id[ident],project["CycPeptMPDB:"+ident]
        require(a["Original_Name_in_Source_Literature"] == dp and a["Source"] == b["source"]
                == "2013_CHUGAI", "Provenance")
        labels,tokens = zip(*seq[dp])
        require(labels == ("8","7","6","5","4","3","2","1","H-1"), "Patent register")
        translated = [MONOMER[t] for t in tokens]
        require(translated == ast.literal_eval(a["Sequence"]) == ast.literal_eval(b["sequence"]), "Sequence")
        require([i for i,t in enumerate(tokens,1) if t.startswith("Me")] == sites, "US/EP positions")
        helm = ".".join(x if len(x)==1 else "["+x+"]" for x in translated)
        p = "PEPTIDE"+ident
        require(a["HELM"] == p+"{"+helm+"}$"+p+","+p+",1:R1-8:R3$$$", "HELM closure")
        x,y = [Chem.MolFromSmiles(s) for s in (a["SMILES"],b["smiles"])]
        require(Chem.MolToSmiles(x,True) == Chem.MolToSmiles(y,True), "Isomeric graph")
        key = graph(x,sites)
        logpe = math.log10(pe[dp])
        require(pe[dp] == ep_pe and round(logpe,2) == float(a["PAMPA"]) == float(b["target"])
                and b["label_relation"] == "eq" and b["endpoint"] == "PAMPA_log10_cm_per_s", "Pe")
        out[dp] = dict(id=ident, patent_column=labels[tokens.index("MePhe")], sites_one_based=sites,
                       inchi_key=key, Pe=pe[dp], log10_Pe=round(logpe,9), archive_log10_Pe=float(a["PAMPA"]))
    out["ratio_701_to_702"] = round(pe["DP-701"]/pe["DP-702"],8)
    out["log10_gap"] = round(math.log10(pe["DP-701"]/pe["DP-702"]),9)
    print(json.dumps(out,indent=2))


if __name__ == "__main__":
    main()
