"""Structure-only audit of missed within-paper N-methyl site comparisons.

Run from B_PAMPA as documented in README.md. Existing code provides the
original SMARTS, graph IDs, reversible edit and eligibility checks.
"""

import argparse
import ast
import csv
import hashlib
import json
import re
import sys
from collections import Counter, defaultdict
from functools import lru_cache
from pathlib import Path

from rdkit import Chem, rdBase

PINS = {
    "lite": "af478487cffd11d79d0554662fccff40d4bdba9377d70d9ea6087a46db33db20",
    "npmmp": "5f23a50103e6d43c9a5cea35b9c96df85207dbccbb0ea115d2664e9eb8af5732",
    "june": "349f1bccff2b00f0534d54ddbdcaa4239c54b2224192366c62cf708258be69dc",
    "snapshot": "7993ebce90c21d5542e65ac3a6a62aab5b83b712d3d6ebed1bdeec21f3307f9f",
    "edits": "c35bc14c0ae71ac2f73a2f4cc51a39d776e87b53546e19bea706647fdcd6f735",
    "review": "a96546f49759b6d988a315f065419203f9d6790a4fc58ed1dca34fbabf7e748e",
}
DEV = {"2020_Townsend", "2021_Kelly"}
KNOWN = {
    "2024_Ly",
    "2020_Hosono",
    "2023_Ghosh",
    "10.1016/j.bbamem.2023.184196",
    "10.1021/acs.jmedchem.3c02162",
    "10.1039/d4sc02758b",
}
MODES = ("strict", "alpha", "amide", "any_N", "unassigned", "flat")
NME = Chem.MolFromSmarts("[N;X3;+0]-[CH3;D1;!R]")
AMIDE = Chem.MolFromSmarts("[C;X3](=[O])-[N;X3;+0]-[CH3;D1;!R]")


def checked(path, code):
    raw = path.read_bytes()
    lf = raw.replace(b"\r\n", b"\n")
    if PINS[code] not in [hashlib.sha256(b).hexdigest() for b in (raw, lf, lf.replace(b"\n", b"\r\n"))]:
        raise ValueError("Input checksum mismatch: " + code)
    return raw


def csv_projection(path, code, fields):
    from public_source_recheck import projected

    yield from projected(checked(path, code), fields)


def write_table(folder, name, rows):
    with (folder / name).open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def paper(link):
    match = re.search(r"10\.\d+/.*$", link)
    if match:
        return match[0].lower()
    if "d4sc02758b" in link.lower():
        return "10.1039/d4sc02758b"
    return link.split("/")[-1]


def inputs(root, june):
    src = root / "data/raw/litefold_pampa.jsonl"
    mirror = []
    for raw in checked(src, "lite").splitlines():
        r = json.loads(raw)["row"]
        mirror.append(
            (
                r["Source"],
                r["ID"],
                r["SMILES"],
                r["Same_Peptides_ID"],
                r["Same_Peptides_Source"],
                r["Sequence"],
                r["Molecule_Shape"],
            )
        )
    yield "lite", mirror
    for key, path in (("npmmp", root / "cache/b60/PAMPA.csv"), ("june", june)):
        batch = list(csv_projection(path, key, ("Link", "ID", "SMILES", "Standardise_SMILES", "Assay")))
        if any(r["Assay"].upper() != "PAMPA" for r in batch):
            raise ValueError("Mixed assay archive")
        for col in ("SMILES", "Standardise_SMILES"):
            yield (
                key + ("_std" if col != "SMILES" else ""),
                [(paper(r["Link"]), r["ID"], r[col], "", "", "", "") for r in batch],
            )


def historical(root, review):
    old = defaultdict(set)
    pairs = root / "results/pairs/edits.csv"
    for r in csv_projection(pairs, "edits", ("source", "parent_id", "variant_id")):
        old[r["source"], r["parent_id"]].add(r["variant_id"])
    for r in csv_projection(review, "review", ("source", "parent_id", "variant_ids")):
        old[r["source"], r["parent_id"]].update(r["variant_ids"].split("|"))
    return old


@lru_cache(None)
def canonical(sm):
    m = Chem.MolFromSmiles(sm) if sm else None
    if m is None:
        return ""
    for a in m.GetAtoms():
        a.SetAtomMapNum(0)
    return pc.canonical(m)


def remove(m, indices):
    if not indices:
        return pc.canonical(m)
    x = Chem.RWMol(m)
    for i in sorted(indices, reverse=True):
        x.RemoveAtom(i)
    Chem.SanitizeMol(x)
    return pc.canonical(x)


@lru_cache(None)
def flat(s):
    return Chem.MolToSmiles(Chem.MolFromSmiles(s), isomericSmiles=False) if s else ""


@lru_cache(None)
def core(s, wide=False):
    m = Chem.MolFromSmiles(s)
    ids = (
        {x[1] for x in m.GetSubstructMatches(NME)}
        if wide
        else {x[3] for x in m.GetSubstructMatches(pc.EDIT)}
    )
    return remove(m, ids)


@lru_cache(None)
def reason(s):
    return pc.eligible(Chem.MolFromSmiles(s) if s else None)


@lru_cache(None)
def links(s):
    # Retain alternate site paths to the same product only once per parent
    # and tier. Recover the nitrogen index in the canonical parent graph.
    m = Chem.MolFromSmiles(s)
    rings = [set(r) for r in m.GetRingInfo().BondRings() if len(r) >= 9]
    alpha, strict = set(), set()
    for c, _, n, k, a, b, _ in m.GetSubstructMatches(pc.EDIT):
        alpha.add(k)
        bonds = {m.GetBondBetweenAtoms(i, j).GetIdx() for i, j in ((c, n), (n, a), (a, b))}
        if any(bonds <= r for r in rings):
            strict.add(k)
    amide = {x[3] for x in m.GetSubstructMatches(AMIDE)}
    found = {}
    for n, k in m.GetSubstructMatches(NME):
        x = Chem.RWMol(m)
        x.RemoveAtom(k)
        Chem.SanitizeMol(x)
        p = pc.canonical(x)
        i = json.loads(x.GetProp("_smilesAtomOutputOrder")).index(n - int(k < n))
        rebuilt = Chem.RWMol(Chem.MolFromSmiles(p))
        c = rebuilt.AddAtom(Chem.Atom(6))
        rebuilt.AddBond(i, c, Chem.BondType.SINGLE)
        Chem.SanitizeMol(rebuilt)
        if pc.canonical(rebuilt) != s:
            raise ArithmeticError("Non-reversible edit")
        level = 0 if k in strict else 1 if k in alpha else 2 if k in amide else 3
        found[p] = min(found.get(p, (99,)), (level, i))
    return found


def sequence_candidates(batch):
    # Diagnostic only. Do not map ambiguous Mono IDs, O-Me or other substitutions.
    def plain(token):
        if token == "Sar":
            return "G"
        if token.startswith("Me_"):
            return token[3:]
        if re.fullmatch("me[A-Z]", token):
            return token[2:]
        return token

    def rot(t):
        return min(t[i:] + t[:i] for i in range(len(t)))

    matches = defaultdict(lambda: defaultdict(set))
    for _, i, s, _, _, seq, shape in batch:
        t = tuple(ast.literal_eval(seq))
        normalize = rot if shape == "Circle" else tuple
        for j, z in enumerate(t):
            if plain(z) != z:
                key = (shape, normalize(t[:j] + (plain(z),) + t[j + 1 :]))
                matches[key][normalize(t)].add(canonical(s))
    hits = []
    for choices in matches.values():
        if len(choices) < 2:
            continue
        options = {g for bucket in choices.values() for g in bucket if g}
        if len(options) >= 2:
            hits.append(options)
    return hits


def graph_keys(graphs):
    return (
        graphs,
        {core(g) for g in graphs},
        {flat(g) for g in graphs},
        {flat(core(g)) for g in graphs},
    )


def overlap(gs, ref):
    checks = [len(a & b) for a, b in zip(graph_keys(gs), ref, strict=True)]
    return "/".join(map(str, checks))


def summarise(batch, archive, src, old, refs):
    by_graph = defaultdict(list)
    duplicate_ids = set()
    why = Counter()
    for _, rid, sm, other, sources, _, _ in batch:
        g = canonical(sm)
        if g:
            by_graph[g].append(rid)
        why[reason(g)] += 1
        if other:
            duplicate_ids.add(rid)
    summary = {
        "archive": archive,
        "source": src,
        "rows": len(batch),
        "graphs": len(by_graph),
        "repeat_rows": sum(len(v) - 1 for v in by_graph.values()),
        "flagged_ids": len(duplicate_ids),
        "invalid_or_disconnected": why["invalid_or_disconnected"],
        "no_macrocycle": why["missing_macrocycle"],
        "unspecified": why["unspecified_stereochemistry"],
    }
    choices = defaultdict(dict)
    for g in sorted(by_graph):
        if reason(g) not in ("", "unspecified_stereochemistry"):
            continue
        for p, (level, n) in links(g).items():
            if bool(reason(g)) or bool(reason(p)):
                level = 4
            for mode in MODES[level:-1]:
                choices[mode, p][g] = n
    for g in sorted({flat(x) for x in by_graph}):
        if reason(g) not in ("", "unspecified_stereochemistry"):
            continue
        for p, (_, n) in links(g).items():
            choices["flat", p][g] = n
    candidates = []
    strict_sets = []
    for mode in MODES:
        reduced = mode == "flat"
        presence = {flat(g) for g in by_graph} if reduced else by_graph.keys()
        counts = Counter()
        exact, explicit, binary, one = set(), set(), set(), set()
        for (typ, p), opts in sorted(choices.items()):
            if typ != mode:
                continue
            n = len(opts)
            if n == 1:
                if p in presence:
                    one.add(core(p, mode not in ("strict", "alpha")))
                continue
            if len(set(opts.values())) != n:
                raise ArithmeticError("Product alias")
            measured = p in presence
            tagged = core(p, mode not in ("strict", "alpha"))
            if {core(g, mode not in ("strict", "alpha")) for g in opts} != {tagged}:
                raise ArithmeticError("Inconsistent demethylation")
            counts["menus"] += 1
            exact.add(tagged)
            if measured:
                explicit.add(tagged)
            if n == 2:
                binary.add(tagged)
            if mode != "strict":
                continue
            strict_sets.append(set(opts))
            for g, i in opts.items():
                orig, bb = pc.edits_for(g)
                if p not in orig or tagged != bb or orig[p][0] != i:
                    raise ArithmeticError("Original pairing differs")
            nodes = {p, *opts}
            prior = old.get((src, pc.identity(p)), set())

            def ids(g):
                return "|".join(sorted(by_graph.get(g, [])))

            gs = sorted(opts, key=lambda g: opts[g])
            record_ids = {i for g in nodes for i in by_graph.get(g, [])}
            candidates.append(
                dict(
                    archive=archive,
                    source=src,
                    prior_secondary_source=src in KNOWN,
                    parent_id=pc.identity(p),
                    backbone=pc.identity(tagged, "core"),
                    parent_record=ids(p),
                    options=n,
                    product_records=";".join(ids(g) for g in gs),
                    site_indices=";".join(str(opts[g]) for g in gs),
                    matched_prior_pair_edges=sum(pc.identity(g) in prior for g in gs)
                    if archive == "lite"
                    else "",
                    flagged_ids="|".join(sorted(duplicate_ids & record_ids)),
                    **{k + "_graph_core_flat_flatcore": overlap(nodes, v) for k, v in refs.items()},
                )
            )
        summary[mode + "_menus"] = counts["menus"]
        summary[mode + "_cores"] = len(exact)
        summary[mode + "_observed_cores"] = len(explicit)
        summary[mode + "_binary_cores"] = len(binary)
        if mode == "strict":
            summary["observed_single_option_cores"] = len(one)
    seq = sequence_candidates(batch) if archive == "lite" else []
    summary["sequence_groups"] = len(seq) if archive == "lite" else ""
    summary["sequence_unconfirmed"] = (
        sum(not any(s <= g for g in strict_sets) for s in seq) if archive == "lite" else ""
    )
    return summary, candidates


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--root", type=Path, default=Path.cwd())
    p.add_argument("--june", type=Path)
    p.add_argument("--review", type=Path)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    sys.path.insert(0, str((a.root / "scripts").resolve()))
    global pc
    import pair_chemistry as pc

    review = a.review or a.root / "results/pairs/protocol_review_candidates.csv"
    june = a.june or a.root / "cache/public_source_recheck/swe.csv"
    old = historical(a.root, review)
    a.out.mkdir(parents=True, exist_ok=True)
    if any(a.out.iterdir()):
        raise ValueError("Use an empty output directory")
    snapshot = csv_projection(a.root / "data/processed/pampa.csv", "snapshot", ("smiles",))
    refs = {"snapshot": graph_keys({canonical(r["smiles"]) for r in snapshot} - {""})}
    stats, menus, meta = [], [], {}
    for archive, batch in inputs(a.root, june):
        raw = defaultdict(list)
        for row in batch:
            raw[row[0]].append(row)
        if archive == "lite":
            refs["development"] = graph_keys({canonical(r[2]) for r in batch if r[0] in DEV} - {""})
            refs["prior_secondary"] = graph_keys(
                {canonical(r[2]) for r in batch if r[0] in KNOWN} - {""}
            )
        for src, rows in sorted(raw.items()):
            if src in DEV:
                continue
            summary, cs = summarise(rows, archive, src, old, refs)
            stats.append(summary)
            menus.extend(cs)
        current = [r for r in stats if r["archive"] == archive]
        meta[archive] = {
            "rows": len(batch),
            "sources": len(raw),
            "excluded_development_rows": sum(len(v) for k, v in raw.items() if k in DEV),
            "max_per_source": {
                k: max(r[k] for r in current) for k in current[0] if k.endswith("_cores")
            },
            "strict_menus": sum(r["strict_menus"] for r in current),
            "strict_sources": sum(bool(r["strict_menus"]) for r in current),
        }
        print(archive, meta[archive], flush=True)
    write_table(a.out, "source_bounds.csv", stats)
    write_table(a.out, "strict_menus.csv", menus)
    files = {
        k: hashlib.sha256((a.out / k).read_bytes()).hexdigest()
        for k in ("source_bounds.csv", "strict_menus.csv")
    }
    status = {
        "inputs": PINS,
        "rdkit": rdBase.rdkitVersion,
        "archives": meta,
        "files": files,
        "exclusions": sorted(DEV),
        "known_secondary_sources": sorted(KNOWN),
        "response_fields_used": [],
        "inference": "Structure-only counts by publication. No source is pooled with any other. Screens are not independent assay replicates.",
    }
    (a.out / "status.json").write_text(json.dumps(status, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    with rdBase.BlockLogs():
        main()
