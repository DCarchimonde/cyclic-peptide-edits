"""B65. Seal the six B60 secondary macrocycle panels before accessing endpoints.

The pinned B60 reader projects only structures and bibliographic fields from
the source archive. Predictions use measured contrasts in the two old donor
libraries only. Do not release or infer the external outcome labels here.
"""
from collections import Counter, defaultdict
import csv
import hashlib
import io
import json
import math
from pathlib import Path

from rdkit import Chem, DataStructs, rdBase
from threadpoolctl import threadpool_limits

import blind_transfer as transfer
import transfer_exchange as extended
import chembl_screen as chembl
import coverage_challenge as split
import external_files as archive
import npmmp_screen as source
from pair_chemistry import edits_for, eligible, identity, read_csv, write_csv

REPORTS = ("secondary_panels.csv", "secondary_options.csv", "secondary_registry.csv", "secondary_status.json")
LOCAL = "secondary_local"
DOI = "10.1016/j.bbamem.2023.184196"
GROUP = ("group_698e99e638bf8388d1", "cite_397e217d317b216814", DOI, "Log Peff")
PANELS = {
    "secondary_291a395e69ab971024": ("3409", "3413;3414", "27|39"),
    "secondary_43b08c8eba4e2062a6": ("3410", "3413;3416", "21|39"),
    "secondary_ac3721b65e136072ac": ("3411", "3414;3416", "21|26"),
    "secondary_f811fb05f6bd9b440a": ("3379", "3409;3410;3411", "21|26|38"),
    "secondary_a869d918483bc9a98b": ("3376", "3430;3431", "33|38"),
    "secondary_a5f70e099045f9c01d": ("3412", "3418;3417;3415", "7|19|24"),
}
SOURCE_SHA = "5f23a50103e6d43c9a5cea35b9c96df85207dbccbb0ea115d2664e9eb8af5732"
REPLAY = {"npmmp_groups.csv":"bdcb3ae4c4108951b28b07164fff283637c5786dc3ff93574156b0a02004cf75",
          "npmmp_panels.csv":"aa4fab87839933a331c9d82cd6e06763a94fd342ad81f6ea7c63ced8e868eeb0"}
# Pins of the original reader and prediction stack. Accept CRLF checkouts.
CODE = {
    "blind_transfer.py":"facaaba1afbc86e62ead3e956def99fcd659d38a944932f3533bf8b60098e673",
    "chembl_screen.py":"690f2db47546eccc0ca9bebe8340298319c3f07219553038327881694e67b0ce",
    "choice_value.py":"cb277c6b6ccddb71c49a4696b7f5af444533e4563d583bb316fd3b44d3e6efa4",
    "contrast_features.py":"d5a9397855672b3244c52e85918adb2c9f902c97ce657259eed13d205e1c6647",
    "coverage_challenge.py":"4b0afd64ad71350e97abbbe91ec5c188264ccb8df0cf93512b1e76d98a4ba4fa",
    "edit_metrics.py":"1f600754352c4b8303f7c45d3558ef19be2fb0dbf077f44ef38441a6646efb92",
    "entity_audit.py":"e03657552c8447e5ed8bffab57db8af4b4056a7dab616f9f3505a1cfe8d80f5b",
    "external_files.py":"59b82f4d69c6472885a646c547d8b201de8901d91ff7d759f7c9e1df73998c16",
    "heldout_design.py":"60c5b9e7bcebe795f2d73d17ff210dec42fa832c03fc5badc3d875f361e93490",
    "npmmp_screen.py":"5b44ea8b39d82e9b76e418f824a7f59ba95c20de64475f67a8d5f43630fdcd89",
    "pair_chemistry.py":"4bb8d7e89175e2f1ba13f0ebeed15b6ebc06d11538f6744a8101bb764e243f56",
    "source_swap.py":"285b07f0c4dcafd7f401884fe8b58d0c4b36564d5014e0e025f4bf954c3ad136",
    "support_design.py":"eb25524e899e91421c897d42b705572a7beea63d8d1456e6f82170d2afe3877e",
}
SUMMARY = ["panel","parent_record","parent_id","backbone_id","options","other_panels_same_backbone",
           "other_panels_sharing_graph","max_whole","max_stripped","linked_similarity",
           "macrocycle_sizes","ring_amide_links","ring_ester_links","ring_alpha_amide_units"]
DETAIL = ["panel","pair_id","parent_record","variant_record","parent_id","variant_id","backbone_id",
          "parent_n_idx","variant_n_idx","variant_in_panels","variant_also_parent"]
DONORS = ("2020_Townsend","2021_Kelly")


def verify_code():
    for name,pin in CODE.items():
        lf = Path(__file__).with_name(name).read_bytes().replace(b"\r\n",b"\n")
        if pin not in {hashlib.sha256(raw).hexdigest() for raw in (lf,lf.replace(b"\n",b"\r\n"))}:
            raise ValueError("code:"+name)


def csv_hash(rows,fields):
    buf = io.StringIO(newline="")
    w = csv.DictWriter(buf,fieldnames=fields,extrasaction="ignore")
    w.writeheader()
    w.writerows(rows)
    return hashlib.sha256(buf.getvalue().encode("utf-8")).hexdigest()


def replay(info):
    raw,info["retrieval"] = source._download()
    if hashlib.sha256(raw).hexdigest()!=SOURCE_SHA:
        raise ValueError("source_sha256")
    batches,counts = defaultdict(list),Counter()
    for key,number,text in source._project(raw,counts):
        batches[key].append((number,text))
    del raw
    if counts["rows"]!=3767 or len(batches)!=29 or GROUP not in batches:
        raise ValueError("projection")
    refs = {}
    for name,n in source.REFS.items():
        table = [archive._keys(t) for t in archive._reference(name)]
        if len(table)!=n or any(x is None for x in table):
            raise ValueError("reference:"+name)
        refs[name] = tuple(map(set,zip(*table)))
    summaries,panels = [],[]
    for key,batch in sorted(batches.items()):
        summary,found = source._screen(key,batch,refs,counts)
        summaries.append(summary)
        panels.extend(found)
    hashes = {"npmmp_groups.csv":csv_hash(summaries,source.GROUPS),
              "npmmp_panels.csv":csv_hash(panels,source.PANELS)}
    info["replay"] = hashes
    if hashes!=REPLAY:
        raise ValueError("B60_reports")
    found = {r["panel"]:(r["parent_records"],r["product_records"],r["sites"]) for r in panels
             if r["observed_parent"] and r["all_disjoint"] and r["group"]==GROUP[0]}
    if found!=PANELS:
        raise ValueError("B60_panels")
    return {str(i):archive._keys(t)[0] for i,t in batches[GROUP]},refs


def describe(graph):
    """Count motifs entirely along a single large ring, without assigning a scaffold class."""
    m = Chem.MolFromSmiles(graph)
    rings = [set(x) for x in m.GetRingInfo().BondRings() if len(x)>=9]
    def count(smarts,idx):
        units = set()
        for match in m.GetSubstructMatches(Chem.MolFromSmarts(smarts)):
            path = [match[i] for i in idx]
            bonds = tuple(m.GetBondBetweenAtoms(a,b).GetIdx() for a,b in zip(path,path[1:]))
            if any(set(bonds)<=r for r in rings):
                units.add(bonds)
        return len(units)
    return dict(macrocycle_sizes="|".join(map(str,sorted(map(len,rings)))),
                ring_amide_links=count("[CX3](=O)-[NX3]",(0,2)),
                ring_ester_links=count("[CX3](=O)-[OX2]-[#6]",(0,2,3)),
                ring_alpha_amide_units=count("[CX3](=O)-[NX3]-[CX4]-[CX3](=O)",(0,2,3,4)))


def audit(records,refs):
    # B58's radius-2 chiral Morgan fingerprints are used for consistency.
    _,all_fp,core_fp = chembl.reference(Counter())
    def similarity(g,bank):
        fp = chembl.structural_key(g)[1]
        return float(max(DataStructs.BulkTanimotoSimilarity(fp,bank)))
    summaries,options,queries = [],[],[]
    membership,backbones,parents = defaultdict(set),Counter(),set()
    for panel,(record,children,sites) in sorted(PANELS.items()):
        p = records[record]
        v = [records[i] for i in children.split(";")]
        graphs = [p,*v]
        if (len(set(graphs))!=len(graphs) or any(eligible(Chem.MolFromSmiles(g)) for g in graphs)
                or identity(GROUP[0]+"|"+p,"secondary")!=panel or any(source._hits(graphs,refs).values())):
            raise ValueError("panel_identity")
        core = archive._keys(p)[1]
        bid = identity(core,"backbone")
        pid = identity(p)
        parents.add(pid)
        backbones[bid] += 1
        for g in graphs:
            membership[identity(g)].add(panel)
        whole = max(similarity(g,all_fp) for g in graphs)
        stripped = similarity(core,core_fp)
        summaries.append(dict(panel=panel,parent_record=record,parent_id=pid,backbone_id=bid,options=len(v),
                              max_whole=whole,max_stripped=stripped,linked_similarity=max(whole,stripped)>=.80,
                              **describe(p)))
        rows = []
        for g,number,site in zip(v,children.split(";"),map(int,sites.split("|")),strict=True):
            reverse,base = edits_for(g)
            pn,vn,me,atom_map = reverse[p]
            if (pn!=site or atom_map[pn]!=vn or base!=core or
                    (vn,me) not in source._ring_sites(Chem.MolFromSmiles(g))):
                raise ValueError("site_mapping")
            key = identity(panel+"|"+g,"option")
            rows.append(dict(pair_id=key,parent_smiles=p,variant_smiles=g,parent_n_idx=pn))
            options.append(dict(panel=panel,pair_id=key,parent_record=record,variant_record=number,
                                parent_id=pid,variant_id=identity(g),backbone_id=bid,
                                parent_n_idx=pn,variant_n_idx=vn))
        queries.append((panel,sorted(rows,key=lambda r:r["pair_id"])))
    if len(parents)!=6 or len(options)!=14 or len({r["pair_id"] for r in options})!=14:
        raise ValueError("panel_counts")
    for r in summaries:
        r["other_panels_same_backbone"] = backbones[r["backbone_id"]]-1
        r["other_panels_sharing_graph"] = len(set().union(
            *(s for s in membership.values() if r["panel"] in s)))-1
    for row in options:
        row["variant_in_panels"] = len(membership[row["variant_id"]])
        row["variant_also_parent"] = row["variant_id"] in parents
    return summaries,options,queries


def verify_predictions(folder,queries,registry,sealed):
    arms = extended.ARMS
    grid = tuple(range(2,17,2))
    if (len(registry)!=12 or {(r["panel"],r["donor"]) for r in registry}!=
            {(p,d) for p in PANELS for d in DONORS} or
            sealed["predictions"]!=split.sha(folder/transfer.LOCAL) or
            sealed["orders"]!=split.sha(folder/transfer.LOCK)):
        raise ValueError("seal_integrity")
    expected = {(p,r["pair_id"],d,a,b) for p,rs in queries for r in rs
                for d in DONORS for a in arms for b in grid}
    totals = Counter()
    for r in read_csv(folder/transfer.LOCAL):
        p,q,d,a,b = r["panel"],r["pair_id"],r["donor"],r["policy"],int(r["budget"])
        prob = float(r["choice_probability"])
        if (p,q,d,a,b) not in expected or not math.isfinite(float(r["score"])) or not 0<=prob<=1:
            raise ValueError("seal_grid")
        expected.remove((p,q,d,a,b))
        totals[p,d,a,b] += prob
    if expected or any(abs(v-1)>1.e-10 for v in totals.values()):
        raise ValueError("seal_probability")


def main(out:Path,threads:int):
    folder = out/LOCAL
    summaries,options,registry,issues = [],[],[],[]
    info = dict(doi=DOI,group=GROUP[0],endpoint=GROUP[-1],source_sha256=SOURCE_SHA,
                commit=source.COMMIT,git_blob=source.BLOB,snapshot_blob=archive.SNAPSHOT,
                mirror_sha256=archive.MIRROR,rdkit=rdBase.rdkitVersion,code=CODE,
                script_sha256=split.sha(Path(__file__)),donor_files=transfer.base.ARCHIVE)
    step = "verify"
    try:
        if threads<1:
            raise ValueError("threads")
        verify_code()
        with rdBase.BlockLogs(), threadpool_limits(limits=threads):
            step = "replay"
            records,refs = replay(info)
            step = "audit"
            summaries,options,queries = audit(records,refs)
            step = "seal"
            folder.mkdir(exist_ok=False)
            write_csv(folder/"options.csv",options,DETAIL)
            pending,pins = extended.seal(folder,queries)
            verify_predictions(folder,queries,pending,pins)
            pins["options"] = split.sha(folder/"options.csv")
            info["commitments"] = pins
            info["policies"] = list(extended.ARMS)
            info["policy_sha256"] = {f:split.sha(Path(__file__).with_name(f))
                                     for f in ("transfer_exchange.py","target_exchange.py")}
            registry = pending
    except Exception as exc:
        # Never echo a raw molecular record or a source row in an error.
        reason = str(exc)
        safe = {"manual_checksum","download_or_checksum","source_sha256","projection",
                "reference:snapshot","reference:mirror","snapshot_checksum","mirror_checksum",
                "B60_reports","B60_panels","panel_identity","site_mapping","panel_counts",
                "seal_integrity","seal_grid","seal_probability","threads"}|{"code:"+f for f in CODE}
        issues.append(step+"_"+(reason if reason in safe else type(exc).__name__))
    finally:
        archive._keys.cache_clear()
    for filename,rows,columns in zip(REPORTS[:3],(summaries,options,registry),
                                    (SUMMARY,DETAIL,transfer.PUBLIC),strict=True):
        write_csv(out/filename,rows,columns)
    result = dict(status="REVIEW" if issues else "OK",panels=len(summaries),
                  sealed_panels=len({r["panel"] for r in registry}),donor_runs=len(registry),
                  distinct_graphs=len({r[k] for r in options for k in ("parent_id","variant_id")}),
                  distinct_backbones=len({r["backbone_id"] for r in summaries}),
                  flagged_similarity=sum(r["linked_similarity"] for r in summaries),
                  labels_unlocked=False,validated_panels=0)
    split.write(out/REPORTS[-1],dict(**result,**info,issues=issues,
        sha256={name:split.sha(out/name) for name in REPORTS[:3]},
        scope="Secondary transfer only. One paper, with shared structures. No independent primary test. "
              "Verify the original source, derivative identities, protocols and use history before scoring.",
        overlap="The panel ID and graph hashes are structure-based. Row numbers are one-based original "
                "CSV data rows. Backbones remove every recognized amide N-methyl. Whole and stripped "
                "matches, both chiral and stereo-free, must be absent in both development references. "
                "Chiral Morgan radius-2 Tanimoto >=0.80 to the snapshot flags relatedness for review.",
        motifs="Counts describe the parent graph. A motif must lie on one perceived ring of at least "
               "nine atoms. Link counts can include carbamates or related motifs and do not assign a chemical class.",
        design="Each panel is a separate query on each old donor study at 2 to 16 measurements in steps "
               "of two. The registry compares protocol exchange against greedy D-opt. Single queries have no deletable protocol. Keep all panels and both donors. Never treat the panels as independent studies.",
        local="Keep secondary_local with its options and prediction files for later adjudication. "
              "A local digest alone cannot certify blind timing. The upstream file includes outcomes. "
              "B60 projects metadata and structure only. No external assay value enters this run.",
        recovery="If the source download fails, put the unmodified pinned archive CSV at cache/b60/PAMPA.csv."))
    print("B_SECONDARY_{status} panels={panels} sealed={sealed_panels} donors={donor_runs} "
          "backbones={distinct_backbones} flagged={flagged_similarity} validated=0".format(**result),flush=True)
    return result
