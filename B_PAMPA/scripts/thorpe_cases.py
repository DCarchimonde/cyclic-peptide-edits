"""B42. Compare locked forecasts with two related, retrospective literature cases."""
import csv
import hashlib
import json
import math
from collections import defaultdict

from edit_metrics import TOL
from pair_chemistry import write_csv

# Thorpe et al., Chem. Sci. 2024, DOI 10.1039/D4SC02758B, Fig. 2B, Table 1.
# Use log Papp (mean and SD) throughout. Diffusion percent is a different endpoint.
OBS = {"4.5":(-5.83,.04),"4.3":(-5.39,.03),"4.4":(-5.68,.04),
       "5.5":(-5.57,.06),"5.3":(-5.42,.04),"5.4":(-5.40,.05)}
CASES = {"4.5":("4.3","4.4"),"5.5":("5.3","5.4")}
PRIMARY = "query_trace_binary_16"


def frozen(out,meta,file):
    raw = (out/file).read_bytes()
    if meta["status"]!="OK" or hashlib.sha256(raw).hexdigest()!=meta["sha256"][file]:
        raise ValueError("Missing or altered forecast "+file)
    return list(csv.DictReader(raw.decode("utf-8-sig").splitlines()))


def collect(rows,ordinal=False):
    groups = defaultdict(dict)
    for r in rows:
        p,c = r["parent"],r["candidate"]
        k = (p,r["model"],r.get("outer",""))
        val = float(r["ordinal_score"] if ordinal else r["predicted_delta"])
        if c not in CASES[p] or c in groups[k] or not math.isfinite(val):
            raise ValueError("Repeated or invalid forecast")
        groups[k][c] = val
    for (p,model,outer),v in groups.items():
        if set(v)!=set(CASES[p]) or any((q,model,outer) not in groups for q in CASES):
            raise ValueError("Incomplete paired forecast")
    return groups


def main(out,threads):
    meta = json.loads((out/"thorpe_predict_status.json").read_text(encoding="utf-8"))
    if meta["assay_labels_used"]!=0 or meta["fitted"]!=0:
        raise ValueError("Use the original frozen models")
    raw = frozen(out,meta,"thorpe_structure_only.csv")
    heads = frozen(out,meta,"thorpe_heads.csv")
    paths = frozen(out,meta,"thorpe_paths.csv")
    scores = [("B04",collect(raw)),("B12",collect(heads,True))]
    if len(scores[0][1])!=8 or len(scores[1][1])!=2*meta["optional_heads"]:
        raise ValueError("Wrong number of forecasts")
    extra = out/"analog_status.json"
    if extra.is_file():
        x = json.loads(extra.read_text(encoding="utf-8"))
        if (x["target_labels_used"] or x["primary"]!=PRIMARY
                or x["input_sha256"]!=meta["sha256"]["thorpe_structure_only.csv"]):
            raise ValueError("Mismatched transfer record")
        adapted = collect(frozen(out,x,"analog_scores.csv"))
        if len(adapted)!=12 or any((p,PRIMARY,"") not in adapted for p in CASES):
            raise ValueError("Incomplete donor forecasts")
        scores.append(("B44",adapted))
    bounds = defaultdict(list)
    for r in paths:
        v = float(r["predicted_delta"])
        if not math.isfinite(v) or r["candidate"] not in CASES[r["parent"]]:
            raise ValueError("Invalid atom map")
        bounds[r["model"],r["candidate"]].append(v)
    rows = []
    for family,group in scores:
        for (p,model,outer),vals in sorted(group.items()):
            a,b = CASES[p]
            diff = vals[a]-vals[b]
            ya,sa = OBS[a]
            yb,sb = OBS[b]
            gap = round(ya-yb,8)
            win = a if gap>0 else b
            tie = abs(diff)<=TOL
            top = "tie" if tie else a if diff>0 else b
            hit = .5 if tie else float(top==win)
            lo = hi = map_sensitive = None
            if family=="B04" and paths:
                v,w = bounds[model,a],bounds[model,b]
                lo,hi = min(v)-max(w),max(v)-min(w)
                def sign(x):
                    return int(x>TOL)-int(x < -TOL)
                map_sensitive = sign(lo)!=sign(hi)
            rows.append(dict(parent=p,model=model,family=family,outer=outer,
                primary=not outer and ((family=="B04" and model=="chem_site") or
                                        (family=="B44" and model==PRIMARY)),
                left=a,right=b,measured_left_minus_right=gap,observed_top=win,
                gap_below_both_sd=abs(gap)<min(sa,sb),predicted_top=top,
                predicted_left_minus_right=diff if family!="B12" else None,
                ordinal_left_minus_right=diff if family=="B12" else None,
                map_margin_min=lo,map_margin_max=hi,map_may_change_top=map_sensitive,
                expected_hit=hit,regret_log_papp=abs(gap)*(1-hit)))
    write_csv(out/"thorpe_cases.csv",rows)
    paired = []
    for p,(a,b) in CASES.items():
        main = {r["family"]:r for r in rows if r["primary"] and r["parent"]==p}
        cold,new = main["B04"],main.get("B44")
        paired.append(dict(parent=p,left=a,right=b,measured_parent=OBS[p][0],sd_parent=OBS[p][1],
            measured_left=OBS[a][0],sd_left=OBS[a][1],measured_right=OBS[b][0],sd_right=OBS[b][1],
            gap_below_both_sd=cold["gap_below_both_sd"],observed_top=cold["observed_top"],
            cold_top=cold["predicted_top"],updated_top=new["predicted_top"] if new else None,
            update_minus_cold_regret=new["regret_log_papp"]-cold["regret_log_papp"] if new else None,
            cold_margin=cold["predicted_left_minus_right"],
            updated_margin=new["predicted_left_minus_right"] if new else None))
    write_csv(out/"thorpe_primary.csv",paired)
    result = dict(status="OK",panels=2,shared_backbones=1,transfer_included=extra.is_file(),
        case_rows=len(rows),near_ties=sum(int(r["gap_below_both_sd"]) for r in paired),
        optional_heads=meta["optional_heads"],mapping=meta["path_status"],validated_panels=0)
    status = dict(**result,doi="10.1039/D4SC02758B",source="Fig. 2B and Table 1, PAMPA log Papp",
        compare="chem_site and "+PRIMARY,sha256_forecasts=meta["sha256"],
        sha256_transfer=x["sha256"] if extra.is_file() else {},
        limits="Retrospective, one provisional backbone. No pooled success rate, independence or novelty claim. "
        "Gap relative to SD is descriptive only. Equal selection probability for score ties. "
        "No conversion of ordinal margins to permeability. Mapping range uses frozen B04 predictions only.")
    (out/"thorpe_cases_status.json").write_text(json.dumps(status,indent=2,allow_nan=False)+"\n",encoding="utf-8")
    print(f"B_THORPE_CASES_OK parents=2 backbones=1 transfer={int(extra.is_file())} near_ties={result['near_ties']}",flush=True)
    return result
