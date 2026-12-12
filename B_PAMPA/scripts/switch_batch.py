"""B_36 to B_40. Which revisions of a PAMPA site choice are supported by the measured pairs?"""
import argparse
from importlib import import_module
import json
from pathlib import Path
import traceback
from zipfile import ZipFile, ZIP_DEFLATED

import coverage_challenge as split

STAGES = {
    "B36":("switch_guard",("switch_status.json","switch_replay.csv","switch_summary.csv")),
    "B37":("switch_review",("guard_effects.csv","guard_changes.csv","guard_clusters.csv","guard_status.json")),
    "B38":("subset_value",("subset_status.json","subset_curves.csv","subset_roles.csv","subset_folds.csv")),
    "B39":("mata_assay_map",("assay_map_status.json","assay_map_headers.csv","assay_map_rows.csv")),
    "B40":("thorpe_panels",("thorpe_graphs.csv","thorpe_sites.csv","thorpe_status.json")),
}
OPTIONAL = ("B39","B40")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--threads",type=int,default=2)
    opts = p.parse_args()
    out = opts.out.resolve()
    out.mkdir(exist_ok=True,parents=True)
    if any(out.iterdir()) or opts.threads<1:
        p.error("Use a fresh output directory and positive thread count")
    plan = dict(seed=split.SEED,layouts=list(range(1,21)),budgets=[4,8,16],primary_budget=16,
                primary_order="query_trace_binary",
                main="guard minus full update mean regret within each study at 16 measurements",
                guard="Accept a revised top set only if it survives deletion of any one purchased pair",
                isolation="B28 layouts. Only preplanned purchase orders, identical information in each comparison",
                baselines="cold, half residual, full update and matched-count margin or random acceptance",
                diagnostics="exact retrospective value over all subsets of eight purchases, no test-driven reselection",
                inference="conditional evaluation-cluster weights. Same studies as previous exploratory analyses",
                sources="local structure and metadata checks only, excluded from evaluation",threads=opts.threads,
                code={p.name:split.sha(p) for p in sorted(Path(__file__).parent.glob("*.py"))})
    split.write(out/"switch_plan.json",plan)
    state,errors,files = {},[],[out/"switch_plan.json"]
    for label,(mod,required) in STAGES.items():
        if label=="B37" and state["B36"]["status"]!="OK":
            state[label] = dict(status="SKIPPED",reason="Requires a complete B36 replay")
            continue
        print(f"Starting {label}",flush=True)
        try:
            result = import_module(mod).main(out,opts.threads)
            json.dumps(result,allow_nan=False)
            if result["status"] not in ("OK","REVIEW") or any(not (out/k).is_file() for k in required):
                raise ValueError("Incomplete "+label+" report")
            state[label] = result
        except (Exception,SystemExit):
            state[label] = dict(status="REVIEW" if label in OPTIONAL else "ERROR")
            errors.append(label+"\n"+traceback.format_exc())
            print(errors[-1],flush=True)
        files.extend(out/k for k in required if (out/k).is_file())
        split.write(out/"progress.json",state)
    if errors:
        (out/"errors.txt").write_text("\n".join(errors),encoding="utf-8")
        files.append(out/"errors.txt")
    status = "OK" if all(state[k]["status"]=="OK" for k in ("B36","B37","B38")) else "REVIEW"
    split.write(out/"batch_status.json",dict(status=status,optional=list(OPTIONAL),steps=state,
                sha256={f.name:split.sha(f) for f in files}))
    path = out/"B_return_36.zip"
    with ZipFile(path.with_suffix(".tmp"),"w",compression=ZIP_DEFLATED) as z:
        for f in files+[out/"batch_status.json"]:
            z.write(f,f.name)
    path.with_suffix(".tmp").replace(path)
    print(f"B_BATCH_{status} "+" ".join(k+"="+state[k]["status"] for k in sorted(state)),flush=True)
    print("B_EXTERNAL_AUDIT "+" ".join(k+"="+state[k]["status"] for k in OPTIONAL)+" validated_panels=0",flush=True)
    print(f"B_RETURN={path}",flush=True)


if __name__=="__main__":
    main()
