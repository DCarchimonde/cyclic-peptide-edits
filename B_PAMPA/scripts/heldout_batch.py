"""B_28–31. Withhold entire query sublibraries from the purchasing pool."""
import argparse
from importlib import import_module
import json
from pathlib import Path
import traceback
from zipfile import ZipFile, ZIP_DEFLATED

import coverage_challenge as split

STAGES = {
    "B28":("heldout_design",("heldout_status.json","heldout_summary.csv","heldout_feasibility.csv")),
    "B29":("cluster_review",("cluster_status.json","cluster_replay.csv","cluster_curves.csv",
                             "cluster_effects.csv","cluster_strata.csv")),
    "B31":("direction_control",("direction_status.json","direction_summary.csv","direction_folds.csv")),
    "B30":("source_recovery",("recovery_status.json","mata_sheets.csv","mata_index.csv")),
}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--threads",type=int,default=2)
    p.add_argument("--offline",action="store_true",help="Skip optional public-source lookup")
    opts = p.parse_args()
    out = opts.out.resolve()
    out.mkdir(exist_ok=True,parents=True)
    if any(out.iterdir()) or opts.threads<1:
        p.error("Use a fresh output directory and positive thread count")
    plan = dict(seed=split.SEED,layouts=list(range(1,21)),budgets=[4,8,16],primary_budget=16,
                main="cover_gap_binary minus query_trace_binary, mean held-out regret, by study",
                isolation="no shared sublibrary, backbone, endpoint ID or endpoint graph within a fold",
                queries="all rankable parents in the held-out fold, structures visible before acquisition",
                uncertainty="evaluation library reweighting conditional on the recorded predictions",
                direction="exhaustive 256 assignments for each main-policy purchase, not a significance test",
                optional_source_inventory=not opts.offline,threads=opts.threads,
                code={p.name:split.sha(p) for p in sorted(Path(__file__).parent.glob("*.py"))})
    split.write(out/"heldout_plan.json",plan)
    state,errors,files = {},[],[out/"heldout_plan.json"]
    for label,(mod,required) in STAGES.items():
        if label=="B30" and opts.offline:
            state[label] = dict(status="SKIPPED",reason="offline")
            continue
        if label in ("B29","B31") and state["B28"]["status"]!="OK":
            state[label] = dict(status="SKIPPED",reason="Requires a complete B28 run")
            continue
        print(f"Starting {label}",flush=True)
        try:
            result = import_module(mod).main(out,opts.threads)
            json.dumps(result,allow_nan=False)
            if result["status"] not in ("OK","REVIEW") or any(not (out/k).is_file() for k in required):
                raise ValueError("Incomplete "+label+" report")
            state[label] = result
        except (Exception,SystemExit):
            state[label] = dict(status="REVIEW" if label=="B30" else "ERROR")
            errors.append(label+"\n"+traceback.format_exc())
            print(errors[-1],flush=True)
        files.extend(out/k for k in required if (out/k).is_file())
        split.write(out/"progress.json",state)
    if errors:
        (out/"errors.txt").write_text("\n".join(errors),encoding="utf-8")
        files.append(out/"errors.txt")
    status = "OK" if all(state[k]["status"]=="OK" for k in ("B28","B29","B31")) else "REVIEW"
    split.write(out/"batch_status.json",dict(status=status,optional="B30",steps=state,
                sha256={f.name:split.sha(f) for f in files}))
    path = out/"B_return_28.zip"
    with ZipFile(path.with_suffix(".tmp"),"w",compression=ZIP_DEFLATED) as z:
        for f in files+[out/"batch_status.json"]:
            z.write(f,f.name)
    path.with_suffix(".tmp").replace(path)
    print(f"B_BATCH_{status} "+" ".join(k+"="+state[k]["status"] for k in sorted(state)),flush=True)
    print(f"B_RETURN={path}",flush=True)


if __name__=="__main__":
    main()
