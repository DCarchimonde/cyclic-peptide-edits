"""B50-B53. What does query-specific acquisition contribute?"""
import argparse
from importlib import import_module
import json
from pathlib import Path
import traceback
from zipfile import ZipFile, ZIP_DEFLATED

import coverage_challenge as split

STAGES = {
    "B50":("query_swap",("swap_effects.csv","swap_clusters.csv","swap_pairs.csv","swap_status.json")),
    "B51":("measurement_curve",("curve_values.csv","curve_integrated.csv","curve_bands.csv",
                                "curve_replay.csv","curve_status.json")),
    "B52":("zero_cases",("zero_effects.csv","zero_sources.csv","zero_maps.csv","zero_status.json")),
    "B53":("replan_omission",("omission_details.csv","omission_summary.csv","omission_replay.csv","omission_status.json")),
}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--threads",type=int,default=2)
    opts = p.parse_args()
    out = opts.out.resolve()
    out.mkdir(exist_ok=True,parents=True)
    if any(out.iterdir()) or opts.threads<1:
        p.error("Use a fresh output directory and positive thread count")
    plan = dict(seed=split.SEED,layouts=list(range(1,21)),budgets=list(range(2,17,2)),primary_budget=16,
                primary_order="query_trace_binary",execution=list(STAGES),
                main="B50: common pool, separate purchases. Own minus partner query regret. Negative favors own.",
                checks={"B51":"Equal-weight regret over all eight budgets. Simultaneous bands against random at 16.",
                        "B52":"Unpooled Ly and Thorpe case studies, two donor studies. Keep all map alternatives.",
                        "B53":"Drop one protocol on both sides and select again. Report all feasible deletions."},
                scope="Retrospective follow-up to B46. Repeated splits are dependent. No policy tuning.",
                threads=opts.threads,
                code={p.name:split.sha(p) for p in sorted(Path(__file__).parent.glob("*.py"))})
    split.write(out/"evidence_plan.json",plan)
    state,errors,files = {},[],[out/"evidence_plan.json"]
    for label,(mod,required) in STAGES.items():
        print(f"Starting {label}",flush=True)
        try:
            result = import_module(mod).main(out,opts.threads)
            json.dumps(result,allow_nan=False)
            if result["status"] not in ("OK","REVIEW") or any(not (out/k).is_file() for k in required):
                raise ValueError("Incomplete "+label+" report")
            state[label] = result
        except (Exception,SystemExit):
            state[label] = dict(status="ERROR")
            errors.append(label+"\n"+traceback.format_exc())
            print(errors[-1],flush=True)
        files.extend(out/k for k in required if (out/k).is_file())
        split.write(out/"progress.json",state)
    if errors:
        (out/"errors.txt").write_text("\n".join(errors),encoding="utf-8")
        files.append(out/"errors.txt")
    status = "OK" if all(state[k]["status"]=="OK" for k in STAGES) else "REVIEW"
    split.write(out/"batch_status.json",dict(status=status,steps=state,
                sha256={f.name:split.sha(f) for f in files}))
    path = out/"B_return_50.zip"
    with ZipFile(path.with_suffix(".tmp"),"w",compression=ZIP_DEFLATED) as z:
        for f in files+[out/"batch_status.json"]:
            z.write(f,f.name)
    path.with_suffix(".tmp").replace(path)
    print(f"B_BATCH_{status} "+" ".join(k+"="+state[k]["status"] for k in sorted(state)),flush=True)
    print(f"B_RETURN={path}",flush=True)


if __name__=="__main__":
    main()
