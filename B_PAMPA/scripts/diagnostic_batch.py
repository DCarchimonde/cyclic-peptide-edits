"""B45-B49. Measurement, acquisition, scoring and mapping sensitivity."""
import argparse
from importlib import import_module
import json
from pathlib import Path
import traceback
from zipfile import ZipFile, ZIP_DEFLATED

import coverage_challenge as split

STAGES = {
    "B45":("contrast_signs",("signs_effects.csv","signs_clusters.csv","signs_folds.csv",
                            "signs_replay.csv","signs_status.json")),
    "B46":("paired_budget",("budget_effects.csv","budget_clusters.csv","budget_replay.csv","budget_status.json")),
    "B47":("contrast_features",("feature_effects.csv","feature_clusters.csv","feature_replay.csv","feature_status.json")),
    "B48":("measurement_sensitivity",("sensitivity_curves.csv","sensitivity_layouts.csv",
                                     "sensitivity_replay.csv","sensitivity_status.json")),
    "B49":("equivalent_edits",("map_summary.csv","map_thorpe.csv","map_replay.csv","map_status.json")),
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
    plan = dict(seed=split.SEED,layouts=list(range(1,21)),budgets=[4,8,16],primary_budget=16,
                primary_order="query_trace_binary",execution=list(STAGES),
                main="B46: paired regret for Trace minus 32-stream random mean at 16 with no learned prior.",
                secondary="B46: Trace at 8 versus random at 16 is exploratory. No equivalence claim.",
                checks={"B45":"Measured directions versus mean over all sign assignments at zero prior.",
                        "B47":"Full kernel versus radius-3 product cosine on the same full-kernel purchase order.",
                        "B48":"Per-variant bounded measurement errors under fixed acquisition.",
                        "B49":"Equivalent index pairs for each product. No assay-based decisions."},
                scope="Same studies as B43. Conditional resampling. No independent confirmation or tuning.",
                threads=opts.threads,
                code={p.name:split.sha(p) for p in sorted(Path(__file__).parent.glob("*.py"))})
    split.write(out/"diagnostic_plan.json",plan)
    state,errors,files = {},[],[out/"diagnostic_plan.json"]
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
    path = out/"B_return_45.zip"
    with ZipFile(path.with_suffix(".tmp"),"w",compression=ZIP_DEFLATED) as z:
        for f in files+[out/"batch_status.json"]:
            z.write(f,f.name)
    path.with_suffix(".tmp").replace(path)
    print(f"B_BATCH_{status} "+" ".join(k+"="+state[k]["status"] for k in sorted(state)),flush=True)
    print(f"B_RETURN={path}",flush=True)


if __name__=="__main__":
    main()
