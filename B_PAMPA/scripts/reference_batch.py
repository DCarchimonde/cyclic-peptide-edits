"""B41-B44. Paired measurement effects and two retrospective literature cases."""
import argparse
from importlib import import_module
import json
from pathlib import Path
import traceback
from zipfile import ZipFile, ZIP_DEFLATED

import coverage_challenge as split

STAGES = {
    "B41":("thorpe_predict",("thorpe_predict_status.json","thorpe_structure_only.csv",
                             "thorpe_heads.csv","thorpe_paths.csv")),
    "B44":("analog_transfer",("analog_status.json","analog_scores.csv","analog_orders.csv")),
    "B42":("thorpe_cases",("thorpe_cases_status.json","thorpe_primary.csv","thorpe_cases.csv")),
    "B43":("paired_priors",("prior_status.json","prior_effects.csv","prior_clusters.csv","prior_replay.csv")),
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
                main="Within each study compare four priors updated from identical pairs, each versus its own cold arm.",
                contrasts="Also compare each revised arm to the revised zero prior and compare changes.",
                inference="Paired cluster sensitivity after averaging within parent. Reuses the original studies.",
                cases="Thorpe et al. 10.1039/D4SC02758B, Fig. 2B, Table 1, PAMPA log Papp only.",
                case_primary="B04 chem_site and fixed Kelly Trace at 16. Freeze forecasts before reading endpoints.",
                limits="Two retrospective, related parents on one provisional backbone. No model selection.",
                threads=opts.threads,
                code={p.name:split.sha(p) for p in sorted(Path(__file__).parent.glob("*.py"))})
    split.write(out/"reference_plan.json",plan)
    state,errors,files = {},[],[out/"reference_plan.json"]
    for label,(mod,required) in STAGES.items():
        if label in ("B42","B44") and state["B41"]["status"]!="OK":
            state[label] = dict(status="SKIPPED",reason="Requires B41 structure predictions")
            continue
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
    path = out/"B_return_41.zip"
    with ZipFile(path.with_suffix(".tmp"),"w",compression=ZIP_DEFLATED) as z:
        for f in files+[out/"batch_status.json"]:
            z.write(f,f.name)
    path.with_suffix(".tmp").replace(path)
    print(f"B_BATCH_{status} "+" ".join(k+"="+state[k]["status"] for k in sorted(state)),flush=True)
    print(f"B_RETURN={path}",flush=True)


if __name__=="__main__":
    main()
