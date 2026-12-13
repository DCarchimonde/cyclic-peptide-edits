"""B62–B67. Target information exchange, archived controls and blind transfer."""
import argparse
from importlib import import_module
import json
from pathlib import Path
import traceback
from zipfile import ZipFile, ZIP_DEFLATED

import coverage_challenge as split

CORE = {"B62":"target_exchange","B63":"exchange_orders","B64":"exchange_readout"}
LOOKUP = {"B65":"secondary_seal","B66":"historical_screen","B67":"historical_seal"}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--threads",type=int,default=2)
    p.add_argument("--offline",action="store_true")
    opts = p.parse_args()
    out = opts.out.resolve()
    out.mkdir(exist_ok=True,parents=True)
    if any(out.iterdir()) or opts.threads<1:
        p.error("Use a fresh output directory and positive thread count")
    scripts = Path(__file__).resolve().parent
    files = [out/"exchange_plan.json"]
    inputs = [scripts.parent/"results/choice_review/decision_effects.csv",scripts.parent/"TARGET_EXCHANGE.md"]
    plan = dict(seed=split.SEED,layouts=list(range(1,21)),budgets=list(range(2,17,2)),
        primary="Protocol exchange minus D-opt greedy AND D-opt exchange. Integrated regret on each source.",
        requirement="All four differences below -1e-7, upper paired protocol limits below 0 and negative equal-cluster differences.",
        secondary="Omission and volume ablations, previous robust_choice, trace, hit and costly mistakes.",
        fixed_decoder="Unchanged B51 full kernel, zero prior and 0.25 ridge. Identical feasible pools.",
        design="Worst integrated target information improvement after each query protocol deletion, retaining 99% of reference log information per prefix.",
        limitations="Development data revisited. No external outcome scoring in this run.",
        core=CORE,lookup=LOOKUP,offline=opts.offline,threads=opts.threads,
        code={f.name:split.sha(f) for f in [*sorted(scripts.glob("*.py")),scripts.parent/"run_b.py"]},
        references={f.name:split.sha(f) if f.is_file() else None for f in inputs})
    split.write(files[0],plan)
    state,errors = {},[]
    for label,name in {**CORE,**LOOKUP}.items():
        if label in CORE and any(state[k]["status"]!="OK" for k in state):
            state[label] = dict(status="SKIPPED",reason="Incomplete preceding core step")
            continue
        if label in LOOKUP and opts.offline:
            state[label] = dict(status="SKIPPED",reason="Offline")
            continue
        if ((label=="B65" and state["B64"]["status"]!="OK") or
                (label=="B67" and (state["B66"]["status"]!="OK" or state["B64"]["status"]!="OK"))):
            state[label] = dict(status="SKIPPED",reason="Incomplete structural search or internal replay")
            continue
        print(f"Starting {label}",flush=True)
        required = ()
        try:
            module = import_module(name)
            required = module.REPORTS
            result = module.main(out,opts.threads)
            json.dumps(result,allow_nan=False)
            if result["status"] not in ("OK","REVIEW") or any(not (out/k).is_file() for k in required):
                raise ValueError("Incomplete "+label+" report")
            if label in LOOKUP and (result.get("validated_panels",0) or result.get("labels_unlocked",False)):
                raise ValueError("Unexpected external outcome evaluation")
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
    core = "OK" if all(state[k]["status"]=="OK" for k in CORE) else "REVIEW"
    lookup = "SKIPPED" if opts.offline else ("OK" if all(state[k]["status"]=="OK" for k in LOOKUP) else "REVIEW")
    status = core if lookup!="REVIEW" else "REVIEW"
    primary = state["B64"].get("internal_support") if core=="OK" else None
    split.write(out/"batch_status.json",dict(status=status,core=core,lookup=lookup,
        internal_support=primary,validated_external_panels=0,steps=state,
        sha256={f.name:split.sha(f) for f in files}))
    path = out/"B_return_62.zip"
    with ZipFile(path.with_suffix(".tmp"),"w",compression=ZIP_DEFLATED) as z:
        for f in files+[out/"batch_status.json"]:
            z.write(f,f.name)
    path.with_suffix(".tmp").replace(path)
    print(f"B_PRIMARY core={core} internal_support={primary} lookup={lookup} validated_external=0",flush=True)
    print("B_EXTERNAL secondary_sealed={} historical_sealed={} verified_primary=0".format(
        state["B65"].get("sealed_panels","NA"),state["B67"].get("sealed_panels","NA")),flush=True)
    print(f"B_BATCH_{status} "+" ".join(k+"="+state[k]["status"] for k in sorted(state)),flush=True)
    print(f"B_RETURN={path}",flush=True)


if __name__=="__main__":
    main()
