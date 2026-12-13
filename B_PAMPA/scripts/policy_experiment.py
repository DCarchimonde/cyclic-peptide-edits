"""B68–B72. Learn the value of replacing one measurement pair. Keep external readouts sealed."""
import argparse
from importlib import import_module
import json
from pathlib import Path
import traceback
from zipfile import ZipFile, ZIP_DEFLATED

import coverage_challenge as split

CORE = {"B68":"policy_features","B69":"policy_history","B70":"policy_orders","B71":"policy_readout"}
LOOKUP = {"B72":"extended_sources"}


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
    files = [out/"policy_plan.json"]
    inputs = [scripts.parent/"results/exchange_review/exchange_effects.csv",scripts.parent/"POLICY_DESIGN.md"]
    plan = dict(seed=split.SEED,layouts=list(range(1,21)),budgets=list(range(2,17,2)),
        primary="learned_swap minus D-opt greedy AND D-opt exchange. Integrated regret on each source.",
        requirement="All four differences below -1e-7, upper paired protocol limits below 0 and negative equal-cluster differences.",
        secondary="Falsifiers are learned_anchors, permuted_swap, single_swap. Old protocol and trace orders are replay controls.",
        algorithm_seed=680013,history_permutation_seed=680054,model_seed=680071,
        fixed_decoder="Unchanged B51 full kernel, zero prior and 0.25 ridge. Identical feasible pools.",
        design="Other-study saving minus harm over greedy, exchange and single-pair replacements. Same actions for untrained and permuted comparisons.",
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
    primary = state["B71"].get("internal_support") if core=="OK" else None
    split.write(out/"batch_status.json",dict(status=status,core=core,lookup=lookup,
        internal_support=primary,falsification_pass=state["B71"].get("falsification_pass"),validated_external_panels=0,steps=state,
        sha256={f.name:split.sha(f) for f in files}))
    path = out/"B_return_68.zip"
    with ZipFile(path.with_suffix(".tmp"),"w",compression=ZIP_DEFLATED) as z:
        for f in files+[out/"batch_status.json"]:
            z.write(f,f.name)
    path.with_suffix(".tmp").replace(path)
    print(f"B_PRIMARY core={core} internal_support={primary} lookup={lookup} validated_external=0",flush=True)
    print("B_EXTERNAL search={} panels={} inferred_only={} verified_primary=0".format(
        lookup,state["B72"].get("panels","NA"),state["B72"].get("inferred_only","NA")),flush=True)
    print(f"B_BATCH_{status} "+" ".join(k+"="+state[k]["status"] for k in sorted(state)),flush=True)
    print(f"B_RETURN={path}",flush=True)


if __name__=="__main__":
    main()
