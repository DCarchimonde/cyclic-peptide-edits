"""B54–B61. Fixed decision rule, locked acquisition schedules and independent source discovery."""
import argparse
from importlib import import_module
import json
from pathlib import Path
import traceback
from zipfile import ZipFile, ZIP_DEFLATED

import coverage_challenge as split

CORE = {"B54":"choice_checks","B55":"choice_orders","B56":"choice_readout","B57":"decision_compare"}
LOOKUP = {"B58":"chembl_screen","B59":"external_files","B60":"npmmp_screen","B61":"blind_transfer"}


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
    files = [out/"choice_plan.json"]
    inputs = [scripts.parent/"results/transfer_review/curve_values.csv",scripts.parent/"CHOICE_DESIGN.md"]
    plan = dict(seed=split.SEED,layouts=list(range(1,21)),budgets=list(range(2,17,2)),
        primary="robust_choice minus d_opt_binary. Mean parent regret across eight prefixes, separately per study.",
        requirement="Both differences below -1e-7, upper protocol reweighting limit below zero and both equal-cluster signs negative.",
        secondary="Matched choice, exchange variants, trace, nearest, random, hit, large loss, individual budgets.",
        fixed_decoder="Full B51 kernel. Zero prior and 0.25 ridge. Same constraints on each arm.",
        design="Maximize worst normalized expected utility over full, change_parent, site_parent.",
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
        if label=="B61" and (state["B58"]["status"]=="ERROR" or state["B56"]["status"]!="OK"):
            state[label] = dict(status="SKIPPED",reason="Missing B58 inputs or unverified B56 decoder")
            continue
        print(f"Starting {label}",flush=True)
        required = ()
        try:
            module = import_module(name)
            required = module.REPORTS
            if label=="B57":
                link = json.loads((out/"choice_readout.json").read_text(encoding="utf-8"))
                if link["ledger_sha256"]!=split.sha(out/module.LEDGER) or link["replay"]!=192:
                    raise ValueError("B56 ledger or archived controls changed")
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
    primary = state["B57"].get("provisional_support") if core=="OK" else None
    split.write(out/"batch_status.json",dict(status=status,core=core,lookup=lookup,
        provisional_support=primary,validated_external_panels=0,steps=state,
        sha256={f.name:split.sha(f) for f in files}))
    path = out/"B_return_55.zip"
    with ZipFile(path.with_suffix(".tmp"),"w",compression=ZIP_DEFLATED) as z:
        for f in files+[out/"batch_status.json"]:
            z.write(f,f.name)
    path.with_suffix(".tmp").replace(path)
    print(f"B_PRIMARY core={core} provisional_support={primary} lookup={lookup} validated_external=0",flush=True)
    print(f"B_BATCH_{status} "+" ".join(k+"="+state[k]["status"] for k in sorted(state)),flush=True)
    print(f"B_RETURN={path}",flush=True)


if __name__=="__main__":
    main()
