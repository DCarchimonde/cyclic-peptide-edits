"""B86–B92. Estimate the transfer of individual contrasts and optimize the purchase order."""
import argparse
from importlib import import_module
import json
from pathlib import Path
import traceback
from zipfile import ZipFile, ZIP_DEFLATED

import coverage_challenge as split

CORE = {"B86":"transport_search","B87":"transport_moments","B88":"transport_orders","B89":"transport_readout"}
AUDIT = {"B92":"transport_audit"}
LOOKUP = {"B90":"workbook_recovery","B91":"workbook_sections"}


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
    files = [out/"transport_plan.json"]
    inputs = [scripts.parent/"results/pilot_review/pilot_effects.csv",scripts.parent/"TRANSPORT_DESIGN.md"]
    plan = dict(seed=split.SEED,layouts=list(range(1,21)),budgets=list(range(2,17,2)),
        primary="transport_dp versus d_opt_binary and d_opt_exchange, integrated over all eight budgets.",
        requirement="All four differences below -1e-7, negative upper protocol limits and negative equal-cluster differences.",
        secondary="Two separate gates for shared-shortlist determinant controls and geometry / shuffled training.",
        design="Cross-study single-pair moments, signed projection, exact nested DP on a shortlist including both anchors.",
        fixed_decoder="Full structural kernel, zero prior, paid pair differences, ridge 0.25.",
        audit_notes="B92 checks individual first-purchase predictions after B89. B90 and B91 are independent lookups.",
        limitations="Development data revisited. No external outcome scoring in this run.",
        core=CORE,audit=AUDIT,lookup=LOOKUP,offline=opts.offline,threads=opts.threads,
        code={f.name:split.sha(f) for f in [*sorted(scripts.glob("*.py")),scripts.parent/"run_b.py"]},
        references={f.name:split.sha(f) if f.is_file() else None for f in inputs})
    split.write(files[0],plan)
    state,errors = {},[]
    for label,name in {**CORE,**AUDIT,**LOOKUP}.items():
        if label in CORE and any(state[k]["status"]!="OK" for k in state):
            state[label] = dict(status="SKIPPED",reason="Incomplete preceding core step")
            continue
        if label in AUDIT and state["B89"]["status"]!="OK":
            state[label] = dict(status="SKIPPED",reason="Readout incomplete")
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
    audit = state["B92"]["status"]
    status = core if lookup!="REVIEW" and audit=="OK" else "REVIEW"
    primary = state["B89"].get("internal_support") if core=="OK" else None
    split.write(out/"batch_status.json",dict(status=status,core=core,audit=audit,lookup=lookup,
        internal_support=primary,stronger_support=state["B89"].get("stronger_support"),
        transfer_support=state["B89"].get("transfer_support"),validated_external_panels=0,steps=state,
        sha256={f.name:split.sha(f) for f in files}))
    path = out/"B_return_86.zip"
    with ZipFile(path.with_suffix(".tmp"),"w",compression=ZIP_DEFLATED) as z:
        for f in files+[out/"batch_status.json"]:
            z.write(f,f.name)
    path.with_suffix(".tmp").replace(path)
    print(f"B_PRIMARY core={core} internal_support={primary} lookup={lookup} validated_external=0",flush=True)
    print("B_EXTERNAL lookup={} verified={}/3 screens={} sections={}/2 validated=0".format(
        lookup,state["B90"].get("verified","NA"),state["B90"].get("screens","NA"),
        state["B91"].get("sections","NA")),flush=True)
    print(f"B_BATCH_{status} "+" ".join(k+"="+state[k]["status"] for k in sorted(state)),flush=True)
    print(f"B_RETURN={path}",flush=True)


if __name__=="__main__":
    main()
