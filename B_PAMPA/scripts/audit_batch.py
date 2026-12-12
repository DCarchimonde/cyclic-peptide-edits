"""Launch B_25 and B_26 independently, then attempt an optional public-source inventory."""
import argparse
from importlib import import_module
import json
from pathlib import Path
import traceback
from zipfile import ZipFile,ZIP_DEFLATED
import coverage_challenge as split

STEPS = {
    "B25": ("entity_audit",("entity_costs.csv","entity_replay.csv","entity_effects.csv","entity_status.json")),
    "B26": ("blind_menu",("blind_summary.csv","blind_libraries.csv","blind_feasibility.csv","blind_status.json")),
    "B27": ("mata_inventory",("mata_status.json","mata_sheets.csv","mata_index.csv")),
}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--threads",type=int,required=True)
    p.add_argument("--offline",action="store_true",help="Skip optional B_27 source inventory")
    args = p.parse_args()
    out = args.out.resolve()
    out.mkdir(exist_ok=True,parents=True)
    if any(out.iterdir()) or args.threads<1:
        p.error("Use an empty output directory and a positive thread count")
    plan = dict(design="B25 entity overlap audit and B26 equal cost query comparisons",
                layouts=list(range(1,21)),budget=16,seed=split.SEED,
                b25_primary="no_purchased_variant",b26_primary=["all","cover_gap_binary","query_trace_binary"],
                b27_optional=True,offline=args.offline,threads=args.threads,
                code={f.name:split.sha(f) for f in sorted(Path(__file__).resolve().parent.glob("*.py"))})
    split.write(out/"audit_plan.json",plan)
    state,errors,files = {},[],[out/"audit_plan.json"]
    for label,(name,required) in STEPS.items():
        if label=="B27" and args.offline:
            state[label] = dict(status="SKIPPED")
            continue
        print(f"Starting {label}",flush=True)
        try:
            result = import_module(name).main(out,args.threads)
            json.dumps(result,allow_nan=False)
            if result["status"] not in ("OK","REVIEW") or any(not (out/f).is_file() for f in required):
                raise ValueError("Incomplete reports for "+label)
            state[label] = result
        except (Exception,SystemExit):
            state[label] = dict(status="REVIEW" if label=="B27" else "ERROR")
            errors.append(label+"\n"+traceback.format_exc())
            print(errors[-1],flush=True)
        files.extend(out/f for f in required if (out/f).is_file())
        split.write(out/"progress.json",state)
    if errors:
        (out/"errors.txt").write_text("\n".join(errors),encoding="utf-8")
        files.append(out/"errors.txt")
    status = "OK" if all(state[k]["status"]=="OK" for k in ("B25","B26")) else "REVIEW"
    split.write(out/"batch_status.json",dict(status=status,optional="B27",steps=state,
                                            sha256={f.name:split.sha(f) for f in files}))
    path = out/"B_return_25.zip"
    with ZipFile(path.with_suffix(".tmp"),"w",compression=ZIP_DEFLATED) as z:
        for f in files+[out/"batch_status.json"]:
            z.write(f,f.name)
    path.with_suffix(".tmp").replace(path)
    print(f"B_BATCH_{status} "+" ".join(k+"="+v["status"] for k,v in state.items()),flush=True)
    print(f"B_RETURN={path}",flush=True)


if __name__=="__main__":
    main()

