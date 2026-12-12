"""B_32 to B_35. Pay for a pair, then decide how to spend the remaining budget."""
import argparse
from importlib import import_module
import json
from pathlib import Path
import traceback
from zipfile import ZipFile, ZIP_DEFLATED

import coverage_challenge as split

STAGES = {
    "B32":("adaptive_budget",("kg_status.json","kg_replay.csv","kg_summary.csv","kg_curves.csv",
                              "kg_clusters.csv","kg_overlap.csv")),
    "B33":("random_repeat",("random_summary.csv","random_repeats.csv","random_status.json")),
    "B34":("mata_panel",("mata_panel_status.json","mata_panel_columns.csv","mata_panel_rows.csv",
                         "mata_panel_terms.csv")),
    "B35":("mata_structures",("mata_structure_status.json","mata_structure_pages.csv","mata_structure_ids.csv",
                              "mata_structure_context.csv")),
}
OPTIONAL = ("B34","B35")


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
                main="kg_adaptive minus kg_fixed, parent mean regret at budget 16 by study",
                isolation="B28 unchanged. Query structures visible. No query labels enter selection.",
                pair="one new backbone, two measurements, common first acquisition for both KG arms",
                fixed="zero innovations during planning. Use actual purchased labels at evaluation.",
                adaptive="one-step knowledge gradient, update after each purchased pair",
                controls="B28 replay, matched arms and 32 new random streams",
                inference="conditional evaluation-cluster weights. Same studies as earlier exploratory analyses.",
                sources="offline, metadata only, excluded from evaluation",threads=opts.threads,
                code={p.name:split.sha(p) for p in sorted(Path(__file__).parent.glob("*.py"))})
    split.write(out/"decision_plan.json",plan)
    state,errors,files = {},[],[out/"decision_plan.json"]
    for label,(mod,required) in STAGES.items():
        if label=="B33" and state["B32"]["status"]!="OK":
            state[label] = dict(status="SKIPPED",reason="Requires a complete B32 replay")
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
    status = "OK" if all(state[k]["status"]=="OK" for k in ("B32","B33")) else "REVIEW"
    split.write(out/"batch_status.json",dict(status=status,optional=list(OPTIONAL),steps=state,
                sha256={f.name:split.sha(f) for f in files}))
    path = out/"B_return_32.zip"
    with ZipFile(path.with_suffix(".tmp"),"w",compression=ZIP_DEFLATED) as z:
        for f in files+[out/"batch_status.json"]:
            z.write(f,f.name)
    path.with_suffix(".tmp").replace(path)
    print(f"B_BATCH_{status} "+" ".join(k+"="+state[k]["status"] for k in sorted(state)),flush=True)
    print(f"B_RETURN={path}",flush=True)


if __name__=="__main__":
    main()
