"""Run B_18 and B_19 independently. Return only compact public-project summaries."""
import argparse
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys
import traceback
from zipfile import ZipFile, ZIP_DEFLATED

import decision_budget as study

ROOT = Path(__file__).resolve().parents[1]
SWAP = ("source_swap.csv","b16_replay.csv","prior_ablation.csv","ly_margins.csv","summary.json")
COMPACT = ("budget_replay.csv","budget_curve.csv","primary.csv","practical.csv","rescue_harm.csv",
           "plan.json","batch_status.json","errors.txt")


def run_swap(out, cache, threads):
    dst = out / "source_swap"
    dst.mkdir(exist_ok=True)
    stamp = cache / "source_swap.json"
    inputs = {str(p.relative_to(ROOT)):study.digest(p) for p in
              [ROOT/"results/external_transfer/external_parents.csv",
               *sorted((ROOT/"runs").glob("external-transfer_*/summary.json")),
               *sorted((ROOT/"runs").glob("external-transfer_*/transfer_predictions.csv"))]}
    if stamp.is_file():
        info = json.loads(stamp.read_text(encoding="utf-8"))
        old = ROOT / "runs" / Path(info["folder"]).name / "source_swap"
        if (info["inputs"] == inputs and set(info["files"]).issubset(SWAP)
                and all((old/k).is_file() and study.digest(old/k)==s for k,s in info["files"].items())):
            for k in info["files"]:
                shutil.copyfile(old/k, dst/k)
            print("Reused completed B_18 from",old,flush=True)
    if not (dst/"summary.json").is_file():
        subprocess.run([sys.executable,"-B","-X","utf8","-u",str(ROOT/"scripts/source_swap.py"),
                        "--out",str(dst),"--threads",str(threads)],check=True,cwd=ROOT)
    meta = json.loads((dst/"summary.json").read_text(encoding="utf-8"))
    if meta["status"] == "OK" and all((dst/k).is_file() for k in SWAP if k!="ly_margins.csv"):
        tmp = stamp.with_suffix(".tmp")
        tmp.write_text(json.dumps(dict(folder=out.name,inputs=inputs,
                           files={k:study.digest(dst/k) for k in SWAP if (dst/k).is_file()})),encoding="utf-8")
        tmp.replace(stamp)
    return {k:meta[k] for k in ("status","replay","same_lower","ly_run","ly_error")}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--threads",type=int,default=2)
    a = p.parse_args()
    out = a.out
    out.mkdir(exist_ok=True,parents=True)
    plan = study.plan_key()
    plan["runner"] = study.digest(__file__)
    plan["threads"] = a.threads
    raw = json.dumps(plan,sort_keys=True,indent=2)
    (out/"plan.json").write_text(raw,encoding="utf-8")
    cache = ROOT/"cache"/"budget_batch"/hashlib.sha256(raw.encode()).hexdigest()[:20]
    cache.mkdir(exist_ok=True,parents=True)
    state, errors = {}, []
    for task in ("B18","B19"):
        try:
            if task=="B18":
                state[task] = run_swap(out,cache,a.threads)
            else:
                stats = study.evaluate(out,cache,a.threads)
                stats["status"] = "OK" if stats["replay"]==stats["checks"]==16 else "REVIEW"
                state[task] = stats
        except Exception:
            state[task] = dict(status="ERROR")
            errors.append(task+"\n"+traceback.format_exc())
            print(errors[-1],flush=True)
    if errors:
        (out/"errors.txt").write_text("\n".join(errors),encoding="utf-8")
    state["status"] = "OK" if all(r["status"]=="OK" for r in state.values()) else "REVIEW"
    (out/"batch_status.json").write_text(json.dumps(state,indent=2),encoding="utf-8")
    archive = out/"B_return.zip"
    with ZipFile(archive.with_suffix(".tmp"),"w",compression=ZIP_DEFLATED) as z:
        for f in [*(out/k for k in COMPACT), *(out/"source_swap"/k for k in SWAP)]:
            if f.is_file():
                z.write(f,f.relative_to(out).as_posix())
    archive.with_suffix(".tmp").replace(archive)
    print(f"B_BATCH_{state['status']} B18={state['B18']['status']} B19={state['B19']['status']} "
          f"lower_both={state['B19'].get('lower_both','NA')}/2",flush=True)
    print(f"B_RETURN={archive}",flush=True)
    return int(bool(errors))


if __name__=="__main__":
    sys.exit(main())

