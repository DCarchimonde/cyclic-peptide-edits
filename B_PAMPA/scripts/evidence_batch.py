"""B_20 and B_21. Independent stages, verified reuse and a small summary archive."""
import argparse
import hashlib
import importlib
from importlib import metadata
import json
from pathlib import Path
import shutil
import sys
import traceback
from zipfile import ZipFile, ZIP_DEFLATED

CODE = Path(__file__).resolve().parent
RESULTS = CODE.parent / "results"
STAGES = {
    "B20": ("support_overlap", "source_swap.csv",
            ("overlap_replay.csv","overlap_balance.csv","overlap_summary.csv","overlap_signs.csv",
             "overlap_status.json")),
    "B21": ("measure_reuse", "budget_curve.csv",
            ("reuse_replay.csv","reuse_summary.csv","reuse_blocks.csv")),
}


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write(path, obj):
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(obj,indent=2,allow_nan=False)+"\n",encoding="utf-8")
    tmp.replace(path)


def manifest(stage, threads):
    module, reference, _ = STAGES[stage]
    base = importlib.import_module("support_design")
    code = ["support_design","query_design","source_swap","support_challenge","edit_metrics",
            "evidence_batch",module]
    if stage=="B21":
        code += ["decision_budget","budget_report"]
    files = [*base.ARCHIVE, "budget_comparison/"+reference]
    versions = {}
    for dep in ("pandas","numpy","scipy","scikit-learn","rdkit","threadpoolctl"):
        try:
            versions[dep] = metadata.version(dep)
        except metadata.PackageNotFoundError:
            versions[dep] = "unknown"
    return dict(stage=stage,threads=threads,python=sys.version.split()[0],versions=versions,
                rdkit=base.rdBase.rdkitVersion,
                code={name:digest(CODE/(name+".py")) for name in code},
                inputs={name:digest(RESULTS/name) for name in files})


def resume(folder, plan, required):
    # Only copy outputs from an identical completed step. Never re-use a failed step.
    for p in sorted(folder.parent.parent.glob("evidence-batch_*/"+folder.name+"/done.json"),reverse=True):
        if p.parent==folder:
            continue
        try:
            old = json.loads(p.read_text(encoding="utf-8"))
            if old["plan"]!=plan or old["result"]["status"]!="OK":
                continue
            checks = old["outputs"]
            if not set(required).issubset(checks) or any(
                    not k or not k.isascii() or not all(c.isalnum() or c in "._-" for c in k)
                    or not k.endswith((".csv",".json",".csv.gz")) or k=="done.json" for k in checks):
                continue
            if any(digest(p.parent/k)!=v for k,v in checks.items()):
                continue
        except (OSError,KeyError,ValueError,TypeError):
            continue
        for name,sha in checks.items():
            shutil.copyfile(p.parent/name,folder/name)
            if digest(folder/name)!=sha:
                raise ValueError("Changed cached report")
        print(f"{folder.name} reused verified stage from {p.parent.parent.name}",flush=True)
        return old["result"]
    return None


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--out",type=Path,required=True)
    parser.add_argument("--threads",type=int,default=2)
    args = parser.parse_args()
    if args.threads<1:
        parser.error("--threads must be positive")
    out = args.out.resolve()
    out.mkdir(parents=True,exist_ok=True)
    state, errors, reports = {},[],[]
    for stage,(module,_,required) in STAGES.items():
        folder = out/stage
        print(f"Starting {stage}",flush=True)
        try:
            folder.mkdir()
            plan = manifest(stage,args.threads)
            result = resume(folder,plan,required)
            reused = result is not None
            if result is None:
                result = importlib.import_module(module).main(folder,args.threads)
            if not all((folder/x).is_file() for x in required):
                raise ValueError("Incomplete stage reports")
            files = {p.name:digest(p) for p in sorted(folder.iterdir()) if p.is_file() and p.name!="done.json"}
            write(folder/"done.json",dict(plan=plan,result=result,outputs=files))
            state[stage] = dict(result,reused=reused)
            reports.extend(folder/f for f in (*required,"done.json"))
        except (Exception,SystemExit):
            errors.append(stage+"\n"+traceback.format_exc())
            print(errors[-1],flush=True)
            state[stage] = dict(status="ERROR")
            reports.extend(folder/f for f in required if (folder/f).is_file())
        write(out/"progress.json",state)
    if errors:
        (out/"errors.txt").write_text("\n".join(errors),encoding="utf-8")
        reports.append(out/"errors.txt")
    status = "OK" if all(r["status"]=="OK" for r in state.values()) else "REVIEW"
    write(out/"batch_status.json",dict(status=status,steps=state,
          sha256={x.relative_to(out).as_posix():digest(x) for x in reports}))
    archive = out/"B_return_20.zip"
    with ZipFile(archive.with_suffix(".tmp"),"w",compression=ZIP_DEFLATED) as z:
        for p in reports+[out/"batch_status.json"]:
            z.write(p,p.relative_to(out).as_posix())
    archive.with_suffix(".tmp").replace(archive)
    print(f"B_BATCH_{status} B20={state['B20']['status']} B21={state['B21']['status']}",flush=True)
    print(f"B_RETURN={archive}",flush=True)
    return int(bool(errors))


if __name__=="__main__":
    sys.exit(main())

