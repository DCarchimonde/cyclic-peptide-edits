"""Verify a public B17 checkout and replay its archived decisions offline."""
import argparse
import csv
import hashlib
import os
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
INDEX = ROOT / "MANIFEST-SHA256.txt"


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def integrity():
    failed = []
    rows = INDEX.read_text(encoding="utf8").splitlines()
    for line in rows:
        expected, name = line.split("  ", 1)
        path = ROOT / name
        if not path.is_file() or digest(path) != expected:
            failed.append(name)
    local = 0
    with (ROOT / "LOCAL_INPUTS.tsv").open(encoding="utf8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            path = ROOT / row["path"]
            if path.exists():
                if not path.is_file() or digest(path) != row["sha256"]:
                    failed.append(row["path"])
                local += 1
    if failed:
        raise SystemExit("Missing or changed files:\n" + "\n".join(failed))
    print(f"SHA256 OK: {len(rows)} public files, {local} optional local paths present.", flush=True)


def run(script, *args):
    env = dict(os.environ, PYTHONUTF8="1", PYTHONDONTWRITEBYTECODE="1",
               OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", OMP_NUM_THREADS="1",
               VECLIB_MAXIMUM_THREADS="1", NUMEXPR_NUM_THREADS="1", MPLBACKEND="Agg")
    env.pop("PYTHONOPTIMIZE", None)
    print("\n>>>", script, *args, flush=True)
    subprocess.run([sys.executable, "-B", script, *args], check=True, cwd=ROOT, env=env)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--integrity-only", action="store_true", help="Use only the standard library.")
    group.add_argument("--audit", action="store_true", help="Add three mathematical checks.")
    args = parser.parse_args()
    integrity()
    if args.integrity_only:
        return
    run("research/initial/Validation/verify.py")
    run("research/extension/R13/reproduce.py")
    run("research/extension/E17/reproduce.py")
    run("research/extension/E17/m15/transfer/verify.py")
    run("plots/Run_All.py", "--check-only")
    if args.audit:
        folder = "research/audit/mathreview/"
        run(folder + "check_examples.py")
        run(folder + "check_boundaries.py", "research/initial")
        run(folder + "check_calibration.py", "research/extension/R13/bench", "research/extension/E17")
    print("\nB17_REPLAY_OK" + (" with mathematical checks" if args.audit else ""))


if __name__ == "__main__":
    main()
