"""Build each complete figure from the research archive. No network access."""

import argparse
import os
import subprocess
import sys

from _inputs import HERE, NAMES, inspect_inputs


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--check-only", action="store_true", help="Verify input files without plotting."
    )
    parser.add_argument(
        "--require-all", action="store_true", help="Fail if any figure lacks local inputs."
    )
    args = parser.parse_args()
    env = dict(
        os.environ,
        OPENBLAS_NUM_THREADS="1",
        MKL_NUM_THREADS="1",
        OMP_NUM_THREADS="1",
    )
    skipped = []
    failed = []
    done = []
    for name in NAMES:
        optional, errors = inspect_inputs(name)
        if errors:
            print(f"ERROR {name}: " + ", ".join(errors), flush=True)
            failed.append(name)
            continue
        if optional:
            print(f"SKIP {name}, requires local inputs: " + ", ".join(optional), flush=True)
            skipped.append(name)
            continue
        if not args.check_only:
            process = subprocess.run(
                [sys.executable, "-X", "utf8", "-B", str(HERE / f"{name}.py")], cwd=HERE, env=env
            )
            if process.returncode:
                failed.append(name)
                continue
        done.append(name)
    action = "verified" if args.check_only else "rendered"
    print(f"{len(done)}/{len(NAMES)} {action}.")
    if skipped:
        print(
            "Skipped: " + ", ".join(skipped) + ". See plots/README.md for the four local inputs."
        )
    if failed:
        print("Failed: " + ", ".join(failed) + ". See errors above.", file=sys.stderr)
    if failed or (args.require_all and skipped):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
