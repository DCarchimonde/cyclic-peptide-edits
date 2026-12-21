"""Copy four authorized local extracts from an existing grouped plot-data directory."""
import argparse
import csv
from hashlib import sha256
from pathlib import Path

ROOT = Path(__file__).resolve().parent
GROUPS = {"f1": "Fig4", "f4": "FigS2"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data", type=Path, help="Directory containing Fig4/ and FigS2/")
    args = parser.parse_args()
    pending = []
    with (ROOT / "LOCAL_INPUTS.tsv").open(encoding="utf8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            dst = ROOT / row["path"]
            if dst.parent.name not in GROUPS:
                continue
            src = args.data / GROUPS[dst.parent.name] / dst.name
            if not src.is_file():
                raise SystemExit(f"Missing input: {src}")
            data = src.read_bytes()
            if sha256(data).hexdigest() != row["sha256"]:
                raise SystemExit(f"Unexpected SHA-256: {src}")
            if dst.exists() and dst.read_bytes() != data:
                raise SystemExit(f"Refusing to replace a different local file: {dst}")
            pending.append((dst, data))
    if len(pending) != 4:
        raise SystemExit("Expected four entries in LOCAL_INPUTS.tsv")
    for dst, data in pending:
        if not dst.exists():
            dst.parent.mkdir(parents=True, exist_ok=True)
            with dst.open("xb") as handle:
                handle.write(data)
    print("Verified four local inputs. Keep these files out of version control.")


if __name__ == "__main__":
    main()
