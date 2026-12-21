"""Acquire or verify the two original public files. Requires Python 3.9+ and no third-party modules."""
import argparse
import csv
from hashlib import sha256
from io import StringIO
from pathlib import Path
from time import sleep
from urllib.request import urlopen

ROOT = Path(__file__).resolve().parent
FILES = {
    "AqSolDB.csv": (
        "https://raw.githubusercontent.com/mcsorkun/AqSolDB/8e02b548fd9a78778ff89a5aa9a460d1a289cc3a/results/data_curated.csv",
        "363a42a4e4ea8e6039758146d34efdd95cde2da81c665316cacc1869e0a805ed",
        9982, ("ID", "SMILES", "Solubility")
    ),
    "Lipophilicity.csv": (
        "https://deepchemdata.s3-us-west-1.amazonaws.com/datasets/Lipophilicity.csv",
        "aed41590cb30609d51d8e08ad3ff06495a76e80e211358801f596b10da69bacd",
        4200, ("CMPD_CHEMBLID", "smiles", "exp")
    )
}

def download(url):
    for i in range(4):
        try:
            with urlopen(url, timeout=90) as rsp:
                return rsp.read()
        except OSError:
            if i == 3:
                raise
            sleep(2 ** i)

def check(name, blob):
    _, digest, rows, cols = FILES[name]
    if sha256(blob).hexdigest() != digest:
        raise ValueError(f"{name} failed SHA-256. The source may have changed.")
    reader = csv.reader(StringIO(blob.decode("utf-8-sig"), newline=""))
    header = next(reader)
    if not set(cols) <= set(header) or sum(1 for _ in reader) != rows:
        raise ValueError(f"{name} failed its schema or record-count check")
    print(f"PASS  {name}  {rows} records  SHA-256 {digest}")

def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--dir", type=Path, default=ROOT / "raw", help="Output or existing data folder")
    ap.add_argument("--offline", action="store_true", help="Verify files only, without making requests")
    args = ap.parse_args()
    if not args.offline:
        args.dir.mkdir(parents=True, exist_ok=True)
    for name, (url, *_rest) in FILES.items():
        path = args.dir / name
        if path.exists() or args.offline:
            check(name, path.read_bytes())
        else:
            contents = download(url)
            check(name, contents)
            with path.open("xb") as output:
                output.write(contents)
if __name__ == "__main__":
    main()
