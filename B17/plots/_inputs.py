"""Verify the exact input files used by a figure."""

import csv
import hashlib
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
NAMES = [f"Fig{i}" for i in range(1, 10)] + [f"FigS{i}" for i in range(1, 12)]


def inspect_inputs(name):
    with (HERE / "Data_Map.csv").open(encoding="utf-8", newline="") as src:
        rows = [row for row in csv.DictReader(src) if row["figure"] == name]
    if not rows or name not in NAMES:
        raise ValueError(f"Missing or unrecognized mapping for {name}")
    optional = []
    errors = []
    for row in rows:
        relative = row["input"]
        file = ROOT / relative
        if not file.is_file():
            if row["source"] == "local":
                optional.append(relative)
            else:
                errors.append("missing " + relative)
        elif hashlib.sha256(file.read_bytes()).hexdigest() != row["sha256"]:
            errors.append("SHA-256 mismatch for " + relative)
    return optional, errors


def get_inputs(name):
    optional, errors = inspect_inputs(name)
    if errors:
        raise ValueError(name + " input error: " + ", ".join(errors))
    if optional:
        raise FileNotFoundError(
            name + " requires local inputs: " + ", ".join(optional) + ". See plots/README.md."
        )
    return ROOT / "research"
