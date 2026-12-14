"""Audit published fiscal totals, without converting orders to unit prices.

Run from this directory. Fetch public award data or use --cache to read a
previously downloaded copy. Outputs are written under --out only.
"""
import argparse
import csv
from decimal import Decimal
import hashlib
import json
from pathlib import Path
import urllib.request
import xml.etree.ElementTree as ET


AWARDS = {
    "75N92022P00157_7529_-NONE-_-NONE-": "PAMPA screening service",
    "12305B22F0106_12H2_12305B19D0010_12H2": "Cyclic peptide microarray",
    "75N93023P01302_7529_-NONE-_-NONE-": "Custom peptide synthesis",
    "75N93022P00893_7529_-NONE-_-NONE-": "Custom peptide synthesis",
    "75N98026P00788_7529_-NONE-_-NONE-": "Custom peptide synthesis",
    "75N95020P00503_7529_-NONE-_-NONE-": "PAMPA supplies",
    "68HE0B22P0123_6800_-NONE-_-NONE-": "PAMPA assay system kit",
}
FPDS = "https://www.fpds.gov/ezsearch/FEEDS/ATOM?FEEDNAME=PUBLIC&q=DESCRIPTION_OF_REQUIREMENT%3A%22PAMPA%22"
USA = "https://api.usaspending.gov/api/v2/awards/CONT_AWD_"
URL = "https://www.usaspending.gov/award/CONT_AWD_"


def fetch(cache, url, filename):
    path = cache / filename
    if not path.exists():
        cache.mkdir(parents=True, exist_ok=True)
        with urllib.request.urlopen(url, timeout=60) as stream:
            raw = stream.read()
        path.write_bytes(raw)
    return path.read_bytes()


def money(value):
    return "null" if value is None else format(value, ".2f")


def write(path, rows):
    with path.open("w", encoding="utf-8", newline="") as out:
        csv_file = csv.DictWriter(out, fieldnames=list(rows[0]), lineterminator="\n")
        csv_file.writeheader()
        csv_file.writerows(rows)


def main(cache, out):
    out.mkdir(parents=True, exist_ok=True)
    rows = []
    for key, category in AWARDS.items():
        url = USA + key + "/"
        raw = fetch(cache, url, key + ".json")
        data = json.loads(raw, parse_float=Decimal)
        assert data["generated_unique_award_id"] == "CONT_AWD_" + key
        assert data["piid"] == key.split("_")[0]
        rows.append(dict(piid=data["piid"], category=category, signed=data["date_signed"],
                         agency=data["funding_agency"]["subtier_agency"]["name"],
                         recipient=data["recipient"]["recipient_name"],
                         uei=data["recipient"]["recipient_uei"],
                         obligation_usd=money(data["total_obligation"]),
                         outlay_usd=money(data["total_outlay"]),
                         account_outlay_usd=money(data["total_account_outlay"]),
                         outlay_disclosed=data["total_outlay"] is not None,
                         unit_price_disclosed=False, linked_to_project=False,
                         api=url, record=URL+key, raw_sha256=hashlib.sha256(raw).hexdigest()))
    write(out / "us_awards.csv", rows)
    raw = fetch(cache, FPDS, "descpampa.xml")
    actions = []
    for entry in ET.fromstring(raw).findall(".//{*}entry"):
        def field(name):
            return entry.findtext(".//{*}" + name)
        if field("PIID") != rows[0]["piid"]:
            continue
        assert field("UEI") == rows[0]["uei"]
        assert "PAMPA SCREENING" in field("descriptionOfContractRequirement")
        actions.append(dict(piid=field("PIID"), modification=field("modNumber"),
                            date=field("signedDate")[:10], recipient=field("vendorName"),
                            uei=field("UEI"), obligation_change_usd=field("obligatedAmount"),
                            cumulative_obligation_usd=field("totalObligatedAmount"),
                            feed=FPDS, raw_sha256=hashlib.sha256(raw).hexdigest()))
    assert len(actions) == 2, "The live FPDS feed may have moved records. Search by PIID."
    assert sum(Decimal(r["obligation_change_usd"]) for r in actions) == Decimal(rows[0]["obligation_usd"])
    write(out / "us_pampa_actions.csv", actions)
    for row in rows:
        print(row["piid"], row["category"], "obligated", row["obligation_usd"], "outlay", row["outlay_usd"])
    print("PASS matched USAspending and FPDS on PIID, UEI, service and sum of obligation changes")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache", type=Path, default=Path("cache"))
    p.add_argument("--out", type=Path, default=Path("verification"))
    args = p.parse_args()
    main(args.cache, args.out)
