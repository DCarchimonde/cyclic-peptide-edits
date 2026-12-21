"""Optional, online ChEMBL 37 check of identifiers and endpoint metadata. No outcome fields requested."""
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import csv
import json
from fetch import ROOT, download, check

api = "https://www.ebi.ac.uk/chembl/api/data/"
fields = ("activity_id", "standard_relation", "relation", "data_validity_comment",
          "standard_type", "potential_duplicate", "standard_units", "molecule_chembl_id")

def page(i):
    uri = ("activity.json?assay_chembl_id=CHEMBL3301363&only=" + ",".join(fields)
           + "&limit=1000&offset=" + str(i * 1000))
    return json.loads(download(api + uri))["activities"]

def main():
    data = ROOT / "raw" / "Lipophilicity.csv"
    check(data.name, data.read_bytes())
    with data.open(encoding="utf-8-sig", newline="") as inp:
        ids = {r["CMPD_CHEMBLID"] for r in csv.DictReader(inp)}
    version = json.loads(download(api + "status.json"))["chembl_db_version"]
    if version != "ChEMBL_37":
        raise RuntimeError(f"Found {version}. This comparison was made for ChEMBL_37 only.")
    assay = json.loads(download(api + "assay/CHEMBL3301363.json"))
    if assay["document_chembl_id"] != "CHEMBL3301361":
        raise ValueError("Unexpected document")
    with ThreadPoolExecutor(3) as pool:
        rows = [r for records in pool.map(page, range(5)) for r in records]
    flags = Counter(tuple(r[k] for k in fields[1:-1]) for r in rows)
    other = {r["molecule_chembl_id"] for r in rows}
    n = len(ids & other)
    if len({r["activity_id"] for r in rows}) != 4200 or len(ids) != 4200 or n != 4180:
        raise ValueError("The ChEMBL identifier comparison changed")
    if flags != Counter({(None, None, None, "LogD7.4", 0, None): 4200}):
        raise ValueError("The metadata check changed")
    print(f"{n} of {len(ids)} identifiers matched directly. All 4,200 activity types were LogD7.4.")
    print("Neither relation field was populated. The DeepChem file remains the benchmark.")
if __name__ == "__main__":
    main()
