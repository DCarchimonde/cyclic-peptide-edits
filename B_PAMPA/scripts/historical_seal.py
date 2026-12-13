"""B67. Freeze choices only for explicit B66 menus after a second overlap screen."""
from collections import Counter
import json
from pathlib import Path
from rdkit import rdBase
from threadpoolctl import threadpool_limits

import blind_transfer as checks
import coverage_challenge as split
import historical_screen as scan
from pair_chemistry import read_csv,write_csv
import transfer_exchange as method

REPORTS = ("historical_registry.csv","historical_seal.json")


def main(out:Path,threads:int):
    status = json.loads((out/scan.REPORTS[-1]).read_bytes())
    path = out/scan.LOCAL
    if (split.sha(path)!=status["local_sha256"] or not status["search_complete"]
            or status["labels_unlocked"] or status["validated_panels"]):
        raise ValueError("External discovery incomplete or changed")
    rows = [r for r in read_csv(path) if r["counted"]=="True" and r["observed_parent"]=="True"]
    if len({r["group_id"] for r in rows})!=status["panels"]:
        raise ValueError("Mismatched panel count")
    stats = Counter()
    pins,registry = {},[]
    with threadpool_limits(limits=threads),rdBase.BlockLogs():
        queries = checks.groups(rows,stats)
        if queries:
            folder = out/"historical_local"
            folder.mkdir()
            registry,pins = method.seal(folder,queries)
    write_csv(out/REPORTS[0],registry,checks.PUBLIC)
    result = dict(status="OK",explicit=status["panels"],sealed_panels=len(queries),
                  donor_runs=len(registry),labels_unlocked=False,validated_panels=0)
    split.write(out/REPORTS[1],dict(**result,commitments=pins,policy=list(method.ARMS),
          exclusions=dict(stats),sha256=split.sha(out/REPORTS[0]),source_sha256=status["local_sha256"],
          scope="Secondary discovery only. Empty coverage means no eligible explicit structures. "
                "Manual verification of source independence and assay protocol is still required."))
    print("B_HISTORY_SEAL_OK explicit={explicit} sealed={sealed_panels} validated=0".format(**result),flush=True)
    return result
