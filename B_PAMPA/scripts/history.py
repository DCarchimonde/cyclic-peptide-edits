"""Rebuild the B36–92 evidence summary from public *_review tables."""
import argparse
import csv
import json
from math import isclose
from pathlib import Path

STUDIES = {"2020_Townsend": 636, "2021_Kelly": 458}
GATES = (("B55", "choice", 2), ("B62", "exchange", 4), ("B68", "policy", 4),
         ("B73", "panel", 6), ("B79", "pilot", 4), ("B86", "transport", 4))


def read(root, folder, stem, **where):
    path = root / (folder+"_review") / (stem+".csv")
    with path.open(encoding="utf-8-sig", newline="") as f:
        return [r for r in csv.DictReader(f) if all(r[k] == str(v) for k, v in where.items())]


def one(*args, **kwargs):
    row, = read(*args, **kwargs)
    return row


def effect(row):
    return ("{:+.5f} [{:+.5f}, {:+.5f}]".format(
        *(float(row[k]) for k in ("delta", "reweight_p025", "reweight_p975")))).replace("-", "−")


def paired_swaps(root, study, n):
    """Each query fold has four partners in each layout. Recover parent weighting."""
    rows = read(root, "transfer", "swap_pairs", target=study)
    if len(rows) != 200 or len({(r["rep"], r["block_a"], r["block_b"]) for r in rows}) != 200:
        raise ValueError("Expected 20 layouts of all ten fold pairs")
    matched = hindsight = mass = both = same = neither = 0
    for row in rows:
        diffs = [int(row["parents_"+s])*(float(row[s+"_own_regret"])-float(row[s+"_swapped_regret"]))
                 for s in ("a", "b")]
        if min(map(abs, diffs)) < 1e-7:
            raise ValueError("Define a tie rule for a changed archive")
        both += int(max(diffs) < 0)
        same += int(min(diffs) < 0 < max(diffs))
        neither += int(min(diffs) > 0)
        matched += sum(diffs)
        # Relative to using the a schedule for both, only b changes and vice versa.
        hindsight += max(diffs)
        mass += int(row["parents_a"]) + int(row["parents_b"])
    ref = one(root, "transfer", "swap_effects", target=study, control="swapped")
    if mass != 20*4*n or not isclose(matched/mass, float(ref["delta_regret"]), abs_tol=1e-10):
        raise ValueError("B50 matched comparison did not replay")
    return (f"| {study.split('_')[1]} | {both} | {same} | {neither} | "
            f"{matched/(2*mass):+.5f} | {hindsight/mass:+.5f} |").replace("-", "−")


def gate(root, batch, folder, size):
    stem = "decision" if folder == "choice" else folder
    rows = read(root, folder, stem+"_intervals", primary=True)
    if len(rows) != size or len({r["policy"] for r in rows}) != 1:
        raise ValueError("Changed primary comparison set")
    passed = 0
    for r in rows:
        if (r["endpoint"], r["cluster"], r["integrated"]) != ("regret", "protocol_id", "True"):
            raise ValueError("Unexpected primary row")
        b = one(root, folder, stem+"_intervals", target=r["target"], control=r["control"],
                policy=r["policy"], integrated=True, endpoint="regret", cluster="backbone_id")
        passed += int(float(r["delta"]) < -1e-7 and float(r["reweight_p975"]) < 0 and
                      float(r["equal_cluster_delta"]) < 0 and float(b["equal_cluster_delta"]) < 0)
    status = json.loads((root / (folder+"_review") / (stem+"_status.json")).read_bytes())
    if status.get("internal_support", status.get("provisional_support")) != (passed == size):
        raise ValueError("Support status differs")
    means = [float(one(root, folder, stem+"_effects", target=name, policy=rows[0]["policy"],
                       integrated=True, control="d_opt_binary")["regret"]) for name in STUDIES]
    link = f"results/{folder}_review/{stem}_intervals.csv"
    return f"| [{batch}]({link}) | `{rows[0]['policy']}` | {means[0]:.6f} | {means[1]:.6f} | {passed}/{size} |"


def render(root):
    earlier, controls, swaps, opening = [], [], [], []
    for study, n in STUDIES.items():
        label = study.split("_")[1]
        guard = one(root, "switch", "guard_effects", target=study, main_contrast=True)
        priors = read(root, "reference", "prior_effects", target=study, policy="query_trace_binary",
                      budget=16, contrast="update_minus_cold")
        zero, = [r for r in priors if r["prior"] == "no_prior"]
        if len(priors) != 4 or not all(float(r["delta_regret"]) < 0 for r in priors):
            raise ValueError("B43 prior result changed")
        earlier.append(f"| {label} | {float(guard['delta_regret']):+.5f} | {float(zero['cold_regret']):.5f} "
                       f"| {float(zero['update_regret']):.5f} |")
        scope = dict(target=study, cluster="protocol_id", endpoint="regret")
        signs = one(root, "diagnostic", "signs_clusters", control="sign_average", **scope)
        swap = one(root, "transfer", "swap_clusters", control="swapped", **scope)
        random = one(root, "transfer", "curve_integrated", control="random_binary", **scope)
        controls.append(f"| {label} | {effect(signs)} | {effect(swap)} | {effect(random)} |")
        swaps.append(paired_swaps(root, study, n))
        audit = one(root, "transport", "moment_audit", objective="real", target=study)
        opening.append(f"| {label} | {float(audit['median_correlation']):+.3f} | "
                       f"{float(audit['selected_loss']):.5f} | {float(audit['greedy_loss']):.5f} | "
                       f"{audit['same_first_primary']}/{audit['folds']} |")
    baselines = []
    for policy in ("random_binary", "d_opt_binary", "d_opt_exchange"):
        means = [float(one(root, "choice", "decision_effects", target=study, policy="robust_choice",
                           control=policy, integrated=True)["control_regret"]) for study in STUDIES]
        baselines.append(f"| [B55](results/choice_review/decision_effects.csv) | `{policy}` | "
                         f"{means[0]:.6f} | {means[1]:.6f} | — |")
    rows = baselines + [gate(root, *config) for config in GATES]
    return """# B36–B92 · Which choices helped site selection?

The two development studies contain 636 Townsend and 458 Kelly parents. Each decision recommends one of the measured sites for adding a backbone N-methyl group. Regret is the shortfall from the best measured site in log10 PAMPA. Lower is better. The 20 layouts repeatedly partition the same parents into five protocol-blocked folds. Intervals reweight protocols after averaging layouts within parent.

## What helped at 16 measurements?

[Requiring agreement after each single-pair deletion](results/switch_review/guard_effects.csv) increased regret relative to the full update with a chem_site prior. With the same Trace purchases, [all four starting models](results/reference_review/prior_effects.csv) improved after updating in each study. The zero prior starts with uniform choices.

| Study | Deletion guard − full update | Zero prior before | Zero prior after |
| --- | ---: | ---: | ---: |
""" + "\n".join(earlier) + """

The [B45 label check](results/diagnostic_review/signs_clusters.csv) holds the eight measured pairs fixed and averages losses over all 256 assignments of the two measured values within each pair. The [B50 query swap](results/transfer_review/swap_clusters.csv) holds out two folds at once and uses the same eligible pool to design each order for either the intended query structures or the partner fold. The [B51 comparison](results/transfer_review/curve_integrated.csv) averages eight budgets from 2 to 16 measured variants. Each cell shows a paired difference and its conditional 95% interval.

| Study | Observed − reassigned labels at 16 | Matched − swapped at 16 | Trace − random across budgets |
| --- | ---: | ---: | ---: |
""" + "\n".join(controls) + """

### Exploratory decomposition of B50

In most [fold pairs](results/transfer_review/swap_pairs.csv), one of the two schedules had lower regret on both query folds. The matched strategy still helped on average. A coin chooses one of the two schedules with equal probability, making its expected difference from matching half the swap contrast. The hindsight rule picks whichever common schedule has smaller total regret over the two folds using the observed outcomes. It measures how much a perfect selector could gain. Each evaluated fold has a 16-measurement allowance. Counts describe the 200 fold pairs per study. Differences weight parents equally over the full analysis.

| Study | Each prefers its own | Same schedule wins both | Each prefers the other's | Matched − coin | Matched − hindsight |
| --- | ---: | ---: | ---: | ---: | ---: |
""" + "\n".join(swaps) + """

## Which acquisition objective performed best across budgets?

Among the listed methods, greedy D-opt minimized mean regret in Townsend and exchange D-opt in Kelly. Each of the six subsequent designs missed at least one required comparison. The final column counts contrasts passing all four conditions, a difference below −0.0000001, a negative upper 95% protocol limit and negative differences under equal protocol and equal backbone weights. B55 compared with greedy D-opt alone, B73 also required the matched volume-panel control, and the remaining designs required both D-opt controls in both studies.

| Archive | Method | Townsend | Kelly | Passed |
| --- | --- | ---: | ---: | ---: |
""" + "\n".join(rows) + """

## Could transferred scores select the first measurement?

The [B92 audit](results/transport_review/moment_audit.csv) ranked eligible pairs by predicted utility and compared ranks with negative realized regret. Both median within-fold correlations were positive. Yet choosing the highest score incurred more regret than greedy D-opt. The optimizer of the full eight-budget schedule sometimes chose another opening.

| Study | Median Spearman correlation | Top score regret | Greedy regret | Same opening as full schedule |
| --- | ---: | ---: | ---: | ---: |
""" + "\n".join(opening) + """

These results describe reuse of two development studies. The literature review through B92 supplied no independent validation of the full purchase design. The [B98 factorial analysis](VALUE_FACTORIAL.md) separates reference selection from the way the measured contrasts enter the decoder.

Regenerate from B_PAMPA with `python scripts/history.py --results results --out HISTORY.md`.
"""


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--results", type=Path, default=Path("results"))
    p.add_argument("--out", type=Path, default=Path("HISTORY.md"))
    a = p.parse_args()
    a.out.write_text(render(a.results), encoding="utf-8")
