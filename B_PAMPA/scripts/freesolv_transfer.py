"""Predeclared hydration-energy transfer test. Acquisition uses structure and GAFF only."""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import itertools
import json
from pathlib import Path
import platform
import time
import urllib.request

import numpy as np
from rdkit import Chem, DataStructs, rdBase
from rdkit.Chem import rdFingerprintGenerator
from rdkit.Chem.rdMolDescriptors import CalcMolFormula
import scipy
from scipy.special import ndtr

import budget_joint as joint
from direct_guarantee import protected, plan_menu

COMMIT = "9d8a8097d587a6c084befbb2abde6dd2a0f31ba3"
URL = f"https://raw.githubusercontent.com/MobleyLab/FreeSolv/{COMMIT}/database.txt"
DIGEST = "2d13f095713bc39b85f85dd7b4e5483fbb12fc694bf253bb1d92a4c4d484f260"
CAPS = (0, 10, 25, 50, 75, 100)
POLICIES = ("gaussian", "exposure", "coverage")


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def source(cache, download):
    path = Path(cache) / "database.txt"
    if not path.exists():
        if not download:
            raise FileNotFoundError(f"Missing {path}. Supply --download or copy the pinned source.")
        for attempt in range(3):
            try:
                with urllib.request.urlopen(URL, timeout=60) as stream:
                    raw = stream.read()
                if hashlib.sha256(raw).hexdigest() != DIGEST:
                    raise ValueError("Unrecognized downloaded database")
                path.parent.mkdir(exist_ok=True, parents=True)
                path.write_bytes(raw)
                break
            except OSError:
                if attempt == 2:
                    raise
                time.sleep(2 ** attempt)
    if sha256(path) != DIGEST:
        raise ValueError("Unrecognized database in local cache")
    return path


def fields(path):
    for line in path.read_text().splitlines():
        if line.strip() and not line.startswith("#"):
            row = [f.strip() for f in line.split(";")]
            if len(row) != 10:
                raise ValueError("Unexpected number of archive fields")
            yield row


def inputs(path):
    """Only identifiers, molecular structures and computed free energies leave this step."""
    raw = sorted((r[0], r[1], -float(r[5])) for r in fields(path))
    structures = defaultdict(list)
    by_id = {}
    for uid, smi, mu in raw:
        mol = Chem.MolFromSmiles(smi)
        if mol is None or uid in by_id or not np.isfinite(mu):
            raise ValueError(f"Invalid record {uid}")
        by_id[uid] = (mol, mu)
        structures[CalcMolFormula(mol)].append(uid)
    canonical = {Chem.MolToSmiles(mol, isomericSmiles=True) for mol, _ in by_id.values()}
    if len(canonical) != len(raw) or len(canonical) != 642:
        raise ValueError("The pinned version must have 642 distinct canonical structures")
    groups = {f: items for f, items in sorted(structures.items()) if len(items) >= 2}
    ids = sorted(itertools.chain.from_iterable(groups.values()))
    index = {uid: i for i, uid in enumerate(ids)}
    menus = [np.array([index[uid] for uid in items]) for items in groups.values()]
    if len(menus) != 125 or len(ids) != 385 or len(index) != len(ids):
        raise ValueError("Unexpected menu counts")
    prior = np.array([by_id[uid][1] for uid in ids])
    fp = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    bits = [fp.GetFingerprint(by_id[uid][0]) for uid in ids]
    gram = np.array([DataStructs.BulkTanimotoSimilarity(v, bits) for v in bits])
    cov = .75 * gram + .25 * np.eye(len(ids))
    if not np.allclose(cov, cov.T) or np.linalg.eigvalsh(cov)[0] < .25 - 1e-9:
        raise ValueError("Invalid covariance")
    return ids, menus, prior, cov


def acquisition(menus, mu, cov):
    """Collapse equal-cost within-menu options before multiple-choice knapsack."""
    all_options = {policy: [] for policy in POLICIES}
    for menu in menus:
        p = joint.probs(mu[menu])
        A = plan_menu(menu, cov, mu, 1., 0.)
        # Direct closed-form check, including deterministic diagonal entries.
        sd = np.sqrt(2. - 2.*cov[np.ix_(menu, menu)])
        gap = mu[menu][None, :] - mu[menu][:, None]
        z = gap / np.where(sd == 0., 1., sd)
        expected = gap * ndtr(z) + sd * np.exp(-0.5 * z*z)/np.sqrt(2.*np.pi)
        np.testing.assert_allclose(A, expected, atol=1e-12, rtol=0.)
        local = {name: [(0, (), 0., 0., None)] for name in POLICIES}
        for size in range(2, len(menu)+1):
            best = {}
            for subset in itertools.combinations(range(len(menu)), size):
                ix = np.array(subset)
                chosen = tuple(int(i) for i in menu[ix])
                obj = dict(gaussian=p[ix] @ A[np.ix_(ix, ix)].max(axis=1),
                           coverage=float(size == len(menu)), exposure=p[ix].sum())
                for name, val in obj.items():
                    sample = (float(val)/len(menus), chosen)
                    if joint.better(sample, best.get(name)):
                        best[name] = sample
            for name, (val, chosen) in best.items():
                local[name].append((size, chosen, val, 0., None))
        for name in POLICIES:
            all_options[name].append(local[name])
    return {name: joint.knapsack(options, cap=len(mu)) for name, options in all_options.items()}


def plans(ids, menus, mu, cov):
    tables = acquisition(menus, mu, cov)
    rows = []
    for percent in CAPS:
        cap = int(percent * len(ids) // 100)
        for name in POLICIES:
            value, (spent, _, bought), _ = joint.choose({0: tables[name]}, cap, 1)
            if len(set(bought)) != spent or spent > cap:
                raise ValueError("Invalid budget")
            rows.append(dict(percent=percent, cap=cap, policy=name, reads=spent,
                             objective=float(value), ids=" ".join(ids[i] for i in bought)))
    for name, chosen in (("prior", []), ("full_read", ids)):
        rows.append(dict(percent=100 if chosen else 0, cap=len(chosen), policy=name, reads=len(chosen),
                         objective="", ids=" ".join(chosen)))
    return rows


def experimental(path, ids):
    measured = {r[0]: (-float(r[3]), float(r[4])) for r in fields(path)}
    y, uncertainty = np.array([measured[uid] for uid in ids]).T
    if not np.isfinite(y).all() or not np.isfinite(uncertainty).all() or np.any(uncertainty < 0.):
        raise ValueError("Invalid experimental fields")
    return y, uncertainty


def evaluate(ids, menus, mu, y, radius, bought):
    selected = np.isin(ids, bought.split())
    visible = np.where(selected, y, np.nan)
    radii = np.where(selected, radius, 0.)
    loss, hit, gains, base, changes, checked = [], [], [], [], [], []
    for m in menus:
        old = joint.probs(mu[m])
        q, bound = protected(old, visible[m], radii[m])
        truth = y[m]
        change = q - old
        achieved = change @ truth
        # Minimum improvement over the simultaneous rectangle is analytic.
        minimum = achieved - np.abs(change) @ radius[m]
        if abs(minimum - bound) > 1.e-10 or bound < -1.e-12 or achieved + 1.e-12 < bound:
            raise AssertionError("Menu lower-bound identity failed")
        if np.any(change[~selected[m]] != 0.) or min(q) < 0. or abs(q.sum()-1.) > 1.e-12:
            raise AssertionError("Unpurchased option mass changed or invalid probabilities")
        loss.append((truth.max() - truth) @ q)
        hit.append((truth >= truth.max() - 1.e-7) @ q)
        gains.append(bound)
        base.append((truth.max() - truth) @ old)
        changes.append(int(np.max(np.abs(change)) > 1.e-12))
        checked.append(int(selected[m].sum() >= 2))
    baseline, regret = np.mean(base), np.mean(loss)
    gain, lower = baseline-regret, np.mean(gains)
    if lower > gain + 1.e-10 or (not np.any(radius) and abs(lower - gain) > 1.e-10):
        raise AssertionError("Aggregate gain identity failed")
    return dict(regret=regret, hit=np.mean(hit), baseline=baseline, improvement=gain,
                lower=lower, changed=sum(changes), menus_with_two_reads=sum(checked))


def save(path, rows):
    with path.open("w", newline="") as stream:
        out = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        out.writeheader()
        for row in rows:
            out.writerow({k: format(v, ".12g") if isinstance(v, float) else v for k, v in row.items()})


def run(cache, out, download=False, plan_only=False):
    import direct_guarantee
    path = source(cache, download)
    ids, menus, mu, cov = inputs(path)
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    rows = plans(ids, menus, mu, cov)
    save(out / "plans.csv", rows)
    audit = dict(url=URL, sha256=sha256(path), plans_sha256=sha256(out / "plans.csv"),
                 python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
                 rdkit=rdBase.rdkitVersion, script_sha256=sha256(__file__),
                 direct_guarantee_sha256=sha256(direct_guarantee.__file__),
                 budget_joint_sha256=sha256(joint.__file__),
                 menus=len(menus), structures=len(ids), excluded_singletons=642-len(ids),
                 menu_size_counts=dict(sorted(Counter(map(len, menus)).items())),
                 prior_ties=int(sum((joint.probs(mu[m])>0).sum()>1 for m in menus)))
    print("PASS input and complete plan SHA-256", audit["sha256"], audit["plans_sha256"])
    print("Menus, candidates and prior ties", len(menus), len(ids), audit["prior_ties"])
    if not plan_only:
        y, uncertainty = experimental(path, ids)
        result = []
        for name, radius in (("zero", np.zeros_like(y)), ("reported", uncertainty)):
            for row in rows:
                metrics = evaluate(ids, menus, mu, y, radius, row["ids"])
                if row["policy"] == "full_read" and name == "zero":
                    assert abs(metrics["regret"]) < 1.e-12 and abs(metrics["hit"] - 1.) < 1.e-12
                result.append(dict(radius=name, **{k: v for k, v in row.items() if k != "ids"}, **metrics))
        save(out / "summary.csv", result)
        audit.update(menu_checks=len(result)*len(menus), readout_rows=len(result),
                     reported_radius_equal_0p6=int((uncertainty == .6).sum()),
                     reported_radius_min=float(uncertainty.min()), reported_radius_max=float(uncertainty.max()))
        print("PASS menu and aggregate bound identities and exact full-read endpoint", audit["menu_checks"])
        print("radius policy cap reads regret hit improvement lower changed")
        for row in result:
            if row["percent"] == 25 or row["policy"] in ("prior", "full_read"):
                print(row["radius"], row["policy"], row["cap"], row["reads"],
                      *(f"{row[k]:.7f}" for k in ("regret", "hit", "improvement", "lower")), row["changed"])
    (out / "audit.json").write_text(json.dumps(audit, sort_keys=True, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--download", action="store_true")
    parser.add_argument("--plan-only", action="store_true", help="Never parse experimental scores or uncertainty")
    args = parser.parse_args()
    run(args.cache, args.out, args.download, args.plan_only)
