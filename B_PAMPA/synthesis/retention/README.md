## Follow-up on retention time

Read PROTOCOL.md before interpreting the three files. The check uses six original files from the pinned public RepoRT revision. The first run added to the initial group and product counts while formatting the inventory. This inflated the printed inventory. The correction changed no file eligibility, model input or purchased set. Compare provenance/first_seal.json with frozen/seal.json for the original plan hashes.

From B_PAMPA use the following commands. The first fetches the pinned sources into a local cache as needed. The next two use the same inputs and the fit and allocation functions in transfer. Generated plans contain indices and predictions. The source archives are not redistributed.

    python synthesis/retention/lock.py --cache runs/retention --out runs/rt_plans
    diff -r synthesis/retention/frozen runs/rt_plans
    python synthesis/retention/evaluate.py --cache runs/retention --out runs/rt_scores
    diff -r synthesis/retention/out runs/rt_scores

Use the pinned numerical environment for byte comparisons. The protocol is an internal record. Outcomes are public. All six sources use the data licenses specified by their providers.
