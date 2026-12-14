# Independent check of the external readouts

Run from B_PAMPA with the original source tables and published result files in place.

```sh
python scripts/replicate_multicentre.py --reviewed --out results/multicentre/independent_reviewed.json
python scripts/replicate_multicentre.py --out results/multicentre/independent.json
```

The first command checks B127. It removes Kaneda from both the reference pool and the held-out queries, reads the revised purchase orders, and regenerates the 512 random schedules per applicable split from the published seed. The second command reproduces the superseded B125/B126 record for provenance.

The audit recovers signed outcomes from the source tables and checks graph identifiers against the frozen inventory. It reuses the project's structural edit definitions and Thorpe graph assignments. It recomputes sparse fingerprint similarities, solves the ridge regression for each prefix from the two recorded option IDs, and assigns each menu its explicit hierarchical weight. It checks every key and both metrics in the panel, cluster, budget and population tables. B127 also checks all 256 cluster sign patterns, changing signs together on both sides of the split.

The audit is conditional on the recorded purchases and the supplied graph assignments. It evaluates their consequences without importing the study's scoring code. It does not rerun the allocation optimizer or the separate cluster-deletion refits.
