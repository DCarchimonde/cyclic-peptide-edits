# Calendar readout cross-check

From B_PAMPA, run the command below after placing the input archives in their normal cache paths.

```sh
python scripts/check_calendar.py --out results/multicentre/calendar_check.json
```

The script reuses the independent replication's source parser and fingerprint kernel. It recovers Golosov by author compound number, rebuilds the calendar eligibility table, checks the saved order IDs, generates random schedules and solves the response regression for both fields. It compares all panel, team, budget and overall estimates. It does not choose new purchase orders.

For uniform selection each binary menu has a hit probability of 0.5 and a regret equal to half its absolute gap. In Thorpe, one backbone has a single menu and the other has two. Equal backbone weights give `(0.63 / 2 + (0.29 / 2 + 0.02 / 2) / 2) / 2 = 0.19625`. Golosov gives `0.50 / 2 = 0.25`. The 2020 cutoff has both teams, yielding `(0.25 + 0.19625) / 2 = 0.223125`. Only Thorpe is evaluated at the 2021 and 2023 cutoffs.

The leading schedule has higher regret than uniform choice at all three cutoffs. Its regret is lower than both D-optimal schedules in 2020 and 2023 and higher in 2021. Thorpe recurs across the cutoffs, so the three comparisons share outcomes.
