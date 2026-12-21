# Solver checks on synthetic data

Run from the directory containing both src and toy, with Python assertions enabled.

    python -B toy/verify.py
    python -B toy/solver_tests.py

The first command is a standard-library check of the exact certificate in [example.md](example.md). The second requires the same NumPy, SciPy and threadpoolctl environment as src/design.py. Its reference output is [solver_summary.json](solver_summary.json). The reported SHA-256 identifies the solver file used. The script prints its results and leaves the saved record unchanged.

## What is tested

The four-candidate example first goes through the deployed basis, pricing and column-generation routines. Optimal probability, lower value, upper value and empirical area decomposition are compared with the exact answers. The numerical tolerance is an absolute 1e-8.

A separate suite generates 100 discrete instances using NumPy's default random generator with seed 89841. Each has one to three groups of three or four candidates and four to eleven equiprobable scenarios per group. The score scale cycles through 1/32, 1/16, 1/8, 1 and 2. These cover regret knots lying inside bins, aligned knots and knots in the open tail beyond 4. Both miss-penalty caps, zero and one, are checked on every instance.

For the primary budget of two reads times the number of groups the checker enumerates every feasible full schedule. It takes direct row maxima and forms empirical regret distribution functions on six elementary intervals. In one finite game a separate slope can be chosen on every elementary interval. In a second game slopes are shared within the solver's fixed bins. If an elementary interval contains multiple full bins then the CDF difference is constant throughout, so a single averaged slope covers the entire attainable contribution. Empty coordinates can be omitted.

The checker explicitly builds both payoff matrices at every distinct-coordinate penalty vertex. An independent primal LP over all schedule probabilities maximizes the guaranteed value under every vertex constraint. The deployed master instead solves a restricted dual and calls the pricing oracle. Both LPs use SciPy's HiGHS backend, so the independent parts are the mathematical formulation, schedule enumeration and payoff calculation. Only the separate four-candidate certificate uses rational arithmetic throughout.

Every coarsened vertex is also tested directly against dynamic programming, including feasibility of the returned schedule. Additional queries vary budget and restrictions, including infeasibility. We check the full-support value of each returned mixture, the loss from within-bin sign cancellation, and whether the exact unbinned optimum lies between the fallback-protected lower bound and the binned upper bound. The unbinned optimum can strictly exceed the value of the particular binned optimizer under unrestricted slopes.

## Reference run

All 200 games passed. Summed across games, 3,362 feasible schedules produced 445,368 entries across the two matrix formulations. There were 6,960 vertex oracle calls and 3,000 other queries. Seven games had strictly positive binning gaps. In four games the returned policy had a negative unrestricted value before fallback, where the baseline supplies zero. The largest difference between a binned master bound and the enumerated optimum was below 6e-16. These are synthetic implementation checks. They do not test the accuracy of a molecular forecast.
