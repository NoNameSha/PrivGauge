# Allocation of a fixed candidate pool

This study reproduces the synthetic comparison in Section 6.5 and Appendix B.2 (Table 17). It needs no database, data download, Python package installation beyond NumPy, or external SQL service. Use a Linux CPU host with Bash, GCC with C++17 and OpenMP, Python 3, NumPy, and GNU coreutils. The reference run used GCC 15.2 and NumPy 2.4.4. The C++ standard library can affect the random draws.

## Run

From the repository root, choose a fresh absolute output path on the compute host, outside the source tree.

```bash
export OUT=/absolute/path/to/a/fresh/run
export JOBS=8
bash run.sh allocation
(cd "$OUT/allocation" && sha256sum -c SHA256SUMS)
```

You can also run `bash src/allocation/run.sh` with the same environment. The stage compiles its own driver and requires neither a global build nor a preparation stage. Choose a fresh run directory to repeat the experiment. A few hundred megabytes of free space suffice.

## Design

The rate in Theorem 4.1 depends on the total number of candidates. With that total fixed, the rate alone cannot tell us how many groups to use. Table 17 compares the possible equal splits.

Keep all 128 output keys on a synthetic catalogue of 51,200 rows. There are 64 large groups of 512 rows and 64 small groups of 288 rows. In setting A all groups are eligible. In setting B only four large groups and all small groups are eligible. The remaining large groups stay in the table with their rows fixed. The eligibility mask is a public input. The planner chooses the allocation within that mask.

For a fixed pool of 64 candidates, compare every equal split with a common number of candidates per active group. Each split uses the largest eligible groups first. Widths in the earlier count benchmark are 8, 32, 64, 128 and 256. The allocation study skips widths above 64 and also tests the full set of divisors of 64. Keep Nested fixed across widths, including width one. The comparison covers seven equal splits per setting. Unequal splits and joint score selection are outside its scope.

The planner uses at most 512 pilot blocks per split, the original simultaneous power threshold with a family size of 2,560, and fixed budgets from 1 through 32. Rank feasible choices by planned calls, then total varied rows, then width. The primary seed is 710000 for A and 710001 for B. Both grids use the same pilots at shared widths. There are 64 independent pilot seeds per setting. For the first seed in each setting an unpruned pilot sweep verifies the staged search. The planner never reads the evaluation reports.

After freezing the pilot choices, generate 65,536 new paired blocks per arm. The same 64 inclusion bits and noise draws per output key are shared across allocations within a paired call. Thus realized input sizes match across allocations even though they can change between calls. The first three splits use identical keys under A and B and are evaluated once. Each block has 32 calls. Every prefix represents a separate fixed-budget test at level 0.05 with a target epsilon of 0.5. The fault and control use integer Laplace scales of 512/0.5 and 1023/0.5, respectively. The predictor uses the first scale in both arms. The evaluation averages the rejection probability over the random cutoff in ties.

## Read the outputs

All paths below are relative to `$OUT/allocation`.

- `out/selection.csv` records both pilot grids, seeds, chosen group count, width and planned budget. The records can appear in different orders under OpenMP.
- `out/independent_pilot_scan.csv` gives the full reference scan on the primary pilot draws. The two selection files are hashed in `out/frozen.sha256` before evaluation.
- `out/exhaustive.csv` contains the held-out rejection rates for both settings and every split, arm and budget. Power at six calls evaluates the selected split at six even if the planner reserved a different budget.
- `INDEX.md` reports the empirical budget for 80% power, selection frequencies and the comparison with the best observed split. The table includes simultaneous Hoeffding intervals.
- `PRECISION.md` gives the additional simultaneous binary relative entropy limits used to check the 80% crossing in Appendix B.2. Both calculations use the same rate family of two settings, seven splits, two arms and 32 budgets. Shared prefixes are allowed. An empirical crossing uses the first budget with estimated power at least 80%. It is distinct from the planner's conservative reservation.
- `out/test.txt` records the simulated layout and the number of paired size checks. `out/test.bin` holds the generated trial outputs. The repository contains source code only.

The program verifies that the pilot and holdout procedures use the intended number of candidates and that the original and exhaustive pilot choices agree on the primary seeds. Estimates are generated from the trials. No expected selection or power value is provided as an input.
