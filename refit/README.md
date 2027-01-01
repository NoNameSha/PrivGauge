# Fitting on six reports

## Fresh fixed-input trials

After preparing the 17 self-join and 11 other plans with the
[fixed-plan driver](../fixed-plans/README.md), keep FIXED and PY set
and run the following from the repository root.

~~~bash
JOBS=2 bash fixed-plans/run.sh refit
~~~

This stage uses the new trial files and the scoring kernels compiled by
the driver. It makes no further service calls. Inspect the per-level
files under FIXED/refit/outputs and the ten paired summaries printed
at completion. The selector compares 0.75 and 1.25 times a reference scale
after marginalizing over hidden inclusions. Keep the selector fixed during
inversion. Each scorer receives the same six reports.

## Original archive replay

Table 46 reuses the original fixed-input trials. The [fixed-plan replay](../shortfall/README.md) documents the source archives. This program does not make fresh calls. It depends on the original archive layout and earlier numerical scoring library. It is separate from the data-free controlled experiment.

On the experiment server copy this folder into a fresh writable run directory. Point PRIOR to an absolute path ending in nonjoin-epsilon/round-1. That directory must supply the original environment file env.sh and code/bound.py with its compiled kernels, Python interpreter and dependencies. Its environment must set R3 to the public SQL archive round containing artifacts. Self-join plans and input blocks are read from selfjoin-epsilon/round-1 relative to the same project root. Preserve all relative links. Run the following in the new directory.

~~~sh
export PRIOR="$ARCHIVE/nonjoin-epsilon/round-1"
JOBS=4 bash refit.sh
~~~

Each plan has 55 thresholds. Check that every task reaches 55 and that the scale selector is identical across thresholds. The summarizer integrates over the shared tie draw, computes paired differences at six calls and uses a Bonferroni correction across ten plans. The two scale guesses bracket the generating value and exclude it. In the grouped sum case the bin probabilities are analytical. Differences between that estimate and a previously trained predictor cannot be attributed to scale alone.

The repository omits the archived data, binaries and results. To repeat the final aggregation from a complete run, source env.sh in the run directory and use "$PY" archived.py.
