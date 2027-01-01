# Offline SQL aggregate study

This directory reproduces the finite-channel study of fixed-budget estimation, fitted scales, and single-class Weighted Nested (WN). It includes synthetic table generators, the input planner, and the statistical kernels. It requires no service account, downloads no datasets, and makes no external SQL calls.

## Scope

DuckDB computes noiseless answers on synthetic groups with ten anchors. Subtracting the anchor subtotal leaves the same center arrays as the clipped or grouped templates in the study. Only the centers and class multiplicities enter the statistical comparisons. The square-count controls use closed-form centers. All noise draws use independent differences of two geometric draws.

This entry point covers the controlled simulation in Tables 29–30. The [planning study](../planning/README.md) reuses the numerical kernels for its own menu search and Retail evaluation. Keep the two runs in separate working directories. It does not reconstruct archived service reports, dataset preparation, or the separate 17-plan comparison.

## Environment

Use Linux, GCC with C++17 and OpenMP, GNU xargs, Bash, and Python 3.11. The reference toolchain used GCC 15.2.0. The requirements file pins the imported Python packages. Install them in the experiment environment before running the job.

```sh
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
```

## Run

Start in a fresh copy of this source directory. The following smoke run compiles the score library, computes the six-call COUNT comparison at threshold 0.50, and saves a single threshold file. The full command reuses completed threshold files. Choose the number of concurrent processes to match the available resources. Each worker uses one computation thread.

```sh
bash launch.sh ct 6 50 50 8
JOBS=4 bash launch.sh
```

Set PY and CXX to override the Python and compiler executables. Assertions must remain enabled. Use a fresh directory after changing code, package versions, or simulation parameters to avoid mixing results.

For a partial run, the five arguments are the operator, candidate count per group, first threshold, last threshold, and number of groups. Thresholds use even integers from 2 through 110 in hundredths. Both endpoints are included. A partial run cannot establish a lower bound without all preceding thresholds.

| Operator | Query or center | Candidate widths | Groups |
| --- | --- | --- | --- |
| ct | Grouped count | 2, 4, 6 | 8, plus 4 for width 6 |
| sm | Grouped sum with candidate weight 2 | 2, 4, 6 | 8 |
| hv | Count reported only when the noisy result reaches 13 | 2, 4, 6 | 8 |
| di | Distinct count with two candidates per previously unseen identifier | 2, 4, 6 | 8 |
| new | Distinct count with a different identifier for every candidate | 6 | 8 |
| tiny | Square count with two fixed rows | 2 | 8 |
| sq | Square count with ten fixed rows | 6 | 8 |

The censored count uses category 2 for all suppressed reports after subtracting the ten anchors. Category 3 remains available at width 2, so an unsuppressed noisy count is always distinguishable from suppression.

## Statistical protocol

Each of the 16 plans uses the same simulated inputs and reports across scores and all 55 thresholds. The study uses 640 trials at each scale multiplier, with the first 128 reserved for planning and the last 512 held out. A seed derived from the plan name determines the entire sequence. The scale multiplier is 1, 1.25, or 1.5 relative to the largest change. The corresponding pure privacy parameter on the plan domain is 1, 0.8, or 2/3.

The fixed predictor uses the nominal scale. The fitted predictor compares the nominal scale and 1.5 times that scale by marginal likelihood before opening any masks. The matched predictor uses the generating scale. The pilot chooses the largest mean fitted endpoint at six calls across the two endpoint scale scenarios. The middle scenario is held out from selection.

The WN solver uses the full count-state box even when there is only one class. It uses finite numerical tolerances, a split-depth limit of 32, integer score masses, and a fixed-point convolution. The interval score uses the total number of selected candidates. Adaptive processes the same reports and uses the disclosures of earlier bits. For the censored operator, only Nested and Adaptive are computed. The first array column duplicates the second to preserve the common layout.

## Read and check the outputs

- `outputs/` holds one compressed matrix for each plan and threshold. Array `r` is ordered by generating scale, trial, call budget, prediction scale and score. Scores are WN, Nested and Adaptive. The scale array `fit` uses 0 for nominal and 2 for the larger scale. Counts and the small square use budgets 2, 6 and 16. Other operators use six calls.
- `logs/summary.txt` lists mean bounds, paired differences, estimated coverage, expected positive shortfall and the plans selected in the pilot. `delta` compares the chosen fitted score with fitted Adaptive. `full vs N` compares single-class WN with Nested. Intervals use paired t statistics with a Bonferroni adjustment for 100 comparisons. `expost` is a descriptive held-out maximum.
- `metrics.py` integrates over a common uniform draw across the grid. The running minimum of the conditional rejection probabilities gives the survival function of the lower endpoint. The shortfall integral accounts for the fractional interval containing 2/3.
- `verify.py` checks the same quantities by differencing that survival function and summing over the endpoint masses. It writes the matrix checksums to `matrices.sha256` and the full launch records its diagnostics in `logs/verification.txt`.

To repeat just the summaries and numerical checks after all 880 files have been generated, run the following.

```sh
python summarize.py
python verify.py
sha256sum -c matrices.sha256
```
