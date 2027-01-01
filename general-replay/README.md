# Fixed-plan uncertainty for SQL queries without joins

For new trials from public inputs, use the [fixed-plan driver](../fixed-plans/README.md). The instructions below check the original archived trials.

This replay reproduces the budget and risk columns of Table 27 in Appendix D.2, “Tightness, Shortfall and Coverage”. It reconstructs the first budget reaching 80% power for 11 fixed inputs and six-call positive shortfall and coverage for seven OpenDP inputs. It uses the stored conditional rejection probabilities of PrivGauge and Adaptive. There is no row search or database access in this stage.

## Inputs

Use Python 3.11 with NumPy and SciPy. The replay was checked on Python 3.11.18, NumPy 2.4.6 and SciPy 1.17.1. Keep assertions enabled. The sibling directory `shortfall` supplies the archive reader, grid and paired interval calculation. The raw trials and their outputs are omitted from the source package. A bit-for-bit replay requires the original two experiment rounds on the analysis server, including their `SHA256SUMS` manifests.

* The inversion round needs `tables/catalogue.csv`, `tables/bounds.csv` and `outputs/first_NAME_LEVEL.npz`. The archive label `Table 9` identifies the 11 primary plans now reported in Table 2. Keep that label when selecting the source rows. For each of the seven OpenDP plans, the 55 levels run from 002 through 110 in steps of two.
* Public round 3 needs `tables/rates.csv` and the 11 files `artifacts/scores/NAME.npz`. The rate table includes the full original comparison family. Each score file contains trial-by-budget-by-method arrays for the positive arm and control arm. The first method is Weighted Nested for repeated identifiers and Nested for the remaining queries. The last method is Adaptive.

## Run on the analysis server

Set CODE to the absolute path of this directory, ARCHIVE to the experiment archive root and OUT to an unused analysis directory. No environment scripts from the input rounds are sourced.

```sh
set -eu
: "${CODE:?Set CODE}"
: "${ARCHIVE:?Set ARCHIVE}"
: "${OUT:?Set OUT}"
PY="${PY:-python3.11}"
mkdir "$OUT"
cd "$OUT"
export PYTHONDONTWRITEBYTECODE=1 PYTHONPATH="$CODE/../shortfall" TMPDIR="$PWD"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
"$PY" "$CODE/risk.py" "$ARCHIVE/nonjoin-epsilon/round-1" \
    "$ARCHIVE/nonjoin-public.xmEHs2kE/round-3"
```

## Checks and interpretation

**Budget bands.** For 2,048 to 16,384 trials per arm, the program verifies every power and control mean and interval for budgets 1 through 16 against the original rate table. It inverts the binary relative-entropy bound for a mean of independent bounded observations, conditional on the frozen score tables. For sample mean x and n blocks, the interval retains values p satisfying n KL(x || p) ≤ log(2 × 11,328 / 0.05). The original 11,328 rates count both arms, all scores and budgets and the extra check runs. Dependence between budgets is allowed. In `budget_bands.csv`, B80 is the first observed power crossing. The earliest possible crossing uses upper power limits and the latest guaranteed crossing uses lower limits. A missing crossing is encoded as `>16`. For an upper endpoint this means there is no guarantee by 16 calls. These fixed-budget comparisons do not authorize stopping at the first rejection.

**Endpoint risks.** The known parameter for each of the seven specified OpenDP output models is one. The argument for this value, including the capped sum and the thresholded reports, is given in the [fixed-plan replay guide](../shortfall/README.md). For each of 1,024 blocks, the running minimum of conditional rejection probabilities along the grid integrates out a common tie draw. The program recovers the endpoint mass function and computes the positive shortfall and probability of covering one. It checks these against the survival integral and the probability of passing 1.02, and checks mean endpoints and overshoot probabilities against the archived summaries. There is no sharp pure-parameter assumption for the four SmartNoise SQL plans.

**Uncertainty.** In `query_risk.csv`, the gain is the Adaptive shortfall minus the PrivGauge shortfall. Lower and upper give approximate two-sided paired t limits with Bonferroni correction over seven plans and seven budgets. The two coverage lower limits use a separate 95% one-sided relative-entropy family over all 98 plan, budget and score combinations. Each family has its own error allowance. The detection and inversion trials are separate.
