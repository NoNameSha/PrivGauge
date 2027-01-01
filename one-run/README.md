# One-run tests for SQL aggregates

This driver reproduces the five-method comparison in Table 4 and Appendix D.4.
Table 35 lets each auditor choose an input. Table 36 gives every scorer
reports generated from the same masks on a separate set of trials. The masks stay hidden during prediction. Adaptive is the main
baseline. The [source notes](../SOURCE_NOTES.md#one-run-sql-adaptations)
describe the three SQL adaptations and link to their reference implementations.

## Public inputs and environment

Run from the repository root on a Linux CPU host with Bash, GNU coreutils,
Python 3.11 and g++ with C++17 and OpenMP. Keep the sibling `controlled`,
`reservations` and `nonjoin-endpoints` directories in place. Set `WORK` to
a fresh writable directory outside the repository.

Follow the [catalogue guide](../nonjoin-catalogues/README.md) to obtain the
original UCI archives and build the catalogues in a separate Python environment.
If you have already built them for Table 1(b), reuse that directory. It must
contain `retail_ids.json`, `click_ids.json` and `retail_sum.json`.

```bash
export WORK=/absolute/path/to/experiment
export CATALOGUES=/absolute/path/to/public/catalogues
mkdir -p "$WORK"
python3.11 -m venv "$WORK/venv"
export PYTHON="$WORK/venv/bin/python"
"$PYTHON" -m pip install -r nonjoin-endpoints/requirements.txt
```

## Optional verification against the reference implementations

To enable the calibration checks, run these commands **before** launching
the comparison. Existing clones with the required commits also work. Keep
the three directory names shown here.

```bash
export AUTHOR_DIR="$WORK/references"
mkdir -p "$AUTHOR_DIR"
git clone https://github.com/zihangxiang/tight-privacy-audit-in-one-run.git "$AUTHOR_DIR/tight-privacy-audit-in-one-run"
git clone https://github.com/zihangxiang/PAABT.git "$AUTHOR_DIR/PAABT"
git clone https://github.com/facebookresearch/PrivacyGuard.git "$AUTHOR_DIR/PrivacyGuard"
```

`prepare_refs.py` reads the pinned commits with `git show`. It stages Xiang's
one-run package (`4d0a20a`), the PAABT quantile (`a48ecc0`) and the two
capped-guess methods from PrivacyGuard (`170818d`) under the output directory.
`authorcheck.py` checks the rejection boundaries used by the SQL adapters.
PrivacyGuard provides an independent implementation of the f-DP recursion.
These checks cover calibration. Input planning and SQL decoding are local
adaptations. Leave `AUTHOR_DIR` unset to run without these checks.

## Run and verify

```bash
export OUT="$WORK/one-run" PG_RUN_ID=original
JOBS=2 bash one-run/run.sh
(cd "$OUT" && sha256sum -c SHA256SUMS)
```

Use a new or empty output directory for each run. Choose 1–12 workers.
The launcher compiles the shared kernel, records the pilot choices, verifies
their checksums after evaluation and checks the output dimensions. With
reference checks enabled, look for `THRESHOLDS VERIFIED` in `author-check.log`.
OpenDP draws fresh noise, so held-out estimates can vary across runs.

## Independent repetition

Run both the pilot and the held-out evaluation again. Use the same public
catalogues and change both the run identifier and the output directory.

~~~bash
OUT="$WORK/replicate-02" PG_RUN_ID=replicate-02 JOBS=2 bash one-run/run.sh
"$PYTHON" -B one-run/verify_repeat.py "$WORK/one-run" "$WORK/replicate-02"
~~~

The default identifier, original, preserves the original deterministic
streams. A new identifier changes the pilot masks and simulated noise,
decoder randomness, tie handling and evaluation masks. OpenDP draws fresh
service noise separately. Changing only OUT reuses the pilot and the
evaluation masks. It does not count as an independent repetition.

The verifier checks each frozen pilot against plans.sha and the widths in
summary.csv. It also checks for different run identifiers and distinct pilot
estimates for every query. The selected widths can coincide across runs.
For the original archived pilot only, pass --legacy-original if it predates
streams.json. Report the two runs separately.

## Comparison protocol

Each call evaluates eight public groups. Retail and Clickstream both use
counts, distinct counts and counts censored below 16 after noise. Retail
also uses sums clipped at 1,000 pence per purchase. A suppressed response
still costs one call. DuckDB computes the answers and OpenDP adds integer
Laplace noise at privacy loss 1 for power or 0.5 for controls. The tested
claim is 0.5 and the significance level is 0.05.

All methods see the same candidate menus and the same alternative model.
The widths are 1, 2, 4, 6, 8 and 12 per group. Distinct counts instead use
one row for each of one to three identifiers, or two rows for each of three.
Each method uses 1,024 simulated trials per layout to choose a plan for
each fixed detection budget and a separate plan for the six-call mean
lower bound. These simulations make no service calls. Evaluation uses
4,096 trials per arm and shares reports when inputs agree.

PrivGauge uses Nested for interchangeable candidates and Weighted Nested
for the three pairs. Adaptive can use earlier disclosed bits. The three
additional scorers decode each inclusion from its marginal posterior before
disclosure. Xiang and f-DP select the number of highest-confidence guesses
in the pilot. Bit Transmission uses every bit with a fixed guess direction.
All methods invert the same grid from 0.02 to 1.10 in steps of 0.02, stopping
at the first claim the test does not reject.

## Reading the outputs

| Target | Files and interpretation |
| --- | --- |
| Table 4(a), end-to-end summary | Use `summary.csv` and `uncertainty.log`. Average the seven queries equally for six-call power, control rejection and mean lower bound. Use the median for the first observed crossing. |
| Table 35 | Read `power6`, `fpr6`, `meanL`, `cover` and `B80` by query and method in `summary.csv`. The detection and estimation choices appear separately. `fDP` and `PAABT` denote f-DP and Bit Transmission. |
| Budget checks | `curve.csv` gives power by budget. `intervals.csv` gives simultaneous limits for the first crossing of 80% power. An open upper limit indicates insufficient evidence within the tested range. These are fixed-budget comparisons, with no early stopping on evaluation reports. |
| Table 4(b), shared reports, and Table 36 | In `matched.csv`, use the PrivGauge detection width from `summary.csv` for each query. Additionally use `k=6` for repeated identifiers. `repeats.csv` gives the paired WN differences from Adaptive with simultaneous limits. A blank `l6` means inversion was omitted for that diagnostic layout. |

Multiply rates by 100 for percentages and power differences by 100 for
percentage points. Keep `X-rand`, `BT-rand` and the `_rand` fields separate
from the primary strict-cutoff comparisons. The pilot records are in
`lock-*.json` and `long-lock.json`. The extended budgets cover Xiang and
f-DP on censored counts through 48 calls, and Bit Transmission through 48
calls for censored counts and sums and 32 for the other queries.
