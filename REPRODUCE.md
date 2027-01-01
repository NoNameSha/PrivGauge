# Reproducing the PrivGauge experiments

The [fixed-plan driver](fixed-plans/README.md) generates new trials for all 28 primary plans. Use the archive workflows below only to reproduce a particular draw. For Table 31, use the [heterogeneity study](heterogeneity/README.md) with three pairs of Clickstream events per group. All five scores use the same masks and reports within each trial.

For the direct H2 tests use the [Chorus instructions](chorus/README.md). For numerical checks run [the certificate verifier](certificates/README.md). Each of these launchers expects a separate output path.

## Pilot outcomes and missing crossings

Run python3 reservations/eligibility.py to check unreserved plans, missing crossings, boundary hits, nonmonotone power and invalid indices. In reservations/eligibility.csv, unreserved means no qualifying pilot budget and unreached means that observed power never reached the target within the tested grid. In the former case the complete comparison is omitted. In the latter case the observed total remains undefined. For the planning study, an unavailable reservation is stored as null in retail/frozen.json. The simulation display uses 17 for a crossing outside the 16-call grid. The public evaluation scores the union of selected inputs and prints NA for a reservation on a different design. Do not interpret missing values as calls.

The nonjoin-endpoints validation stage saves each method's decisions in selected-plans.csv before checking eligibility for the published matched contrasts. If the methods select different rows, the validation stops with those decisions and the available per-input results. Never report the paired contrast or a savings percentage for an ineligible design.

For Tables 1(a) and 8 and Appendix D.6, follow the [planning guide](planning/README.md). Run the pilots before processing Retail. The two methods can choose different inputs, so check each frozen selection before comparing scores. For Table 8, check the `bonus` plans in `retail/frozen.json`. The power contrast at three calls is detection minus estimation. The bound contrasts at six and 16 calls are estimation minus detection. Keep the 22-level planning grid distinct from the 55-level fixed-plan inversion. The [controlled study](controlled/README.md) covers Tables 29–30. The [Proposition 5.5 certificate](subset-gap/README.md) runs independently.

## Figure 2

The three rows in panels (a) and (c) use separate Retail trials. Start in the repository root on the computation server. Use the [Retail input search environment](free-choice/README.md) for the first two drivers. For the third, follow [Three SQL studies](#three-sql-studies) in a fresh writable copy of `sql-study/` with the two UCI archives. Use a separate output directory for each driver.

```bash
export RETAIL_ZIP=/absolute/path/to/352.zip
export JOBS=2
export BASE=/absolute/path/to/fresh/experiment
OUT="$BASE/count" bash free-choice/run.sh
OUT="$BASE/buyers" bash distinct-128/run.sh
```

| Query | Preset scored by Nested | Independent plan choices and six-call power |
|---|---|---|
| 1 · COUNT, D.5 | In `$BASE/count/summary.txt`, use `P6` on the `count_1_0 PG` line. | Read both `P6` fields under `primary count`. Check each width under `count` in `$BASE/count/frozen.json`. |
| 2 · COUNT DISTINCT, D.5, Table 43 | Read `power[5]` under `128-64-0` in `$BASE/buyers/summary.json` for 64 pairs. | In `$BASE/buyers/locked.json` read `choices.fixed` in PrivGauge, Adaptive order. Match each record to `summary.txt` using rows, buyers and score. Read `P6`. |
| 3 · HAVING, D.5, Table 41 | Use six candidates at the post-noise threshold of 14. | In `$WORK/sql-suppression/round-1/results.log`, find the line containing both `Appendix D.5 Retail HAVING T=14` and `six-call detection power`. This line supplies all three percentages. Check `retail14` in the adjacent `frozen.json`. |

The [128-purchase driver](distinct-128/README.md) also produces `$BASE/buyers/fig4.txt` for panel (b) and Figure 5. For the scoring comparison in Section 6.5 and Table 43, read `power[5]` for `128-0-1` (Adaptive) and `128-0-0` (Nested) in the same `summary.json`. Both score identical reports on 128 distinct candidate buyers. Use the paired `gain (128, 0, 0) (128, 0, 1)` line in `summary.txt` for the difference. The JSON rates are fractions. The text summaries give percentages. Round only after computing the contrast.

The variable-width search in `choices.upto` belongs to Table 43. The six-candidate distinct-count study and the threshold-15 check from `free-choice/` are separate Appendix D.5 comparisons.

For the comparison with the baseline in Figure 2(c), use Adaptive with its own selected plan. The preset column serves as a control for row selection under Nested. In each study, freeze the plan and reservation from the simulated pilot for each method. On independent DuckDB and OpenDP releases, read six-call detection and control rates and the first observed budget reaching 80% power. Report this crossing separately from the pilot reservation. The additional pilot seeds in the Retail input search measure selection stability. Keep the primary plans fixed throughout evaluation.

## Archived reports

For the [repeated-buyer comparison](shortfall/README.md#repeated-buyers) in Appendix D.2 and fixed-input Tables 2 and 26–27, use the [trial replay](shortfall/README.md). Use Table 20(a) for detection by plan and Table 26 for mean lower bounds. In Table 26 use the six-call columns for One interval on counts and for Nested and Totals on mixed plans. The [additional risk replay](general-replay/README.md) supplies the budget intervals and risk columns of Table 27. The [scale-fitting study](refit/README.md) covers Table 46. All three workflows require the relevant archives on the analysis server.

## Non-join comparisons

Tables 1(b) and 3 and Appendices D.3, D.4, D.6 and D.8 use the public Online Retail and Clickstream archives listed under [Public inputs](#public-inputs). Work on a Linux computation host. Keep the repository root as the working directory, choose an absolute path for each variable, and set up a separate environment per study. Read the linked component guides for exact pins, tool revisions and validation checks. A full run requires substantially more disk space than a smoke test.

```bash
export WORK=/absolute/path/to/empty/experiment
export DATA=/absolute/path/to/archives
export CATALOGUES="$WORK/catalogues"
mkdir -p "$WORK"
python3.11 -m venv "$WORK/inputs-env"
"$WORK/inputs-env/bin/python" -m pip install duckdb==2.0.1 pandas==3.1.2 openpyxl==3.1.5
"$WORK/inputs-env/bin/python" nonjoin-catalogues/build.py --data "$DATA" --output "$CATALOGUES"
```

1. **End-to-end audits and repeated identifiers.** Use the [endpoint guide](nonjoin-endpoints/README.md). Run the smoke check, then the complete driver in a separate directory. Read `B80_any` for the first observed crossing on the tested grid. Multirow methods use every integer through 16, paired estimators divide the total evenly between inputs. Use `B80_even` only to compare methods on an even grid. The selected distinct plans use three candidates. For the repeated-ID comparison in Appendix D.4, keep the six candidates and compare methods within a plan. Pair assumes a known integer noise law. BayE gives a posterior quantile. Preserve these distinctions in any new comparison.
2. **Fixed neighbors.** Follow the [tool guide](nonjoin-pair-tools/README.md) to install StatDP, DP-Sniper and DP-Auditorium at the pinned revisions. For Table 40 read `grid_first80` in `budgets.csv`, use randomized Nested and Abstention, and charge all stages. Keep the common-grid and integer-grid crossings separate. These inputs and tools differ from the DPAudit comparison.
3. **Full inversion.** The [timing guide](nonjoin-inversion/README.md) describes both modes. Use archived reports for direct comparison to Table 49. The public route generates controlled draws to exercise the same kernels. It cannot recover the original random reports. The sum here is binned, whereas the two tool experiments use pence. Record the processor, compiler, thread count and cache state.

The repository contains code and instructions. Public data, external tool checkouts, report archives, generated grids and benchmark outputs are excluded.


## New comparisons and certificates

Follow the [analytic checks](certificates/README.md) for Proposition A.11, the repeated-buyer bounds in Appendix A.10 and the separate model calibration check in D.6. These run independently of catalogue construction. The power limit for a uniformly calibrated fixed-pair test and the model-specific BayE adjustment have different assumptions.

After the public catalogue step above, activate the environment with the [endpoint dependencies](nonjoin-endpoints/requirements.txt). Keep the working directory at the repository root. Each output path must be empty. Adjust the number of concurrent jobs to the host.

```bash
export PYTHON="$WORK/endpoint-env/bin/python"
"$PYTHON" -m pip install openpyxl==3.1.5
JOBS=2 OUT="$WORK/reservations" bash reservations/run.sh
SMOKE=1 OUT="$WORK/heterogeneity-small" bash heterogeneity/run.sh
JOBS=4 OUT="$WORK/heterogeneity" bash heterogeneity/run.sh
```

- **Table 1(b), Table 45.** Read the [reserved budgets](reservations/README.md) from the saved choices. Read the six-call estimates and first observed crossings from the held-out evaluation. Match the paired BayE columns by dataset and query to the endpoint driver in step 1. Use the shared six-call reports for the comparison with Adaptive.
- **Table 3(a,b), Tables 31–33.** Follow the [study guide](heterogeneity/README.md). For Retail use all three pairs of purchases in panel (a) and two lines per price in panel (b). The six-call bound in Table 33 is evaluated on the plan chosen for detection. For Table 3(c), use the separate price-band study below.
- **Validation.** Check each generated manifest inside its output directory. OpenDP draws fresh noise. Report sampling variation separately from any change to a design, budget or calibration rule.

## One-run audits on SQL aggregates

For Sections 6.3–6.4, Table 4 and Appendix D.4, [build the public catalogues](#non-join-comparisons) and use the Python environment described in the [one-run guide](one-run/README.md). Start at the repository root. Set `PYTHON` to the Python executable in that environment and `CATALOGUES` to the catalogue directory. Choose a fresh output directory.

```bash
JOBS=2 OUT="$WORK/one-run" bash one-run/run.sh
```

1. **Table 35, independent choices.** Use `summary.csv` for six-call detection power, control rejection, the first observed budget reaching 80% power and the mean 95% lower bound on ε. The pilot maximizes predicted power at each fixed budget. Report the crossing from `curve.csv` with its limits in `intervals.csv`. A crossing may use a different input at each budget. Table 1(b) uses the separate [advance reservation](reservations/README.md) protocol.
2. **Six-call estimation.** Match each input to its objective. The columns `k_detect` and `k_estimate` give candidates per group. The corresponding `r` columns count guessed bits over all calls and groups. A zero in these columns means the method has no fixed guess quota. For the lower bound, use the initial rejected prefix of the same 55-point grid for every score. Average over trials within each query before taking the unweighted mean over queries.
3. **Table 36, shared reports.** In `matched.csv`, compare methods within a query and width. For the repeated-identifier contrast, select six rows arranged in three pairs. For the single-candidate check, keep the original and randomized cutoffs separate. Use the paired differences from the shared-report trials when assessing scoring gains.

For the independent repeat in D.4, change both PG_RUN_ID and OUT. Follow the [two-run check](one-run/README.md#independent-repetition). A new OUT alone changes the service noise but reuses the pilot and masks.

The [baseline notes](SOURCE_NOTES.md#one-run-sql-adaptations) explain the SQL decoder, the reference implementations and the distinction from Appendix B.1.

## Three SQL studies

For Figure 2, row 3, Tables 3(c) and 6, and the supporting studies in Appendices D.3 and D.5 (Tables 34 and 41–42), use [the integrated driver](sql-study/README.md). A fresh copy of `sql-study/` contains its own planning and scoring kernels. Run from that directory on the computation server. The entry point is `reproduce.sh`. See the [public inputs](#public-inputs) for the two original UCI archives.

~~~bash
set -e
sha256sum --quiet -c SHA256SUMS
export WORK=/absolute/path/to/a/fresh/experiment
export RETAIL_ZIP=/absolute/path/to/352.zip
export D=/absolute/path/to/the/directory/holding/553.zip
export JOBS=8
python3.11 -m venv "$WORK/env"
source "$WORK/env/bin/activate"
python3 -m pip install -r planning/requirements.txt
bash reproduce.sh
~~~

Use a writable working copy for the shared library build. The count stages use up to 12 single-thread workers. On smaller machines, reduce `-P12` in both `having.sh` and `endpoint.sh` after verifying the sources. `JOBS` controls only the sum stage. For a Retail-only run, follow [the separate sum procedure](sql-study/mixed.md) in a fresh workspace.

| Study | Files relative to `$WORK` | Reading the comparison |
|---|---|---|
| COUNT and HAVING, Tables 6 and 41 | `sql-suppression/round-1/{frozen.json,results.log}` | Check the widths and quotas for `retail14`. Find `Appendix D.5 Retail HAVING T=14` for the preset and independently selected six-call comparisons. Use the held-out crossings for the call comparison. |
| Count estimation, Table 42 | `sql-suppression/round-2/{chosen.json,results.log}` | Match the public groups to round 1. Check six-call endpoint differences, risk and coverage on the fresh evaluation. |
| Mixed sums, Tables 3(c) and 34 | `sql-mixed-estimate/round-*/out/frozen.json` and `summary.txt` in each round directory | Round 1 uses weights 1 and 2. Rounds 2–3 are exploratory. For Table 3(c), read `test (4, 2) L` in round 1 (Table 34), then the `L` fields of `selected` in rounds 1–3 (Table 34). The output order is WN, Totals, Nested and Adaptive. Use `cross` and `free` for the corresponding contrasts. |

Both count rounds need the generated `sql-choice/round-2/planning/retail/pools.json`. Round 2 also reads the detection selections and checks the saved group list from round 1. Keep the three directories together. Each score in the sum study chooses from the same 14 compositions. Report the primary and exploratory comparisons separately, including ties and intervals that span zero. The OpenDP draws are fresh on each run.

## Legacy experiments

Use the bundled root launcher for the following stages. Use the [build instructions](README.md#build-and-check) once per run. Then choose a comparison from the [experiment index](EXPERIMENTS.md). Commands assume that `WORK`, `PY`, `JOBS` and `OUT` are still set in the same shell. Output paths in this guide are relative to `$OUT`. The [TLC guide](tlc/README.md#generated-files) lists the outputs of the separate taxi-trip study.

## Fixed candidate pool in Table 17

For Section 6.5 and Appendix B.2, follow the [allocation guide](src/allocation/README.md). From the repository root, run `bash run.sh allocation` with `OUT` set to a fresh absolute path. This self-contained stage uses synthetic data and builds its own programs. It can run before all data and build stages described below. Selection and evaluation use independent random streams.

## Public inputs

Put the three UCI archives in `$WORK/public`. Rename the ZIP files as shown and leave the contents and row order intact. The loader checks their SHA-256 digests against sources.sha256. Additional inputs depend on the study.

| File under `DATA` | Source and format | Used by |
|---|---|---|
| `352.zip` | [UCI Online Retail](https://archive.ics.uci.edu/dataset/352/online+retail), [Daqing Chen, 2015](https://doi.org/10.24432/C5BW33). The workbook `Online Retail.xlsx` contains 541,909 invoice lines | `prepare` |
| `501.zip` | [UCI Beijing Multi-Site Air Quality](https://archive.ics.uci.edu/dataset/501/beijing+multi+site+air+quality+data), [Song Chen, 2017](https://doi.org/10.24432/C5RK5G). Keep the nested ZIP intact (420,768 readings) | `prepare` |
| `553.zip` | [Clickstream Data for Online Shopping](https://archive.ics.uci.edu/dataset/553/clickstream+data+for+online+shopping), [Dataset 553, 2019](https://doi.org/10.24432/C5QK7X), hosted by the UCI Machine Learning Repository. The semicolon-delimited CSV contains 165,474 views | `prepare` |
| `trips.parquet` | [NYC TLC yellow taxi trips](https://www.nyc.gov/site/tlc/about/tlc-trip-record-data.page), [January 2024 Parquet file](https://d37ci6vzurychx.cloudfront.net/trip-data/yellow_tripdata_2024-01.parquet), 2,964,624 trips. Route counts use `PULocationID` and `DOLocationID`. The Chorus audits also use `tpep_pickup_datetime` | Route counts in the eight-key panel and the [Chorus audits](tlc/README.md) |
| `payments_original.csv` | [City of Chicago Department of Finance, Payments](https://data.cityofchicago.org/d/s4vu-giwb). Earlier export of 2025 payments, 116,144 rows, with columns `check_date,vendor_name,amount` in that order | Count profiles, C.1 and B.5 |
| `payments.csv` | Chicago export with `check_date,vendor_name` and either 116,144 or 116,156 rows | Count profiles if `payments_original.csv` is absent |
| `chicago.csv` | Later Chicago export, 116,156 rows, with columns `check_date,vendor_name,amount` in that order | `scarce` and an alternative C.1 run |
| `dimension_map.csv` | Clickstream map supplied by the user, with columns `index,group,product`. The first data row has index 0 | `dimension` |

### Chicago snapshots

Both exports cover payments made in 2025. Counts use `payments_original.csv` if present and otherwise read `payments.csv`. Class plans use `payments_original.csv` first and then `chicago.csv`. The three UCI datasets yield 12 plans. Chicago adds two. The paper uses the earlier export for C.1 and B.5, and the later export for the scarce-price study in C.4. Keep the original date and vendor strings and use dollars with at most two decimal places.

The later export has SHA-256 digest `f6f89505ab2855732285e82e81bdb07f1032fdd891947e33e0c09fd5760e0dae`. To use it for both counts and class plans, supply the same export as `payments.csv` and `chicago.csv` in a separate input directory. Record which export you used. The city revises historical payments, so two downloads with the same row count can differ. The screening bound in B.5 requires the earlier export with amounts. The archive lacks both export dates and a digest for the earlier file. A new download cannot establish an exact match to that snapshot.

### Preparation

```bash
export DATA="$WORK/public"
bash run.sh prepare
bash run.sh profile-check
```

Run these stages once per `OUT`. For `planner`, `counts` and `ablation`, check that `input/profiles.cfg` has eight entries. They cover Retail product and hour, Clickstream date and date–category, Beijing station, TLC pickup–drop-off pair, and Chicago vendor and date. The TLC input supplies route frequencies.

The files in `input/` describe counts and fixed plans. The files in `weighted/` hold the weighted and fixed-pair inputs. A name such as `Retail.json` can occur in both directories.

### Filters and units

| Dataset | Grouping | Left alias | Right alias |
|---|---|---|---|
| Retail | Product and hour for counts, hour for filtered inputs | Positive quantity and price of 1–1,000 pence | Quantity at least two and positive price |
| Beijing | Station | Rounded PM2.5 between 25 and 75 | Rounded PM10 between 50 and 150 |
| Clickstream | Join on day and category, report by day | Positive order and page number at most three, with price in dollars | Order greater than one and price flag equal to one |
| Chicago | Join on date and vendor, report by date | Positive amount, expressed in integer cents | Amount of at least $10,000 |

Both filtered Retail aliases exclude cancellations. Price and air-quality conversions round ties up. A missing Beijing reading fails the corresponding filter.

## Experimental unit and inference

One call returns the vector for all selected groups. At a fixed budget `B`, a trial consists of `B` calls and one decision. The background stays fixed throughout the trial. In the independent design, each candidate has its own fair coin on every call. In the joint design, a single coin controls the entire block. The privacy parameter for a block depends on its size.

For a controlled count comparison, `A` bounds the effect of a row on one alias. `Δ` is the largest change when the same row affects both aliases. The fault and control arms use integer Laplace scales `A/ε` and `Δ/ε` respectively. By default the predictor uses `A/ε` in both arms. OpenDP draws the noise. The default claim is ε = 0.5, the test level is 0.05 and the target power is 0.8.

Choose the plan and budget on the pilot sample. Estimate power on the holdout and the false-positive rate on the control. For methods scored on the same reports, compute differences within each trial. For independent samples, subtract opposite confidence limits. Use exact binomial intervals for binary decisions. When a trial contributes a conditional rejection probability, use the bounded-mean interval from Appendix B.1. Apply the family size specified for that comparison.

### Retail counts without suppression

In [Table 41](sql-study/README.md#grouped-counts-and-suppression), use the Retail row marked “none” and the `retail0` entry in `$WORK/sql-suppression/round-1/results.log`. One call returns all eight hourly counts. Within each hour, vary one or six of 16 purchases and keep the rest fixed.

- **Input choice.** Read `B1` and `B6` for Nested. The observed 80% crossing fell from 15 calls to five.
- **Scoring.** Both planners chose six rows per hour. On the same reports, Adaptive reached 80% in six calls and Nested in five. The simultaneous 95% ranges overlap.

The [116-call lower bound](certificates/README.md#one-fixed-pair) in Proposition A.11 applies to uniformly valid tests confined to one neighboring pair at true loss 1, claim 0.5 and level 0.05. It is a theoretical reference. Table 1(b) separately reports an empirical crossing of 116 for BayE on a different catalogue. Figure 2(c), row 1, comes from the independent [Retail input search](free-choice/README.md).

### Additional scoring checks in Appendix B.1

For Table 18(b), use the same six reports across scoring rules within each library. For the [SQL adaptation of confidence ranking](SOURCE_NOTES.md#baseline-adaptations), order predictions by confidence and choose the prefix with the highest predicted binomial power before revealing any mask bit. Sample without replacement when a prefix takes only part of a group. This comparison evaluates the ranking rule with our SQL predictions and calibration. Appendix D.4 instead fixes the number of guesses in the pilot before the service returns any evaluation reports. Use the [one-run driver](one-run/README.md) for Tables 35–36.

For the sequential likelihood check, let `v` be the predicted probability of a hit given earlier truths. Clip it to `u` in `[1−p, p]`, where `p = 1/(1+exp(−ε))`. Multiply the running product, initially one, by `v/u` for a hit or `(1−v)/(1−u)` for a miss. Reject with probability `min(1, α × product)`.

### Reading a budget curve

Each prefix defines a separate fixed-budget test. The first budget where estimated power reaches the target is the point estimate. The upper confidence band gives the earliest compatible crossing and the lower band gives the latest. If a band never reaches the target, the corresponding endpoint stays open. Some files mark this with `>` or with the first integer beyond the grid. A crossing summarizes repeated trials. A single audit still uses a budget fixed in advance.

## Count experiments

### Candidate width and Table 7

```bash
bash run.sh width
bash run.sh width-time
bash run.sh inclusion
```

For a largest group size `M`, the width study keeps groups of size `m` with `2m − 1 > M`. Each design fixes `m − k` rows and varies `k` candidates. The one-row and 128-row designs share their first bit and noise. Read `width/public_crossings.csv` for the budgets and `width/public_savings.csv` for the contrast. The plot appears in `width/figure1c.svg` when the Retail intervals close.

The timing stage rotates the order of the literal join and squared-frequency queries after warm-up. It takes the budgets from the current run. For Table 7, `inclusion` selects the block width in a pilot, fixes the choice and evaluates it on independent draws. Its `inclusion/release/` directory contains `curves.csv`, `summary.csv`, `width_at_six.csv` and `paired_at_six.csv`. Table 15 reuses these reports. Compare each scale test and PrivGauge separately on controls with a common scale and controls with group-specific scales. Each scale test assumes a particular noise law. A rejection alone cannot establish a violation of DP.

### Width selection and depth

```bash
bash run.sh planner
bash run.sh counts
bash run.sh ablation
```

The earlier public-data planner benchmark considers widths 128, 64, 32, 8 and 256 in that order for each quota and claim. It writes `planner/planning.csv`. The model validation and the OpenDP holdout use separate samples.

| Output | Interpretation |
|---|---|
| `counts/holdout.csv` | Pilot budget, best observed crossing across widths and holdout crossing at the selected width |
| `counts/paired.csv` | Interval scores evaluated on identical reports |
| `counts/all_rows.csv` | All-row comparison with new inclusion masks and the noise from the width-128 holdout |
| `ablation/depth_results.csv` | One interval, one split, two levels and full recursion at the pilot budgets |

The all-row bound sums the groupwise fourth-moment bounds and applies the one-center shift and reciprocal Taylor bound. The Hit comparison is a separate simulation. If the fixed-width pilot never reaches the target within 32 calls, the ablation stops and identifies the open budget.

### Placement, calibration and privacy extensions

- `placement` varies the fixed background at a common capacity and width. It compares the binomial calculation with simulated blocks and checks the threshold using rational arithmetic.
- `retail-bounds` computes the finite Retail certificates from public group sizes and verifies them independently. The single-row Monte Carlo calculation under `width` is a separate estimate.
- `numeric` compares floating-point and integer calibration. `peaks` enumerates small intervals and bounds sampled larger intervals with directed decimal arithmetic. `groups` and `cap` vary group choice and caps.
- `gaussian` evaluates the concentrated-privacy claim and its conversion separately.
- `transfer` compares scores under a common integer-noise sampler. The [Table 18(b) entry](EXPERIMENTS.md#main-text) describes the three count profiles.

## Noise and scale fitting

```bash
bash run.sh noise
bash run.sh fit
```

`noise` runs the balanced `(k, ε)` grid and the three public profiles. It varies the noise above and below the predictor's scale and includes group-specific, rounded, smoothed and compliant controls. The paired comparisons share candidate masks. The confirmation sample uses a separate stream. Use only the candidate grid for Figure 6(a). Panels (b) and (c) give the 17 self-joins and the 11 plans without joins equal weight within their own family at each budget.

`fit` estimates the scale from the report prefix at each budget. It marginalizes over the hidden count at each location, selects the highest-likelihood scale and breaks ties in favor of the smaller value. Calibration precedes opening the keys. Compare the two-choice and 21-choice rules separately with the fixed-scale, known-scale and split-level rules. The Retail confirmation uses a fresh sample. See `fit/stats/` and `fit/holdout/`. Allow several GB for the working arrays.

For Section 6.8, use the [archived-report study](refit/README.md) for tightness under misspecified scales (Table 46). For detection, use Table 19 for the first budget reaching 80% power under each noise law. The separate `fit` study supplies the fixed-budget results in Table 10 and the crossing estimates for Fitted, Known and Split in Appendix B.4. Keep the two sets of trials separate.

## Weighted inputs

### Fixed plans

Each output group contributes at most one fine key. To qualify, a group must have enough rows that match both aliases and a full-capacity effect above the single-alias bound.

| Plan | Candidate rule |
|---|---|
| C | Start with six dual matches. Replace the last with the single-sided match of largest effect if that effect is positive. |
| D | Space distinct eligible prices across their sorted ranks. Fill remaining positions in decreasing order of effect. Chicago D uses three candidates and the other D plans use six. |
| S2 | Select 20 high-price rows and four lower-price rows. |
| S3 | Move two of the lower-price rows in S2 to an intermediate price. |

For each plan, Weighted Nested (WN), Totals (`Count-LP` in the output), Nested and Adaptive score the same masks and reports. WN and Totals use verified linear programs. The fixed-plan Nested comparator uses floating-point interval scores. With noise scale `s`, plans of up to six candidates use depth six and grid spacing at most `s/16`. The 24-candidate plans use depth four and spacing at most `s/4`. See the [implementation notes](SOURCE_NOTES.md#counts-and-weighted-sums) for how the two LPs represent states.

| Stage | Plans | Calls per block | Fault blocks | Control blocks |
|---|---|---:|---:|---:|
| `fixed` | UCI | 32 | 4,096 | 1,024 |
| `fixed` | Chicago | 32 | 1,024 | 256 |
| `repeat` | Beijing C, Retail C, Beijing S2 and S3 | 32 | 12,288 | — |
| `epsilon-one` | Same four plans at ε = 1 | 16 | 1,024 | 256 |

Each stage writes `rates.csv`, `gains.csv`, `crossings.csv` and `walltime.csv` under its own directory. Table 20(a) reports the fixed plans. Use fresh trials for the four repeats in Table 20(b). The ε = 1 comparison pairs WN with Totals at a fixed claim. The separate confidence-bound study in Section 6.2 requires inversion over a grid and falls outside this stage. For the input comparison in Table 22, run `access`. It holds the group, row and call quotas fixed while varying the mix of dual and single-sided matches in Beijing and Retail.

### Screening

`screen` fits candidate private channels from each public plan. A floating-point search proposes scales and cuts. A separate integer calculation checks the proposed exclusions. The files are `screen/ceilings.json` and `screen/directed.json`. Table 13(a) reports four plans at 32 calls. For Table 13(b), count the budgets excluded from 1 through 32 for each of the 14 plans. Distinguish the initial fit from the refit.

`payments` marks rows whose deletion effect exceeds the single-alias bound and enumerates candidate widths including zero. It fits the increment envelope by weighted nonincreasing regression. See `payments/bounds.csv` for bounds on the selected input and on all fixed subsets. Use the earlier three-column Chicago file for both preparation and screening.

### Allocation and cost

```bash
bash run.sh selection
bash run.sh cost
bash run.sh precision
```

`selection` evaluates each feasible 24-row allocation on 512 pilot blocks. It records each score's choice in `weighted/frozen.json` before the independent 16-call comparison. `cost` evaluates the selected and prescribed allocations over a separate budget grid. `precision` uses the same plans to study grid resolution.

Read `weighted/validation-rates.csv` alongside `weighted/validation-costs.csv`. The timing records in `weighted/times-weighted.json` refer to the selected inputs. Separate the pilot and grid construction costs from SQL and scoring time per audit.

### Six prices and scarce repeated prices

`prices` creates four independent groups. Each has 94 left-only items priced at 100, 94 right-only items and six dual matches priced at 50, 60, 70, 80, 90 and 100. When all six are candidates and the included prices form the set `X`, the answer is `(9400 + sum(X)) × (94 + |X|)`. When a plan varies a subset, the remaining dual matches stay in the background.

The experiment fixes 16 calls and two noise scales. It first compares the full design with nonempty subsets, then lets the pooled method search its own subsets. The four chosen policies go to an independent confirmation sample. The three directories are `prices/`, `price-search/` and `price-confirm/`. One command runs the full sequence.

`scarce` uses the later Chicago export. It verifies the input digest and gives each method the same 15 nonempty subsets. Before evaluation, the driver checks the digest of the policy selected on the pilot sample.

## Optional tool environment

The fixed-pair comparisons need the packages in `requirements-tools.txt` and three source checkouts. Place each checkout under `$WORK/tools` at the revision shown below. Keep the directory `gdp/python/dp_auditorium` intact.

| Directory | Source revision |
|---|---|
| `statdp` | [StatDP, d1f1e8f](https://github.com/cmla-psu/statdp/tree/d1f1e8fafa1fe15342dc9502654ec241585b9919) |
| `dp-sniper` | [DP-Sniper, ee087b2](https://github.com/eth-sri/dp-sniper/tree/ee087b2584ca97d1064154db5dd2bda0bb5a8ceb) |
| `gdp` | [DP-Auditorium, 3bb0254](https://github.com/google/differential-privacy/tree/3bb0254727c3dae8ef73c539492bc075b1c3d8af/python/dp_auditorium) |

```bash
"$PY" -m pip install -r requirements-tools.txt
export TOOLS="$WORK/tools"
bash run.sh pairs
bash run.sh pairs-time
bash run.sh pairs-extended
```

These stages cover fixed-pair power in Table 37, budgets, timings and power at 1,024 calls in the fixed-pair discussion in Appendix D.4. See the [baseline notes](SOURCE_NOTES.md#baseline-adaptations) for the scope of each adapter. For Table 38, follow the [self-join replay](selfjoin-pair/README.md) with the archived arrays. For the gain column in Table 38(a), subtract the mean Pair bound from the mean PrivGauge bound at the same budget. Both procedures give one-sided 95% confidence bounds. For the six-call gains in the text accompanying Table 38(a), subtract the mean BayE posterior endpoint instead. Compute both differences before rounding. Table 38(b) in Appendix D.4 reports six-call power and control rejection at a claim of 0.5, plus the first even budget reaching 80% power. Count a rejection only if the lower endpoint exceeds 0.5.

The six workloads use public aggregates in an in-memory SQLite database with integer noise drawn by OpenDP. The benchmark supplies one pair per query from the public catalogue. No service calls go to pair selection. The budget includes any probes, training, event selection and confirmation used by the adapter. Methods in a matched trial share reports. Keep the allocation for each trial, including trials where a method finishes early.

- `pairs` runs the 256-call comparison. See `pairs/analysis/randomized.csv` for fixed and randomized cutoffs. Binary decisions use exact binomial intervals. Integrating the cutoff coin gives a bounded mean.
- `pairs-time` runs independent SQL trials on the count and sum budget grids and records 12 warm repetitions.
- `pairs-extended` adds the Retail count grid and a separate control. The control batches scalar noise draws to estimate the false-positive rate. Use the SQL trials for execution time.

## Model bounds, SQL variants and scaling

### Table 9(b)

`model-lower` constructs and independently verifies a discretized comparison for the product model. `model-upper` simulates sufficient budgets and integrates the randomized cutoff (Appendix D.7). Both assume independent unit-scale Laplace noise. Their logs are `model-lower/certificate.log`, `model-lower/cross.log` and `model-upper/sufficiency.log`. The [system experiment entry](EXPERIMENTS.md#system-experiments) distinguishes these model calculations from the measurements in Table 9.

### Additional SQL queries

`structures` checks clean counts for two and three aliases in DuckDB. It then times two ways of computing answer multiplicities, a direct Cartesian product and an incremental merge of equal totals. The multiplicities must agree. `capped` uses a public count cap and specified noise scales.

`dimension` requires a row map with one unique index per included Clickstream view. April views supply the distinct public products in each group. The other views supply the mutable rows. The results depend on this map, so record its digest with the run.

### Computational cost

Run `scaling` on an idle CPU with `JOBS=1`. For Nested, the full scan and the sweep use the same caps and must agree before the study times eight-release blocks. For WN, the benchmark builds a sparse program, times nine central grid points and counts the LP solves. See `scaling/times.csv` for individual measurements and `scaling/medians.csv` for medians over three runs. Peak resident memory includes the tables held by the process.

### Fixed-report bounds and inversion costs

Use the [fixed-plan procedure](fixed-plans/README.md) for the 28 primary plans. For Figure 6(b–c), average the plan means with equal weights at 1, 2, 4, 6, 8, 12 and 16 calls. Report the 17 self-join and 11 other plans separately. Keep the 1,024 inversion trials separate from the power runs and the additional plans in Table 25.

For the six-call summary in Appendix D.8, first use includes construction, initialization and inversion. The cached measurement includes loading. Measure the change in resident memory after initialization and after temporary buffers have been released. For Table 48, keep construction and setup in seconds, cache size in MiB and median inversion after loading in milliseconds. Time all 55 levels in each of 21 warm trials per method and budget. Exclude planning, SQL execution, report generation and network time.

## Comparing runs

Record the input dates and digests, source checksum, CPU, compiler flags, solver versions and worker count. Match the plan, budget, trial count and units before comparing power. Columns marked `pct` or `percent` use percentages. Paired gains in `points` use percentage points. Report open crossings as bounds and keep control rates with their corresponding fault rates.
