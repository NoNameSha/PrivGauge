# PrivGauge

Experiment code for *Query-Aware Auditing of Differentially Private SQL Aggregates*. The [full paper](FULL_VERSION/PrivGauge-Full.pdf) includes Appendices A–E.

```bash
git clone https://github.com/NoNameSha/PrivGauge.git
cd PrivGauge
sha256sum --quiet -c SHA256SUMS
```

## What this repository can reproduce

This repository contains the study code, configurations and instructions. Public data, third-party libraries, experiment outputs and historical trial archives are separate. Start with the [experiment index](EXPERIMENTS.md) and the [coverage list](#scope).

| Goal | Procedure |
|---|---|
| Verify the cap bound and all 50 comparison matrices in A.3, A.4 and A.10 | [Generate and check certificates](certificates/README.md) using only the Python standard library |
| Run the 28 fixed-input plans in D.2, refit scales and time all 55 levels | [Build fresh trials or read archived trials](fixed-plans/README.md) |
| Compare five scores on repeated Clickstream sessions in Table 31 | Use the [repeated-identifier study](heterogeneity/README.md) with two events per session |
| Repeat the seven tasks in D.4 with fresh planning streams | [Set the run ID as well as the output directory](one-run/README.md#independent-repetition) |
| Check the H2 path used for Table 9 | [Compile the three drivers](chorus/README.md) and run the small fixtures before the full measurements |

## Start here

For **Sections 6.3–6.4, Table 4 and Appendix D.4**, start with the [one-run comparisons](one-run/README.md). Adaptive is the main comparator. Table 35 lets each of the five methods choose inputs on the same seven Retail and Clickstream queries. Table 36 fixes the inputs and gives each scorer the same reports. The [run instructions](REPRODUCE.md#one-run-audits-on-sql-aggregates) cover both comparisons.

PrivGauge chooses inputs before the audit and scores the resulting reports. Use the objective of the experiment to choose the mode and evaluation metric.

- **Estimation mode · Tightness.** Fix the call budget and compare mean lower confidence bounds on ε. Where the target loss is known, also report expected positive shortfall and coverage. Sections 6.2–6.3 cover independently selected inputs and shared reports. The shared-report comparison isolates scoring.
- **Detection mode · Efficiency.** Fix the privacy claim and test level, then compare the calls needed to reach 80% power. Sections 6.4–6.5 also compare scores on identical reports and row choices with a common scorer.

For input selection (Challenge 1), compare plans under a common score, then vary the audit objective. For scoring (Challenge 2), reuse the reports and vary which counts the scorer can distinguish. The three rows follow Section 4.

| Insight | What to hold fixed | Where to look |
|---|---|---|
| 4.1 · Objective-Oriented Input Design | Hold Nested fixed and vary the input. To compare objectives, hold the score and candidate pool fixed and let each mode choose its plan. | Figure 2(c), Sections 6.5–6.6, Tables 6–8, 17 and 44, and Appendix D.5. Section 6.7 compares a fixed pair with independent replacements. |
| 4.2 · Total Counts for Interchangeable Rows | Use one purchase per new buyer. Check the interval for the total on the same report, then compare scores with the input held fixed. | Figures 2(b) and 5, Sections 5.2 and 6.5, Appendices A.2 and D.4, Tables 36 and 43. |
| 4.3 · Class Counts for Heterogeneous Rows | Keep reports and the fitted scale fixed to compare separate counts with a pooled count. Then let each score choose from the same menu. | Figure 4, Section 6.3, Table 3, Appendix D.3, Table 34, and Appendix D.4, Table 36. |

For **Figure 2**, follow the [three Retail queries](REPRODUCE.md#figure-2). Match the numbered queries in panels (a) and (c). Each row uses a separate evaluation. Read across a row to compare six-call power at the same test level. The first two columns hold Nested fixed. The baseline in the final sentence is Adaptive, shown in blue. PrivGauge and Adaptive each select a plan from the same menu for the last two columns.

Panel (b) illustrates the second query. Panel (c) summarizes the results for all three queries. Section 6.5 and Table 43 compare the two scores on identical reports for 128 distinct candidate buyers.

**Figure 3** in Section 3.1 illustrates how replacing one trip can affect both sides of a self-join. Section 6.7 and Appendix D.7 report the separate [TLC study](tlc/README.md) on sampled trips.

**Figure 4** illustrates the two-price sum in Proposition 4.4. Appendix A.2 derives the mask likelihoods for reports `Y ≥ 11`. The [fixed-report comparison](shortfall/README.md#repeated-buyers) in Appendix D.2 uses a separate Retail distinct-count query.

For **Appendix A.9 (Proposition A.11) and Appendix A.10**, run the [analytic checks](certificates/README.md). These generate the fixed-pair envelopes, check the model sensitivity of BayE, construct comparison channels and verify the rounded certificates. They need no trial files.

For **Table 1(b) and Table 45**, use the [reservation guide](reservations/README.md) for the PrivGauge and Adaptive evaluations. Use the paired columns of Table 39 for BayE. The initial study used point estimates to choose budgets. Table 39 presents its endpoints, with the detection comparison summarized in the text. For Table 45, the reservation study applies Algorithm 1 with simultaneous lower limits before independent evaluation. The first observed crossing is a separate measure.

For **Table 3(a,b) and Tables 31–33**, run the [heterogeneity study](heterogeneity/README.md). It compares five scores on repeated identifiers, varies identifier supply, repeats the compliant controls and evaluates observed invoice prices. These sums keep distinct price contributions. For **Table 3(c)**, use the [price-band study](sql-study/mixed.md) in Appendix D.3. It uses a separate weighted sum and a fitted scale.

For the comparisons in **Tables 39–40 and 49**, [build the Retail and Clickstream catalogues](nonjoin-catalogues/README.md) once. Run the [seven-query comparison](nonjoin-endpoints/README.md) to compare PrivGauge with the adapted DPAudit estimators and Adaptive. Use the same driver to hold both purchases per buyer in the candidate pool and compare scores on identical reports. The [single-pair study](nonjoin-pair-tools/README.md) charges tool training and search. The [timing study](nonjoin-inversion/README.md) distinguishes construction, loading and scoring across all 55 levels. The [execution guide](REPRODUCE.md#non-join-comparisons) gives the environment sequence.

For **Table 1(a) and Table 8 in Sections 6.2, 6.4 and 6.6**, start with the [input planning study](planning/README.md). PrivGauge and Adaptive each search the same menu using their own pilot estimates. The evaluation runs on public Online Retail rows using DuckDB for SQL and OpenDP for noise. Appendix D.6 compares the choices made for detection and estimation. Keep the `planning/` and `controlled/` directories side by side on the computation server.

For **Tables 3(c), 6, 34 and 41–42**, run the [three SQL studies](REPRODUCE.md#three-sql-studies) from the self-contained `sql-study/` directory. The first study changes which rows are randomized while keeping Nested fixed. The second estimates lower bounds from six fresh count reports. The third tests whether keeping separate counts for different contributions tightens the lower bound for a sum. All scores share a fitted noise scale on a given input. All three run from public rows without trial archives. The two count studies use a different design menu from Table 1.

| Paper location | Procedure | Required inputs |
|---|---|---|
| Figure 2(a,c), row 1, Appendix D.5 | [COUNT with up to six candidates per hour](free-choice/README.md) | Online Retail |
| Figure 2, row 2 and panel (b), Figure 5, Appendix D.5, Table 43 | [COUNT DISTINCT with 128 candidate purchases per product](distinct-128/README.md) | Online Retail |
| Figure 2(a,c), row 3, Sections 6.2 and 6.5, Tables 6 and 41–42 | [Post-noise HAVING at 14 and the grouped-count studies](sql-study/README.md) | Online Retail and Clickstream |
| Section 6.3 and Appendix D.3, Tables 3(c) and 34 | [Contribution classes in Retail sums](sql-study/mixed.md) | Online Retail alone for the separate sum driver |
| Sections 6.3–6.4, Appendix D.4, Tables 4 and 35–36 | [Separate input choices and scoring on the same reports](one-run/README.md) | Public Retail and Clickstream catalogues |
| Proposition 5.5 | [Finite-budget certificate](subset-gap/README.md) | Standard Python library only |
| Tables 29–30 | [Controlled simulation](controlled/README.md) | Generated tables and the listed dependencies |
| Table 2 and Appendix D.2 (Tables 26–27, Table 28) | [Fixed-plan replay](shortfall/README.md) | Original trial archives |
| Section 6.8 and Appendix D.8, Table 46 | [Scale misspecification in estimation](refit/README.md) | Archived reports and scoring environment |
| Table 27, Appendix D.2 | [Per-plan risk and budget intervals](general-replay/README.md) | Inversion and public SQL archives, plus the sibling `shortfall/` code |

The replay and scale-fitting stages use archived observations without calling a service. For the standalone simulation, install the dependencies in a fresh copy of `controlled/` and run `bash launch.sh`. Keep outputs separate from the planning run. The repository includes no public data, trial archives or saved results.

## Legacy workflow

Run the legacy stages with `bash run.sh STAGE` at the root of this repository. The launcher and src/ are included. The public-menu study uses a separate `planning/run.sh`. The [execution guide](REPRODUCE.md) lists dependencies for each experiment.

The synthetic allocation experiment in Section 6.5 and Appendix B.2 (Table 17) runs independently. Set `OUT` to a fresh absolute path and run `bash run.sh allocation` from the repository root. See the [fixed-candidate study](src/allocation/README.md). It uses the same count planner as the public-data benchmark. Section, figure and table numbers in these guides follow the full paper. The code retains the original output filenames.

Section 4.1 relates the call budget to the frequency and size of row contributions. The derivations for fixed matches, distinct counts, rare maximal effects and a fixed pair appear in Appendices A.1, A.6, A.8 and A.9, respectively. Theorem 4.1 gives the detection rate for a fixed plan under its stated conditions. Proposition 4.2 explains why a short detection budget can coexist with a loose lower bound. Proposition A.11 in Appendix A.9 bounds power and shortfall for a fixed neighboring pair. In a self-join, fixed matches can keep a candidate’s contribution large across inputs. Start with `placement` to run the square-count example in Appendix A.1 without a dataset. The separate width study uses three UCI archives to compare one candidate per group with 128. The experiment index lists the commands for the other figures and tables.

| Path | Contents |
|---|---|
| [`run.sh`](run.sh), [`build.sh`](build.sh) | Main experiment launcher and native library build |
| [`src/`](src) | Scoring, planning, experiments and statistics |
| [`src/allocation/`](src/allocation/README.md) | Allocation of a fixed candidate pool |
| [`planning/`](planning/README.md), [`reservations/`](reservations/README.md) | Input planning and advance call budgets |
| [`sql-study/`](sql-study/README.md), [`free-choice/`](free-choice/README.md), [`distinct-128/`](distinct-128/README.md) | Grouped counts, suppression, price-band sums and the Figure 2 input searches |
| [`one-run/`](one-run/README.md), [`heterogeneity/`](heterogeneity/README.md) | Comparisons with one-run audits, repeated identifiers and original prices |
| [`nonjoin-catalogues/`](nonjoin-catalogues/README.md), [`nonjoin-endpoints/`](nonjoin-endpoints/README.md), [`nonjoin-pair-tools/`](nonjoin-pair-tools/README.md), [`nonjoin-inversion/`](nonjoin-inversion/README.md) | Queries without joins, including the external tools and timings |
| [`fixed-plans/`](fixed-plans/README.md), [`shortfall/`](shortfall/README.md), [`general-replay/`](general-replay/README.md), [`selfjoin-pair/`](selfjoin-pair/README.md), [`refit/`](refit/README.md) | Fixed-input plans, fresh or replayed from archived trials |
| [`controlled/`](controlled/README.md) | Simulation on generated tables |
| [`certificates/`](certificates/README.md), [`subset-gap/`](subset-gap/README.md) | Exact checks that need only the Python standard library |
| [`chorus/`](chorus/README.md) | Drivers for the SQL generated by Chorus wPINQ |
| [`tlc/`](tlc/README.md) | Source code and study design for the taxi-trip audits |
| [`tlc/timing/`](tlc/timing/README.md) | Latency benchmark of Chorus on taxi trips |
| [`EXPERIMENTS.md`](EXPERIMENTS.md) | Paper locations, available stages and gaps in coverage |
| [`REPRODUCE.md`](REPRODUCE.md) | Input files, commands and output files |
| [`SOURCE_NOTES.md`](SOURCE_NOTES.md) | Baseline adaptations, output labels and numerical checks |

## Build and check

Use an x86-64 Linux CPU server with Bash, GNU coreutils, g++ with C++17 and OpenMP, and CPython 3.11 with SQLite. Run the commands from this directory. Set `WORK` to an absolute path outside the source tree.

```bash
set -e
sha256sum -c SHA256SUMS
export WORK=/absolute/path/to/workspace
mkdir -p "$WORK"
python3.11 -m venv "$WORK/venv"
export PY="$WORK/venv/bin/python"
"$PY" -m pip install -r requirements.txt
export OUT="$WORK/run-001"
export JOBS=1
bash run.sh build
bash run.sh check
bash run.sh placement
```

`check` compares two implementations of the score on the same simulated reports. It also checks scale selection, probability mass and interval calculations. Keep Python assertions enabled. The placement stage saves its files in `$OUT/placement`.

## Candidate width on public data

Place `352.zip`, `501.zip` and `553.zip` under `$WORK/public`. The [input list](REPRODUCE.md#public-inputs) gives their sources and lists the additional files for other studies. Collect all the files needed for this run before `prepare`.

```bash
export DATA="$WORK/public"
bash run.sh prepare
bash run.sh profile-check
bash run.sh width
bash run.sh width-time
```

`width/public_crossings.csv` gives the first budget at which each design reaches the target power. If both intervals close, `width/figure1c.svg` plots the comparison. The optional `width-time` stage uses the budgets from this run for SQL timing. All paths here are relative to `$OUT`.

## Stage dependencies

Run `bash run.sh help` for the command list. Use `bash run.sh STAGE` after the build. The first two rows run without public inputs. The allocation stage builds its own executables. All other rows require `prepare`. Within a row, an arrow marks a required step. A comma separates independent choices.

| Study | Stages | Additional requirements |
|---|---|---|
| Fixed pool of 64 candidates (Table 17) | `allocation` | No public data or prior stage |
| Checks and model calculations | `check`, `placement`, `peaks`, `model-lower`, `model-upper`, `capped`, `prices`, `scaling` | None |
| Catalogue checks | `profile-check` | Keep `DATA` available |
| Count designs | `width` → `width-time`, `inclusion`, `retail-bounds` | SQL timing reads the UCI files |
| Width selection and interval depth | `planner` → `counts` or `ablation` | TLC and Chicago count profiles |
| Calibration and grouping | `numeric`, `groups`, `cap`, `gaussian` | |
| Noise and scale selection | `noise`, `fit` | Allow several GB for working arrays |
| Fixed plans and count comparisons | `fixed`, `repeat`, `epsilon-one`, `transfer` | A Chicago file with amounts for the full plan set |
| Screening | `screen`, `payments` | `payments` requires `payments_original.csv` |
| Candidate choice | `access`, `scarce` | `scarce` requires `chicago.csv` |
| Weighted sums | `selection` → `cost` or `precision` | |
| SQL variants | `structures`, `dimension` | `dimension` requires `dimension_map.csv` |
| Fixed-pair comparisons | `pairs` → `pairs-extended`, `pairs-time` | [Optional tool environment](REPRODUCE.md#optional-tool-environment) |

## Repeating a run

Keep `DATA`, `OUT` and the virtual environment in separate directories. Use the same `OUT` for dependent stages and run them one at a time. The launcher records each completed stage in `$OUT/status`. After an interruption, inspect the stage output and start a fresh `OUT` with `build` and the prerequisites for that stage. Changing a public input also requires a new run.

For timings, use `JOBS=1` on an idle CPU. Record the compiler, solver versions and input digests. OpenDP draws fresh noise on each run. [Implementation notes](SOURCE_NOTES.md) describe which quantities can vary and which checks should agree exactly.

## Scope

The root launcher includes the model checks. The [H2 driver](chorus/README.md) requires a local build of Chorus and the [taxi-trip inputs](tlc/README.md). The repository does not contain compiled third-party software or measurements.

The following measurements require additional drivers or original trial archives. The [experiment index](EXPERIMENTS.md) distinguishes related stages from the missing measurements.

- Additional D.7 ablations, resampled-trip runs and historical online latencies beyond the main Table 9 fixtures.
- [Table 38](selfjoin-pair/README.md) includes the adapted DPAudit estimators and independent checks. Replaying both panels needs the historical sufficient statistics for the three self-joins.
- The SmartNoise SQL and PyDP rows of Table 18(b) in B.3, the PyDP audits and the DuckDB check of the answer tables in Appendix C.1.
- The Tumult comparison in Appendix D.1.
- The timings with basis reuse in Appendix D.8.
- Exact historical draws and the additional Table 25 diagnostics require the trial archives. Use the [fixed-plan driver](fixed-plans/README.md) for fresh runs of Tables 2, 26–28, 46 and 48. The stage epsilon-one covers the separate repeat in Appendix C.1.
