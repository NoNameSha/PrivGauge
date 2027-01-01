# Experiment index

| Location | Entry | Design |
|---|---|---|
| A.3, A.4 and A.10 | [certificates](certificates/README.md) | Rebuild deterministic witnesses and verify their inequalities |
| Tables 2, 26–28, 46 and 48 | [fixed plans](fixed-plans/README.md) | Fresh public inputs or exact historical replay |
| D.3, Table 31 | [Repeated identifiers](heterogeneity/README.md) | Five scores on the same Clickstream reports with three pairs of events per group |
| D.4, Tables 35–36 and repeat | [new planning streams](one-run/README.md#independent-repetition) | Change both the identifier and output path |
| §6.7, Table 9, D.7 | [Chorus](chorus/README.md) | Three compiled drivers, two requests and fixed table lengths |

Use the linked instructions for each standalone directory. For legacy stages only, run `bash run.sh STAGE` from the root of this repository. The script `planning/run.sh` has a different role and runs the public-menu simulation. The [dependency table](README.md#stage-dependencies) lists the required inputs and earlier stages. An arrow indicates execution order. Separate commands on the same row can share a run directory. Source paths below start at `src/` unless they name another directory.

## Fixed allocation of 64 candidates

| Paper | Comparison | Stage | Source |
|---|---|---|---|
| §§4.1, 6.5 and Appendix B.2, Table 17 | Allocation with all groups eligible or four large groups eligible alongside the small groups | [allocation](src/allocation/README.md) | `count_planner.hpp`, `allocation/choose.cpp`, `allocation/holdout.cpp`, `allocation/summary.py`, `allocation/precision.py` |

The index follows the full paper, with Tables 1–10 in the article and Tables 11–49 in the appendices. A dash in the source column identifies a comparison for which this repository lacks a complete driver.

## Main text

| Paper | Comparison | Stage | Source |
|---|---|---|---|
| §§2.2–2.3, 6.1 | Public group sizes, filtered counts and weighted inputs | `prepare` → `profile-check` | `depth/catalogues.py`, `catalogue.py`, `validation/profiles.py`, `inclusion/profile91.py` |
| §§6.2, 6.4, Table 1(a) | PrivGauge and Adaptive choose inputs independently, then use real Retail rows with DuckDB and OpenDP | [Input planning](planning/README.md) | `planning/run.sh` → `planning/retail.sh` |
| §§6.2–6.4, Table 1(b) | Multirow evaluation after selection and a separate maximum-change pair for DPAudit | [Advance planning](reservations/README.md) and [paired reference](nonjoin-endpoints/README.md) | `reservations/run.sh` and `nonjoin-endpoints/run.sh` |
| Fig. 2(a,c), row 1, §§3.3, 5.1 and 6.5, Appendix D.5 | Vary the number of candidate purchases in each hourly count | [Retail input search](free-choice/README.md) | `free-choice/run.sh` |
| Fig. 2, row 2 and panel (b), Fig. 5, §§3.3–3.4, 5.1–5.2 and 6.5, Appendix D.5, Table 43 | Distribute 128 purchases across buyers, check the Nested interval and compare scores on shared reports | [Retail distinct counts](distinct-128/README.md) | `distinct-128/run.sh` |
| Fig. 2(a,c), row 3, §§3.3, 5.1 and 6.5, Appendix D.5, Table 41 | Apply HAVING at 14 to noisy Retail counts | [Threshold study](sql-study/README.md#grouped-counts-and-suppression) | `sql-study/reproduce.sh` → `summary.py` |
| Fig. 3, §3.1 | Trace one trip through both sides of a self-join | Section 3.1 and Appendix D.7 | Worked example |
| Fig. 4, §4.3 | Compare the hit rates for a two-price sum with the corresponding DP caps | Proposition 4.4 and Appendix A.2 | Analytic example |
| §6.2, Tables 2 and 26–27 | Six-call lower bounds on fixed reports for self-joins and queries without joins | [Archived reports](shortfall/README.md) | `shortfall/replay.py` |
| §6.2, Fig. 6(b–c) | Mean lower bounds by budget | [Statistical replay](shortfall/README.md) | shortfall/replay.py |
| §6.2, Table 42 | Replan for the lower bound using six reports on the same public groups | [Count estimation](sql-study/README.md#grouped-counts-and-suppression) | `sql-study/reproduce.sh` → `endpoint.sh`, `endpoint.py` |
| §§4.3, 6.3, Table 3(a,b) | Five scores on repeated buyers and four on original Retail prices | [Heterogeneous rows](heterogeneity/README.md) | `heterogeneity/run.sh` |
| §§4.3, 6.3, Table 3(c) | Compare class counts, pooled totals and Adaptive on shared reports, then let each score choose its own input | [Price-band sums](sql-study/mixed.md) | `sql-study/mixed.py` |
| §§6.3–6.4, Tables 4 and 35–36 | Compare PrivGauge with Adaptive, Xiang, f-DP and Bit Transmission under equal input access and on shared reports | [One-run SQL audits](one-run/README.md) | `one-run/run.sh` |
| §6.4 and B.3, Table 18(b) | Nested, One interval and Adaptive on the same count reports | `transfer` | `class_study.py`, `grid_study.py`, `general.cpp` |
| §§6.4, 6.8, Table 5 | Allocation and cost at 24 candidates per group | `selection` → `cost` | `selection.py`, `weighted_eval.cpp`, `budgets.py`, `cost_contrasts.py` |
| §6.4 | Candidate choice, six distinct prices and scarce repeated prices | `access`, `prices`, `scarce` | `depth/design.cpp`, `prices/`, `validation/scarce.py` |
| §6.5, Table 6 | Vary count width with the other rows fixed, including four suppression thresholds | [Count detection](sql-study/README.md#grouped-counts-and-suppression) | `sql-study/reproduce.sh` → `having.sh`, `summary.py` |
| §§4.1, 6.5, width study | One or 128 candidates per group with matched noise, followed by SQL timing | `width` → `width-time` | `studies/public_draw.py`, `studies/public_run.py`, `studies/score.cpp`, `studies/width_figure.py`, `studies/observed_cost.py` |
| §6.5, Table 7 | 128 independent rows, blocks of three, or all 128 rows varied together | `inclusion` | `inclusion/select91.py`, `inclusion/draw91.py`, `inclusion/score91.py`, `inclusion/summarize91.py` |
| §6.5, Fig. 6(a) | Candidate count and privacy level | `noise` | `noise/grid93.py`, `noise/fig93.py` |
| §§6.4, 6.5 | Width selection and interval depth | `planner` → `counts` and `ablation` | `planning.cpp`, `count_study.py`, `depth/depth.cpp` |
| §§4.1, 6.6, Tables 8, 42 and 44 | Compare Estimation Mode and Detection Mode within each method using the same menu | [Tiered count](planning/README.md) and [thresholded counts](sql-study/README.md) | `planning/retail_report.py` and `sql-study/endpoint.py` |
| §6.7 and D.7 | Independent privacy-loss bound on one pair of TLC tables | [TLC confirmation](tlc/README.md#generated-files) | `tlc/` |
| §§4.1, 6.7, Table 9(a) | Five-call power on sampled and arranged TLC trips | [TLC audits](tlc/README.md) | `tlc/` |
| §6.7, Table 9(b) | [Model bounds on calls for synthetic employee tables](#system-experiments) | `model-lower`, `model-upper` | `model/certify.py`, `model/cross.py`, `model/conservative.py` |
| §6.8, Table 10 | Detection power under scale misspecification, with fitting before mask disclosure | `fit` | `fit/fit95.py`, `fit/choose95.py`, `fit/stats95.py`, `fit/holdout95.py` |
| §6.8 | Screening fixed plans and independently repeating selected plans | `screen`, `repeat` | `validation/screen.py`, `validation/directed.py`, `class_study.py` |

Figure 1 illustrates three SQL aggregates and a joint release in which the service accounts for only one of two counts. Figure 2 compares three Retail queries. Panels (a) and (c) use the same order. Rows 1 and 3 vary the number of randomized purchases per hour. Row 2 varies buyer multiplicities among 128 purchases per product. Panel (b) illustrates row 2 with ten fixed buyers and one purchase per candidate buyer. The [output map](REPRODUCE.md#figure-2) distinguishes the independent choices in panel (c) from the separate comparison on shared reports in Section 6.5 and Table 43.

Figure 3 replaces one trip while keeping the table size fixed. Within a time bin, let L and R count drop-offs and pickups at each zone. Sum L × R / (L + R) over zones with at least one endpoint, then repeat after replacement. A single trip affects both sides, so the weighted sum can change by more than one. This example requires no trial data. Section 6.7 and Appendix D.7 report the separate [TLC measurements](tlc/README.md).

Figure 4 uses two independently included purchases priced at 1 and 10. After subtracting the fixed subtotal, the four sums are 0, 1, 10 and 11. For reports `Y ≥ 11` with integer Laplace noise of scale 16, Appendix A.2 gives the relative likelihoods of the four masks. Normalize these likelihoods and compare the probability of including both purchases and the probability of including the purchase priced at 10 with their respective 0.5-DP caps. This calculation requires no trial archives.

Appendix D.2 compares scores on [shared Retail reports](shortfall/README.md#repeated-buyers) and separately compares [distinct-count inputs](shortfall/README.md#earlier-fixed-input-comparisons). Table 3(a) uses fresh reports for the three-buyer design.

Figure 5 uses the 128 candidates in Figure 2(b). With ten fixed buyers and a report of 76, normalize the weights binom(128,j) exp(−|j−66|) over j from 0 to 128. For each interval, sum the normalized weights inside it. For the DP cap, replace the exponential by exp(−0.5|j−v|), normalize for each integer v in the interval and take the largest interval mass. At the first split, Nested selects the interval maximizing posterior mass minus cap. Check the illustrated interval 65–67 before examining narrower and wider regions. The bars show two probabilities for one prediction. The decision uses the calibrated sum of the scores after mask disclosure.

Figure 6(a) uses the noise study. For panels (b–c), average the bounds at each of the seven budgets separately for the 17 self-joins and the 11 plans without joins (Appendix D.2). Figure sources are in the Overleaf package.

`transfer` scores the Retail product, Clickstream date and Clickstream date–category profiles of Table 18(b) with OpenDP integer noise. Table 18(b) uses the OpenDP Retail run. Its SmartNoise SQL and PyDP rows require separate drivers.

## Appendix A. Theoretical foundations and privacy extensions

| Paper | Calculation | Stage | Source |
|---|---|---|---|
| A.1, Table 11 | Background placement, thresholds and simulation | `placement` | `placement/`, `validation/predictions.py` |
| A.1, Table 12 | Unequal group sizes, all-row information bound and Hit comparison | `planner` → `counts` | `count_study.py` |
| A.1 | Finite bounds for Retail | `retail-bounds` | `inclusion/exact91.py`, `inclusion/many91.py`, `inclusion/replicate91.py` |
| A.2 | Nonadaptive prediction limits and pooling examples | `placement` | `validation/limits.py`, `validation/predictions.py` |
| A.3 | Interval caps, recurrence and sweep | `numeric`, `peaks`, `selection` → `precision` | `calibration.cpp`, `interval_caps.py`, `validation/peaks.py`, `precision.py` |
| A.4, Table 13(a) | Divergence and two-point power ceilings at 32 calls for four fixed plans | `screen` | `validation/screen.py`, `validation/directed.py` |
| A.4, Table 13(b) | Budgets excluded by screening 14 plans with fixed and refitted channels | `screen` | `validation/screen.py`, `validation/directed.py` |
| A.4 | Equal-capacity certificates and product bounds | `placement`, `model-lower` | `studies/square_certificate.py`, `fit/finite95.py`, `model/` |
| A.5 | Discrete Gaussian calculations under two privacy claims | `gaussian` | `gaussian.py`, `gaussian.cpp` |
| A.7, Proposition 5.5 | Finite power gap on the two-candidate example | [Certificate](subset-gap/README.md) | `subset-gap/verify.py` |
| A.9 (Proposition A.11), A.10 and D.6 | Fixed-pair power and shortfall, sensitivity to calibration and loss of pooled information | [Certificates](certificates/README.md) | certificates/run.sh |
| Proposition 5.5 and its proof | Count subsets and an exact fractional split for the model example | [Finite-budget certificate](subset-gap/README.md) | `subset-gap/verify.py` |

The exchangeability argument in A.2 and the extensions in A.5 are analytic. For an (ε, δ)-DP lower bound, fix δ before the audit and recalibrate each grid test for the number of hidden bits before inverting the prefix of rejections. Bounds from RDP, zCDP or f-DP use a valid conversion of the claimed guarantee. The direct zCDP calculation is separate. An entity-level audit requires each bit flip to produce a neighboring input under the service’s entity definition. The reported pure-DP power and call budgets apply only to their tested settings.

## Appendix B. Experimental design and count audits

| Paper | Comparison | Stage | Source |
|---|---|---|---|
| B.1, Table 14 | Matched trials, paired differences and simultaneous intervals | `width`, `inclusion`, `transfer`, `noise` | `studies/common.py`, `validation/statistics_check.py`, `grid_study.py` |
| B.2, Table 16(a,b) | Width selection at two privacy levels, group counts and caps. Read (a) and (b) side by side by grouping key | `planner` → `counts`, `groups`, `cap` | `planning.cpp`, `depth/planner_summary.py`, `count_study.py`, `calibration.cpp` |
| B.3, Table 18(a) | One interval, one split, two levels and full recursion | `planner` → `ablation` | `depth/depth.cpp`, `depth/scores.hpp`, `depth/summary.py` |
| B.4, Table 15 | Scale tests on the same reports as Table 7, with common and group-specific controls | `inclusion` | `inclusion/scale91.py`, `inclusion/group_scale91.py`, `inclusion/lr91.py` |
| B.4, Table 19 and text | Call budgets under different noise laws and the separate scale-fitting study | `noise`, `fit` | `noise/`, `fit/` |
| B.5, Chicago screening bounds | Selected payment plans and a bound over all fixed subsets | `payments` | `payment_screen.py` |

See the [Appendix B.1 scoring protocol](REPRODUCE.md#additional-scoring-checks-in-appendix-b1) for confidence ranking and sequential likelihoods. The ranking procedure in D.4 selects the guess quota on independent pilot draws.

For Table 17, see the [fixed allocation study](#fixed-allocation-of-64-candidates). The Chicago screening check in B.5 requires the earlier Chicago export with amounts. The [input table](REPRODUCE.md#public-inputs) distinguishes the two exports.

## Appendix C. Row selection and weighted scoring

| Paper | Comparison | Stage | Source |
|---|---|---|---|
| C.1, Table 20 | (a) Compare Weighted Nested, Totals, Nested and Adaptive on shared reports. (b) Repeat independently. The separate ε = 1 check is in the text. | `fixed`, `repeat`, `epsilon-one` | `validation/profiles.py`, `class_study.py`, `grid_study.py`, `weighted.py`, `general.cpp` |
| C.2, Table 22 | All-dual and mixed candidates under equal quotas | `access` | `depth/regions.py`, `depth/design.cpp`, `depth/summary.py` |
| C.3, Table 21 | Six prices, subset search and independent confirmation | `prices` | `prices/`, `validation/price_search.py`, `validation/price_confirm.py` |
| C.4, Table 23 | Allocation, cost, grid precision and scarce prices | `selection` → `cost` and `precision`, `scarce` | `selection.py`, `expand.py`, `budgets.py`, `prices/scarce.cpp`, `validation/scarce.py` |

The C.1 stages use the OpenDP sampler. Within one C.2 design the scores use the same reports. Comparing the two designs allows the candidate set to change under equal quotas.

## Appendix D. Evidence for the SQL audits

| Paper | Comparison | Stage | Source |
|---|---|---|---|
| D.1, Table 25 | Additional query plans | [Trial replay](shortfall/README.md) | `shortfall/replay.py` |
| D.1 | Multiple keys, repeated aliases and merge costs | `structures` | `structures.py` |
| D.1 | Capped counts and a public dimension | `capped`, `dimension` | `structures.py` |
| D.2, Tables 26–27 | Bounds by budget for self-joins and queries without joins | [Trial replay](shortfall/README.md) | `shortfall/replay.py` |
| D.2, tightness discussion, Table 26 | Six-call self-join bounds for One interval on counts, Nested and Totals on mixed inputs | [Trial replay](shortfall/README.md) | `shortfall/replay.py` |
| D.2, Table 27 | First crossing intervals on 11 plans and six-call risk and coverage on seven OpenDP plans | [Risk and budget replay](general-replay/README.md) | `general-replay/risk.py` |
| D.2, Table 29 | Six-call estimates with a fitted scale on generated data | [Controlled study](controlled/README.md) | `controlled/launch.sh` |
| D.2, repeated buyers | Hold buyer IDs and six reports fixed, then compare Nested with Weighted Nested | [Score replay](shortfall/README.md#repeated-buyers) | `shortfall/replay.py` |
| D.2, Figure 6(b–c) | Mean lower bounds at seven budgets, weighting plans equally within each study | [Trial replay](shortfall/README.md) | `shortfall/replay.py` |
| D.3, Tables 31–32 | Repeated sessions, fresh identifiers and independent controls | [Identifier supply](heterogeneity/README.md) | heterogeneity/run.sh |
| D.3, Table 33 | Price mixtures under two input menus | [Observed prices](heterogeneity/README.md) | heterogeneity/run.sh |
| D.3, Table 34 | Table 3(c) uses the first fixed mixture from the left columns and all three selections from the right columns. Only the first weight pair was specified in advance. | [Mixed sums](sql-study/mixed.md) | `sql-study/mixed.py` |
| D.4, Table 35(a,b) | Choose each method’s input per objective and fixed budget on seven SQL queries | [One-run comparisons](one-run/README.md) | `one-run/run.sh` → `summary.csv`, `curve.csv`, `intervals.csv` |
| D.4, Table 36 | Score identical reports, including repeated identifiers with WN, and check the effect of cutoff randomization | [Shared reports](REPRODUCE.md#one-run-audits-on-sql-aggregates) | Same run → `matched.csv` |
| D.4, Table 37 | Fixed neighboring pairs at 256 calls | `pairs` | `pair.py`, `adapters.py`, `studies/fair.py` |
| D.4, Table 38(a) and accompanying text | DPAudit endpoints and one-sided 95% confidence bounds for Pair and PrivGauge at 2, 6 and 16 calls. Compare PrivGauge with BayE at six calls using unrounded means. | [Recompute from archived trials](selfjoin-pair/README.md) | selfjoin-pair/run.sh |
| D.4, Table 38(b) | Six-call detection and control rejection, then the first even budget reaching 80% power with separate input designs | [Recompute from archived trials](selfjoin-pair/README.md) | selfjoin-pair/run.sh |
| D.4, Table 39 | Mean endpoints at 2, 6 and 16 calls. The text summarizes the initial detection run. Use the separate reservation study for the multirow cells in Table 1(b) | [Seven-query study](nonjoin-endpoints/README.md) | `nonjoin-endpoints/run.sh` |
| D.4, Table 40 | Fixed Retail neighbors. Read each cell as power / control rejection at 256 calls / common-grid crossing from `grid_first80`. Use `first80` only for the separate integer-grid check | [Tool adapters](nonjoin-pair-tools/README.md) | `nonjoin-pair-tools/run.sh` |
| D.4, fixed-pair timing and budgets | Fixed-pair trials, timings and extended budgets | `pairs-time`, `pairs` → `pairs-extended` | `run_pairs.sh`, `pair.py`, `studies/time_pairs.py`, `studies/extended.py`, `studies/pair_control.py` |
| D.4, fixed-pair extension | Single-pair power at 1,024 calls. The separate six-call comparison uses Table 7 | `pairs` → `pairs-extended`, `inclusion` | `studies/extended.py`, `noise/threshold93.py`, `inclusion/` |
| D.4, repeated-ID check | Fixed paired identifiers, WN versus Nested and Adaptive on the same reports. The text reports differences for Retail buyers and Clickstream sessions | [Seven-query study](nonjoin-endpoints/README.md) | Filter the same run by `design=k6` in the two distinct-count tasks |
| D.5, Table 41 | Reservations, held-out crossings and control rejection for grouped counts, including Retail HAVING at 14 | [Integrated driver](REPRODUCE.md#three-sql-studies) | `sql-study/having.py`, `sql-study/summary.py` |
| D.5, Table 42 | Replanned six-call count estimates, shortfall and coverage | [Integrated driver](REPRODUCE.md#three-sql-studies) | `sql-study/endpoint.py` |
| D.5, Table 43 | COUNT DISTINCT with fixed and variable candidate counts, repeated pilots and the one-call power ceiling | [128-purchase study](distinct-128/README.md) | `distinct-128/run.sh` |
| D.5, smaller Retail checks | COUNT, COUNT DISTINCT and HAVING at 15 with up to six candidate purchases | [Retail input search](free-choice/README.md) | `free-choice/run.sh` |
| D.6, Table 44 | Planning choices under the same constraints, supplementing Table 8 in Section 6.6 | [Input planning](planning/README.md) | `planning/trial.py`, `planning/report.py`, `planning/retail.py` |
| D.6, Table 45 | Read detection from the left columns and estimation from the right. Freeze each objective separately, compare power, coverage and shortfall, and repeat the detection pilot | [Reservations](reservations/README.md) | reservations/run.sh |
| D.7, model calculation for Table 9(b) | Product-model bounds for the six fixed designs | `model-lower`, `model-upper` | `model/` |
| D.7 | Sampled and arranged trip tables | [TLC audits](tlc/README.md) | `tlc/` |
| D.8, Table 47 | Nested setup, scoring, LP construction and memory | `scaling` | `scaling.cpp`, `scaling.py`, `weighted.py` |
| D.8, full inversion (text) | Six-call costs on first use and with loading, plus additional resident memory | [Timing replay](shortfall/README.md) | `shortfall/replay.py` |
| D.8, Table 48 | Per-plan setup, cache size and inversion times over 55 grid points after loading | [Timing replay](shortfall/README.md) | `shortfall/replay.py` |
| D.8, Table 49 | Warm, first-use and reload costs for 55 levels on the fixed OpenDP plans of Table 27 | [Inversion study](nonjoin-inversion/README.md) | `MODE=archive` uses external inputs. `MODE=fresh` reconstructs the workload |

D.1 uses small DuckDB tables for the join structures and a model for capped counts. The `dimension` stage reads a public map from `DATA`, and each map defines its own design. The `scaling` stage times independent LP solves.

## Estimation and scope

| Location | Comparison | Procedure |
| --- | --- | --- |
| Tables 29–30 | Fitted estimation mode, full one-class WN and the per-scale risk check in Appendix D.2 | [Data-free simulation](controlled/README.md) |
| Tables 2, 26 and 28, Appendix D.2 and Figure 6(b–c) | Shared reports, archived power curves, self-join shortfall and coverage (Table 28, left), and endpoint gains without joins (right) | [Archive replay](shortfall/README.md) |
| §6.8 and D.8, Table 46 | Bound tightness when both candidate scales differ from the generating scale. Within each dataset the order is PrivGauge / Adaptive | [Archived report fitting](refit/README.md) |
| D.1, Table 24 | Operator support and analytical conditions | Consult the cited specifications and the stated plan restrictions. No extra trial is required. |

The replay covers published summaries only when the original trials are available. It does not replace data collection, the legacy audit drivers or library setup.

## System experiments

Section 6.7 and Appendix D.7 distinguish the independent fixed-event test of the requested ε = 1 from Table 9(a)’s five-call comparison on fresh reports. The [TLC guide](tlc/README.md#generated-files) maps each design to its outputs. The [Chorus source notes](SOURCE_NOTES.md#chorus-and-wpinq) trace the rewrite and explain why the H2 runs produced no ledger observation.

For the H2 measurements in Table 9(a,b), use the [trip and employee launcher](chorus/README.md). Only the model limits in 9(b) come from model-lower and model-upper. The [coverage list](README.md#scope) identifies additional studies requiring separate drivers or archives.

See the [implementation notes](SOURCE_NOTES.md) for the method names used in output files.
