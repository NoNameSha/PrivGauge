# Three end-to-end SQL studies

This directory contains the complete source for the count detection, count estimation and price-band sum studies in Sections 6.2, 6.3, 6.5 and 6.6 and Appendices D.3 and D.5. DuckDB executes the grouped queries on public rows and OpenDP supplies integer Laplace noise under a controlled release model. The studies evaluate audit procedures under externally chosen claims. They do not test a hosted SQL service. No earlier trial archives are needed. The repository excludes datasets, sampled outputs and saved results.

| Paper | Stage | Summary relative to `$WORK` |
|---|---|---|
| Detection, Figure 2(a,c) row 3, Tables 6 and 41 | COUNT and HAVING detection | `sql-suppression/round-1/results.log` |
| Estimation, Table 42 | Six-call count estimation | `sql-suppression/round-2/results.log` |
| Estimation, Tables 3(c) and 34 | Contribution classes and bound tightness for SUM | `sql-mixed-estimate/round-*/summary.txt` |

The two count studies use the same public rows to compare input designs and test how the audit objective affects the selected width (Section 4.1, Proposition 4.2). The [sum study](mixed.md) tests the effect of pooling contribution classes (Section 4.3). Using the scoring rule in Section 5.2, compare Weighted Nested with its pooled variant, Totals, on identical reports. Then allow each method to select its own rows.

This driver supplies row 3 of Figure 2(a,c) from the Retail HAVING comparison at threshold 14 in Appendix D.5. In this repository, `free-choice/` supplies the COUNT comparison in row 1 and a separate HAVING check at 15. The `distinct-128/` directory supplies row 2, panel (b) and the separate comparison on shared reports in Section 6.5 and Table 43 (Appendix D.5).

## Reproduction

On the computation server, use Linux, Bash, GNU xargs, Python 3.11, g++ with C++17 and OpenMP, and the packages in `planning/requirements.txt`. Obtain original unmodified [UCI Online Retail](https://archive.ics.uci.edu/dataset/352/online+retail) and [UCI Clickstream](https://archive.ics.uci.edu/dataset/553/clickstream+data+for+online+shopping) archives. Keep the latter under the name `553.zip`. Use separate paths for the inputs, sources and outputs. Start in a writable copy of the directory containing `reproduce.sh`. Verify source files before running. The count stages use up to 12 single-thread workers. On smaller machines, reduce `-P12` in `having.sh` and `endpoint.sh` after verification. The sum stage uses eight workers by default. Set `JOBS` to change that number.

~~~sh
sha256sum --quiet -c SHA256SUMS
python3.11 -m venv env
source env/bin/activate
python3 -m pip install -r planning/requirements.txt
export WORK=/absolute/path/to/fresh/experiment
export RETAIL_ZIP=/absolute/path/to/352.zip
export D=/absolute/path/to/directory/containing/553.zip
bash reproduce.sh
~~~

The driver builds `controlled/general.so` in the working copy, prepares the Retail pool, runs both count stages, and then evaluates the three sum specifications. Use a new `WORK` path for every replication. Keep `sql-choice/` and both `sql-suppression/` rounds together. The estimation stage checks that the public pools match, then reads the frozen detection selections for the comparison in Section 6.6. The held-out estimation reports are fresh.

## Grouped counts and suppression

Each of eight public groups offers up to six randomized rows. All remaining rows stay fixed. A call returns eight counts, with a suppression symbol for any noisy count that falls below the threshold. The reference is an ordinary grouped count without suppression. Four variants apply thresholds 13 through 16 after noise. The server never applies these filters to the true counts. Reusing the same independently perturbed counts across filters creates paired benchmark conditions. An audit sees only the selected condition.

**Figure 2, row 3 and Appendix D.5.** Find `Appendix D.5 Retail HAVING T=14` in `$WORK/sql-suppression/round-1/results.log`. The line reports detection power after six calls as percentages to two decimal places. The preset uses Nested with six candidate purchases per hour. The other columns use the widths chosen by PrivGauge and Adaptive in `frozen.json` under `retail14`. Each width counts purchases varied independently with probability one half per call. Compare the first two columns to isolate selection under Nested. If the selected widths coincide, the last two columns compare scores on the same reports. Table 41 rounds the selected powers to one decimal place.

**Six-call gains in Appendix D.5.** Subtract the preset Nested score’s rejection probability from that of the selected Nested plan at each matched trial index. For the second contrast, subtract the selected Adaptive plan’s rejection probability from the selected PrivGauge plan’s. The log labels this contrast as scoring for equal widths and end-to-end otherwise. It reports both differences in percentage points with approximate 95% paired t intervals. The Bonferroni family includes two six-call contrasts for each of the ten dataset and threshold settings. The original 120-contrast adjustment for later budgets is separate.

Retail takes 16 eligible rows from each of the eight hourly pools built by planning/retail.py. Clickstream takes the first eight date and clothing-model groups in lexicographic order with 10 to 22 records. The complete eligible rows of each selected group determine its capacity. The row order, widths and groups are fixed before any service call. Public groups permit testing the suppression rule without testing key discovery. Counts depend on group sizes alone, so these data support a mechanism comparison conditional on those capacities.

1. The pilot draws 1,536 independent trials per design. Each method uses its own score. The reservation is the earliest budget for which a simultaneous KL lower limit reaches 80% power across that query's 6 widths, 2 scores and 32 budgets. Equal reservations favor fewer candidates. The cheap comparison rule maximizes the number of candidates times the prior probability of an unsuppressed count, averaged across groups at the alternative noise scale. This is an informed heuristic. It is allowed the same model as the planners.
2. A full evaluation uses disjoint pilot and release draws. Each input and arm gets 3,072 audits. At each width the deterministic SQL is checked for every mask, then executed in batches on freshly masked rows. Each count has sensitivity one. The tested claim is 0.5 and the false-positive threshold is 0.05. The alternative and control noise scales are one and two. The code uses the alternative model to score both arms. Each method uses the same reports within an input.
3. In `sql-suppression/round-1/results.log`, `D` and `A` are the Nested and Adaptive widths from the pilots. `res` gives the reserved quota. `B1` and `B6` use Nested at fixed widths one and six. The bracketed first-crossing regions use a two-tailed KL bound over all 3,840 power entries. A missing crossing is printed as `>32` or `33`. The oracle minimum is descriptive and never determines the decision. Control rejection is evaluated at six calls. The power contrasts at 16 calls and at the reserved budget use approximate Bonferroni-adjusted t intervals with an allowance of 120 contrasts. Each condition uses matched trial indices. A tie means the two point estimates agree at the tested budgets.
4. The exploratory follow-up in `sql-suppression/round-2` uses fresh OpenDP reports. Both methods know the nominal scale for this count study. Estimation mode chooses the width maximizing the mean six-call pilot endpoint. The inversion grid has spacing 0.05 through 1.10. The largest likelihood ratio remains available on the surviving count tail. Read `chosen.json` for selections. In `results.log`, `D` and `E` list the detection and estimation widths, with Nested first and Adaptive second. The `gain` column compares both independently selected methods. `E-D` and `E-6` hold Nested fixed and compare its estimation choice against its detection choice and the maximum width, respectively. The summary also gives positive shortfall and coverage. Approximate paired t intervals allow for 80 contrasts.

## Contribution classes in Retail sums

Table 3(c) in Section 6.3 compares six-call mean lower bounds. Use the fixed mixture for weights (1, 2) in the left columns of Table 34 to compare scores on identical reports. Then use the three weight pairs in the right columns, where each score selects from the same 14 inputs. Scores choosing different inputs use separate reports. See [mixed.md](mixed.md) for the scoring protocol and the separate mixed-sum commands. The integrated driver runs all three price-band specifications. The first is the primary comparison. The other two are exploratory. The prices determine a binary band. The numerical weights represent three alternative query definitions and are not raw monetary values. Each trial uses six reports. The scoring rules know the integer Laplace family but must estimate its scale from the same reports. Results are in `sql-mixed-estimate/round-*/summary.txt`.

Native OpenDP noise is not seeded by these scripts. Repeated evaluations can shift estimates and observed first-crossing budgets. Use the confidence bands and report all designs, including ties and reversals. Results are conditional on the realized finite-menu pilots.
