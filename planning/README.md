# Independent input planning on public Retail rows

This directory reproduces Table 1(a) in Sections 6.2 and 6.4, Table 8 in Section 6.6 and Table 44 in Appendix D.6. Proposition 4.2 in Section 4.1 explains why the two modes can choose different inputs. For Table 8, compare their choices on the tiered count while holding the score and the candidate pool fixed. Estimation Mode ranks plans by the expected lower bound at a fixed budget. Detection Mode seeks the fewest calls to reach the power target. This directory includes the planner, SQL queries, mechanism wrapper, scoring interface, statistical checks and CPU accounting. Keep the sibling [controlled](../controlled/README.md) directory in place. No service credentials, training data, generated reports or expected results are included.

## Environment and commands

Use Linux, Python 3.11, a C++17 compiler with OpenMP, and an empty working copy on the computation server. The scripts write to the copy. Use an isolated environment for this experiment. The OpenDP version here differs from that used by some of the previous benchmarks. Obtain the original [UCI Online Retail archive](https://archive.ics.uci.edu/dataset/352/online+retail) and set RETAIL_ZIP to its absolute path. Keep the ZIP intact. The loader verifies its SHA-256 digest.

Run from the planning directory. Choose JOBS to fit the machine. Each worker uses one thread. Multiple workers can require several GiB of RAM.

~~~sh
python3.11 -m venv env
export PY="$PWD/env/bin/python"
"$PY" -m pip install -r requirements.txt
export JOBS=4
export RETAIL_ZIP=/absolute/path/to/352.zip
bash run.sh
sha256sum --quiet -c checksums.sha256
bash retail.sh "$RETAIL_ZIP"
sha256sum --quiet -c retail/sha256.txt
~~~

The first command script builds the shared library from ../controlled/general.cpp. It simulates all menu choices before the independent evaluation. The second selects from the pilot keys only, checks the SQL on the original Retail rows, and runs the held-out study. To keep the two stages in different working directories, point PILOT at the first stage's absolute outputs directory and compile the library in the second working copy as in run.sh. No earlier raw audit traces are needed.

## Design

- Each method uses its own score on every eligible input in a common finite menu. All inputs have eight public groups. An ordinary query offers widths 1, 2, 4 and 6. Paired buyers require an even width. The tiered count offers 1, 2, 4, 8 and 16. Low and high weights, paired and unique IDs, and the two fixed backgrounds for the censored query are enumerated separately. Every public template is checked against DuckDB including the all-zero mask. The scripts assume these particular queries and do not parse arbitrary SQL.
- The generator uses independent trials and common random numbers across thresholds and candidate designs. Files for a plan contain separate pilot, test and control fields. Only the 1,024 pilot trials drive selection. The 2,048 simulated evaluation trials are used for a descriptive menu comparison. The OpenDP evaluation starts from new masks and fresh mechanism noise.
- For detection, test all integer budgets through 16 at level 0.05. The claim is 0.5 for the six ordinary queries and 0.1 for the tiered count. Apply the simultaneous one-sided binary KL rule to the pilot means across both methods, all designs for that query and all budgets. Sort qualifying choices by calls, width and cohort. The first observed crossing in the evaluation is a separate statistic. In the simulation report, 17 denotes no observed crossing by 16.
- For estimation, apply the common tie draw across a 0.05 grid through 1.10. Each method maximizes its own mean lower endpoint for the target budget. The input is fixed before reading any held-out report. The audit uses the global service target of 1 when comparing designs. The primary scorer is Nested on one class and Weighted Nested on the repeated-buyer plan. Adaptive uses the same prediction law and may use earlier disclosures. The guard in retail.py checks that the independent searches agreed on the winning rows for this study. It does not set one method's input from the other. If a changed solver or a modified menu gives different winners, examine those choices and evaluate each winning design separately before computing any paired comparisons.
- The public pool uses positive noncancelled purchases with known buyers at the eight most active eligible hours. The first distinct customers supply fixed rows. Price bands start at five pounds. The SQL wrapper computes grouped answers in DuckDB. It submits the integer vector to OpenDP's Laplace measurement at L1 distance, with independent coordinates. Batch calls share no noise. HAVING suppresses the noisy count below 13. The test claim is external to the chosen mechanism, and this experiment assesses the audit procedure. It documents no vulnerability in OpenDP.
- The native evaluation uses 4,096 trials per arm. OpenDP uses its own entropy. Repeated runs have Monte Carlo variation, including variation in observed threshold crossings. Timings are process CPU time for both methods together. The planner cost includes checks on actual rows and synthetic pilot evaluation. File import, library builds, process startup and held-out scoring are separate. A logical call releases one vector of eight groups. Batched CPU measurements do not predict network latency.

## Checking the analysis

The first-stage report lists the selected plan, reserved budget, descriptive best plan and uncertainty. The second-stage report prints the reservation and the power of each design at that reservation, the observed first crossing, six-call power and control rejection, mean endpoint, expected positive shortfall, estimated coverage and paired differences. For tiered counts, use the detection reservation only on the detection design. Power at three calls compares the two designs at a common budget. Comparisons across different inputs use independent trials paired by their index. The scripts check the running minimum over thresholds against integration over endpoint masses. Budget bands use two-sided binary KL bounds across eight inputs, two methods and sixteen prefixes. The differences use approximate two-sided t intervals with an allowance of 32 comparisons.

### Table 8 and the two audit objectives

Read `retail/frozen.json` under `bonus`. The two entries are PrivGauge and Adaptive. Within each entry, `D` selects a detection plan, `E` selects a six-call estimation plan and `E16` records the separate 16-call choice. The table compares the same input widths at both estimation budgets. On the tiered count, the last increment is twice an ordinary increment. Fixing 15 rows lets a single random bit toggle that increment. Varying all 16 rows exposes more ordinary increments but rarely reaches the last one.

In `retail/summary.txt`, match each `bonus` input to its width. Read `P3` and `L16` on the `mode` line, `L6` on the `risk` line and the six-call `control` rate and observed `B80` on the main line. Convert power and control rates to percentages. Compare modes within each score. The `D-E power3` contrast subtracts estimation from detection. The `E-D L6,16` contrasts reverse this order. The script prints Nested first and Adaptive second. Each contrast compares separate draws across inputs. The direct contrasts assume widths 16 and 1. Check the frozen choices before using them with a modified menu.

To rerun just the reports from saved arrays, keep the worker logs and use the same interpreter and directory.

~~~sh
"$PY" report.py
"$PY" retail_report.py
"$PY" costs.py
~~~

Run each new replication in a clean working copy. To retain the exact pilot selection, keep the first-stage arrays and the frozen menu beside the mechanism logs on the computation server.

## Reading pilot decisions

The Retail stage records separate choices before issuing calls. It evaluates every distinct winning input. Read the reservation only on its own detection design. An unavailable pilot has a null reservation and a null detection input. The 16-versus-one tiered contrast requires that both methods chose those widths.
