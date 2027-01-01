# Self-join comparison with paired Laplace estimators

Table 38 in Appendix D.4 compares independently designed inputs. This archived-trial replay uses the SQL adaptation described in [the method notes](../SOURCE_NOTES.md#baseline-adaptations). It differs from the fixed-pair experiment in Table 37 and the public seven-query study in Tables 39 and 45.

Use CPython 3.11 on Linux with NumPy, SciPy and pandas. Set TABLES to the retained dpaudit-comparison/round-2/tables directory with its links to round-1/tables intact. Do not copy or reorder rows inside a trial. The required inputs are design.json, the dp- and ja- arrays for both arms, all 55 level arrays per query and the extended arrays of cumulative classification errors. The launcher reads them through links in a separate directory. Only the study code is included. The public data alone cannot reconstruct the historical noise draws.

~~~bash
export TABLES=/absolute/archive/dpaudit-comparison/round-2/tables
export OUT=/absolute/experiment/empty-directory
export PY=/absolute/path/to/python3.11
bash selfjoin-pair/run.sh
~~~

The procedure recomputes posterior and likelihood endpoints, exact model rates and paired rejection probabilities. It inverts the 55-point grid for PrivGauge and the randomized Pair test. It checks the paired limits independently and verifies the crossing curve against the model on the common grid. The script expects all 12 combinations of three tasks and four methods to reach the target in the retained experiment. A missing crossing invalidates that historical check.

For Table 38(a), read tables/L.csv for the two one-sided bounds and tables/pair-small.csv for the posterior and likelihood endpoints. In tables/L.csv, the PrivGauge and D-Pair columns hold the bounds for PrivGauge and Pair. Compare the appropriate unrounded endpoints before rounding the difference. The BayE posterior endpoint uses a model-specific interpretation. For Table 38(b), read tables/main.csv for the first even crossing and six-call rates. Keep the held-out reports separate from the model calculations. No new service calls are made.
