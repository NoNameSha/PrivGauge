# Chorus wPINQ on local H2 fixtures

Section 6.7, Table 9 and Appendix D.7 use two separate samples. The fixed-event test compares two supplied tables. The power study uses fresh reports and hidden choices on each call. The rewriter generates SQL for H2. The driver does not use an accounting API, so it measures no ledger debit. Neither the trip replacements nor the employee positions are discovered by the input planner.

## Environment

Work from the repository root on a Linux CPU host. Use a dedicated Python 3.11 environment, Bash, GNU coreutils, g++ with C++17 and OpenMP, and JDK 21. Install the versions in requirements.txt and tlc/requirements.txt. Supply a compiled [Chorus checkout](https://github.com/uvm-plaid/chorus/tree/35b9c06a9d0bf00d0b1eef1231f0b5ea0b237f1c) at that exact commit. The launcher compiles the three study drivers. The class path must contain Chorus classes, the checkout's dependencies, matching Scala 2.12.18 compiler, library and reflect jars, and H2 2.3.232. Exclude other versions of Scala and H2. Do not mix directories from two builds.

~~~bash
export PY=/absolute/path/to/venv/bin/python
export JAVA=/absolute/path/to/jdk/bin/java
"$PY" -m pip install -r requirements.txt -r tlc/requirements.txt
export CHORUS_CP='/absolute/chorus/classes:/absolute/jars/scala-reflect-2.12.18.jar:/absolute/jars/*'
export TRIPS=/absolute/data/yellow_tripdata_2024-01.parquet
export OUT=/absolute/experiment/new-run
export JOBS=2
bash chorus/run.sh smoke
~~~

Use the [January 2024 yellow taxi file](https://d37ci6vzurychx.cloudfront.net/trip-data/yellow_tripdata_2024-01.parquet) in its original order. The row count must be 2,964,624. The supplied positions.json contains only row indices, bin assignments and design choices. The driver reads the columns from the parquet file and recomputes each center. Changing the file or its order changes the design. No private database, account credentials or live service is needed.

The smoke test compiles the drivers and kernels, executes both arms on small fixtures and checks report dimensions, masks and scores. It prints a pass message and produces no estimates for publication. Each mode creates a new table9-MODE directory under OUT and refuses to overwrite an existing one. Retain space for the full report stream, especially for multirow. Run only the modes needed.

## Measurements

~~~bash
bash chorus/run.sh tlc
bash chorus/run.sh employee
bash chorus/run.sh multirow
~~~

- **Trips, Table 9(a).** See [the two fixed designs and outputs](../tlc/README.md#generated-files). Use table9-tlc/summary for the event counts and the independent five-call evaluations. The pair study uses 8,192 releases on each side for the requested scale and 4,096 on each side for the control. Each power arm uses 4,096 fresh five-call trials.
- **Employees, Table 9(a).** EqualRows and public-domain.yaml implement the fixed-domain study. Read table9-employee/employee_pair.csv for the event test and employee_five.csv for the paired scores on one or 128 departments. Both arms test a claim of one. The control requests half that value.
- **Employee blocks, Table 9(b).** GroupedRows and wide.yaml use 864 positions per department. For each of one and four departments, vary one, four or sixteen positions per department. The table size stays fixed. Each arm uses 32 shards of 128 trials up to 512 divided by the department count in calls. Check table9-multirow/multirow.csv for observed crossings and interval limits. A missing crossing is censored. The score kernel checks Nested against the independent implementation. Run the [model checks](../REPRODUCE.md#table-9b) separately for theoretical limits. They do not execute H2.

The masks are reproducible. H2 draws fresh noise, so hit counts, bounds and observed crossings may differ. The scripts target the main Table 9 designs. Additional sampling studies and historical latency measurements are distinct experiments. See [scope](../README.md#scope).
