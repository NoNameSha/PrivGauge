# Fixed-input comparisons and inversion cost

This directory prepares the 17 self-join and 11 other SQL plans in Table 2
and Appendix D.2. It also scores the fitted-scale comparison and measures
the self-join inversion costs in Appendix D.8. It does not select a plan
using the test reports. The [one-run comparison](../one-run/README.md)
uses a separate search over inputs.

## Fresh trials

Use a Linux CPU host with glibc, procfs, Bash, GNU coreutils and g++ with
C++17 and OpenMP. Run from the repository root. Put the data, environments,
compiled libraries and outputs on a writable experiment volume outside the
source tree. Keep both Python environments isolated. In particular, do not
add the SmartNoise environment to the OpenDP import path.

Prepare the public inputs as follows.

1. Follow the [catalogue guide](../nonjoin-catalogues/README.md) for
   Online Retail and Clickstream. The three JSON files under
   CATALOGUES contain group assignments, line identifiers and values.
2. For the self-join panel, also place the UCI Beijing Multi-Site Air
   Quality archive in DATA as 501.zip. Check the three UCI digests in
   src/sources.sha256. Include the Chicago payments snapshot with the
   original vendor, date and amount columns. The preparation script
   accepts payments_original.csv (116,144 rows) or the checked chicago.csv
   extract (116,156 rows). Record the snapshot used. A later export can
   change the plan. The Chicago catalogues are required for the full
   17-plan comparison.
3. Create clean directories. Set WORK, DATA and CATALOGUES to absolute
   paths. The existing root prepare stage creates both catalog.json and
   catalogues.json in CATS.

~~~bash
export WORK=/absolute/path/to/experiment
export DATA=/absolute/path/to/source-data
export CATALOGUES=/absolute/path/to/public/catalogues
mkdir -p "$WORK"
python3.11 -m venv "$WORK/native"
python3.11 -m venv "$WORK/smart"
export PY="$WORK/native/bin/python" SMART_PY="$WORK/smart/bin/python"
"$PY" -m pip install -r requirements.txt "opendp[polars]==0.16.0" polars==1.36.1
"$SMART_PY" -m pip install smartnoise-sql==1.0.10 opendp==0.14.2
export CATS="$WORK/catalogues/input" FIXED="$WORK/fixed"
OUT="$WORK/catalogues" bash run.sh prepare
bash fixed-plans/run.sh build
bash fixed-plans/run.sh public
bash fixed-plans/run.sh smart
bash fixed-plans/run.sh joins
~~~

The public stage draws OpenDP counts and distinct counts and trains the
sum predictor on independent draws. The two OpenDP HAVING plans censor
the count reports below 16. Their likelihood includes the probability of
suppression. The smart stage uses SQLite and SmartNoise SQL for distinct
counts and HAVING. The joins stage tabulates the answers and adds integer
Laplace noise using OpenDP. The scripts retain masks, outputs and plan
digests on the experiment volume. OpenDP and SmartNoise use fresh noise.
Expect agreement within sampling error.

To check the scoring interfaces, run a small prefix at the claim. Each
named plan still builds its full score grid at that claim.

~~~bash
bash fixed-plans/run.sh smoke Retail_product retail_many retail_repeat_paired retail_sn_having
~~~

The following stages use the same FIXED directory. The inversion stage
can take hours for heterogeneous inputs. Each worker owns one plan. Start
with one worker and check disk space before increasing JOBS. Completed
per-level outputs are reused on restart. Use an empty FIXED directory for a
new draw or any change in the procedure. Do not mix levels from two draws.

~~~bash
JOBS=2 bash fixed-plans/run.sh invert
bash fixed-plans/run.sh report
bash fixed-plans/run.sh rates
JOBS=2 bash fixed-plans/run.sh refit
bash fixed-plans/run.sh timing
~~~

## Checks and outputs

- **Bounds.** Read tables/fixed.csv at 1, 2, 4, 6, 8, 12 and 16 calls.
  For each plan, 1,024 trial blocks supply common report prefixes to all
  methods and all 55 claims. The grid runs from 0.02 through 1.10. Each
  endpoint integrates the running minimum of rejection probabilities under
  one common tie draw. The report checks the endpoint again by summing the
  mass at each possible value. The gain is PrivGauge minus Adaptive.
- **Shortfall and coverage.** The 17 self-join plans use the largest
  attainable increment divided by the generating scale. The seven OpenDP
  plans without joins use one. The four SmartNoise plans have no sharp
  reference in this comparison. Leave those loss and coverage entries
  blank. Positive reductions mean lower expected shortfall for PrivGauge.
  Read each per-plan column before taking equal-weight averages.
- **Power and control.** Read tables/prefixes.csv for the 11 fixed inputs
  without joins. Every integer prefix through 16 is scored at the claim
  0.5, using all available trials in each arm. The alternative is configured
  at one. The crossing interval uses the first upper-band crossing and
  the first lower-band crossing. An entry above 16 is right-censored.
  The simultaneous limits retain the original 22,656 one-sided comparisons.
  This fresh run uses its own scoring stream. The archived replay below
  checks the historical draw and its recorded rates.
- **Scale fitting.** The refit stage uses six reports to select a predictor
  on each trial before mask disclosure. See [scale fitting](../refit/README.md).
- **Timing.** Use an idle host. Each of 48 self-join plan and method pairs
  runs 21 traces at 2, 6 and 16 calls. The benchmark checks score vectors
  against the batch inversion at each grid point. Read tables/costs.csv
  for online medians, quartiles, setup and payload. Read tables/rss.csv
  for the six-call resident-memory difference in a fresh process.
  Compare the same plan, method and budget. The serialized score payload
  and the change in process memory measure different costs.

## Exact replay from retained trial files

For a historical audit, set ARCHIVE to the parent of selfjoin-epsilon,
nonjoin-epsilon and nonjoin-public.xmEHs2kE. With a fresh FIXED directory,
run build followed by archive. This path validates stored trials and timing
traces and writes its summaries in FIXED/replay. It does not generate reports
or time a new host. The additional diagnostic plans in Appendix D.1 are
included in this replay. The repository contains code and instructions
only. Without the archives, use the fresh-trial path above for the 28
primary fixed inputs. See [archive layout](../shortfall/README.md) and
[uncertainty calculations](../general-replay/README.md).
