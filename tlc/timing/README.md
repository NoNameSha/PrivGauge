# TLC latency benchmark

The paths below refer to the timing directory in this repository. This benchmark compares the latency of Chorus wPINQ on New York taxi trips and on synthetic employee tables of the same size. It supplements the timings in the paper. The query joins the drop-off zone of one trip to the pickup zone of another.

| File | Purpose |
| --- | --- |
| `src/tlc_sample.py` | Draws the trip sample for one round |
| `src/core.py` | Picks an idle CPU for a run and records it in `placement.txt` |
| `src/Timing.scala` | Turns the durations of one run into a row of the timing CSV |
| `analysis/report.py` | Aggregates warm calls, CPU time, phase times and cold starts |
| `analysis/read_summary.py` | Prints the three timing summaries |
| `analysis/display.py` | Writes the summary as a Markdown report |

The database driver is a separate program that calls `Timing.scala`. The commands below start from the repository root and use the environment of the [TLC audits](../README.md#run). The Scala version is 2.12.18.

## Draw a sample

```bash
"$PY" -B tlc/timing/src/tlc_sample.py "$DATA/trips.parquet" --round 1 --rows 6912
```

Use the January 2024 yellow taxi file in its published row order, because the samples are drawn by row number. The command prints the table size and the number of nonempty time bins. The function `initial_table` returns the pickup zone, drop-off zone and time bin of each sampled trip. It accepts rounds 1 to 10 and 864, 3,456 or 6,912 rows. Smaller tables take a prefix of the same draw with coarser time bins.

## Summarize the timings

Set `SUMMARY` to the directory with `paired.csv`, `startup.csv` and `sizes.csv`. The driver writes these files through `Timing.scala`. Each row also has its round and its initial number of matching pairs.

```bash
"$PY" -B tlc/timing/analysis/read_summary.py "$SUMMARY"
```

This prints the warm, cold and smaller-table summaries and leaves the CSV files unchanged. For the Markdown report, place the files in `tlc/timing/summary/`, with the run counts and host load in `verified.json`, and run both steps.

```bash
"$PY" -B tlc/timing/analysis/report.py --final
"$PY" -B tlc/timing/analysis/display.py --final
```

## Timing format

`Timing.scala` takes six durations per call in nanoseconds: elapsed time, thread CPU time, update, rewrite, prepare, and execution including reading the result. Durations in the CSV are in milliseconds. The histogram lists `bin:count` pairs in 0.1 ms bins, separated by vertical bars. The median and the 95th percentile come from the pooled histograms, and throughput is the reciprocal of the mean elapsed time.
