# TLC audits of Chorus

Section 6.7 and Appendix D.7 test the SQL generated for a request of ε = 1. H2 ran this SQL directly, outside the [Chorus accounting interface](../SOURCE_NOTES.md#chorus-and-wpinq).

The query counts, for each daily time bin, the pairs of trips in which one ends in the zone where the other starts.

```sql
SELECT a.time_bin, COUNT(*) FROM trips a JOIN trips b
ON a.dropoff_key = b.pickup_key GROUP BY a.time_bin
```

A key is `1000 * (bin + 1) + zone`, so trips join only within one of the 128 bins. Both tables hold 6,912 trips from January 2024. `sample` is a random sample with 90 usable bins. `structured` has 54 trips per bin that join like the employees of one department.

| File | Purpose |
|---|---|
| `design.json` (generated) | Trips of each table by row number in the source file, starting at 0. For each selected bin, it gives the varied trip (`high`), its replacement (`low`) and the exact wPINQ answer without and with the varied trip (`centers`) |
| `prepare.py` | Reads `chorus/positions.json`, rebuilds both tables, computes both answers per bin, writes `design.json` and draws the masks |
| `TlcRows.scala`, `schema.yaml` | Release the noisy counts for every mask through Chorus and H2 |
| `score.py` | Scores the reports and writes the [output files](#generated-files) |
| [`timing/`](timing/README.md) | Latency benchmark on taxi trips and synthetic employees |

Section 5.1 accepts a supplied two-state answer table for each bin because pickup and drop-off use different columns. The authors supplied the plans. One hidden bit chooses the original trip or its replacement, keeping the table size fixed. For the power comparison, use Algorithm 1, lines 9–12, with this plan fixed. The study evaluates execution and scoring without testing automated input selection.

## Run

Use the [Table 9 environment](../chorus/README.md#environment). From the repository root run `bash chorus/run.sh smoke` and then `bash chorus/run.sh tlc`. For another design, the preparation script accepts `--design` with a file in the same row-index format. It checks table lengths, slot identities and bins. Changing the positions creates a different experiment.

`study` requests ε = 1 and `control` requests ε = 0.5. The audit tests ε = 1 in both. The arguments of `TlcRows` are the table prefix, the mask file, the report file, ε, a limit on the calls (0 for all) and `prepared`, or `fresh` to rewrite the SQL on every call.

## Generated files

The scoring step writes three CSV files to `$OUT/table9-tlc/summary/` in the run directory. The `pair` study estimates a lower bound on privacy loss independently of PrivGauge scores. The power summaries use separate reports for `many` and `one`. The call columns below count releases across each study, while Table 9(a) gives the power per five-call audit. The repository excludes the CSV files.

| Task | Varied trips | Study calls | Control calls | Output |
|---|---|---:|---:|---|
| `pair` | One trip, both tables released equally often | 16,384 | 8,192 | `epsilon_test.csv` |
| `many` | One trip in every selected bin | 20,480 | 20,480 | `five_calls.csv`, `power_by_calls.csv` |
| `one` | One trip in one bin | 20,480 | 20,480 | `five_calls.csv`, `power_by_calls.csv` |

- `epsilon_test.csv` counts the reports at or above the higher answer on each side. `lower` is the lower confidence limit on the privacy loss and `exact` is its exact value.
- `five_calls.csv` gives the power of Nested and Abstention over 4,096 audits of five calls, in percent. `strict` is the power of Nested without randomization at the cutoff.
- `power_by_calls.csv` gives the power after one to five calls.

Simultaneous 95% intervals cover a family of 48 rates. The paired gains printed by `score.py` use a separate family of 24 comparisons. A fixed seed determines the masks. H2 draws fresh noise when executing the rewritten SQL, so counts and rates can vary across runs.
