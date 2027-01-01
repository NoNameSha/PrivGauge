"""Write the timing report in Markdown from the aggregated summaries."""

from pathlib import Path as P
import json, csv, os, sys
import numpy as np
import pyarrow
import report, contextlib, io

folder = P(__file__).resolve().parents[1]
os.chdir(folder)
s = P("summary")


def fromfile(name):
    return json.loads((s / name).read_text())


def get_values(file):
    return list(csv.DictReader(open(s / file)))


def get_cpu():
    info = [
        z.partition(":")[2].strip() for z in open("/proc/cpuinfo") if z.startswith("model name")
    ]
    return info[0].replace("  ", " ").strip()


def fmt(x):
    return f"{x:,.1f}"


def strength(x):
    return f"{x:.2f}"


def percent(x):
    return f"{x:.1f}%"


def main(final):
    if final:
        outcome = fromfile("verified.json")
        a, b = fromfile("timing-summary.json"), fromfile("size-summary.json")
    else:
        with contextlib.redirect_stdout(io.StringIO()):
            a = report.view(s / "paired.csv", s / "startup.csv")
            b = report.view(s / "sizes.csv", None)
    modes = {"rewrite": "Fresh rewrite", "prepared": "Prepared"}
    shapes = [
        ("6,912 · 128 groups", a, "128"),
        ("6,912 · scalar", a, "1"),
        ("864 · 1 group", b, "1"),
        ("3,456 · 4 groups", b, "4"),
    ]
    mono = lambda d, g, m, ds: d["-".join((g, m, ds))]
    H = mono(a, "128", "rewrite", "TLC")
    I = mono(a, "128", "rewrite", "Synthetic")
    Q = mono(a, "128", "rewrite", "ratios")
    text = []

    def line(*ss):
        text.extend(ss)

    line("# Chorus wPINQ on NYC TLC and synthetic employee tables", "")
    if not final:
        line("Preview from the rounds completed so far.", "")
    line(
        "## Overall performance",
        "",
        f"At 6,912 rows and 128 groups, a full request had a median latency of **{H['median_ms']:,.2f} ms on TLC** and **{I['median_ms']:,.2f} ms on the employee data**. The ratio of the two pooled medians was {Q['median_ratio']:.2f}×. The median of the within-round ratios was {Q['median_paired_ratio']:.2f}×, with a range from {Q['range_paired_ratio'][0]:.2f}× to {Q['range_paired_ratio'][1]:.2f}×.",
        "",
    )
    line(
        f"On the starting tables, the ordinary equality join has {H['initial_mean_pairs']:,.0f} potential matching pairs on average for TLC, compared with {I['initial_mean_pairs']:,.0f} on the synthetic data. The two tables have the same length, but many trips share a zone whereas employee identifiers are unique, so the TLC join does more work.",
        "",
    )
    line(
        "## Warm requests",
        "",
        "The elapsed time includes the one-row update and its commit. The fresh path then parses the SQL, calls the Chorus wPINQ rewriter, prepares the statement in H2, executes it, consumes all rows and commits. The prepared path reuses the rewritten, prepared statement. Every call executes a fresh database query.",
        "",
    )
    line(
        "| Rows and output | Path | Input | Timed | p50 ms | p95 ms | Mean ms | Mean thread CPU ms | Calls/s |",
        "|---|---|---|---:|---:|---:|---:|---:|---:|",
    )
    for label, dd, g in shapes:
        for m, mode in modes.items():
            for ds in ["TLC", "Synthetic"]:
                p = mono(dd, g, m, ds)
                line(
                    "| "
                    + " | ".join(
                        [
                            label,
                            mode,
                            ds,
                            str(p["calls"]),
                            f"{p['median_ms']:,.2f}",
                            *[fmt(p[k]) for k in ("p95_ms", "mean_ms", "thread_cpu_mean_ms")],
                            strength(p["serial_per_s"]),
                        ]
                    )
                    + " |"
                )
    line(
        "",
        "Calls/s is the reciprocal of mean elapsed time for sequential calls on one stream. It excludes gaps between requests. Thread CPU time covers the request thread and excludes scheduling delays.",
        "",
    )
    line(
        "## Paired comparisons",
        "",
        "| Rows and output | Path | Initial matching pairs, TLC vs synthetic | Ratio of pooled medians | Median of round ratios | Round ratio range | Ratio of mean thread CPU times |",
        "|---|---|---|---:|---:|---:|---:|",
    )
    for label, dd, g in shapes:
        u = mono(dd, g, "rewrite", "TLC")
        v = mono(dd, g, "rewrite", "Synthetic")
        for m, mode in modes.items():
            z = mono(dd, g, m, "ratios")
            line(
                f"| {label} | {mode} | {u['initial_mean_pairs']:,.0f} vs {v['initial_mean_pairs']:,.0f} | {z['median_ratio']:.2f}× | {z['median_paired_ratio']:.2f}× | {z['range_paired_ratio'][0]:.2f}–{z['range_paired_ratio'][1]:.2f}× | {z['cpu_ratio']:.2f}× |"
            )
    line(
        "",
        "Each round pairs the two sources under one JVM and one logical CPU for a given size. The same physical update slot is used for both sources. Ratios divide TLC time by employee time. Matching pairs are computed on the starting tables before the first update.",
        "",
    )
    if final:
        line(
            "## Variation across the ten matched samples",
            "",
            "Each entry covers the 128-group path that rewrites the SQL on every request. Host load is the one-minute average when the paired run started. The variation across rounds combines differences between samples and in host load.",
            "",
        )
        line(
            "| Round | Starting load | TLC initial pairs | TLC p50 ms | Employee p50 ms | p50 ratio | TLC mean CPU ms | Employee mean CPU ms |",
            "|---:|---:|---:|---:|---:|---:|---:|---:|",
        )
        warm = get_values("paired.csv")
        for rec in outcome["rounds"]:
            r = rec["round"]
            m = {
                e["dataset"]: e
                for e in warm
                if e["path"] == "rewrite" and e["groups"] == "128" and int(e["round"]) == r
            }
            q, w = m["TLC"], m["Synthetic"]
            u, v = float(q["median_ms"]), float(w["median_ms"])
            line(
                f"| {r} | {rec['host_load1']:.1f} | {int(q['initial_join_rows']):,} | {u:,.1f} | {v:,.1f} | {u/v:.2f}× | {float(q['cpu_mean_ms']):,.1f} | {float(w['cpu_mean_ms']):,.1f} |"
            )
        line("")
    line(
        "## Time by phase",
        "",
        "| Rows and output | Input | Update ms | Rewrite ms | Prepare ms | Execute and read ms | Execute share |",
        "|---|---|---:|---:|---:|---:|---:|",
    )
    for label, dd, g in shapes:
        for ds in ("TLC", "Synthetic"):
            p = mono(dd, g, "rewrite", ds)
            line(
                "| "
                + " | ".join(
                    [
                        label,
                        ds,
                        *[
                            fmt(p[k])
                            for k in (
                                "mean_update_ms",
                                "mean_rewrite_ms",
                                "mean_prepare_ms",
                                "mean_execute_ms",
                            )
                        ],
                        percent(p["mean_execute_pct"]),
                    ]
                )
                + " |"
            )
    line(
        "",
        "The entries are means on the fresh path. The final component includes closing the statement and committing. The share divides the mean final component by mean total time.",
        "",
    )
    line(
        "## Cold first report",
        "",
        "| Rows and output | Input | Fresh JVMs | Median s | Interquartile range in s |",
        "|---|---|---:|---:|---:|",
    )
    for label, dd, g in shapes[:2]:
        for ds in ("TLC", "Synthetic"):
            p = mono(dd, g, "rewrite", ds)
            line(
                f"| {label} | {ds} | {p['cold_jvms']} | {p['cold_median_ms']/1000:.3f} | {p['cold_iqr'][0]/1000:.3f}–{p['cold_iqr'][1]/1000:.3f} |"
            )
    line(
        "",
        "Each trial uses a new JVM. The JVM uptime is read after the first full result has been consumed and the table size checked. These trials include loading the prepared input text, building in-memory tables and indexes, rewriting and preparing the SQL, changing one row, and executing a single request. The timer excludes job scheduling and sampling from the Parquet file.",
        "",
    )
    line("## Data and measurement protocol", "")
    line(
        "* The source is the January 2024 NYC TLC Yellow Taxi Parquet file with 2,964,624 records. Each round draws 6,912 initial trips and 88 additional trips without replacement from the full file. Ten separately seeded rounds may overlap. The two smaller tables use the first 864 or 3,456 observations from each random draw. The draws do not depend on query answers."
    )
    line(
        "* The employee input uses the two neighboring synthetic tables with 128 departments. The two smaller tables combine their blocks to obtain 864 rows per department. The updated slot alternates between the two employee records. Each trip update uses a new trip in the same slot. The total number of replacements is one per call for all group counts."
    )
    line(
        "* The query joins the drop-off zone of one trip to the pickup zone of another in the same table and counts self matches. The corresponding employee keys are manager and employee identifiers. The common schema uses a separate slot key and identical indexes on the source, destination and grouping columns. All cases use the same wPINQ setting with epsilon 1. The SQL after rewriting is identical across the two inputs for each output shape."
    )
    line(
        "* Grouped TLC queries use equal-duration bins of pickup time within a day. The grouped employee query uses departments. The number of output rows is fixed by a public list. The 6,912-row scalar query has no grouping. The 864-row query has one explicit group. The smaller runs change both the table size and the group count."
    )
    line(
        "* In round 2 of the 864-row case, two consecutive replacement trips have identical fields. We swap the order of two timed replacements so that every update changes the table. The set of replacements stays the same."
    )
    line(
        "* Each JVM shuffles the request order within every cycle. The first 24 calls per input, shape and path warm up the runtime, followed by 64 timed calls. Each reported warm distribution pools 640 calls. The timer excludes the post-call size check, initial data loading, network, and downstream audit scoring. Medians and nearest-rank p95 values come from pooled 0.1 ms bins. The two middle bins are averaged for the median. Means and round ratios use the original nanosecond timings."
    )
    line(
        "* Every call consumes its full output. Both tables run through the same harness, so their times are directly comparable.",
        "",
    )
    line(
        "## Environment",
        "",
        f"Chorus at commit 35b9c06a9d0bf00d0b1eef1231f0b5ea0b237f1c runs with H2 2.3.232 in memory, JDK 21.0.8 and Scala 2.12.18. The host CPU is {get_cpu()}. Each JVM is pinned to one logical CPU with serial GC and a 1–2 GiB heap. Up to three independent main samples ran concurrently. The startup and size checks used separate worker processes. Python {sys.version.split()[0]}, NumPy {np.__version__} and PyArrow {pyarrow.__version__} prepared the inputs.",
        "",
    )
    if final:
        low, high = map(lambda f: f(c["host_load1"] for c in outcome["rounds"]), [min, max])
        line(
            f"The one-minute host load at the start of the main rounds ranged from {low:.1f} to {high:.1f}. The server also ran other jobs, and absolute times depend on the host.",
            "",
        )
        line(
            f"The benchmark has {outcome['timed']:,} timed requests, {outcome['warmup']:,} warm-ups and {outcome['cold']} cold starts. Each run checks the sampled rows, the single changed slot, the table length, the SQL hash, the report shape and the timing histogram.",
            "",
        )
        line(
            "The timings are in paired.csv, startup.csv and sizes.csv in this folder, their aggregates in timing-summary.json and size-summary.json, and the run counts and host load in verified.json."
        )
        out = s / "RESULTS.md"
        out.write_text("\n".join(text) + "\n")
    print(text[4 if final else 6])
    print("Table rows", sum(l.startswith("| ") for l in text))
    if final:
        print("report created", out.resolve())


if __name__ == "__main__":
    main("--final" in sys.argv)
