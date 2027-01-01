"""Aggregate the timing histograms, CPU times, phase times and cold starts."""

from pathlib import Path as P
import csv, math, os, json, sys, collections
from statistics import median, mean
import numpy as np

here = P(__file__).resolve().parents[1]
os.chdir(here)


def quant(values, alpha):
    return float(np.quantile(np.asarray(values), alpha))


def interval(values):
    return [round(quant(values, i), 4) for i in (0.25, 0.75)]


def get_hist(s):
    acc = collections.Counter()
    for part in s.split("|"):
        where, num = map(int, part.split(":"))
        acc[where] += num
    return acc


def dist(rows):
    data = collections.Counter()
    for r in rows:
        data.update(get_hist(r["hist_100us"]))
    assert sum(data.values()) == sum(int(r["measured"]) for r in rows)
    return sorted(v * 0.1 for v in data.elements())


def summarize(rows, cold):
    D = dist(rows)
    n = len(D)
    assert all(
        r["dataset"] == rows[0]["dataset"]
        and r["groups"] == rows[0]["groups"]
        and r["path"] == rows[0]["path"]
        and r["n"] == rows[0]["n"]
        and r["sql_hash"] == rows[0]["sql_hash"]
        for r in rows
    )
    avg = lambda key: mean(float(r[key]) for r in rows)
    L = lambda key: [float(r[key]) for r in rows]
    ret = {
        "calls": n,
        "rounds": len(rows),
        "median_ms": median(D),
        "p95_ms": D[math.ceil(n * 0.95) - 1],
        "mean_ms": avg("mean_ms"),
        "serial_per_s": 1000 / avg("mean_ms"),
        "median_by_round": median(L("median_ms")),
        "round_min": min(L("median_ms")),
        "round_max": max(L("median_ms")),
        "round_iqr": interval(L("median_ms")),
        "initial_mean_pairs": avg("initial_join_rows"),
        "initial_pairs_range": [min(L("initial_join_rows")), max(L("initial_join_rows"))],
        "mean_update_ms": avg("update_mean_ms"),
        "mean_rewrite_ms": avg("rewrite_mean_ms"),
        "mean_prepare_ms": avg("prepare_mean_ms"),
        "mean_execute_ms": avg("query_mean_ms"),
        "mean_execute_pct": 100 * avg("query_mean_ms") / avg("mean_ms"),
        "thread_cpu_mean_ms": avg("cpu_mean_ms"),
        "mean_cpu_fraction": avg("cpu_mean_ms") / avg("mean_ms"),
        "first_vs_last_half": median(
            [float(r["half2_med_ms"]) / float(r["half1_med_ms"]) for r in rows]
        ),
        "median_table_setup_ms": median(L("load_ms")),
        "first_plan_ms": median(
            [float(r["init_rewrite_ms"]) + float(r["init_prepare_ms"]) for r in rows]
        ),
    }
    if cold:
        dt = [int(r["uptime_to_first_ms"]) for r in cold]
        ret["cold_jvms"] = len(dt)
        ret["cold_median_ms"] = median(dt)
        ret["cold_iqr"] = interval(dt)
    return {k: round(v, 6) if isinstance(v, float) else v for k, v in ret.items()}


def read(p):
    with open(p) as f:
        return list(csv.DictReader(f))


def view(file, coldfile, final=False):
    d = read(file)
    ck = read(coldfile) if coldfile and coldfile.is_file() else []
    if not d:
        return {}
    rounds = sorted(set(int(r["round"]) for r in d))
    groups = sorted(set(r["groups"] for r in d), key=int)
    if final:
        assert rounds == list(range(1, 11))
    print("rounds:", rounds, "arms:", len(d), "rows seen:", sorted(set(r["n"] for r in d)))
    out = {}
    for g in groups:
        part = [r for r in d if r["groups"] == g]
        assert len(part) == len(rounds) * 4
        assert len(set(r["sql_hash"] for r in part)) == 1
        for path in ["rewrite", "prepared"]:
            D = {}
            for ds in ["TLC", "Synthetic"]:
                lst = [r for r in part if r["dataset"] == ds and r["path"] == path]
                lst.sort(key=lambda r: int(r["round"]))
                assert [int(r["round"]) for r in lst] == rounds
                D[ds] = lst
                cl = [r for r in ck if r["groups"] == g and r["dataset"] == ds]
                if final and coldfile:
                    assert len(cl) == 10 and all(r["sql_hash"] == part[0]["sql_hash"] for r in cl)
                if not cl and final and coldfile:
                    raise ValueError()
                s = summarize(lst, cl)
                out[(g + "-" + path + "-" + ds)] = s
                print(
                    g,
                    path,
                    ds,
                    "n",
                    s["calls"],
                    "p50,p95,mean,qps",
                    *[round(s[k], 3) for k in ("median_ms", "p95_ms", "mean_ms", "serial_per_s")],
                    "cold",
                    s.get("cold_median_ms"),
                    "pairs",
                    round(s["initial_mean_pairs"]),
                    "query%",
                    round(s["mean_execute_pct"], 2)
                )
            t, s = D["TLC"], D["Synthetic"]
            ratios = [float(x["median_ms"]) / float(y["median_ms"]) for x, y in zip(t, s)]
            mratio = median(ratios)
            z = {
                "median_paired_ratio": mratio,
                "range_paired_ratio": [min(ratios), max(ratios)],
                "median_ratio": median(dist(t)) / median(dist(s)),
                "mean_ratio": mean(float(x["mean_ms"]) for x in t)
                / mean(float(y["mean_ms"]) for y in s),
                "cpu_ratio": mean(float(x["cpu_mean_ms"]) for x in t)
                / mean(float(y["cpu_mean_ms"]) for y in s),
                "pair_count_ratio": mean(float(x["initial_join_rows"]) for x in t)
                / mean(float(y["initial_join_rows"]) for y in s),
            }
            z["round_ratio_iqr"] = interval(ratios)
            out[g + "-" + path + "-ratios"] = z
            print(
                "ratios pooled median/mean/paired median/thread CPU",
                *(
                    round(z[k], 2)
                    for k in ("median_ratio", "mean_ratio", "median_paired_ratio", "cpu_ratio")
                )
            )
    return out


if __name__ == "__main__":
    root = P("summary")
    final = "--final" in sys.argv
    for f, cname, outname in [
        ("paired.csv", "startup.csv", "timing-summary"),
        ("sizes.csv", None, "size-summary"),
    ]:
        src = root / f
        if not src.exists() or src.stat().st_size == 0:
            continue
        data = view(src, (root / cname) if cname else None, final=final)
        if final:
            (root / (outname + ".json")).write_text(json.dumps(data, indent=2) + "\n")
