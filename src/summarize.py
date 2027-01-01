"""Aggregate trial records for the selected experiment."""

import csv, json, sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import beta
from scipy.optimize import brentq
from scipy.special import kl_div, logsumexp


def interval(k, n, m):
    a = 0.05 / (2 * m)
    return (
        k / n,
        beta.ppf(a, k, n - k + 1) if k else 0.0,
        beta.isf(a, k + 1, n - k) if k < n else 1.0,
    )


def mean_kl(x, m):
    r = float(x.mean())

    def f(p):
        return len(x) * (kl_div(r, p) + kl_div(1 - r, 1 - p)) - np.log(2 * m / 0.05)

    return (r, brentq(f, 0.0, r) if r else 0.0, brentq(f, r, 1.0) if r < 1.0 else 1.0)


def paired(x, m):
    x = np.asarray(x, dtype=float)
    h = np.array([0.1, 0.25, 0.5, 0.75, 0.95])[:, None]

    def low(z):
        def f(t):
            return logsumexp(np.log1p(h * (z - t) / (1 + t)).sum(axis=1)) - np.log(5 * 2 * m / 0.05)

        return brentq(f, -1 + 1e-12, 1.0) if f(-1 + 1e-12) >= 0 else -1.0

    return (float(x.mean()), low(x), -low(-x))


def row(stem, v):
    return {stem + ext: 100 * x for ext, x in zip(["", "_lo", "_hi"], v)}


def pairs(p):
    a = pd.concat([pd.read_csv(x) for x in sorted(p.glob("pair-*.csv"))], ignore_index=True)
    assert (a.B == a.calls).all() and a.reject.isin([0, 1]).all()
    assert not a.duplicated(["task", "id", "B", "method", "control"]).any()
    cells = a.groupby(["task", "B", "control", "method"]).reject.agg(["size", "sum"]).reset_index()
    assert len(cells) == 252
    res = []
    for (task, b, m), g in a.groupby(["task", "B", "method"]):
        n = 1024 if b > 256 else 2048
        r = dict(task=task, B=b, method=m, trials=n)
        for arm, key in enumerate(["power", "size"]):
            z = g[g.control == arm].sort_values("id")
            assert np.array_equal(z.id, np.arange(n))
            k = int(z.reject.sum())
            r[key + "_count"] = k
            r.update(row(key, interval(k, n, len(cells))))
        if b == 256 and m != "PrivGauge":
            y = (
                a[(a.task == task) & (a.B == b) & (a.method == "PrivGauge") & (a.control == 0)]
                .sort_values("id")
                .reject.to_numpy()
            )
            x = g[g.control == 0].sort_values("id").reject.to_numpy()
            r.update(row("gain", paired(y - x, 30)))
        res.append(r)
    u = pd.DataFrame(res)
    t = pd.concat([pd.read_csv(x) for x in sorted(p.glob("warm-*.csv"))], ignore_index=True)
    assert len(t) == 12 * 36 and (t.groupby(["task", "method"]).size() == 12).all()
    tm = t.groupby(["task", "method"])[["setup_us", "online_ms"]].median().reset_index()
    tb = u[u.B == 256].merge(tm, how="left", on=["task", "method"])
    u.to_csv(p / "pairs-all.csv", index=False)
    tb.to_csv(p / "pairs-common.csv", index=False)
    print(
        "Fixed 256, power (%)\n",
        tb.pivot(index="task", columns="method", values="power").round(3).to_string(),
    )
    print(
        "Fixed 256, corrected (%)\n",
        tb.pivot(index="task", columns="method", values="size").round(3).to_string(),
    )
    print("Minimum simultaneous lower gain at B=256", tb.gain_lo.min())
    print("Largest simultaneous lower limit, corrected", u.size_lo.max())
    print(
        "Online ms\n",
        tb.pivot(index="task", columns="method", values="online_ms").round(3).to_string(),
    )
    print(
        "Fixed-budget extra horizons PrivGauge\n",
        u[u.method == "PrivGauge"][
            ["task", "B", "power", "power_lo", "power_hi", "size", "size_lo", "size_hi"]
        ]
        .round(2)
        .to_string(index=False),
    )
    print(
        "Weighted grid\n",
        u[u.task.str.endswith("sum")]
        .pivot(index=["task", "B"], columns="method", values="power")
        .round(3)
        .to_string(),
    )


def weighted(p):
    frozen = json.loads((p / "frozen.json").read_text())
    times = json.loads((p / "times-weighted.json").read_text())
    methods = ["Adaptive", "Nested", "WN"]
    rows = []
    for name, choice in frozen.items():
        plans = list(json.loads((p / (name + "-menu.json")).read_text()))
        expected = 4 if name == "Retail" else 3
        assert len(plans) == expected
        dat = {}
        cost = np.zeros((len(plans), 3))
        gridcost = []
        for j, key in enumerate(plans):
            prefix = p / (name + "-" + key)
            runs = []
            for stage, n in enumerate((512, 4096, 2048)):
                with np.load(str(prefix) + f".{stage}.npz") as f:
                    v = f["decisions"]
                    assert (
                        v.shape == (n, 3) and np.isfinite(v).all() and v.max() <= 1 and v.min() >= 0
                    )
                    runs.append(v)
            dat[key] = runs
            c = json.loads(Path(str(prefix) + ".0.json").read_text())
            for i, s in enumerate(c["methods"]):
                cost[j, i] = s["setup_s"] + s["score_s"] + c["generation"]
            g = json.loads(Path(str(prefix) + ".grid.json").read_text())
            gridcost.append(g["cpu_s"])
            cost[j, 2] += g["cpu_s"]
        assert [choice[k] for k in methods] == [
            plans[i] for i in np.argmax([v[0].mean(0) for v in dat.values()], axis=0)
        ]
        for tag in plans + ["chosen"]:
            wn = dat[choice["WN"] if tag == "chosen" else tag][1][:, 2]
            for i, label in enumerate(methods):
                pick = choice[label] if tag == "chosen" else tag
                pilot, pwr, ctrl = [q[:, i] for q in dat[pick]]
                r = dict(
                    dataset=name, allocation=tag, method=label, plan=pick, pilot=100 * pilot.mean()
                )
                r.update(row("power", mean_kl(pwr, 60)))
                r.update(row("size", mean_kl(ctrl, 60)))
                if i != 2:
                    r.update(row("gain", paired(wn - pwr, 26)))
                r["table_s"] = gridcost[plans.index(pick)] if i == 2 else 0.0
                if tag == "chosen":
                    r["all_tables_s"] = sum(gridcost) if i == 2 else 0.0
                    r["pilot_with_setup_s"] = float(cost[:, i].sum())
                    r["sql_noise_ms"], r["score_ms"], r["online_ms"] = np.median(
                        times[name][label], axis=0
                    )
                rows.append(r)
    t = pd.DataFrame(rows)
    t.to_csv(p / "weighted.csv", index=False)
    print(
        "16 calls by allocation\n",
        t.pivot(index=["dataset", "allocation"], columns="method", values="power")
        .round(3)
        .to_string(),
    )
    print(
        "Selected\n",
        t[t.allocation == "chosen"].drop(columns="allocation").round(4).to_string(index=False),
    )
    print("Control max", t["size"].max(), t.size_lo.max())


if __name__ == "__main__":
    if sys.argv[2] in ("all", "pair"):
        pairs(Path(sys.argv[1]))
    if sys.argv[2] in ("all", "weighted"):
        weighted(Path(sys.argv[1]))
