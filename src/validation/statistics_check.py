"""Check trial counts and statistical summaries for Table 3 and C.3."""

from pathlib import Path
from math import exp, log, sqrt
import argparse, json
import numpy as np
import pandas as pd
from scipy.special import expit, logsumexp, kl_div
from scipy.optimize import brentq
from scipy.stats import beta, binom


def rates(x, m):
    v = x.mean()

    def level(u):
        return len(x) * (kl_div(v, u) + kl_div(1 - v, 1 - u)) - log(2 * m / 0.05)

    return np.array((v, brentq(level, 0, v) if v else 0, brentq(level, v, 1) if v < 1 else 1)) * 100


def gain(x, m):
    def end(z):
        h = np.array([0.1, 0.25, 0.5, 0.75, 0.95])[:, None]

        def evidence(u):
            terms = np.log(1 + h * (z[None, :] - u) / (1 + u)).sum(axis=1)
            return logsumexp(terms) - log(5) - log(2 * m / 0.05)

        return brentq(evidence, -1 + 1e-10, 1) if evidence(-1 + 1e-10) > 0 else -1

    return np.array([x.mean(), end(x), -end(-x)]) * 100


def cp(x, m):
    n = len(x)
    k = x.sum()
    delta = 0.025 / m
    return (
        np.array(
            (
                k / n,
                beta.ppf(delta, k, n - k + 1) if k else 0.0,
                beta.isf(delta, k + 1, n - k) if k < n else 1.0,
            )
        )
        * 100
    )


def predict(n, h, p):
    u = np.arange(n + 1)
    k = binom.isf(0.05, u, expit(0.5))
    assert (binom.sf(k, u, expit(0.5)) <= 0.05 + 1e-12).all()
    return float(binom.pmf(u, n, h) @ binom.sf(k, u, p)) * 100


def pairs(folder):
    t = pd.concat([pd.read_csv(f) for f in folder.glob("pair-*.csv")], ignore_index=True)
    assert (t.B == t.calls).all() and t.reject.isin((0, 1)).all()
    n = t.groupby(["task", "B", "control", "method"]).ngroups
    print("raw task/arm/id/budget/method records", len(t), "rate cells", n)
    assert n == 252
    pivot = t.pivot(index=["task", "B", "control", "id"], columns="method", values="reject")
    assert not pivot.isna().any().any()
    print("rejections by arm at 256")
    print(pivot.xs(256, level="B").groupby(["task", "control"]).sum().to_string())
    src = pd.read_csv(folder / "pairs-all.csv").set_index(["task", "B", "method"])
    lows = []
    cl = []
    highest = 0
    for (task, B, ctrl), block in pivot.groupby(level=["task", "B", "control"]):
        for method in block:
            a = block[method].to_numpy()
            stat = cp(a, 252)
            row = src.loc[task, B, method]
            key = "size" if ctrl else "power"
            ref = row[[key, key + "_lo", key + "_hi"]].to_numpy()
            assert np.allclose(stat, ref, atol=1e-8, rtol=0)
            if ctrl:
                cl.append(stat[1])
                highest = max(highest, stat[0])
            if B == 256 and method != "PrivGauge" and not ctrl:
                g = gain(block.PrivGauge.to_numpy() - a, 30)
                assert np.allclose(
                    g, row[["gain", "gain_lo", "gain_hi"]].to_numpy(), atol=1e-8, rtol=0
                )
                lows.append(g[1])
                if method == "MAP":
                    print("gain over Midpoint", task, g)
    print(
        "gain family",
        len(lows),
        "smallest lower bound",
        min(lows),
        "largest control/lower",
        highest,
        max(cl),
    )
    times = pd.concat([pd.read_csv(f) for f in folder.glob("warm-*.csv")])
    assert (times.groupby(["task", "method"]).size() == 12).all()
    tm = times[times.method == "PrivGauge"].groupby("task").online_ms.median()
    print("warm PrivGauge ms", tm.to_dict())
    for task, g in src.reset_index().query("method=='PrivGauge'").groupby("task"):
        dat, op = task.split("-")
        cat = json.loads((folder / (dat + ".json")).read_text())
        A = cat["square"][0][1] if op == "count" else cat["A"]
        d = 2 * A - 1 if op == "count" else cat["delta"]
        s = 2 * A
        r = d / s
        h = (1 + exp(-r)) / (1 + exp(-1 / s))
        mid = 1 - (exp(-(d // 2 + 1) / s) + exp(-((d + 1) // 2) / s)) / (2 * (1 + exp(-1 / s)))
        p = predict(256, h, expit(r))
        row = g[g.B == 256].iloc[0]
        print(
            task,
            "d",
            d,
            "s",
            s,
            "d/s",
            r,
            "keep",
            h,
            "hit",
            expit(r),
            "model",
            p,
            predict(256, 1, mid),
            "observed",
            row.power,
            "first",
            g[g.power >= 80].B.min(),
            g[g.power_lo >= 80].B.min(),
        )
        if not row.power_lo <= p <= row.power_hi:
            print("Model prediction outside the empirical interval on this fresh run", task)
    print("histogram error term", 6 * (1 + exp(0.5)) * sqrt(log(4 / 0.025) / (2 * 128)))


def price(folder):
    q = np.fromfile(folder / "fault.bin", dtype=np.float64).reshape(8192, 128)
    c = np.fromfile(folder / "control.bin", dtype=np.float64).reshape(2048, 128)
    assert ((q >= 0) & (q <= 1)).all() and ((c >= 0) & (c <= 1)).all()
    ref = pd.read_csv(folder / "price_results.csv")
    assert len(ref) == 128
    out = []
    for j in range(128):
        pow = rates(q[:, j], 383)
        ctrl = rates(c[:, j], 383)
        g = gain(q[:, 0] - q[:, j], 383) if j else np.zeros(3)
        row = np.concatenate((pow, ctrl, g))
        assert np.allclose(row, ref.iloc[j, 1:].to_numpy(float), rtol=0, atol=5.1e-7)
        out.append(row)
        if j in [0, 1, 63, 64, 126, 127]:
            print(ref.score[j], row)
    out = np.array(out)
    print("highest simultaneous control lower", out[:, 4].max(), "min gain lower", out[1:, 7].min())
    assert len(out) == 128


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--pairs", type=Path)
    ap.add_argument("--prices", type=Path)
    opt = ap.parse_args()
    if not (opt.pairs or opt.prices):
        ap.error("supply --pairs or --prices")
    if opt.pairs:
        pairs(opt.pairs)
    if opt.prices:
        price(opt.prices)
