"""Summarize paired score differences and crossing intervals for B.3 and C.2."""

import csv, math
from pathlib import Path
import numpy as np
from scipy.special import logsumexp, kl_div
from scipy.optimize import brentq


def rates(x, count):
    m = x.mean(0)

    def solve(r):
        f = lambda p: (kl_div(r, p) + kl_div(1 - r, 1 - p)) * len(x) - math.log(2 * count / 0.05)
        return (0.0 if r == 0 else brentq(f, 0.0, r), 1.0 if r == 1 else brentq(f, r, 1.0))

    l, u = np.array([solve(p) for p in m]).T
    first = lambda v: next((i for i, p in enumerate(v, 1) if p >= 0.8), 33)
    return np.stack([m, l, u], axis=1), [first(m), first(u), first(l)]


def diff(x, count):
    h = np.array([0.1, 0.25, 0.5, 0.75, 0.95])[:, None]

    def lower(z):
        def f(t):
            return logsumexp(np.log1p(h * (z - t) / (1 + t)).sum(axis=1)) - math.log(
                5 * 2 * count / 0.05
            )

        return -1 if f(-1 + 1e-12) < 0 else brentq(f, -1 + 1e-12, 1)

    return x.mean(), lower(x), -lower(-x)


def pct(xs):
    return [round(100 * v, 6) for v in xs]


def run(depth=True):
    name = "depth" if depth else "design"
    if depth:
        tasks = [s.split()[:6] for s in open("tasks.txt")]
        assert len(tasks) == 32
        arms = ["Binary", "One", "Two", "Full"]
        focus = 3
    else:
        tasks = [[k, k, 6, 0.5, 16, g] for k, g in [("Beijing", 12), ("Retail", 7)]]
        arms = ["DualNested", "DualWN", "MixWN", "MixCountLP"]
        focus = 2
    a = open(name + "_curves.csv", "w")
    b = open(name + "_results.csv", "w")
    curves = csv.writer(a)
    results = csv.writer(b)
    cols = ["key", "quota_or_k", "eps", "G", "arm"]
    curves.writerow(cols + ["B", "power", "lo", "hi"])
    results.writerow(
        cols + ["B", "power", "lo", "hi", "cross", "lower", "upper", "gain", "gain_lo", "gain_hi"]
    )
    bag = {}
    for file, key, quota, eps, F, g in tasks:
        y = np.fromfile(str(file) + ".bin", dtype=np.float64).reshape(-1, 32, 4)
        assert len(y) == (2048 if depth else 4096) and np.all((y >= 0) & (y <= 1))
        i = int(F) - 1
        for j, arm in enumerate(arms):
            header = [key, quota, eps, g, arm]
            curve, cr = rates(y[:, :, j], len(tasks) * 4 * 32)
            for t, row in enumerate(curve):
                curves.writerow(header + [t + 1] + pct(row))
            gains = (
                pct(diff(y[:, i, focus] - y[:, i, j], 3 * len(tasks))) if j != focus else [""] * 3
            )
            results.writerow(header + [F] + pct(curve[i]) + cr + gains)
            bag.setdefault((eps, arm), []).append([*cr, *(gains or [])])
    a.close()
    b.close()
    if depth:
        with open("depth_aggregate.csv", "w") as dst:
            w = csv.writer(dst)
            w.writerow(
                [
                    "eps",
                    "arm",
                    "sum_first",
                    "sum_lo",
                    "sum_hi",
                    "min_gain",
                    "max_gain",
                    "min_lower",
                    "positive_lower",
                    "n_open_upper",
                ]
            )
            for (e, arm), v in bag.items():
                z = np.array([r[:3] for r in v])
                upper_open = int((z[:, 2] == 33).sum())
                bounds = [int(a.sum()) if a.max() <= 32 else "open" for a in z.T]
                stats = [""] * 4
                if arm != "Full":
                    u = np.array([r[3:] for r in v])
                    stats = [u[:, 0].min(), u[:, 0].max(), u[:, 1].min(), (u[:, 1] > 0).sum()]
                w.writerow([e, arm, *bounds, *stats, upper_open])


if __name__ == "__main__":
    run(True)
    if Path("Retail.bin").exists():
        run(False)
