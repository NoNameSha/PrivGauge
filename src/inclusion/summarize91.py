"""Invert simultaneous power bands over the fixed budget grid."""

from pathlib import Path
import numpy as np, pandas as pd, json
from scipy.special import kl_div
from common import rates

base = Path("scores")
methods = ["independent", "block128", "tuned", "one", "scale", "group", "weighted"]
names = dict(Retail_product="Retail", Beijing_station="Beijing", Click_date="Clickstream")
N = 8192
B = 128
T = 3 * B * 31
D = json.loads(Path("catalog.json").read_text())


def interval(p):
    p = np.clip(p, 0, 1)
    l = np.zeros_like(p)
    u = p.copy()
    v = p.copy()
    w = l + 1

    def diff(q):
        return N * (kl_div(p, q) + kl_div(1 - p, 1 - q)) - np.log(2 * T / 0.05)

    for i in range(62):
        x = 0.5 * (l + u)
        y = 0.5 * (v + w)
        test = diff(x) >= 0
        test2 = diff(y) >= 0
        l, u = np.where(test, x, l), np.where(test, u, x)
        v, w = np.where(test2, v, y), np.where(test2, y, w)
    return np.array([p, l, w])


def first(u):
    a = np.flatnonzero(u >= 0.8)
    return a[0] + 1 if len(a) else ">128"


data = []
summary = []
ceiling = []
for key, ds in names.items():
    g = D[key]["groups"]
    for method in methods:
        arms = ["fault", "correct", "clip", "local"] + (
            ["pairclip"] if method in ("group", "scale", "weighted") else []
        )
        table = {}
        for arm in arms:
            with np.load(base / key / (method + "-" + arm + ".npz")) as z:
                x = z["r"]
                d = z["d"]
            assert x.shape == d.shape == (N, B) and np.all(x >= 0) and np.all(x <= 1)
            p = x.mean(axis=0)
            u = d.mean(axis=0)
            val = interval(p)
            assert np.max(np.abs(val[:, 5] * 100 - rates(x[:, 5], T))) < 1e-6
            table[arm] = val
            for b in range(B):
                data.append([ds, method, arm, b + 1, N, *val[:, b] * 100, u[b] * 100])
        p, l, h = table["fault"]
        t = first(p)
        idx = t - 1 if isinstance(t, (int, np.integer)) else None
        q = table["correct"][0]
        a = table["local"][0]
        row = [
            ds,
            method,
            p[0] * 100,
            p[5] * 100,
            l[5] * 100,
            h[5] * 100,
            q[5] * 100,
            a[5] * 100,
            t,
            first(h),
            first(l),
            p[idx] * 100 if idx != None else None,
            q[idx] * 100 if idx != None else None,
            a[idx] * 100 if idx != None else None,
        ]
        summary.append(row)
    # Per-group bridge to a private service.
    rho = -np.log1p(-0.5 * np.exp(-32))
    ceiling.append([ds, g, 0.05 * np.exp(128 * g * rho), int(np.ceil(np.log(16) / (g * rho)))])
f = Path("release")
f.mkdir(exist_ok=True)
dd = pd.DataFrame(
    data,
    columns="dataset method arm calls trials mean_pct lower95_pct upper95_pct without_boundary_coin_pct".split(),
)
assert len(dd) == T
dd.to_csv(f / "curves.csv", index=False, float_format="%.9f")
s = pd.DataFrame(
    summary,
    columns="dataset method power1 power6 lo6 hi6 size6_global size6_local first80 first80_lower first80_upper power_at_first80 size_at_first80_global size_at_first80_local".split(),
)
s.to_csv(f / "summary.csv", index=False, float_format="%.8f")
print(s.round(2).to_string(index=False), flush=True)
pd.DataFrame(
    ceiling, columns=["dataset", "G", "upper_power_at_128", "necessary_calls_for_80"]
).to_csv(f / "endpoint_bound.csv", index=False)
print(
    "max size with standard model",
    dd.query('arm=="correct"').groupby("method").mean_pct.max().round(4),
)
print(
    "clipped 128 masks",
    dd.query('arm=="clip"').mean_pct.to_numpy().tolist()
    == dd.query('arm=="correct"').mean_pct.to_numpy().tolist(),
)
print(
    dd.query('arm=="pairclip" and calls in [1,6]')[["dataset", "method", "calls", "mean_pct"]]
    .round(3)
    .to_string(index=False)
)
print(
    "statistically significant excesses",
    dd.query('arm in ["correct","local","clip"] and lower95_pct > 5')
    .groupby(["method", "dataset", "arm"])
    .size(),
)
print("Family", T)
