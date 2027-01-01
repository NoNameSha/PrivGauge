import json
from pathlib import Path

import numpy as np
from exp import limit
from scipy.stats import t

from plans import H, N, names

f = json.loads(Path("locked.json").read_text())
ncomp = 2 * H * len(f["targets"]) * 2 * 2


def ci(f):
    return (limit(float(f), N, ncomp), limit(float(f), N, ncomp, True))


def cross(curve):
    return next((b + 1 for b, y in enumerate(curve) if y >= 0.8), H + 1)


def check(s):
    c = np.array([ci(y) for y in s])
    return (cross(s), cross(c[:, 1]), cross(c[:, 0]))


def pct(v):
    return "%.5f" % (100 * v)


def with_ci(v):
    return (pct(v), *[pct(q) for q in ci(v)])


data = {}
digests = set()
summary = {}
for k, p in f["targets"]:
    for arm in (1, 2):
        with np.load(f"held-{k}-{p}-{arm}.npz") as d:
            a = d["r"]
            c = d["curve"]
            assert (
                a.shape == (N, 2) and c.shape == (H, 2) and np.allclose(c[5], a.mean(0))
            )
            assert np.all((0 <= a) & (a <= 1)) and np.all((0 <= c) & (c <= 1))
            assert len(d["hashes"]) == 4
            for h in d["hashes"]:
                assert h not in digests
                digests.add(h)
            for j in range(2):
                data[k, p, arm, j] = (c[:, j], a[:, j])
    for j in [0, 1]:
        y = data[k, p, 1, j][0]
        z = data[k, p, 2, j][0]
        print(
            "row",
            k,
            k - p,
            names[j],
            "P6",
            with_ci(y[5]),
            "F6",
            with_ci(z[5]),
            "B80",
            check(y),
            "P1..6",
            list(map(pct, y[:6])),
            "P16",
            pct(y[-1]),
        )
        summary[f"{k}-{p}-{j}"] = dict(
            power=y.tolist(),
            control=z.tolist(),
            B80=check(y),
            p6CI=ci(y[5]),
            f6CI=ci(z[5]),
        )


def gap(a, b):
    k, p, i = a
    l, q, j = b
    x = data[k, p, 1, i][1]
    y = data[l, q, 1, j][1]
    gap = (x - y).mean()
    se = (
        (x - y).std(ddof=1) / np.sqrt(N)
        if (k, p) == (l, q)
        else np.sqrt((x.var(ddof=1) + y.var(ddof=1)) / N)
    )
    w = t.isf(0.05 / (2 * 5), N - 1) * se
    print("gain", a, b, pct(gap), "approx Bonferroni", pct(gap - w), pct(gap + w))


for key, row in f["choices"].items():
    for j, c in enumerate(row):
        k, p, B = c["k"], c["p"], c["B"]
        power = data[k, p, 1, j][0]
        print(
            key,
            names[j],
            "reservation",
            B,
            "P",
            with_ci(power[B - 1]),
            "F",
            with_ci(data[k, p, 2, j][0][B - 1]),
            "prev power",
            with_ci(power[B - 2]) if B > 1 else None,
        )
    gap(*[(m["k"], m["p"], j) for j, m in enumerate(row)])
gap((128, 0, 0), (128, 0, 1))
gap((128, 0, 0), (128, 64, 0))
gap((128, f["choices"]["fixed"][1]["p"], 1), (128, 0, 1))
st = json.loads(Path("repeats.json").read_text())
assert len(st) == 12
for j in range(2):
    print(
        "sensitivity",
        names[j],
        [(r[j]["k"] - r[j]["p"], r[j]["B"], r[j]["tied"]) for r in st],
    )
print(
    "reduction",
    [
        (
            a["k"],
            a["k"] - a["p"],
            b["k"],
            b["k"] - b["p"],
            100
            * (
                1.0
                - cross(data[a["k"], a["p"], 1, 0][0])
                / cross(data[b["k"], b["p"], 1, 1][0])
            ),
        )
        for a, b in f["choices"].values()
    ],
)
Path("summary.json").write_text(json.dumps(summary, indent=2))
print("verified", len(digests), "chunks")
