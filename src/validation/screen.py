"""Fit private channels on separate fitting and likelihood bins for A.4.

The screen stage passes proposed scales and cuts to directed.py for verification.
"""

from collections import Counter, defaultdict
from decimal import Decimal as D, getcontext
from math import comb, exp, tanh, sinh, expm1, log, prod, ceil
from itertools import product
from pathlib import Path
import json, sys
import numpy as np

getcontext().prec = 70
J = 1536
coordinate = np.arange(-J, J + 1, dtype=np.int64)
step = 128
E = np.exp(-coordinate / step)
unit = 1 << 31
CS = [0, 1, 2, 3, 4, 5, 6, 8, 10, 12, 15, 18, 22, 27, 32, 40, 50, 60]
kl = 0.8 * log(16) - 0.2 * log(19 / 4)


def inputs(g):
    l, r, rows = g["L"], g["R"], g["rows"]
    classes = Counter(map(tuple, rows))
    limits = list(classes.values())
    initial = (l - sum(w for w, b in rows), r - sum(b for w, b in rows))
    edge = [l * b + w * (r - b) for w, b in classes]
    z = {}
    for x in product(*(range(v + 1) for v in limits)):
        c = (initial[0] + sum(j * w for j, (w, b) in zip(x, classes))) * (
            initial[1] + sum(j * b for j, (w, b) in zip(x, classes))
        )
        mult = prod(comb(a, b) for a, b in zip(limits, x))
        z[x] = (c, mult)
    return z, edge


def fit(z, edge, A):
    offsets = {}
    sums = defaultdict(lambda: [0, 0])
    for x, (y, n) in z.items():
        rest = tuple(j for j, d in zip(x, edge) if d <= A)
        shift = A * sum(j for j, d in zip(x, edge) if d > A)
        offsets[x] = (rest, shift)
        sums[rest][0] += n * (y - shift)
        sums[rest][1] += n
    centers = {}
    freq = Counter()
    for x, (u, v) in offsets.items():
        a, n = sums[u]
        centers[x] = v + (2 * a + n) // (2 * n)
        c, m = z[x]
        freq[abs(c - centers[x])] += m
        for j, v in enumerate(x):
            if v:
                previous = x[:j] + (v - 1,) + x[j + 1 :]
                assert 0 <= centers[x] - centers[previous] <= A
    return freq


def choose(g, A):
    z, edge = inputs(g)
    C = 1 / sinh(1 / (2 * A))

    def model(pct):
        Ap = (A * (100 + pct) + 50) // 100
        freq = fit(z, edge, Ap)
        avg = sum(m * (j + C * expm1(-j / (2 * A))) for j, m in freq.items()) / sum(freq.values())
        kl = log(tanh(0.25 / A) / tanh(0.25 / Ap)) + C * (0.5 / Ap - 0.5 / A) + avg / (2 * Ap)
        return (kl, 2 * Ap, freq)

    m = list(map(model, CS))
    return m[0], min(m, key=lambda q: q[0])


def floor_log(s, t):
    def ds(s):
        a = (-D(1) / s).exp()
        return (1 - a) / (1 + a)

    return int((ds(s) / ds(t)).ln() * step * s * t)


def upper_tail_decreasing(lo, hi, s, mu=0):
    # P(lo<=X<=hi) for the integer Laplace at mu. Ignore invalid bins.
    def F(x):
        dx = np.asarray(x, dtype=np.longdouble) - mu
        tail = np.exp(-np.where(dx < 0, -dx, dx + 1) / s) / (1 + np.exp(-np.longdouble(1) / s))
        return np.where(dx < 0, tail, 1 - tail)

    return F(hi) - F(lo - 1)


def distribution(s, t, freq):
    # The paired masses in a bin can be added before splitting.
    j = coordinate
    f = np.zeros(len(j), dtype=np.longdouble)
    q = np.zeros_like(f)
    offset = floor_log(s, t) if s != t else 0
    for n, m in freq.items():
        if s == t:
            h = (step * n - j * s) // (2 * step)
            for U, mu in [(f, 0), (q, n)]:
                dx = (h - mu).astype(np.longdouble)
                t0 = np.exp(-np.where(dx < 0, -dx, dx + 1) / s) / (
                    1 + np.exp(-np.longdouble(1) / s)
                )
                U += m * np.where(
                    j * s <= -step * n,
                    1,
                    np.where(j * s > step * n, 0, np.where(dx < 0, t0, 1 - t0)),
                )
        else:
            # Python integers for large products (Retail).
            a = offset + step * n * s
            if a + J * s * t > 2**63 - 1:
                L = np.array([a - int(x) * s * t for x in j], dtype=object)
            else:
                L = a - j * (s * t)
            lo = -(L // (step * (t - s)))
            hi = np.where(
                L < step * n * (s + t),
                L // (step * (s + t)),
                (L - 2 * step * n * s) // (step * (t - s)),
            )
            for U, r, mu in [(f, s, 0), (q, t, n)]:
                U += m * np.where(L < 0, 0, upper_tail_decreasing(lo, hi, r, mu))
    f = -np.diff(f) / sum(freq.values())
    q = -np.diff(q) / sum(freq.values())
    d = np.exp(-np.longdouble(1) / step)
    x = (q * np.exp(j[:-1].astype(np.longdouble) / step) - d * f) / (1 - d)
    assert x.min() > -1e-7 and (f - x).min() > -1e-7
    m = np.zeros(len(j), dtype=np.longdouble)
    x = np.clip(x, 0, np.maximum(f, 0))
    m[:-1] += x
    m[1:] += np.maximum(f - x, 0)
    assert m.sum() <= 1 + 1e-9
    return np.floor(m * unit).astype(np.int64)


def multiply(a, b):
    # mass product <= 2^62. No overflow can occur.
    assert a.min() >= 0 and a.sum() <= unit and b.min() >= 0 and b.sum() <= unit
    return np.convolve(a, b)[J : 3 * J + 1] >> 31


def assess(one):
    u = one
    upper = []
    cuts = []
    for b in range(1, 33):
        if b > 1:
            u = multiply(u, one)
        p = u / unit
        left = np.cumsum(p)
        right = np.cumsum((p * E)[::-1])[::-1] - p * E
        values = 1 - left + (0.05 - right) / E
        upper.append(float(values.min()))
        cuts.append(int(np.argmin(values) - J))
    excluded = max([i + 1 for i, q in enumerate(upper) if q < 0.8], default=0)
    return excluded, upper, cuts


def check(tag, plan, DIST=distribution):
    s = plan["A"] * 2
    allfits = [choose(g, plan["A"]) for g in plan["groups"]]
    original, new = zip(*allfits)
    k = sum(v[0] for v in original)
    q = sum(sum(d * d * m for d, m in f.items()) / sum(f.values()) for _, _, f in original) / (
        2 * s * s
    )
    budgets = (min(32, ceil(kl / q) - 1), min(32, ceil(kl / k) - 1))
    values = []
    for fits in (original, new):
        u = None
        for _, t, f in fits:
            p = DIST(s, t, f)
            u = p if u is None else multiply(u, p)
        values.append(assess(u))
    fixed, refit = values
    B, UB, cuts = refit
    print(
        tag,
        "Q K L R",
        *budgets,
        fixed[0],
        B,
        "cap32",
        round(100 * UB[-1], 8),
        "v32",
        cuts[-1],
        "scales",
        [t for _, t, f in new],
        flush=True,
    )
    return dict(
        Q=budgets[0],
        K=budgets[1],
        L=fixed[0],
        R=B,
        s=s,
        scales=[t for _, t, f in new],
        upper=UB,
        threshold128=cuts,
    )


def main(dist=distribution, output="ceilings.json"):
    plans = json.loads(Path(sys.argv[1] if len(sys.argv) > 1 else "catalogues.json").read_text())
    result = {tag: check(tag, p, dist) for tag, p in plans.items()}
    print("Q K L R totals", *(sum(v[k] for v in result.values()) for k in ["Q", "K", "L", "R"]))
    Path(output).write_text(json.dumps(result, indent=1))


if __name__ == "__main__":
    main()
