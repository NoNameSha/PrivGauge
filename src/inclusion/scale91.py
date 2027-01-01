"""Known-law scale diagnostic and matched lawful-release controls."""

from pathlib import Path
import sys, os, time, csv, json
import numpy as np
from decimal import Decimal as DC, getcontext

getcontext().prec = 66
from scipy.special import betainc
from scipy.stats import binom


def law(n, s):
    success = -np.expm1(-1.0 / s)
    zero = success / (2 - success)
    z = np.arange(min(n + 1, 70))
    a = binom.pmf(z, n, zero)
    assert abs(a.sum() - 1) < 5e-12

    # sum of n-z independent positive geometric variables.
    def prob(t):
        return np.dot(
            a, np.where(z == n, 1.0, betainc(np.maximum(n - z, 1), t - (n - z) + 1, success))
        )

    return prob


def precise(n, s, t):
    r = (-DC(1) / s).exp()
    # F(t) = 1 - P(X + Z < n), X~Bin(t,1-r), Z~Bin(n,(1-r)/(1+r)), independent.
    # Direct probability recursion at extended precision.
    x = (-(DC(int(t)) / s)).exp()
    z = (2 * r / (1 + r)) ** n
    rat = (1 - r) / r
    vec = [x]
    u = x
    for i in range(1, n):
        x = x * rat * (t - i + 1) / i
        u += x
        vec.append(u)
    result = z * vec[-1]
    for i in range(1, n):
        z = z * rat * (n - i + 1) / (2 * i)
        result += z * vec[n - i - 1]
    return 1 - result


def critical(n, s):
    f = law(n, s)
    l = 0
    h = n * s
    while h - l > 1:
        x = (l + h) // 2
        if f(x) >= 0.05:
            h = x
        else:
            l = x
    level = DC(1) / 20
    fl = precise(n, s, h - 1)
    fh = precise(n, s, h)
    while fl >= level:
        h -= 1
        fh = fl
        fl = precise(n, s, h - 1)
    while fh < level:
        h += 1
        fl = fh
        fh = precise(n, s, h)
    q = (level - fl) / (fh - fl)
    assert 0 <= q <= 1 and fl <= level <= fh
    return h, float(q), float(fl), float(fh)


def thresholds(g, s0, s1, B):
    rows = []
    for b in range(1, B + 1):
        n = g * b
        t, c, fl, fh = critical(n, s0)
        power = (1.0 - c) * float(precise(n, s1, t - 1)) + c * float(precise(n, s1, t))
        rows.append([b, n, t, c, fl, fh, power])
    return rows


for key in ["Click_date", "Beijing_station", "Retail_product"]:
    src = Path("draws") / key
    meta = json.loads((src / "meta.json").read_text())
    caps = np.array(meta["capacities"], np.int64)
    M = int(max(caps))
    G = len(caps)
    B = meta["B"]
    N = meta["N"]
    rows = thresholds(G, 4 * M - 2, 2 * M, B)
    assert all(0 <= z[-1] <= 1 for z in rows)
    print(key, rows[0], next(i[0] for i in rows if i[-1] >= 0.8), flush=True)
    dst = Path("scores") / key
    dst.mkdir(parents=True, exist_ok=True)
    with open(dst / "thresholds.csv", "w") as z:
        wr = csv.writer(z)
        wr.writerow("budget coordinates cutoff coin cdf_left cdf_right model_power".split())
        wr.writerows(rows)
    t = np.array([r[2] for r in rows], np.int64)
    coin = np.array([r[3] for r in rows])

    def load(name):
        return np.load(src / (name + ".npy"), mmap_mode="r")

    for arm in ("fault", "correct", "clip", "local", "pairclip"):
        v = load("correct" if "clip" in arm else arm)
        p = np.empty((N, B))
        de = np.empty((N, B), np.uint8)
        J = load("J")
        x = load("bit")
        for i in range(0, N, 256):
            sl = slice(i, i + 256)
            nz = v[sl].astype(np.int64)
            if "clip" in arm:
                if arm == "clip":
                    centers = (caps - 128 + J[sl]) ** 2
                else:
                    centers = np.broadcast_to(caps**2, nz.shape).copy()
                    centers[:, :, 0] = (caps[0] - 1 + x[sl][:, :, 0].astype(np.int64)) ** 2
                nz = np.clip(centers + nz, 0, caps**2) - centers
            S = np.cumsum(np.abs(nz).sum(axis=2), axis=1)
            de[sl] = S < t
            p[sl] = de[sl] + coin * (S == t)
        np.savez(dst / ("scale-" + arm + ".npz"), r=p, d=de)
        print(key, arm, np.round(p.mean(axis=0)[[0, 1, 2, 5, 15, 127]], 6), flush=True)
