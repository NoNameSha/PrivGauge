import json, sys, os, numpy as np, pandas as pd
from scipy.special import kl_div
from pathlib import Path
from statistics_check import gain, rates
from itertools import combinations
from time import time

out = Path("stats")
out.mkdir(exist_ok=True)


def band(p, n, T):
    p = np.clip(p, 0, 1)
    l = np.zeros_like(p)
    r = p.copy()
    L = p.copy()
    R = l + 1

    def outside(v):
        return n * (kl_div(p, v) + kl_div(1 - p, 1 - v)) > np.log(2 * T / 0.05)

    for _ in range(60):
        x = 0.5 * (l + r)
        a = outside(x)
        l = np.where(a, x, l)
        r = np.where(a, r, x)
        y = 0.5 * (L + R)
        b = outside(y)
        L = np.where(b, L, y)
        R = np.where(b, y, R)
    return np.stack((p, l, R), axis=0)


def cross(p):
    pos = np.flatnonzero(p >= 0.80)
    return int(pos[0] + 1) if len(pos) else len(p) + 1


def bands(u, T):
    n, b = u.shape
    assert u.min() >= 0 and u.max() <= 1
    q = band(u.mean(axis=0), n, T)
    assert (q[0] >= q[1]).all() and (q[2] >= q[0]).all()
    for j in [0, b - 1]:
        assert np.max(abs(rates(u[:, j], T) - 100 * q[:, j])) < 1e-6
    return q


def readfit(k, a, acceptpartial=False):
    from choose95 import path, getname, required, models, horizons, true

    out = {}
    ch = np.load(path(k, a))
    h = horizons(k, a)
    t = np.full_like(ch, np.nan, dtype=float)
    sel = np.zeros_like(ch, dtype=bool)
    sel[:, h - 1] = True
    rowmask = np.zeros_like(ch, np.int16)
    for m in models:
        req = required(k, a, m)
        if not req.any():
            continue
        dest = getname(k, a, m)
        if not dest.exists():
            if acceptpartial:
                return None
            raise FileNotFoundError(dest)
        z = np.load(dest)
        idx = z["idx"]
        v = z["v"]
        assert np.array_equal(idx, np.flatnonzero(req))
        if m in ("10", "15", true(a)):
            out[m] = v.reshape(len(ch), len(h), 2)
        if len(m) <= 2:
            good = ch.ravel()[idx] == int(m)
            ii = idx[good]
            t.ravel()[ii] = v[good, 0]
            rowmask.ravel()[ii] += 1
    assert (rowmask == sel).all() and np.array_equal(np.isfinite(t), sel)
    p = out["10"][:, :, 1]
    q = out["15"][:, :, 1]
    rr = {
        "fixed": out["10"][:, :, 0],
        "split": np.minimum(1.0, p + q - p * q),
        "fit": t[:, h - 1],
        "known": out[true(a)][:, :, 0],
    }
    return h, rr


def fitted(strict):
    from choose95 import arms, keys, budget, horizons, path

    T = 4 * sum(len(horizons(k, a)) for k in keys for a in arms)
    P = 6 * len(keys) * len(arms) * 5
    print("families", T, P)
    assert T == 1344 and P == 540
    result = []
    points = []
    contrasts = []
    ests = []
    for k in keys:
        for a in arms:
            r = readfit(k, a, not strict)
            if r is None:
                print("pending", k, a)
                continue
            h, rr = r
            for method, u in rr.items():
                q = bands(u, T)
                if len(h) == 128:
                    cc = [cross(q[i]) for i in (0, 2, 1)]
                    result.append([k, a, method, *cc])
                points.extend([k, a, method, int(b), *q[:, j] * 100] for j, b in enumerate(h))
            ch = np.load(path(k, a))
            for b in budget:
                j = np.where(h == b)[0][0]
                s = ch[:, b - 1] * 0.1
                ests.append([k, a, b, s.mean(), s.std(), *np.quantile(s, [0.1, 0.5, 0.9])])
                for y, x in combinations(rr, 2):
                    dd = rr[x][:, j] - rr[y][:, j]
                    contrasts.append([k, a, b, x, y, *gain(dd, P)])
    if strict:
        assert len(points) == T and len(contrasts) == P
    df = pd.DataFrame(points, columns="key arm method B power lo hi".split())
    if len(df) == 0:
        return
    ranges = pd.DataFrame(result, columns="key arm method b80 lower upper".split())
    print(ranges.to_string(index=False))
    pair = pd.DataFrame(contrasts, columns="key arm B a b diff lo hi".split())
    fitdf = pd.DataFrame(ests, columns="key arm B mean sd p10 p50 p90".split())
    print(
        df.query("arm in ['1000','1500'] and B in [6,30,57,72,128]")
        .pivot(index=["key", "arm", "B"], columns="method", values="power")
        .round(3)
        .to_string()
    )
    print(df[df.arm.str.endswith("null")].groupby("method")[["power", "lo"]].max())
    print(
        pair.query(
            "key=='Retail_product' and a=='fit' and arm in ['1000','1500'] and B in [6,57,72]"
        )
        .round(3)
        .to_string(index=False)
    )
    tag = "fresh" if strict else "partial"
    for name, t in [("rates", df), ("cross", ranges), ("paired", pair), ("estimates", fitdf)]:
        t.to_csv(out / f"{tag}_{name}.csv", index=False)


if __name__ == "__main__":
    fitted("strict" in sys.argv)
