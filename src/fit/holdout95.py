import os

"""Confirm the two-scale rule on an independent Retail sample.

Each of six arms has 8,192 blocks of 96 calls. Four rules use the same
reports at level 0.05. The primary budgets are six calls at the nominal
scale and 57 and 72 calls at 1.5 times that scale. The other arms use
multipliers of 1.25 and 1.75 and the global and group-specific controls.
The rate family covers 6 x 4 x 96 cells. The paired family compares the
selected rule with three alternatives at 6, 30, 57, 72 and 96 calls.
"""
from choose95 import *
from stats95 import bands, cross
from statistics_check import gain
from pathlib import Path
import importlib.metadata as md
import pandas as pd
import json, hashlib
from scipy.special import logsumexp, gammaln

d = Path("holdout")
d.mkdir(exist_ok=True)
n = 8192
B = 96
key = "Retail_product"
seed = 9504191
c, s = public(key)
G = len(c)
shape = (n, B, G)
alm = ["1000", "1500", "1250", "1750", "globalnull", "groupnull"]
ll = ct.CDLL(str(Path("libpair95.so").resolve()))
f2 = ll.fit
f2.argtypes = [ct.c_int] * 3 + [ct.c_double] + [ct.c_void_p] * 3
f2.restype = None


def store(dest, a):
    with dest.with_suffix(".tmp").open("wb") as fp:
        np.save(fp, a)
    dest.with_suffix(".tmp").rename(dest)


def produce_holdout(a):
    import opendp.prelude as dp

    assert md.version("opendp") == "0.16.0"
    dp.enable_features("contrib")
    vals = np.empty(shape, np.int32)
    ss = scales(key, a)
    for si in sorted(set(ss)):
        idx = np.where(ss == si)[0]
        mech = dp.m.make_laplace(
            dp.vector_domain(dp.atom_domain(T="i64")), dp.l1_distance(T="i64"), scale=float(si)
        )
        for st in range(0, n, 64):
            v = np.asarray(mech([0] * (64 * B * len(idx))), dtype=np.int64)
            assert np.max(np.abs(v)) < 2**31
            vals[st : st + 64, :, idx] = v.reshape(64, B, -1)
    return vals


def data(a):
    x = np.load(d / "masks.npy", mmap_mode="r")
    z = np.load(d / (a + ".npy"), mmap_mode="r")
    return x, np.ascontiguousarray(c[np.arange(G), x] + z, np.float64)


def generate(a):
    target = d / (a + ".npy")
    est = d / (a + "_level.npy")
    if not target.exists():
        store(target, produce_holdout(a))
    if not est.exists():
        x, y = data(a)
        r = np.empty((n, B), np.uint8)
        f2(n, B, G, s, c.ctypes.data, y.ctypes.data, r.ctypes.data)
        assert r.min() >= 5 and r.max() <= 6
        j = np.arange(129)
        lp = gammaln(129) - gammaln(j + 1) - gammaln(129 - j) - 128 * np.log(2)
        ell = np.array(
            [
                np.log(np.tanh(0.5 / z)) + logsumexp(lp - abs(c - y[:6, ..., None]) / z, axis=-1)
                for z in [s, 1.5 * s]
            ]
        )
        assert np.array_equal(ell.sum(-1).cumsum(-1).argmax(0) + 5, r[:6])
        store(est, r)
    print(
        time.strftime("%T"),
        "reports",
        a,
        hashlib.sha256(target.read_bytes()).hexdigest(),
        flush=True,
    )


def one(spec):
    a, m = spec
    dest = d / (a + "_" + m + ".npy")
    if dest.exists():
        return
    start = time.monotonic()
    x, y = data(a)
    sc = np.ascontiguousarray(scales(key, m), np.float64)
    lib.reset_cache()
    out = np.full((n, B, 2), -1.0, float)
    req = np.ones((n, B), np.uint8)
    lib.score_grid(
        n,
        B,
        G,
        c.ctypes.data,
        sc.ctypes.data,
        y.ctypes.data,
        x.ctypes.data,
        req.ctypes.data,
        out.ctypes.data,
    )
    assert out.min() >= 0 and out.max() <= 1 and (out[:, :, 0] >= out[:, :, 1]).all()
    store(dest, out)
    lib.reset_cache()
    print(time.strftime("%T"), "decisions", a, m, round(time.monotonic() - start, 1), flush=True)


def summarise():
    rates = []
    crossings = []
    contrasts = []
    bench = [6, 30, 57, 72, 96]
    R = 6 * 4 * B
    T = 6 * 3 * len(bench)
    for a in alm:
        get = lambda m: np.load(d / (a + "_" + m + ".npy"))
        p = get("1000")
        q = get("1500")
        ref = get(a)
        sel = get("level")
        u = p[:, :, 1]
        v = q[:, :, 1]
        selected = np.where(sel == 5, p[:, :, 0], q[:, :, 0])
        methods = {
            "fixed": p[:, :, 0],
            "split": np.minimum(1, u + v - u * v),
            "known": ref[:, :, 0],
            "choose": selected,
        }
        for m, z in methods.items():
            qq = bands(z, R)
            crossings.append([a, m, *[cross(qq[j]) for j in (0, 2, 1)]])
            rates.extend([a, m, b + 1, *qq[:, b] * 100] for b in range(B))
            if m != "choose":
                for b in bench:
                    contrasts.append([a, b, m, *gain(selected[:, b - 1] - z[:, b - 1], T)])
    assert len(rates) == R and len(contrasts) == T
    tab = pd.DataFrame(rates, columns="arm method B power low high".split())
    cr = pd.DataFrame(crossings, columns="arm method b80 lo hi".split())
    ct = pd.DataFrame(contrasts, columns="arm B vs diff low high".split())
    print("cohorts, comparisons", n, R, T)
    print(cr.to_string(index=False))
    print(
        tab.query("B in [6,30,57,72,96]")
        .pivot(index=["arm", "B"], columns="method", values="power")
        .round(5)
        .to_string()
    )
    print(
        tab.query("method=='choose' and ((arm=='1000' and B==6) or (arm=='1500' and B in [57,72]))")
        .round(5)
        .to_string(index=False)
    )
    print(
        ct.query("(arm=='1000' and B==6) or (arm=='1500' and B in [57,72])")
        .round(5)
        .to_string(index=False)
    )
    print(
        tab.query("method=='choose' and arm in ['globalnull','groupnull']")
        .nlargest(3, "power")
        .to_string(index=False)
    )
    print(tab.query("arm in ['globalnull','groupnull']").groupby("method")[["power", "low"]].max())
    for file, data in [("rates", tab), ("cross", cr), ("paired", ct)]:
        data.to_csv(d / (file + ".csv"), index=False)
    print("Checked fresh confirmation", flush=True)


if __name__ == "__main__":
    p = d / "masks.npy"
    if not p.exists():
        store(p, np.random.default_rng(seed).binomial(128, 0.5, size=shape).astype(np.uint8))
    assert np.load(p).shape == shape
    print("plan 8192 x 96 x 25, six arms, mask seed", seed, time.strftime("%T"), flush=True)
    with mp.Pool(min(6, int(os.environ.get("JOBS", "1")))) as pool:
        list(pool.imap_unordered(generate, alm))
    jobs = [(a, m) for a in alm for m in dict.fromkeys(["1000", "1500", a])]
    with mp.Pool(min(8, int(os.environ.get("JOBS", "1")))) as pool:
        list(pool.imap_unordered(one, jobs, chunksize=1))
    summarise()
