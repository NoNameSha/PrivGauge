import os

"""Balanced product queries. Same default Nested accuracy at every (epsilon,k)."""
from compute93 import *
from math import ceil
import multiprocessing as mp

opts = [0.125, 0.25, 0.5, 1.0]
ks = [1, 4, 16, 64, 128]
ng = 4096
gg = 4
M = 8192


def dim(k, e):
    return 64 + ceil(18 / (k * e * e))


def grid_path(k, e):
    return Path("grid") / ("e" + str(e) + "-k" + str(k) + ".npz")


def task(job):
    k, e = job
    t = time.monotonic()
    dst = grid_path(k, e)
    if dst.exists():
        return
    b = dim(k, e)
    s = M / e
    seed = 9330000 + opts.index(e) * 1000 + k
    g = np.random.default_rng(seed)
    centers = np.tile((M - k + np.arange(k + 1)) ** 2, (gg, 1))
    mask = g.binomial(k, 0.5, (ng, b, gg)).astype("int16")
    center = (M - k + mask.astype("int64")) ** 2
    rates = []
    for sigma in [s, (2 * M - 1) / e]:
        p = -np.expm1(-1.0 / sigma)
        r = np.empty((ng, b), float)
        for i in range(0, ng, 256):
            sl = slice(i, i + 256)
            x = mask[sl]
            shape = x.shape
            y = center[sl] + g.geometric(p, shape) - g.geometric(p, shape)
            r[sl] = run(centers, y, x, np.full(gg, s), e=e)[:, :, 0]
        rates.append(r)
    w = dst.with_suffix(".partial")
    with w.open("wb") as fp:
        np.savez(fp, fault=rates[0], null=rates[1], seed=seed)
    w.rename(dst)
    p = rates[0].mean(0)
    ff = np.flatnonzero(p >= 0.8)
    print(
        "eps",
        e,
        "k",
        k,
        "Bmax",
        b,
        "B80",
        int(ff[0] + 1) if len(ff) else "NA",
        "maxnull",
        round(rates[1].mean(0).max(), 5),
        "time",
        round(time.monotonic() - t, 1),
        flush=True,
    )


if __name__ == "__main__":
    Path("grid").mkdir(exist_ok=True)
    items = [(k, e) for k in ks for e in opts[::-1]]
    with mp.get_context("spawn").Pool(min(4, int(os.environ.get("JOBS", "1")))) as pool:
        pool.map(task, items, chunksize=1)
    print("GRID COMPLETE", flush=True)
