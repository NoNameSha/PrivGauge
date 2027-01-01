import os
from settings93 import keys, base, scales
import numpy as np, ctypes as ct, time, multiprocessing as mp
from scipy.special import logsumexp, gammaln
from pathlib import Path
import sys

f = ct.CDLL(str(Path("libfit95.so").resolve())).fit
f.argtypes = [ct.c_int] * 3 + [ct.c_double] + [ct.c_void_p] * 3
f.restype = None
dst = Path("fitted")
dst.mkdir(exist_ok=True)
arms = ["1500", "1000", "1250", "1750", "globalnull", "groupnull"]


def path(key, tag):
    return dst / (key + "-" + tag + ".npy")


def get(key, tag):
    return np.load("draw/" + key + "-" + tag + ".npy", mmap_mode="r")


budget = [6, 30, 57, 72, 128]


def horizons(key, arm):
    return np.arange(1, 129) if key == keys[0] and arm in ("1500", "1000") else np.array(budget)


def public(key):
    m = base(key)
    return np.ascontiguousarray((m[:, None] - 128 + np.arange(129)) ** 2, dtype=float), float(
        2 * m.max()
    )


def produce(key, arm):
    c, s = public(key)
    z = get(key, arm)
    x = get(key, "mask")
    return np.ascontiguousarray(c[np.arange(len(c)), x] + z, np.float64)


def fit(y, c, s):
    n, b, g = y.shape
    ch = np.empty((n, b), np.uint8)
    f(n, b, g, s, c.ctypes.data, y.ctypes.data, ch.ctypes.data)
    return ch


def verify(y, c, s, out):
    j = np.arange(129)
    logprior = gammaln(129) - gammaln(j + 1) - gammaln(129 - j) - 128 * np.log(2)
    grid = np.arange(5, 26) * s / 10
    llik = np.array(
        [
            np.log(np.tanh(0.5 / ss)) + logsumexp(logprior - abs(c - y[..., None]) / ss, axis=-1)
            for ss in grid
        ]
    )
    direct = llik.sum(axis=-1).cumsum(axis=-1).argmax(axis=0) + 5
    assert (direct == out).all()


def worker(j):
    key, arm = j
    file = path(*j)
    if file.exists():
        return
    t = time.monotonic()
    y = produce(key, arm)
    c, s = public(key)
    ch = fit(y, c, s)
    assert ch.min() >= 5 and ch.max() <= 25
    verify(y[:3], c, s, ch[:3])
    assert np.array_equal(fit(y[:16, :57].copy(), c, s), ch[:16, :57])
    np.save(file, ch)
    print(
        key,
        arm,
        "MLE and prefix checks passed",
        np.round(np.mean(ch[:, np.array(budget) - 1] / 10, axis=0), 4),
        round(time.monotonic() - t, 1),
        flush=True,
    )


if __name__ == "__main__":
    with mp.Pool(min(6, int(os.environ.get("JOBS", "1")))) as p:
        list(p.imap_unordered(worker, [(key, arm) for arm in arms for key in keys]))
    print("Verified all fitted predictors.")
