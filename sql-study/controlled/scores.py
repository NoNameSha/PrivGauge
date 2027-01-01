"""Array interface to the two statistical score kernels."""
import ctypes as ct
import os
import hashlib
from pathlib import Path
import numpy as np
from scipy.special import expit
from scipy.stats import binom
from weighted import Pricer

LIB = ct.CDLL(str(Path(__file__).resolve().with_name("general.so")))


def seed(name):
    return int.from_bytes(hashlib.sha256(name.encode()).digest()[:6], "big")


def adaptive_cutoffs(n, eps):
    trials = np.arange(n + 1)
    p = expit(eps)
    c = binom.isf(0.05, trials, p).astype(np.int32)
    tail = binom.sf(c, trials, p)
    tie = np.clip((0.05 - tail) / binom.pmf(c, trials, p), 0, 1)
    assert np.all(np.isfinite(tie)) and np.max(tail) <= 0.05 + 1e-10
    return c, np.ascontiguousarray(tie, np.float64)


def evaluate(path, lp, eps, scale, seed, y, bits):
    n, b, g, k = bits.shape
    assert y.shape == bits.shape[:3] and np.all(bits <= 1)
    assert 1 <= k <= (24 if lp else 128)
    y = np.ascontiguousarray(y, np.int64)
    bits = np.ascontiguousarray(bits, np.uint8)
    c, t = adaptive_cutoffs(g * b * k, eps)
    func = LIB.evaluate_grid
    func.argtypes = (
        [ct.c_char_p] + [ct.c_int] * 5 + [ct.c_double, ct.c_double, ct.c_uint64] + [ct.c_void_p] * 5
    )
    func.restype = None
    out = np.zeros((n, b, 4), np.float64)
    func(
        os.fsencode(path),
        int(lp),
        k,
        g,
        n,
        b,
        scale,
        eps,
        seed,
        y.ctypes.data,
        bits.ctypes.data,
        c.ctypes.data,
        t.ctypes.data,
        out.ctypes.data,
    )
    assert np.all(np.isfinite(out)) and out.min() >= 0 and out.max() <= 1
    return out[:, :, : 4 if lp else 3]


def run(L, x, y, seed, eps):
    n, b, g, k = x.shape
    d = L.shape[2]
    assert k <= 6 and L.shape == (g, k+1, d) and np.isfinite(L).all() and L.min() >= 0
    likelihood = np.ascontiguousarray(np.maximum(L.transpose(0, 2, 1), 1e-15), np.float64)
    code = np.ascontiguousarray(y, np.int32)
    assert code.shape == (n, b, g) and code.min() >= 0 and code.max() < d
    x = np.ascontiguousarray(x, np.uint8)
    cut, tie = adaptive_cutoffs(g*b*k, eps)
    out = np.zeros((n, b, 3), np.float64)
    func = LIB.categorical
    func.argtypes = [ct.c_int]*5 + [ct.c_double, ct.c_uint64] + [ct.c_void_p]*6
    func.restype = None
    func(k, g, n, b, d, eps, seed, *[a.ctypes.data for a in (likelihood, code, x, cut, tie, out)])
    assert np.isfinite(out).all() and (out >= 0).all() and (out <= 1).all()
    return out
