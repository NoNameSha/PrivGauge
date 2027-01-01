"""Statistical routines and two-sided simultaneous limits for fixed budgets."""

import os, sys, ctypes as ct
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import expit
from scipy.stats import binom
from statistics_check import gain, rates, cp

lib = ct.CDLL(str(Path("score.so").resolve()))
lib.run_nested.argtypes = [ct.c_int] * 4 + [ct.c_void_p] + [ct.c_double] * 3 + [ct.c_void_p] * 3
lib.run_nested.restype = None


def nested(c, y, x, s=1.0, e=1.0, a=0.01):
    y = np.ascontiguousarray(y, dtype=np.float64)
    x = np.ascontiguousarray(x, dtype=np.int32)
    n, b, g = y.shape
    assert x.shape == y.shape and np.isfinite(y).all()
    c = np.ascontiguousarray(c, dtype=np.float64).reshape(g, -1)
    # Beyond either extreme all Laplace likelihoods have a common exponential factor.
    # Remove it before exponentiation, especially on the control at scale 201.
    assert np.all(np.diff(c, axis=1) > 0)
    y = np.ascontiguousarray(np.clip(y, c[:, 0], c[:, -1]))
    k = c.shape[1] - 1
    assert 1 <= k <= 256 and x.min() >= 0 and x.max() <= k
    z = np.zeros((n, b, 2))
    lib.run_nested(k, n, b, g, c.ctypes.data, s, e, a, y.ctypes.data, x.ctypes.data, z.ctypes.data)
    assert (
        np.isfinite(z).all() and z.min() >= 0 and z.max() <= 1 and (z[:, :, 0] >= z[:, :, 1]).all()
    )
    return z[:, :, 0], z[:, :, 1]


def bit_scores(lo, hi, y, x):
    n, b, g = y.shape
    mid = (lo + hi) / 2
    correct = (y > mid) == x
    keep = (y <= lo) | (y >= hi)
    q = expit(1.0)

    def calls(z):
        return np.cumsum(z.sum(axis=-1), axis=1)

    def hit(use):
        m = calls(use)
        h = calls(correct & use)
        return (binom.sf(h - 1, m, q) <= 0.01).astype(int), m, h

    endpoint, count, k = hit(keep)
    midpoint, _, _ = hit(np.ones_like(keep))
    nr, nd = nested(np.tile([lo, hi], (g, 1)), y, x)
    return dict(Nested=nr, Nested_no_coin=nd, Endpoint=endpoint, Midpoint=midpoint), count, k


def summarize(v, groups, comparisons, path, keys=None):
    if keys is None:
        keys = list(v["method"].unique())
    out = []
    diff = []
    parts = []
    for cat, rows in v.groupby(groups, sort=False):
        label = dict(zip(groups, cat))
        mat = rows.pivot(index="trial", columns="method", values="u")
        assert mat.notna().all().all()
        parts.append((label, mat))
    ncf = sum(len(t.columns) + sum(l in t and r in t for l, r in comparisons) for _, t in parts)
    for label, t in parts:
        for method in t:
            u = t[method].to_numpy(float)
            binary = np.isin(u, (0, 1)).all()
            # Use the bounded-rate interval for any integrated method even when observed decisions happen to be integral.
            bounded = method in [
                "Nested",
                "Nested128",
                "Nested1",
                "Endpoints_coin",
                "Midpoint_coin",
                "Single_Nested",
                "Multi_Nested",
            ]
            assert binary or bounded
            p, l, h = (rates if bounded else cp)(u, ncf)
            out.append(
                dict(
                    **label,
                    method=method,
                    N=len(u),
                    sum_u=u.sum(),
                    mean_pct=p,
                    lo=l,
                    hi=h,
                    family=ncf,
                    interval="KL" if bounded else "CP",
                )
            )
        for left, right in comparisons:
            if left not in t or right not in t:
                continue
            u = (t[left] - t[right]).to_numpy(float)
            g, l, h = gain(u, ncf)
            diff.append(
                dict(**label, left=left, right=right, N=len(u), mean_pp=g, lo=l, hi=h, family=ncf)
            )
    out = pd.DataFrame(out)
    diff = pd.DataFrame(diff)
    out.to_csv(path + "_rates.csv", index=False, float_format="%.9g")
    diff.to_csv(path + "_gains.csv", index=False, float_format="%.9g")
    return out, diff
