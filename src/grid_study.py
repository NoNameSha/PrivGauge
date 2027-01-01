"""Construct count and weighted score tables for B.1 and C.1.

OpenDP draws integer Laplace noise on a vector of zeros. The public
group sizes and candidate masks determine the centers.
"""

from collections import Counter
from itertools import product
from math import ceil, comb, prod
import ctypes as ct
import os
from pathlib import Path
import numpy as np
import opendp.prelude as dp
from scipy.special import expit
from scipy.stats import binom
from weighted import Pricer
from statistics_check import rates, gain

dp.enable_features("contrib")


def noise(scale, shape):
    m = dp.m.make_laplace(
        dp.vector_domain(dp.atom_domain(T="i64")), dp.l1_distance(T="i64"), scale=float(scale)
    )
    n = prod(shape)
    return np.asarray(m([0] * n), dtype=np.int64).reshape(shape)


def structure(group):
    L, R = group["L"], group["R"]
    freq = Counter(map(tuple, group["rows"]))
    classes = sorted(freq, key=lambda v: (L * v[1] + v[0] * (R - v[1]), v))
    sizes = [freq[t] for t in classes]
    rows = [v for v in classes for _ in range(freq[v])]
    l = L - sum(w for w, b in rows)
    r = R - sum(b for w, b in rows)
    assert l >= 0 and r >= 0
    states = list(product(*(range(n + 1) for n in sizes)))
    mult = [prod(comb(n, j) for n, j in zip(sizes, z)) for z in states]
    c = np.array(
        [
            (l + sum(j * w for j, (w, b) in zip(z, classes)))
            * (r + sum(j * b for j, (w, b) in zip(z, classes)))
            for z in states
        ],
        np.int64,
    )
    assert sum(mult) == 2 ** len(rows) and c[-1] == L * R and c[0] < c[-1]
    return sizes, states, mult, c, rows


def tables(path, groups, scale, eps, build_lp):
    prepared = []
    with path.open("x") as out:
        for group in groups:
            sizes, states, mult, c, rows = structure(group)
            prepared.append(rows)
            k = len(rows)
            print(len(sizes), *sizes, file=out)
            for u, z, h in zip(c, states, mult):
                print(int(u), sum(z), h, file=out)
            if not build_lp:
                continue
            assert k <= 24
            depth, spacing = (6, 16) if k <= 6 else (4, 4)
            steps = max(1, ceil(int(c[-1] - c[0]) * spacing / scale))
            totals = np.asarray(list(map(sum, states)), int)
            for pooled in (False, True):
                if pooled:
                    solver = Pricer(
                        [k], [(i,) for i in range(k + 1)], [comb(k, i) for i in range(k + 1)], eps
                    )
                else:
                    solver = Pricer(sizes, states, mult, eps)
                print(steps + 1, file=out)
                for y in np.linspace(c[0], c[-1], steps + 1):
                    post = np.asarray(mult, dtype=float) * np.exp(-np.abs(c - y) / scale)
                    if pooled:
                        post = np.bincount(totals, weights=post, minlength=k + 1)
                    chain = list(solver.layers(post / post.sum(), depth))
                    print(len(chain), file=out)
                    for score, cap, inc in chain:
                        print(score, cap, *inc, file=out)
    return np.asarray(prepared, dtype=np.int64)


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
    lib = ct.CDLL(str(Path(os.environ["BUILD"]) / "general.so"))
    func = lib.evaluate_grid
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


def blocks(path, rows, plan, eps, ctrl, n, b, seed, lp=True, batch=64):
    groups = plan["groups"]
    g, k = rows.shape[:2]
    fixed = np.array([[z["L"], z["R"]] for z in groups], np.int64) - rows.sum(axis=1)
    rng = np.random.default_rng(seed)
    pred = plan["A"] / eps
    sigma = plan["Delta"] / eps if ctrl else pred
    all_scores = []
    for i in range(0, n, batch):
        x = rng.integers(0, 2, (min(n - i, batch), b, g, k), np.uint8)
        sums = fixed + np.einsum("nbgk,gkd->nbgd", x, rows)
        mu = sums[..., 0] * sums[..., 1]
        y = mu + noise(sigma, mu.shape)
        all_scores.append(evaluate(path, lp, eps, pred, seed + 193000 + i, y, x))
    return np.concatenate(all_scores)


def first(x, level=80.0):
    v = np.flatnonzero(np.asarray(x) >= level)
    return int(v[0]) + 1 if len(v) else "open"


def summaries(table, values, names, family, contrasts, meta, only_first=False):
    rates_out, gains_out, budgets_out = table
    for j, name in enumerate(names):
        trace = []
        for h in range(values.shape[1]):
            x = values[:, h, j]
            z = rates(x, family)
            trace.append(z)
            rates_out.writerow([*meta, name, h + 1, *z])
            if j > 0 and contrasts and (j == 1 or not only_first):
                gains_out.writerow(
                    [*meta, names[0], name, h + 1, *gain(values[:, h, 0] - x, contrasts)]
                )
        v = np.asarray(trace)
        budgets_out.writerow([*meta, name, first(v[:, 0]), first(v[:, 2]), first(v[:, 1])])
