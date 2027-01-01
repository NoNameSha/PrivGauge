"""Independent bounded block outcomes."""

import csv, math
from pathlib import Path
import numpy as np
from scipy.special import logsumexp, kl_div
from scipy.optimize import brentq


def rates(x, count):
    m = x.mean(0)

    def solve(r):
        f = lambda p: (kl_div(r, p) + kl_div(1 - r, 1 - p)) * len(x) - math.log(2 * count / 0.05)
        return (0.0 if r == 0 else brentq(f, 0.0, r), 1.0 if r == 1 else brentq(f, r, 1.0))

    l, u = np.array([solve(p) for p in m]).T
    first = lambda v: next((i for i, p in enumerate(v, 1) if p >= 0.8), 33)
    return np.stack([m, l, u], axis=1), [first(m), first(u), first(l)]


def diff(x, count):
    h = np.array([0.1, 0.25, 0.5, 0.75, 0.95])[:, None]

    def lower(z):
        def f(t):
            return logsumexp(np.log1p(h * (z - t) / (1 + t)).sum(axis=1)) - math.log(
                5 * 2 * count / 0.05
            )

        return -1 if f(-1 + 1e-12) < 0 else brentq(f, -1 + 1e-12, 1)

    return x.mean(), lower(x), -lower(-x)
