"""Compare five scores on common COUNT DISTINCT reports."""
import os
import sys
from functools import lru_cache
from itertools import product
from math import comb, prod
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix, vstack

import scores
from grid import paired_grid
from native_service import Design, G, seed, writecsv
from weighted import Pricer


class Restricted(Pricer):
    """Require equal layer values at equal noiseless distinct counts.

    The dual DP constraints still act on the full class-count graph.
    """

    def __init__(self, sizes, states, mult, eps, labels):
        super().__init__(sizes, states, mult, eps)
        ids = list(labels)
        self.rep = np.asarray([ids.index(v) for v in ids])
        rows, cols, vals = [], [], []
        for i, j in enumerate(self.rep):
            if i == j:
                continue
            for a, b in [(i, j), (j, i)]:
                rows.extend([len(rows) // 2] * 2)
                cols.extend([a, b])
                vals.extend([1., -1.])
        if rows:
            eq = coo_matrix((vals, (rows, cols)), shape=(len(rows) // 2, self.mat.shape[1]))
            self.mat = vstack((self.mat, eq), format="csr")
            self.zeros = np.zeros(self.mat.shape[0])

    def cap(self, f, lam):
        # Enforce the ties again after rounding, before the dual certificate.
        f[:] = f[self.rep]
        return super().cap(f, lam)


def make_grid(sizes, centers, h, scale, points, restricted=False):
    """Build one group's joint-state LP and total-only LP grids."""
    states = list(product(*(range(u + 1) for u in sizes)))
    mult = [prod(comb(u, i) for u, i in zip(sizes, z)) for z in states]
    k = sum(sizes)
    totals = list(map(sum, states))
    eps = h / 100
    lines = [" ".join(map(str, [len(sizes), *sizes]))]
    lines.extend(f"{int(u)} {j} {n}" for u, j, n in zip(centers, totals, mult, strict=True))
    for pooled in [False, True]:
        if pooled:
            solver = Pricer([k], [(i,) for i in range(k + 1)], [comb(k, i) for i in range(k + 1)], eps)
        elif restricted:
            solver = Restricted(sizes, states, mult, eps, centers)
        else:
            solver = Pricer(sizes, states, mult, eps)
        lines.append(str(points))
        for y in np.linspace(0, max(centers), points):
            mass = np.asarray(mult) * np.exp(-np.abs(np.asarray(centers) - y) / scale)
            if pooled:
                mass = np.bincount(totals, weights=mass, minlength=k + 1)
            layers = list(solver.layers(mass / mass.sum(), 6))
            lines.append(str(len(layers)))
            for weight, cap, inc in layers:
                if restricted and not pooled:
                    assert np.array_equal(inc, inc[solver.rep])
                lines.append(" ".join(map(str, (weight, cap, *inc))))
    return "\n".join(lines) + "\n"


def evaluate_grid(text, x, y, h, scale, st):
    path = Path("tmp") / f"{os.getpid()}.grid"
    path.write_text(text * G)
    return scores.evaluate(path, True, h / 100, float(scale), st, y, x)


def invert(evaluate, x, y, n, base):
    """Use the same six reports and one shared tie uniform across null values."""
    x, y = x[:n, :6], y[:n, :6]
    surv = np.ones_like(base[:n, 5])
    mean, clipped = np.zeros_like(surv), np.zeros_like(surv)
    for h in range(2, 111, 2):
        probability = evaluate(x, y, h)[:, -1]
        if h == 50:
            assert np.max(abs(probability - base[:n, 5])) < 1e-9
        surv = np.minimum(surv, probability)
        mean += surv * .02
        if h <= 100:
            clipped += surv * .02
        if h == 102:
            over = surv.copy()
    return mean, 1 - clipped, 1 - over


def cross(x):
    z = np.flatnonzero(x >= .8)
    return int(z[0]) + 1 if len(z) else 99


def report(label, names, power, control, mean, shortfall, coverage):
    rows = []
    for j, method in enumerate(names):
        curve = power[:, :, j].mean(0)
        row = dict(label=label, method=method, n=len(power), m=len(mean), b80=cross(curve),
                   p6=curve[5], fp6=control[:, 5, j].mean(), lower=mean[:, j].mean(),
                   short=shortfall[:, j].mean(), cov=coverage[:, j].mean())
        for key, values in [("power", power[:, 5]), ("L", mean), ("short", shortfall)]:
            diff = values[:, 0] - values[:, j]
            row["diff" + key] = diff.mean()
            row["se" + key] = diff.std(ddof=1) / np.sqrt(len(diff))
        row.update({f"p{i}": v for i, v in enumerate(curve, 1)})
        rows.append(row)
    writecsv(label, rows)


@lru_cache(maxsize=2)
def u_grid(h):
    centers = [sum(i > 0 for i in state) for state in product(range(3), repeat=3)]
    return make_grid([2] * 3, centers, h, 1, 4, restricted=True)


def paired_scores(x, y, h, st):
    full = scores.evaluate(paired_grid(h), True, h / 100, 1., st, y, x)
    constrained = evaluate_grid(u_grid(h), x, y, h, 1, st)
    assert np.max(abs(constrained[:, :, 1:] - full[:, :, 1:])) < 1e-10
    return np.concatenate((full, constrained[:, :, :1]), axis=-1)


def pairs(ds):
    label = "pairs-" + ds
    query = Design(ds + "_distinct")
    st = seed("comparison" + label)

    def evaluate(x, y, h):
        return paired_scores(x, y, h, st)

    rates = []
    for factor in (1, 2):
        rng = np.random.default_rng(seed(label + "p0" + str(factor)))
        x = rng.integers(0, 2, (8192, 16, G, 6), dtype=np.uint8)
        y = query.release(x @ (1 << np.arange(6)), factor)
        rates.append(evaluate(x, y, 50))
        if factor == 1:
            xp, yp = x, y
    query.db.close()
    bounds = invert(evaluate, xp, yp, 2048, rates[0])
    report(label, ["WN", "Totals", "Nested", "Adaptive", "U-LP"], *rates, *bounds)


if __name__ == "__main__":
    pairs(sys.argv[1])
