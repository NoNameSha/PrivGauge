"""Single-threaded linear optimization of class-score chains."""
from decimal import Decimal, ROUND_CEILING
from math import exp, log
import warnings

import numpy as np
from scipy.optimize import linprog as _lp, OptimizeWarning
from scipy.sparse import coo_matrix

S = 1 << 24
V = 10**9


def linprog(*args, **kwargs):
    # HiGHS accepts these options even when SciPy does not recognize them.
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", "Unrecognized options", OptimizeWarning)
        kwargs.update(options={"threads": 1, "parallel": False})
        return _lp(*args, **kwargs)


class Pricer:
    def __init__(self, sizes, states, mult, eps=0.5):
        self.upper = int((Decimal(str(eps)).exp()*V).to_integral_value(rounding=ROUND_CEILING))
        self.m = mult
        n = len(states)
        self.n = n
        index = dict(zip(states, range(n)))
        self.edges = []
        for i, z in enumerate(states):
            for a, k in enumerate(sizes):
                if z[a] < k:
                    j = index[z[:a] + (z[a] + 1,) + z[a + 1 :]]
                    self.edges.extend([(i, j), (j, i)])
        # Scale each outgoing flow variable by the multiplicity of its source.
        row = list(range(n)) * 2
        col = list(range(n)) + [n] * n
        data = [1.0] * n + [-1.0] * n
        for j, (a, b) in enumerate(self.edges):
            row.extend([a, b])
            col.extend([n + 1 + j] * 2)
            data.extend([-1.0, exp(eps) * mult[a] / mult[b]])
        self.mat = coo_matrix((data, (row, col)), shape=(n, n + 1 + len(self.edges))).tocsr()
        self.zeros = np.zeros(n)
        self.tail = np.zeros(len(self.edges))
        self.lps = 0

    def cap(self, f, lam):
        inflow = [0] * self.n
        outflow = [0] * self.n
        for value, (i, j) in zip(lam, self.edges):
            x = max(0, round(float(value) * S * self.m[i]))
            inflow[j] += x
            outflow[i] += x
        return min(
            S,
            max(
                int(f[i]) - ((V * outflow[i] - self.upper * inflow[i]) // (V * self.m[i]))
                for i in range(self.n)
            ),
        )

    def layers(self, post, depth=4):
        def split(l, q, p, r, t, h, d):
            if d > depth or t - q <= 2:
                return []
            slope = (h - p) * S / (t - q)
            if not 0.002 <= slope <= 30:
                return []
            obj = np.concatenate((-post, [slope], self.tail))
            box = list(zip(l / S, r / S)) + [(q / S, t / S)] + [(0.0, None)] * len(self.edges)
            sol = linprog(obj, A_ub=self.mat, b_ub=self.zeros, bounds=box, method="highs")
            self.lps += 1
            if not sol.success:
                raise ValueError(sol.message)
            f = np.clip(np.rint(S * sol.x[: self.n]).astype(np.int64), l, r)
            a = self.cap(f, sol.x[self.n + 1 :])
            z = post @ f / S
            if not (q < a < t and z - p - slope * (a - q) / S > 1e-6):
                return []
            return split(l, q, p, f, a, z, d + 1) + [(f, a, z)] + split(f, a, z, r, t, h, d + 1)

        l = np.zeros(self.n, dtype=np.int64)
        r = np.full(self.n, S, dtype=np.int64)
        chain = split(l, 0, 0.0, r, S, 1.0, 1) + [(r, S, 1.0)]
        old, q, p, w = l, 0, 0.0, 72
        for f, a, z in chain:
            assert q < a and (f >= old).all()
            w = min(w, max(-72, round(12 * log(max(1e-140, z - p) * S / (a - q)))))
            yield w, a - q, f - old
            old, q, p = f, a, z


