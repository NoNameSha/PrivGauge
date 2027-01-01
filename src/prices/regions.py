"""Build depth-six tables for the distinct-price option."""

import csv, json, time, math
from itertools import product
import numpy as np
from scipy.optimize import linprog
from pathlib import Path

S = 2**24
V = 10**9
U = 1648721271


def regions(mult, states, ps):
    n = len(mult)
    edges = [
        (i, j)
        for i, z in enumerate(states)
        for j, w in enumerate(states)
        if sum(abs(a - b) for a, b in zip(z, w)) == 1
    ]
    mat = np.zeros((n, n + 1 + len(edges)))
    mat[:, :n] = np.eye(n)
    mat[:, n] = -1
    for ei, (i, j) in enumerate(edges):
        mat[i, n + 1 + ei] = -1 / mult[i]
        mat[j, n + 1 + ei] = math.exp(0.5) / mult[j]

    def certificate(F, flow):
        ins = [0] * n
        outs = [0] * n
        for (i, j), h in zip(edges, flow):
            outs[i] += int(h)
            ins[j] += int(h)
        return min(
            S, max(int(F[i]) - ((V * outs[i] - U * ins[i]) // (V * int(mult[i]))) for i in range(n))
        )

    def split(L, Q, P, R, T, H, d):
        if d > 6 or T - Q <= 2:
            return []
        slope = (H - P) * S / (T - Q)
        if not 0.002 <= slope <= 30:
            return []
        obj = np.r_[-ps, slope, np.zeros(len(edges))]
        box = list(zip(L / S, R / S)) + [(Q / S, T / S)] + [(0.0, None)] * len(edges)
        sol = linprog(obj, A_ub=mat, b_ub=np.zeros(n), bounds=box, method="highs")
        assert sol.success, sol.message
        f = np.clip(np.rint(S * sol.x[:n]).astype(int), L, R)
        q = certificate(f, np.rint(S * np.maximum(sol.x[n + 1 :], 0)))
        p = ps @ f / S
        if not (Q < q < T and p - P - slope * (q - Q) / S > 1e-6):
            return []
        return split(L, Q, P, f, q, p, d + 1) + [(f, q, p)] + split(f, q, p, R, T, H, d + 1)

    z = np.zeros(n, dtype=int)
    end = np.full(n, S)
    chain = split(z, 0, 0.0, end, S, 1.0, 1) + [(end, S, 1.0)]
    lo = z
    q = 0
    p = 0.0
    w = 72
    for f, u, r in chain:
        assert u > q and (f >= lo).all()
        w = min(w, max(-72, round(12 * math.log(max(1e-140, r - p) * S / (u - q)))))
        yield w, u - q, f - lo
        lo = f
        q = u
        p = r


def shape(l, r, both, arm):
    mixed = arm >= 2
    left = mixed and l > both and (r >= l or r == both)
    right = mixed and not left and r > both
    assert not mixed or left or right
    return [
        (l - 6 + j + x + (1 - x) * int(right)) * (r - 6 + j + x + (1 - x) * int(left))
        for j, x in product(range(6), range(2))
    ]
