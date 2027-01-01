"""Verify the product-model lower bound by an independent calculation."""

import numpy as np, math, json, time
from math import comb
from fractions import Fraction as F


def test(k, n):
    a = json.load(open("factors-k%d.json" % k))
    D = 10**18
    ref = np.array(a["T"], dtype=object)
    h = F(151, 6528)

    # Two alternating Taylor polynomials enclose the endpoint and interior masses.
    def exp_bound(n):
        return sum((-h) ** t / math.factorial(t) for t in range(n + 1))

    ll, rr = exp_bound(13), exp_bound(14)

    # Check all rational probabilities; every enclosure settles the scaled floor.
    # Use tighter powers in the event a floor is not separated.
    def vals(e, end):
        initial = D / (1 + e) if end else D * (1 - e) / (1 + e)
        A = initial.numerator
        B = initial.denominator
        return [A * e.numerator**j // (B * e.denominator**j) for j in range(m * k + 1)]

    # exact monotone bounds on prefactor and separate bounds on powers
    def vec(l, r, end):
        f = D / (1 + r) if end else D * (1 - r) / (1 + r)
        num, den = f.numerator, f.denominator
        out = []
        for step in range(m * k + 1):
            out.append(num // den)
            num *= l.numerator
            den *= l.denominator
        return out

    m = 64

    def direct(end):
        L = vec(ll, rr, end)
        U = vec(rr, ll, end)
        assert L == U, (k, end, sum(x != y for x, y in zip(L, U)))
        return L

    E = direct(True)
    I = direct(False)
    Z = np.arange(k + 1)
    X = np.arange(m * k + 1)
    P = np.array(
        [
            [(E if x == 0 or x == k * m else I)[abs(i * m - x)] for x in range(k * m + 1)]
            for i in range(k + 1)
        ],
        dtype=object,
    )
    assert P.tolist() == a["P"]
    # Validate the exact private matrix by unrolling the geometric tail.
    r = F(9197, 25000)
    assert 1 / r < sum(F(1, math.factorial(l)) for l in range(10))
    M = [
        [
            ((1 - r) / (1 + r)) * r ** abs(i - j) / (1 - r if j in (0, k) else 1)
            for j in range(k + 1)
        ]
        for i in range(k + 1)
    ]
    assert all(sum(row) == 1 for row in M)
    assert all(r * M[i][j] <= M[i + 1][j] <= M[i][j] / r for i in range(k) for j in range(k + 1))
    K = np.array([[int(c * D) for c in row] for row in M], dtype=object)
    assert K.tolist() == a["K"]
    W = np.diag([comb(k, j) for j in range(k + 1)]).astype(object)

    def norm(T):
        return (T * D) // T.sum(1, keepdims=True)

    T = norm(np.maximum(0, m - abs(m * Z[:, None] - X)).astype(object))
    for _ in range(128):
        A = (P * D**2) // (K @ T)
        T = norm(T * ((K.T @ W) @ A))
    assert (ref == T).all()
    Q = K @ T // D
    assert Q.tolist() == a["Q"]
    assert all(0 < sum(r) <= D for r in T)
    # Independent split on each atom by exact Fractions.
    idx, arr = json.load(open("z%d.json" % k))
    z = F(257, 256)
    ratios = {i: z**i for i in range(idx - 3, idx + len(arr) + 3)}
    B = {}
    for i in range(k + 1):
        for p, q in zip(P[i], Q[i]):
            j = math.floor(math.log(p / q) / math.log(257 / 256))
            assert ratios[j] <= F(p, q) < ratios[j + 1]
            xi = (F(q) - p / ratios[j + 1]) / (1 / ratios[j] - 1 / ratios[j + 1])
            for atom, mass in ((j, xi), (j + 1, p - xi)):
                B[atom] = B.get(atom, 0) + int(mass * comb(k, i) / (1 << k))
    assert [B.get(i, 0) for i in range(idx, idx + len(arr))] == arr
    assert sum(arr) == sum(B.values())
    print("geometry, comparison, split agree for k", k, flush=True)

    # Different convolution order: right to left, base 2^128, full tails through deviation 25.
    def prod(x, y):
        i, L = x
        j, R = y

        def pack(z):
            return int.from_bytes(b"".join(n.to_bytes(16, "little") for n in z), "little")

        raw = (pack(L) * pack(R)).to_bytes(16 * (len(L) + len(R) - 1), "little")
        W = [int.from_bytes(raw[t : t + 16], "little") for t in range(0, len(raw), 16)]
        assert sum(W) == sum(L) * sum(R)
        u = i + j
        V = [(u + t, v // D) for t, v in enumerate(W) if abs(u + t) <= 25 * 256]
        l = next(t for t, a in enumerate(V) if a[1])
        r = next(t for t, a in enumerate(V[::-1]) if a[1])
        return V[l][0], [e[1] for e in V[l : len(V) - r]]

    cur = (idx, arr)
    res = (0, [D])
    j = n
    while j:
        if j % 2:
            res = prod(res, cur)
        j >>= 1
        if j:
            cur = prod(cur, cur)
    first, C = res
    upper = 111 * D // 100 - sum(min(v, int(v * 11 * z ** (-f))) for f, v in enumerate(C, first))
    print("cross-check intermediate", upper, flush=True)
    assert upper < 8 * D // 10
    print(
        "k",
        k,
        "cells",
        n,
        "ceiling",
        upper,
        "/10^18; G=1,4 lower",
        n + 1,
        n // 4 + 1,
        "lost units",
        D - sum(C),
        flush=True,
    )


for k, n in [(1, 384), (4, 140), (16, 88)]:
    test(k, n)
print("crosscheck passed", flush=True)
