"""Reproducible lower bounds for a fixed product experiment. All certification uses integers."""

from fractions import Fraction as F
from math import comb, factorial, log1p, log
from decimal import Decimal, localcontext, Inexact, Rounded
from time import monotonic
from hashlib import sha256
import sys, json

D = 10**18
m = 64
R = 256
trunc = 24 * R
beta = F(36788, 100000)
assert beta * sum(F(1, factorial(j)) for j in range(11)) > 1
assert 0 < beta < 1


def floor(x):
    return x.numerator // x.denominator


def matP(k):
    h = F(151, 102 * m)
    den = 10**38

    def ser(n):
        return sum((-h) ** j / factorial(j) for j in range(n + 1))

    l = floor(den * ser(19))
    u = -floor(-den * ser(20))
    assert 0 < l <= u < den
    A = B = den
    e = []
    v = []
    for i in range(k * m + 1):
        a, b = (D * A // (den + u), D * B // (den + l))
        c, d = (D * A * (den - u) // (den * (den + u)), D * B * (den - l) // (den * (den + l)))
        assert a == b and c == d and c > 0
        e.append(a)
        v.append(c)
        A = A * l // den
        B = (B * u + den - 1) // den
    return [
        [(e if x in (0, k * m) else v)[abs(m * i - x)] for x in range(m * k + 1)]
        for i in range(k + 1)
    ]


def make(k, steps=128):
    I = range(k + 1)
    X = range(k * m + 1)
    P = matP(k)
    exactM = [
        [beta ** abs(i - j) * (1 - beta) ** int(j not in (0, k)) / (1 + beta) for j in I] for i in I
    ]
    assert all(sum(row) == 1 for row in exactM)
    assert max(exactM[i + 1][j] / exactM[i][j] for i in range(k) for j in I) == 1 / beta
    K = [[floor(D * val) for val in row] for row in exactM]
    w = [comb(k, i) for i in I]

    def norm(U):
        V = []
        for row in U:
            s = sum(row)
            assert s > 0
            vals = [(val * D) // s for val in row]
            assert D - len(row) < sum(vals) <= D
            V.append(vals)
        return V

    T = norm([[max(m - abs(m * j - x), 0) for x in X] for j in I])
    js = [[j for j in I if T[j][x] > 0] for x in X]
    xs = [[x for x in X if T[j][x] > 0] for j in I]

    def product():
        return [[sum(K[i][j] * T[j][x] for j in js[x]) for x in X] for i in I]

    for it in range(steps):
        H = product()
        U = [[P[i][x] * D * D // H[i][x] for x in X] for i in I]
        new = [[0 for x in X] for j in I]
        for j in I:
            for x in xs[j]:
                new[j][x] = T[j][x] * sum(w[i] * K[i][j] * U[i][x] for i in I)
        T = norm(new)
    H = product()
    Q = [[v // D for v in row] for row in H]
    for mat in (P, Q):
        assert all(min(row) > 0 and D - 10**5 < sum(row) <= D for row in mat)
    dig = lambda o: sha256(json.dumps(o, separators=(",", ":")).encode()).hexdigest()
    print(
        "k",
        k,
        "min_Q",
        min(min(r) for r in Q),
        "min_P",
        min(min(r) for r in P),
        "T",
        dig(T),
        "P",
        dig(P),
        "Q",
        dig(Q),
    )
    with open("factors-k%d.json" % k, "w") as f:
        json.dump(dict(P=P, Q=Q, T=T, K=K), f)
    return P, Q, w


def power_ratio(j):
    return ((R + 1) ** j, R**j) if j >= 0 else (R ** (-j), (R + 1) ** (-j))


def split(P, Q, w):
    k = len(w) - 1
    coeff = {}
    for i, weight in enumerate(w):
        for p, q in zip(P[i], Q[i]):
            # float is used only as an index guess. Each inequality is checked using integers.
            j = int(log(p / q) / log1p(1 / R) // 1)
            n, d = power_ratio(j)
            while q * n > p * d:
                j -= 1
                n, d = power_ratio(j)
            while (R + 1) * q * n <= (R * p * d):
                j += 1
                n, d = power_ratio(j)
            assert q * n <= p * d and (R + 1) * q * n > R * p * d
            lower = (R + 1) * q * n - R * p * d
            upper = (R + 1) * (p * d - q * n)
            assert lower + upper == p * d and min(lower, upper) >= 0
            assert lower * (R + 1) + upper * R == q * n * (R + 1)
            for ind, s in [(j, lower), (j + 1, upper)]:
                coeff[ind] = coeff.get(ind, 0) + weight * s // (d * (2**k))
    coeff = {p: x for p, x in coeff.items() if x}
    a = min(coeff)
    b = max(coeff)
    assert D - 10**6 < sum(coeff.values()) <= D
    return a, [coeff.get(x, 0) for x in range(a, b + 1)]


def conv(a, b):
    ia, A = a
    ib, B = b
    assert 0 <= sum(A) <= D and 0 <= sum(B) <= D
    n = len(A) + len(B) - 1
    # One coefficient cannot exceed D^2. Decimal multiplication of packed integers is exact.
    l = 38
    with localcontext() as ctx:
        ctx.prec = n * l + 16
        ctx.Emax = 10**8
        ctx.Emin = -(10**8)
        ctx.traps[Inexact] = True
        ctx.traps[Rounded] = True

        def enc(A):
            return Decimal("".join(str(c).zfill(l) for c in A))

        G = enc(A)
        H = G if A is B else enc(B)
        buf = format(G * H, "f").zfill(n * l)
        assert len(buf) == n * l
    C = [int(buf[i : i + l]) for i in range(0, n * l, l)]
    assert sum(C) == sum(A) * sum(B)
    i = ia + ib
    lo = max(0, -trunc - i)
    hi = min(len(C), trunc + 1 - i)
    C = [v // D for v in C[lo:hi]]
    i += lo
    while C[-1] == 0:
        C.pop()
    lo = next(k for k, y in enumerate(C) if y)
    return i + lo, C[lo:]


def cap(z, n):
    # Left to right powering. All terms are rounded down.
    res = z
    for b in bin(n)[3:]:
        res = conv(res, res)
        if b == "1":
            res = conv(res, z)
    j, A = res
    mass = sum(A)
    sub = 0
    for val in A:
        if j <= 0:
            sub += val
        else:
            num, den = power_ratio(j)
            sub += min(val, 11 * den * val // num)
        j += 1
    up = 111 * D // 100 - sub
    print(
        "B*G",
        n,
        "one-sided ceiling",
        str(up).zfill(18),
        "lost",
        D - mass,
        "sub",
        sub,
        "valid",
        up < 8 * D // 10,
    )
    return up


if __name__ == "__main__":
    for k, n in [(1, 384), (4, 140), (16, 88)]:
        st = monotonic()
        P, Q, w = make(k)
        z = split(P, Q, w)
        print("grid", z[0], len(z[1]), "dropped", D - sum(z[1]), "time", monotonic() - st)
        with open("z%d.json" % k, "w") as f:
            json.dump(z, f)
        u = cap(z, n)
        assert u < 8 * D // 10
        print("cpu check ok, elapsed", round(monotonic() - st, 3), flush=True)
