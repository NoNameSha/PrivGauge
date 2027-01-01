"""Exact one-versus-128 certificate under the fixed public capacity profile."""

import math, json, time
from pathlib import Path
from fractions import Fraction as F
import ctypes as c, numpy as np
from functools import lru_cache

D = 10**12
V = 10**70
m = json.loads(Path("catalog.json").read_text())["Retail_product"]["capacities"]
s = 2 * max(m)
assert s == 4626 and len(m) == 25


def ceil(a, b):
    return -((-a) // b)


def up(x):
    return ceil(x.numerator, x.denominator)


def expneg(den):
    lo = sum(F((-1) ** i, den**i * math.factorial(i)) for i in range(62))
    hi = lo + F(1, den**62 * math.factorial(62))
    return int(V * lo), up(V * hi)


rl, rh = expneg(s)


def powers(t):
    x = [V]
    y = [V]
    for i in range(t):
        x.append(x[-1] * rl // V)
        y.append(ceil(y[-1] * rh, V))
    return x, y


low, high = powers(128 * (2 * max(m) - 128) + 4)
lib = c.CDLL("./poly91.so")
lib.times91.argtypes = [c.c_void_p, c.c_int, c.c_int, c.c_void_p, c.c_void_p, c.c_int]
lib.times91.restype = None


def conv(a, b, up):
    a = np.ascontiguousarray(a, dtype=np.uint64)
    b = np.ascontiguousarray(b, dtype=np.uint64)
    assert a.max() < 2 * D and b.max() < 2 * D
    z = np.empty(len(a) + len(b) - 1, dtype=np.uint64)
    lib.times91(z.ctypes.data, len(a), len(b), a.ctypes.data, b.ctypes.data, up)
    return z


def certone(a):
    gap = 2 * a - 1
    rlo, rhi = expneg(2)

    # Fold tails into the two edge centers. Return V times each conditional mass, enclosed.
    def law(t):
        denHi = V + rh
        denLo = V + rl
        if t in [0, gap]:
            return low[t] * V // denHi, ceil(high[t] * V, denLo)
        return low[t] * (V - rh) // denHi, ceil(high[t] * (V - rl), denLo)

    @lru_cache(None)
    def grid(j):
        x = F(129, 128) ** j
        return x.numerator, x.denominator

    H = {}
    for y in range(gap + 1):
        l, h = law(gap - y)
        l0, h0 = law(y)
        # Q=max(Ptotal(1-q),min(P1,Ptotal*q)).
        a1 = max((l + l0) * rlo // (V + rlo), min(l, (l + l0) * V // (V + rhi)))
        a2 = max(ceil((h + h0) * rhi, V + rhi), min(h, ceil((h + h0) * V, V + rlo)))
        assert 0 < l <= h and 0 < a1 <= a2
        # Float used only to guess an index, certified below by integer comparisons.
        if abs(2 * y - gap) <= s // 2:
            H[0] = H.get(0, 0) + ceil(h * D, V)
            continue
        j = math.floor(math.log(a1 / h) / math.log1p(1 / 128))
        while grid(j)[0] * h > grid(j)[1] * a1:
            j -= 1
        while grid(j + 1)[0] * h <= grid(j + 1)[1] * a1:
            j += 1
        u, v = grid(j)
        z, w = grid(j + 1)
        assert u * h <= a1 * v and z * l >= a2 * w, (j, y, gap)
        # Contributions preserving the mean likelihood ratio. b^(j+1)-b^j=b^j/128.
        lower = ceil(D * (129 * u * h - 128 * v * a1), V * u)
        upper = ceil(128 * D * (v * a2 - u * l), V * u)
        assert lower >= 0 and upper >= 0
        H[j] = H.get(j, 0) + lower
        H[j + 1] = H.get(j + 1, 0) + upper
    assert D <= sum(H.values()) < D + 2 * (gap + 1) + 100
    return min(H), [H.get(j, 0) for j in range(min(H), max(H) + 1)]


def one():
    A = [D]
    minimum = 0
    profile = []
    for cap in m:
        lo, z = certone(cap)
        minimum += lo
        A = conv(A, z, 1)
        profile.append([cap, lo, z])
    assert int(A.sum()) >= D
    print("one call support", minimum, minimum + len(A) - 1, "rounded mass", int(A.sum()))
    res = [D]
    bounds = {}
    for B in range(1, 45):
        res = conv(res, A, 1)
        if B not in [6, 43, 44]:
            continue
        t = F(3) if B == 6 else F(11, 4)
        start = B * minimum
        assert start < 0
        # A lower enclosure of b^j for j decreasing from zero.
        z = V
        total = 0
        for j in range(-1, start - 1, -1):
            z = z * 128 // 129
            total += int(res[j - start]) * max(0, t.denominator * V - t.numerator * z)
        bound = t / 20 + F(total, t.denominator * V * D)
        print("one", B, "t", t, "bound", float(bound), "mass", int(res.sum()), flush=True)
        assert bound < (F(226, 1000) if B == 6 else F(798, 1000))
        bounds[str(B)] = [str(t), str(bound)]
    Path("one-certificate.json").write_text(
        json.dumps(dict(groups=profile, upper=bounds), indent=1) + "\n"
    )


if __name__ == "__main__":
    one()
