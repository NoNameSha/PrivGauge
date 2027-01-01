"""Verify the R and Cap columns of Table 12 with integer arithmetic.

The search supplies candidate scales and cuts. Directed bounds certify each entry.
"""

import json, sys
from fractions import Fraction as F
from math import factorial
from functools import lru_cache
from pathlib import Path
import numpy as np
from screen import J, unit, step, inputs, fit, multiply

K = 160
S = 1 << K


@lru_cache(None)
def base(s):
    # Alternating series for exp(-1/s), all scales in these profiles >= 128.
    assert s >= 128
    a = sum((F(-1, s) ** j) / factorial(j) for j in range(26))
    b = a + F(1, s) ** 26 / factorial(26)
    low = int(a * S)
    assert low == int(b * S)
    return low


@lru_cache(None)
def offset(s, t):
    # floor(128*s*t*log(d_s/d_t)) by lower and upper log series
    if s == t:
        return 0

    def d(x):
        return F(S - x, S + x)

    def logend(x, up):
        z = (x - 1) / (x + 1)
        assert 0 < z < F(1, 4)
        n = 36
        # Positive series for atanh. Use a common dyadic precision to limit
        # rational arithmetic costs while keeping outward endpoints.
        a, b = z.numerator, z.denominator
        v, w = a, b
        total = 0
        for i in range(n):
            total += 2 * v * S // (w * (2 * i + 1))
            v *= a * a
            w *= b * b
        if up:
            total += n + 1 + 3 * v * S // w
        return total * step * s * t // S

    lower = logend(d(base(s) + 1) / d(base(t)), False)
    upper = logend(d(base(s)) / d(base(t) + 1), True)
    assert lower == upper
    return lower


class Tails:
    def __init__(self, s):
        self.r = base(s)
        p = self.r
        self.powers = []
        for _ in range(8):
            a = [S, p]
            for i in range(2, 256):
                a.append((a[-1] * p) >> K)
            self.powers.append(a)
            p = (a[-1] * p) >> K

    def lower(self, n):
        v = S
        i = 0
        while n:
            v = (v * self.powers[i][n & 255]) >> K
            i += 1
            n >>= 8
        return v

    def tail(self, n):
        # Approximate S*r^n/(1+r), n>=1. Absolute error <= 2*n+2.
        return (self.lower(n) << K) // (S + self.r)

    def cdf(self, x):
        return S - self.tail(x + 1) if x >= 0 else self.tail(-x)


def constants():
    ts = Tails(step)
    low = []
    high = []
    for i in range(2 * J + 1):
        a = ts.lower(i)
        low.append(a)
        high.append(a + max(0, 2 * i - 1))
    return low, high


EL, EU = constants()


def e_pair(j):
    # Lower and upper bounds on S exp(-j/128).
    if j >= 0:
        return EL[j], EU[j]
    return S * S // EU[-j], (S * S + EL[-j] - 1) // EL[-j]


def masses(s, t, freq):
    # F and Q are integer approximations to weighted superlevel probabilities.
    # For each CDF one tail with exponent <= m is used. An interval uses two
    # CDFs. Differencing successive intervals uses four, hence <=8m+8 units.
    L = Tails(s)
    H = Tails(t)
    f = [0] * (2 * J + 1)
    g = f.copy()
    m = 1
    a0 = offset(s, t)
    for n, w in freq.items():
        if s == t:
            last = min(J, n * step // s)
            bottom = max(-J, (-n * step) // s + 1)
            for j in range(-J, bottom):
                f[j + J] += w * S
                g[j + J] += w * S
            for j in range(bottom, last + 1):
                b = (n * step - j * s) // (2 * step)
                m = max(m, abs(b) + 1, abs(b - n) + 1)
                f[J + j] += w * L.cdf(b)
                g[J + j] += w * H.cdf(b - n)
        else:
            initial = a0 + step * n * s
            for j in range(-J, min(J, initial // (s * t)) + 1):
                d = initial - j * s * t
                lo = -(d // (step * (t - s))) - 1
                hi = (
                    d // (step * (s + t))
                    if d < step * n * (s + t)
                    else (d - 2 * step * n * s) // (step * (t - s))
                )
                assert hi > lo
                m = max(m, abs(lo) + n + 1, abs(hi) + n + 1)
                f[J + j] += w * (L.cdf(hi) - L.cdf(lo))
                g[J + j] += w * (H.cdf(hi - n) - H.cdf(lo - n))
    # Use exact integer floors for the two subatoms at each lattice edge.
    total = sum(freq.values())
    error = (8 * m + 10) * total
    v = [0] * (2 * J + 1)
    denom = S * total
    for i in range(2 * J):
        p = f[i] - f[i + 1]
        q = g[i] - g[i + 1]
        pl = max(0, p - error)
        ph = p + error
        ql = max(0, q - error)
        qh = q + error
        al, ah = e_pair(i - J)
        bl, bh = e_pair(i - J + 1)
        assert ph >= pl and qh >= ql and al > bh
        v[i] += max(0, (ql * S - ph * bh) // (ah - bl))
        v[i + 1] += max(0, (al * pl - qh * S) // (ah - bl))
    r = np.array([a * unit // denom for a in v], dtype=np.int64)
    assert r.min() >= 0 and r.sum() <= unit
    return r


def upper(p, cut):
    i = cut + J
    assert 0 <= i <= 2 * J
    # beta <= 1 + .05 exp(v) - sum p[u] min(1,exp(v-u)).
    sub = int(p[: i + 1].sum()) * S + sum(int(x) * y for x, y in zip(p[i + 1 :], EL[1:]))
    num = 20 * unit * S + unit * e_pair(-cut)[1] - 20 * sub
    denom = 20 * unit * S
    assert num > 0
    return F(num, denom)


def verify(plan, scales, cuts):
    s = plan["A"] * 2
    assert len(scales) == len(plan["groups"]) and len(cuts) == 32
    one = None
    for t, g in zip(scales, plan["groups"]):
        assert t >= s and t % 2 == 0
        freq = fit(*inputs(g), t // 2)
        u = masses(s, t, freq)
        one = u if one is None else multiply(one, u)
    p = one
    bounds = []
    for b, v in enumerate(cuts, 1):
        if b > 1:
            p = multiply(p, one)
        bounds.append(upper(p, v))
    excluded = max((i + 1 for i, v in enumerate(bounds) if v < F(4, 5)), default=0)
    return excluded, bounds


if __name__ == "__main__":
    plans = json.loads(Path("catalogues.json").read_text())
    proposed = json.loads(Path("ceilings.json").read_text())
    cnt = 0
    results = {}
    for name, plan in plans.items():
        a = proposed[name]
        excluded, u = verify(plan, a["scales"], a["threshold128"])
        cnt += excluded
        cap = -((-10000 * u[-1]) // 1)
        print(
            name,
            "R",
            excluded,
            "upper@32",
            float(100 * u[-1]),
            "rounded up (%)",
            cap / 100,
            flush=True,
        )
        results[name] = {
            "R": excluded,
            "cap32_bp": cap,
            "upper_times_1e10": [-((-10000000000 * v) // 1) for v in u],
        }
        assert excluded == a["R"]
    print("Verified exclusion count", cnt, "plans", len(plans))
    Path("directed.json").write_text(json.dumps(results, indent=1))
