"""Nonadaptive guess check for Appendix A.2."""

from math import comb, exp, log, ceil
from fractions import Fraction as F
from decimal import Decimal as D, getcontext, ROUND_CEILING
from scipy.special import expit
from scipy.stats import binom

getcontext().prec = 65


def check_c(k):
    # T[a][u] is the exact integer numerator when denom is Q**a.
    P, Q = 6224593, 10000000
    T = []
    binoms = [[comb(a, u) for u in range(a + 1)] for a in range(k + 1)]
    for a in range(k + 1):
        ts = [0] * (a + 2)
        for u in range(a, -1, -1):
            ts[u] = ts[u + 1] + binoms[a][u] * P**u * (Q - P) ** (a - u)
        assert ts[0] == Q**a
        T.append(ts)
    Cs = []
    scale = 10**14
    for j in range(k // 2 + 1):
        num, den = 0, 1
        for a in range(k + 1):
            b = k - a
            h = 0
            for u in range(min(j, a), max(0, j - b) - 1, -1):
                h += binoms[a][u] * binoms[b][j - u]
                d = T[a][u] * T[b][b - j + u]
                if h * den > num * d:
                    num, den = h, d
            assert h == binoms[k][j]
        # Complementing actual signs and guesses gives the same two-hit pair.
        den *= binoms[k][j]
        Cs.append((num * Q**k * scale + den - 1) // den)
    C = F(sum(binoms[k][j] * Cs[min(j, k - j)] for j in range(k + 1)), scale * 2**k)
    c = D(C.numerator) / D(C.denominator)
    c_up = c.quantize(D("1e-14"), rounding=ROUND_CEILING)
    print(
        "A.2",
        k,
        "C (after per-j rounding)",
        c,
        "up",
        c_up,
        "first B",
        ceil(log(16) / (4 * log(float(c_up)))),
        flush=True,
    )
    if k == 256:
        for b in (16, 24, 143):
            print("at B", b, "ceiling (%)", 5 * c_up ** (4 * b))


if __name__ == "__main__":
    for k in [8, 32, 128, 256]:
        check_c(k)
