"""Analytic checks for placement, pooling and pilot calibration."""

from scipy.stats import binom
from scipy.special import expit
from scipy.optimize import brentq
from math import comb, exp, log, fsum
import numpy as np


def placement():
    k, M, G = 256, 8192, 4
    for eps in (0.5, 1, 4):
        q = comb(k, k // 2) / fsum(comb(k, i) * exp(-eps * abs(i - k // 2)) for i in range(k + 1))
        s = M / eps
        a = exp(-1 / s)

        def p(F):
            return 1 - exp(-F / s) * (((1 + a) / 2) ** k - (1 + a ** (k + 1)) / (2**k * (1 + a)))

        def power(B):
            n = B * G
            c = binom.isf(0.05, n, q)
            t = (0.05 - binom.sf(c, n, q)) / binom.pmf(c, n, q)
            return binom.sf(c, n, p(M - k)) + t * binom.pmf(c, n, p(M - k))

        low = next(F for F in range(M - k + 1) if p(F) > q)
        first = next(B for B in range(1, 601) if power(B) >= 0.8)
        print(
            "A.1 eps, q, p near capacity, first F, at 24, first B",
            eps,
            q,
            p(M - k),
            low,
            power(24),
            first,
        )
        if eps == 0.5:
            print("threshold 33", [(x, binom.sf(32, 96, p(x))) for x in (7713, 7714)])


def pooling():
    ratios = []
    for sgn in (-1, 1):
        n = exp(0.19 * sgn) + exp(0.595 * sgn)
        ratios.extend([n / 2, 2 * exp(0.84 * sgn) / n])
    p = (exp(0.595) + exp(0.84)) / (1 + exp(0.19) + exp(0.595) + exp(0.84))
    print("A.2 ratio range, posterior and null", min(ratios), max(ratios), p, expit(0.5))
    assert exp(-0.5) < min(ratios) < max(ratios) < exp(0.5) and p > expit(0.5)


def pilots():
    kl = lambda x, y: x * log(x / y) + (1 - x) * log((1 - x) / (1 - y))
    cut = brentq(lambda x: 512 * kl(x, 0.8) - log(2560 / 0.05), 0.8001, 0.9999)
    fail = exp(-512 * kl(cut, 0.926))
    print("B.2 cut, additional risk per task, total", cut, fail, 1856 * 0.05 / 2560 + 16 * fail)


if __name__ == "__main__":
    placement()
    pooling()
    pilots()
