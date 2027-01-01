from fractions import Fraction as F
from math import factorial, comb, ceil, exp, log


# Alternating exponential bounds on [0,1] for t=1,1/2,16383/16384
def E(x, n):
    return sum(((-x) ** j / F(factorial(j))) for j in range(n + 1))


D = 100000
p = 62246
b = 73104
r = 68393
assert (1 + E(F(1), 29)) / 2 > F(r, D)
assert F(1) / (1 + E(F(16383, 16384), 28)) > F(b, D)
assert F(1) / (1 + E(F(1, 2), 29)) < F(p, D)


def calc(n):
    val = F(0)
    pd = F(0)
    for m in range(n + 1):
        pm = comb(n, m) * r**m * (D - r) ** (n - m)
        tot = D**m
        over = 0
        succ = 0
        for i in range(m, -1, -1):
            a0 = comb(m, i) * p**i * (D - p) ** (m - i)
            a1 = comb(m, i) * b**i * (D - b) ** (m - i)
            if 20 * (over + a0) >= tot:
                prob = F(tot - 20 * over, 20 * a0)
                assert 0 <= prob <= 1
                beta = (succ + prob * a1) / tot
                assert F(over + prob * a0, tot) == F(1, 20)
                assert beta >= pd
                pd = beta
                val += pm * beta
                break
            over += a0
            succ += a1
    val /= D**n
    print(
        "cells",
        n,
        "power",
        float(val),
        "floor(1e6*p)",
        val.numerator * 10**6 // val.denominator,
        flush=True,
    )
    return val


for n in (168, 169, 172):
    beta = calc(n)
assert beta > F(4, 5)
print("loose bound", ceil(2 * log(20) / (4 * (exp(-0.75) * 0.5 / 32) ** 2)))
