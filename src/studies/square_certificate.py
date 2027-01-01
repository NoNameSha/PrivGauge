# Pure integer certificates at predetermined parameters.
from math import comb
from fractions import Fraction as F
from decimal import Decimal, getcontext

getcontext().prec = 60


def exneg(x):
    assert 0 <= x <= 2
    T = S = F(1)
    for n in range(1, 42):
        T *= -x / n
        if n == 41:
            return S + T, S
        S += T


class I:
    def __init__(self, a, b=None):
        self.l = F(a)
        self.h = F(a if b is None else b)
        assert self.l <= self.h

    def __add__(self, b):
        if not isinstance(b, I):
            b = I(b)
        return I(self.l + b.l, self.h + b.h)

    __radd__ = __add__

    def __neg__(self):
        return I(-self.h, -self.l)

    def __sub__(self, b):
        return self + (-b)

    def __rsub__(self, b):
        return -self + b

    def __mul__(self, b):
        if not isinstance(b, I):
            b = I(b)
        x = [a * z for a in [self.l, self.h] for z in [b.l, b.h]]
        return I(min(x), max(x))

    __rmul__ = __mul__

    def __truediv__(self, b):
        if not isinstance(b, I):
            b = I(b)
        assert b.l > 0
        return self * I(1 / b.h, 1 / b.l)

    def __rtruediv__(self, b):
        return I(b) / self


def E(x):
    return I(*exneg(F(x)))


def bracket(x, W):
    return x.l.numerator * W // x.l.denominator, -((-x.h.numerator * W) // x.h.denominator)


def dec(v):
    return Decimal(v.numerator) / Decimal(v.denominator)


W = 10**14
M = 8192
d = 2 * M - 1
s = 2 * M
j = (d + M) // 2 + 1


def tail(h):
    if h <= 0:
        return 1 - tail(1 - h)
    return E(F(h, s)) / (1 + E(F(1, s)))


p = 1 / (1 + E(F(1, 2)))
b = 1 / (1 + E(F(d, s)))
r = ((1 - p) * tail(j - d) - p * tail(j)) / (b - p)
P = bracket(p, W)
B = bracket(b, W)
R = bracket(r, W)
print("p b r scaled by", W, P, B, R)
for n in [148, 149]:
    acc = 0
    for z in range(n + 1):
        w = comb(n, z) * R[1] ** z * (W - R[0]) ** (n - z)
        inner = sum(
            comb(z, h)
            * max(0, 4 * B[1] ** h * (W - B[0]) ** (z - h) - 11 * P[0] ** h * (W - P[1]) ** (z - h))
            for h in range(z + 1)
        )
        acc += w * inner * W ** (n - z)
    upper = F(11, 80) + F(acc, 4 * W ** (2 * n))
    print("Marked comparison upper", n, dec(upper))
    assert upper < F(8, 10)


def cap(k, eps, radius):
    a, b = bracket(E(eps), W)
    x = [a**j * W ** (k - j) for j in range(k + 1)]
    y = [b**j * W ** (k - j) for j in range(k + 1)]
    m = [comb(k, i) for i in range(k + 1)]
    dens = [sum(m[i] * x[abs(i - v)] for i in range(k + 1)) for v in range(k + 1)]
    return max(
        F(
            sum(
                m[i] * y[abs(i - v)] for i in range(max(h - radius, 0), min(k + 1, h + radius + 1))
            ),
            dens[v],
        )
        for v in range(k + 1)
        for h in range(k + 1)
    )


q = cap(128, F(1, 2), 1)
p = 1 - E(F(3 * (2 * (M - 128) + 1), 4 * M))
print("q upper", dec(q), "p lower", dec(p.l))
assert q < F(59204, 100000) and p.l > F(77159, 100000)


def bin_tail(n, h, p):
    return sum(F(comb(n, m)) * p**m * (1 - p) ** (n - m) for m in range(h, n + 1))


sz = bin_tail(44, 32, F(59204, 100000))
pw = bin_tail(44, 32, F(77159, 100000))
print("size,power", dec(sz), dec(pw))
assert sz < F(45, 1000) and pw > F(812, 1000)
# Uniform guarantee for all M>=8192
# r <= (1-p-sqrt(p*(1-p))*exp(-1/2))/(b_min-p).
p = 1 / (1 + E(F(1, 2)))
b = 1 / (1 + E(F(16383, 16384)))
y = p * (1 - p)
X = E(F(1, 2))
# integer lower bound for the square root with 12 fractional places
from math import isqrt

root = F(isqrt(y.l.numerator * (10**24) // y.l.denominator), 10**12)
assert root * root <= y.l
rbar = (1 - p - root * X) / (b - p)
print("uniform r upper, p lower, b upper", dec(rbar.h), dec(p.l), dec((1 / (1 + E(F(1)))).h))
assert rbar.h < F(77, 100) and p.l > F(62245, 100000) and (1 / (1 + E(F(1)))).h < F(73106, 100000)
P0 = 62245
P1 = 73106
Z = 100000
for n, w, t in [(148, 11, 4), (44, 15, 4), (44, 4, 1)]:
    x = 0
    for m in range(n + 1):
        weight = comb(n, m) * 77**m * 23 ** (n - m)
        y = sum(
            comb(m, h) * max(0, t * P1**h * (Z - P1) ** (m - h) - w * P0**h * (Z - P0) ** (m - h))
            for h in range(m + 1)
        )
        x += weight * y * Z ** (n - m)
    upper = F(w, 20 * t) + F(x, t * (100 * Z) ** n)
    print("uniform power upper", n, F(w, t), dec(upper))
    if n == 148:
        assert upper < F(8, 10)
    if n == 44:
        assert upper < F(4, 10)
