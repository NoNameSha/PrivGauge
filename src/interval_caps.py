"""Compute upper 24-bit interval caps with exact rational peaks for a square profile."""

from fractions import Fraction
from math import comb, factorial
import sys
from pathlib import Path


def generate(k, e, dest):
    num, den = 1648721271 if e == 0.5 else 2718281829, 10**9
    x = Fraction(1, 2) if e == 0.5 else Fraction(1)
    approx = sum(x**j / factorial(j) for j in range(17))
    assert approx + x**17 / factorial(17) / (1 - x / 18) < Fraction(num, den)
    grid = 1 << 24
    base = [pow(den, j) * pow(num, k - j) for j in range(k + 1)]
    weights = [comb(k, j) for j in range(k + 1)]
    prefixes = []
    for h in range(k + 1):
        z = [0]
        for j in range(k + 1):
            z.append(z[-1] + weights[j] * base[abs(j - h)])
        prefixes.append(z)
    out = [[0] * (k + 2) for _ in range(k + 2)]
    for l in range(k + 1):
        v = l
        for r in range(l + 1, k + 2):
            # Theorem on monotone peaks. Equality keeps the left peak.
            def cap(i):
                a = prefixes[i]
                return (a[r] - a[l]) * grid, a[-1]

            n, d = cap(v)
            while v < r - 1:
                a, b = cap(v + 1)
                if a * d <= b * n:
                    break
                v += 1
                n, d = a, b
            upper = (n + d - 1) // d
            assert 0 < upper <= grid
            if k <= 32 or (l * 1009 + r) % 71 == 0:
                assert upper == max((a + b - 1) // b for a, b in map(cap, range(l, r)))
            out[l][r] = upper
    with Path(dest).open("w") as f:
        print(k, e, file=f)
        for a in out:
            print(*a, file=f)


if __name__ == "__main__":
    for e in (0.5, 1):
        for k in (32, 64, 128, 256):
            generate(k, e, Path(sys.argv[1]) / f"caps-{int(2 * e)}-{k}.txt")
