"""Appendix A.3. Exact small caps and directed checks of long intervals."""

from fractions import Fraction as F
from math import comb, factorial
from decimal import Decimal, localcontext, ROUND_FLOOR, ROUND_CEILING
import csv, random, tempfile
from pathlib import Path
from interval_caps import generate


def small(k, e):
    # Integer values proportional to pi(j) times exp(-epsilon*abs(j-v)).
    top = 1648721271 if e == 0.5 else 2718281829
    weights = [10 ** (9 * j) * top ** (k - j) for j in range(k + 1)]
    rows = []
    for v in range(k + 1):
        a = [0]
        for i in range(k + 1):
            a.append(a[-1] + comb(k, i) * weights[abs(i - v)])
        rows.append(a)
    with tempfile.TemporaryDirectory(dir=".") as temp:
        p = Path(temp) / "caps"
        generate(k, e, p)
        cap = [list(map(int, l.split())) for l in p.read_text().splitlines()[1:]]
    cases = 0
    for l in range(k + 1):
        peak = l
        for r in range(l + 1, k + 2):

            def ratio(i):
                row = rows[i]
                return F(row[r] - row[l], row[-1])

            best = max(range(l, r), key=ratio)
            assert best >= peak
            while peak + 1 < r and ratio(peak + 1) > ratio(peak):
                peak += 1
            assert peak == best
            a = ratio(best) * (1 << 24)
            assert cap[l][r] == -(-a.numerator // a.denominator)
            cases += 1
    return cases


def recurrence(mass, ratio, direction):
    with localcontext() as ctx:
        ctx.prec = 66
        ctx.rounding = direction
        left = []
        right = []
        x = Decimal(0)
        for a in mass:
            x = x * ratio + a
            left.append(x)
        x = Decimal(0)
        for a in mass[::-1]:
            x = x * ratio + a
            right.append(x)
        return [a + b - w for a, b, w in zip(left, reversed(right), mass)]


def large(k, e):
    # Use positive terms throughout. A directed enclosure is retained for
    # each possible peak, including intervals whose optimum rounds to one.
    x = F(e)
    lo = sum((-x) ** j / factorial(j) for j in range(63 + 1))
    hi = lo + (-x) ** 64 / factorial(64)

    def dec(u, mode):
        with localcontext() as ctx:
            ctx.prec = 66
            ctx.rounding = mode
            return Decimal(u.numerator) / Decimal(u.denominator)

    left, right = dec(lo, ROUND_FLOOR), dec(hi, ROUND_CEILING)
    low = lambda x: recurrence(x, left, ROUND_FLOOR)
    high = lambda x: recurrence(x, right, ROUND_CEILING)
    mass = [Decimal(comb(k, j)) for j in range(k + 1)]
    dl, dh = low(mass), high(mass)
    rng = random.Random(102 + k)
    for _ in range(32):
        l, r = sorted(rng.sample(range(k + 2), 2))
        a = mass[l:r]
        nl, nh = low(a), high(a)
        with localcontext() as work:
            work.prec = 66
            work.rounding = ROUND_FLOOR
            lower = max(v / dh[i + l] for i, v in enumerate(nl))
            work.rounding = ROUND_CEILING
            upper = min(Decimal(1), max(v / dl[i + l] for i, v in enumerate(nh)))
            assert 0 < lower <= upper <= 1 and upper - lower < Decimal("1e-58")
    return 32


if __name__ == "__main__":
    with open("peak_checks.csv", "x") as file:
        out = csv.writer(file)
        out.writerow(["width", "epsilon", "mode", "checks"])
        for eps in (0.5, 1.0):
            for k in (1, 2, 4, 8, 16, 24, 32, 64):
                out.writerow([k, eps, "exhaustive", small(k, eps)])
            for k in (128, 256, 512, 1024, 2048):
                out.writerow([k, eps, "enclosed", large(k, eps)])
