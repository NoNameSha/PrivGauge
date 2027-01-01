#!/usr/bin/env python3
"""Check the finite-budget separation of hard prefixes and fractional WN.

Python 3.8+; only the standard library is needed. No files are read or written.
The bounds are deterministic. This is not a Monte Carlo power estimate.
"""

from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, localcontext
from fractions import Fraction as F
from itertools import product


def require(condition, msg):
    if not condition:
        raise ArithmeticError(msg)


def exp_bounds(x, terms=32):
    """Rational bounds for exp(x) by a positive series and a geometric tail."""
    require(0 <= x < terms + 2, "invalid argument for series bound")
    term = total = F(1)
    for i in range(1, terms + 1):
        term = term * x / i
        total += term
    first_omitted = term * x / (terms + 1)
    return total, total + first_omitted / (1 - x / (terms + 2))


def maximum_mass(subset, left, right):
    # Maximize normalized linear mass over a rectangle. Along either axis
    # the ratio of affine functions is monotone or constant.
    masses = []
    for u, v in product((1 / left, left), (1 / right, right)):
        counts = (u, F(2), v)
        masses.append(sum(counts[i] for i in subset) / sum(counts))
    return max(masses)


def hard_prefixes(a_hi, b_hi, r_lo):
    # Enlarge the alternative rectangle and shrink the null rectangle.
    for mask in range(1, 7):
        subset = tuple(i for i in range(3) if mask >> i & 1)
        hit_hi = maximum_mass(subset, a_hi, b_hi)
        cap_lo = maximum_mass(subset, r_lo, r_lo)
        require(hit_hi < cap_lo, "no strict gap for " + str(subset))
        print("Verified strict cap slack for count subset", subset)


def positive_integer_power(x, n):
    """Multiply positive factors with the caller's directed rounding."""
    p = Decimal(1)
    while n:
        if n % 2:
            p *= x
        x *= x
        n //= 2
    return p


def binomial_tail(m, cutoff, prob, rounding):
    """One-sided enclosure of P[Bin(m,prob) >= cutoff].

    The probability and complement are exact finite decimals. Every factor
    in the descending recurrence is positive. All operations therefore
    preserve upper bounds under ceiling and lower bounds under floor.
    """
    with localcontext() as ctx:
        ctx.prec, ctx.rounding = 48, rounding
        p = Decimal(prob)
        complement = 1 - p
        mass = positive_integer_power(p, m)
        total = mass
        for j in range(m, cutoff, -1):
            mass = mass * j * complement / (m - j + 1) / p
            total += mass
        return total


def main():
    _, a_hi = exp_bounds(F(5, 7))
    b_lo, b_hi = exp_bounds(F(1))
    r_lo, r_hi = exp_bounds(F(49, 50))
    hard_prefixes(a_hi, b_hi, r_lo)

    # For y >= 16 the count posterior is proportional to (1/a, 2, b).
    # Moving the excess from 2 to 1 enforces 2*v2=r*v1. Check that
    # 2*v0/v1=(r+2)/(a*(b+2)) lies strictly between 1/r and r.
    require(b_lo > r_hi > 1, "expected a positive violating gap")
    require(r_lo * (r_lo + 2) > a_hi * (b_hi + 2), "transfer infeasible")

    _, e12_hi = exp_bounds(F(12, 7))
    e12_lo, _ = exp_bounds(F(12, 7))
    e1_lo, _ = exp_bounds(F(1, 7))
    e02_lo, _ = exp_bounds(F(1, 50))
    z_lo = 1 + 2 / b_hi + 1 / e12_hi
    z_hi = 1 + 2 / b_lo + 1 / e12_lo
    t_lo = z_lo / (4 * (1 + 1 / e1_lo))
    q_hi = r_hi / (2 + r_hi)
    q_lo = r_lo / (2 + r_lo)
    p_lo = q_lo + 2 * (1 - 1 / e02_lo) / ((2 + r_hi) * z_hi)
    q_upper, p_lower = "0.5712255", "0.5756570"
    require(q_hi < F(q_upper), "invalid upper bound on the reference hit rate")
    require(p_lo > F(p_lower), "invalid lower bound on the alternative hit rate")
    require(t_lo > F("0.255"), "invalid lower bound on the tail rate")

    n, m, cutoff = 360000, 90000, 51655
    # M = number of cells in the high tail. Hoeffding gives
    # P(M < m) <= exp(-2*(n*0.255 - m)^2/n).
    gap = n * F("0.255") - m
    require(gap > 0 and 2 * gap**2 / n >= 18, "invalid shortage exponent")
    require(b_lo**18 > 10**7, "invalid upper bound on shortage probability")
    null_hi = binomial_tail(m, cutoff, q_upper, ROUND_CEILING)
    power_lo = binomial_tail(m, cutoff, p_lower, ROUND_FLOOR)
    total_lo = F(power_lo) * (1 - F(1, 10**7))
    require(null_hi < Decimal("0.05"), "reference size is too large")
    require(power_lo > Decimal("0.851"), "conditional power bound failed")
    require(total_lo > F("0.85"), "unconditional power bound failed")
    print("High-tail first split verified optimal by feasible mass transfer.")
    print("Conditional reference rejection probability at most", null_hi)
    print("Conditional power with enough reports at least", power_lo)
    print("Certified power of exact WN above 85% at", n, "independent cells.")


if __name__ == "__main__":
    main()
