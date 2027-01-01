"""Rational error budgets (A.3) and finite fixed-pair witnesses (A.4)."""
from fractions import Fraction as F
from math import factorial

UNIT = 10**22


def ceil_div(n, d):
    return -((-n) // d)


def up(x, unit=UNIT):
    return ceil_div(x.numerator * unit, x.denominator)


def down(x, unit=UNIT):
    return (x.numerator * unit) // x.denominator


def cap_error():
    # log(r_plus / r) <= (r_plus - r_lower) / r_lower.
    r_lo = sum(F(1, 2**i * factorial(i)) for i in range(17))
    r_hi = r_lo + F(36, 35 * 2**17 * factorial(17))
    relaxed = F(1648721271, 10**9)
    assert r_hi < relaxed
    for width in (1, 64, 2048):
        shift = F(width, 4) * (relaxed - r_lo) / r_lo
        # Only for caps evaluated exactly at the relaxed parameter and then
        # rounded up once. No floating-point algorithm is assumed here.
        print("A.3: k", width, "ratio error at most", up(shift), "/", UNIT,
              "with 52-bit ceiling at most", up(shift + F(1, 2**52)), "/", UNIT)
        assert shift + F(1, 2**52) < F(932, 10**10)


def decay(x):
    """Bounds on exp(-x) by alternating Taylor sums."""
    assert F(0) <= x <= 1
    term, value = F(1), F(1)
    for i in range(1, 30):
        term *= -x / i
        value += term
    return value, value - term


def parameters(M):
    d, s = 2 * M - 1, 2 * M
    j = (d + M) // 2 + 1
    # Subscripts refer to interval endpoints. For j-d <= 0 the inclusive
    # tail is 1 - exp(-(1+d-j)/s)/(1+exp(-1/s)).
    z0, z1 = decay(F(1, s))
    a0, a1 = decay(F(1, 2))
    c0, c1 = decay(F(d, s))
    p0, p1 = 1 / (1+a1), 1 / (1+a0)
    b0, b1 = 1 / (1+c1), 1 / (1+c0)
    l0, l1 = decay(F(1+d-j, s))
    h0, h1 = decay(F(j, s))
    r0 = ((1-p1)*(1-l1/(1+z0)) - p1*h1/(1+z0)) / (b1-p0)
    r1 = ((1-p0)*(1-l0/(1+z1)) - p0*h0/(1+z1)) / (b0-p1)
    t0, t1 = (1+c0)/(1+z1), (1+c1)/(1+z0)
    assert 0 < p0 <= p1 < b0 <= b1 < 1
    assert 0 < r0 <= r1 < 1 and 0 < t0 <= t1 < 1
    return (p0, p1), (b0, b1), (r0, r1), (t0, t1)


def pascal(n, interval, upper):
    """One-direction mass bounds, in units 1/UNIT. Each row is independent."""
    a, b = interval
    if upper:
        p, q, bump = up(b), up(1-a), UNIT-1
    else:
        p, q, bump = down(a), down(1-b), 0
    rows = [[UNIT]]
    for _ in range(n):
        row = [0] + rows[-1] + [0]
        rows.append([(i*p+j*q+bump)//UNIT for i, j in zip(row, row[1:])])
    return rows


def ceiling(p, b, r):
    """Upper dual evaluated at a grid point near a likelihood-ratio break."""
    n = 149
    alt, ref = pascal(n, b, True), pascal(n, p, False)
    marks = pascal(n, r, True)[n]
    # Bound the bracket by (alt_upper-u*ref_lower)_+, then multiply
    # by the upper mark mass. Every choice of nonnegative u is valid.
    grid = 10**8
    low, high = 0, 20*grid
    cells = [(marks[m], grid*x, y) for m in range(n+1)
             for x, y in zip(alt[m], ref[m]) if marks[m] and x]
    while high - low > 1:
        mid = (low + high) // 2
        # Right derivative, multiplied by the common positive denominator.
        active = sum(w*y for w, x, y in cells if x > mid*y)
        if 20*active > UNIT**2:
            low = mid
        else:
            high = mid
    def dual(h):
        excess = sum(w*max(0, x-h*y) for w, x, y in cells)
        return F(h, 20*grid) + F(excess, grid*UNIT**2)
    val, h = min((dual(k), k) for k in (low, high))
    assert val < F(79934, 100000)
    return h, grid, val


def achievable(p, b, t):
    """Conservative binomial cutoffs, conditional on each retained count."""
    n = 169
    alt, ref = pascal(n, b, False), pascal(n, p, True)
    keep = pascal(n, t, False)[n]
    total = 0
    for m in range(n+1):
        capacity, power = UNIT // 20, 0
        for i in reversed(range(m+1)):
            if ref[m][i] <= capacity:
                capacity -= ref[m][i]
                power += UNIT * alt[m][i]
            else:
                power += (capacity * UNIT // ref[m][i]) * alt[m][i]
                break
        total += keep[m] * power
    result = F(total, UNIT**3)
    assert result > F(80065, 100000)
    return result


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Verification requires Python assertions. Remove -O.")
    cap_error()
    for M in (2313, 21883, 2265, 2038):
        p, b, r, t = parameters(M)
        h, grid, hi = ceiling(p, b, r)
        lo = achievable(p, b, t)
        print("A.4: M", M, "u", h, "/", grid,
              "upper(149)", up(hi, 10**10), "/", 10**10,
              "lower(169)", down(lo, 10**10), "/", 10**10)
