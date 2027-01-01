"""Rational checks for the full-randomization bound and the one-class ceiling."""

from fractions import Fraction as F
from math import ceil, comb, factorial


def log_above_one(x):
    # Positive series for 2 atanh((x-1)/(x+1)), with a geometric tail.
    z = (x - 1) / (x + 1)
    assert 0 <= z < 1
    terms = 256
    lower = 2 * sum(z**j / j for j in range(1, 2 * terms, 2))
    tail = 2 * z ** (2 * terms + 1) / ((2 * terms + 1) * (1 - z * z))
    return lower, lower + tail


def exp_bounds(x):
    assert 0 < x < 20
    total = sum(x**i / factorial(i) for i in range(48))
    return total, total + x**48 / factorial(48) / (1 - x / 49)


def kl_lower():
    # kl(.8 || .05) = .8 log(16) - .2 log(19/4)
    return (4 * log_above_one(F(16))[0] - log_above_one(F(19, 4))[1]) / 5


def all_rows():
    m, groups, eps = 8192, 4, F(1, 2)
    kl = kl_lower()
    assert kl > F(19064, 10000)
    for k in (256, m):
        lower = 64 * m * m * kl / (groups * eps**2 * (3 * k * k - 2 * k))
        assert ceil(lower) == {256: 41756, m: 41}[k]
        print("Same-scale bound, k =", k, "calls >=", ceil(lower))
    for t in (96, 112, 128, 144, 160, 192):
        u = F(2 * t, m)
        # For 0 < x <= eps/M the log-partition curvature is <= cosh(eps/M)/x^2.
        _, exp_hi = exp_bounds(eps / m)
        scale_kl = exp_hi * u * u / 2
        tail_prob = 1 / exp_bounds(F(2 * t * t, m))[0]
        shift_kl = (12 * eps**2 / (m * m)) * F(m, 4 * t) ** 4 * tail_prob / (1 + u)
        upper = scale_kl + shift_kl
        if t == 128:
            bound = F(54035, 10**8)
            assert upper < bound and groups * 882 * bound < kl
            assert ceil(kl / (groups * upper)) == 883
        print("t =", t, "per-cell KL <=", float(upper), "calls >=", ceil(kl / (groups * upper)))


def near_capacity():
    # An upper bound on q_k from the central guess, rounding exp(-eps) down.
    k, m, s = 256, 8192, 16384
    rho = F(606530, 10**6)
    assert rho * exp_bounds(F(1, 2))[1] < 1
    q_upper = comb(k, k // 2) / sum(comb(k, i) * rho ** abs(i - k // 2) for i in range(k + 1))
    d = 2 * (m - k) + 1
    hit_lower = 1 - 1 / exp_bounds(F(d, 2 * s))[0]
    q, p = F(259, 1000), F(383, 1000)
    assert q_upper < q and hit_lower > p

    def tail(prob):
        return sum(comb(96, j) * prob**j * (1 - prob) ** (96 - j) for j in range(33, 97))

    assert tail(q) < F(41, 1000) and tail(p) > F(814, 1000)
    print("24 calls, 33/96 hits: size <=", float(tail(q)), "power >=", float(tail(p)))


def bernoulli_ceiling(n):
    # A larger p and smaller q relax the binary experiment.
    p = F(731059, 10**6)
    q = F(622459, 10**6)
    assert exp_bounds(F(1))[1] < p / (1 - p)
    assert exp_bounds(F(1, 2))[0] > q / (1 - q)
    budget = F(1, 20)
    power = F(0)
    for successes in range(n, -1, -1):

        def mass(rate):
            return comb(n, successes) * rate**successes * (1 - rate) ** (n - successes)

        take = min(F(1), budget / mass(q))
        power += take * mass(p)
        budget -= take * mass(q)
        if not budget:
            break
    assert n == 64 and power < F(5755, 10000)
    print("One-class ceiling, cells =", n, "power <=", float(power))


if __name__ == "__main__":
    all_rows()
    near_capacity()
    bernoulli_ceiling(64)
