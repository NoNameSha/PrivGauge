"""Interval evaluation of the fixed-pair power and shortfall bounds."""
from math import comb

from mpmath import iv

iv.dps = 55
Q = iv.mpf
ALPHA = Q(1) / 20
THETA = Q(1)
TEST = Q(1) / 2
H = Q(1) / 50


def mass(n, j, eta):
    return comb(n, j) * iv.exp(j * eta) / (1 + iv.exp(eta)) ** n


def envelope(n, eta, theta=THETA):
    """Fill the upper tail in decreasing likelihood-ratio order."""
    remaining = ALPHA
    power = Q(0)
    for j in range(n, -1, -1):
        null = mass(n, j, eta)
        alt = mass(n, j, theta)
        if remaining < null:
            gamma = remaining / null
            return j, gamma, power + gamma * alt
        if not remaining > null:
            raise ArithmeticError("Ambiguous cutoff: increase interval precision.")
        remaining -= null
        power += alt
    raise ArithmeticError("No binomial cutoff found.")


def int_exp(rate, a, b):
    if rate == 0:
        return b - a
    return (iv.exp(rate * b) - iv.exp(rate * a)) / rate


def segment(c, a, b):
    """Integrate beta_6(eta,1) over a segment with fixed cutoff c."""
    tail = sum(mass(6, j, THETA) for j in range(c + 1, 7))
    weight = sum((ALPHA - int(j > c)) * comb(6, j) * int_exp(j - c, a, b)
                 for j in range(7))
    return (b - a) * tail + mass(6, c, THETA) * weight / comb(6, c)


def run():
    target = Q(4) / 5
    # A test at a larger budget may ignore the extra samples.
    left, right = 0, 1
    while envelope(right, TEST)[2] < target:
        left, right = right, 2 * right
    while right - left > 1:
        mid = (left + right) // 2
        if envelope(mid, TEST)[2] < target:
            left = mid
        else:
            right = mid
    assert envelope(left, TEST)[2] < target < envelope(right, TEST)[2]
    print("First fixed-pair envelope crossing", right)
    for b in sorted({4, 5, 6, 7, 8, 9, 16, left, right}):
        c, gamma, beta = envelope(b, TEST)
        print("Calls", b, "cutoff", c, "randomization", gamma, "power", beta)

    # At eta=0, P(S>=5) is above alpha and P(S=6) below it. Both
    # probabilities increase, so the sole switch occurs at p(eta)^6=alpha.
    p = ALPHA ** (Q(1) / 6)
    switch = iv.log(p / (1 - p))
    assert Q(1) / 64 < ALPHA < Q(7) / 64 and 0 < switch < THETA
    area = segment(5, Q(0), switch) + segment(6, switch, THETA)
    grid = H * sum(envelope(6, i * H)[2] for i in range(1, 51))
    print("Six-call cutoff switch", switch)
    print("Continuous capped mean upper bound", area, "shortfall lower bound", 1 - area)
    print("Grid capped mean upper bound", grid, "shortfall lower bound", 1 - grid)
    print("Grid mean upper bound to 1.10", grid + 5 * H * ALPHA)
    for i in (0, 10, 20, 25, 30, 40, 50):
        print("Six-call power at level", i, "/ 50", envelope(6, i * H)[2])


if __name__ == "__main__":
    run()
