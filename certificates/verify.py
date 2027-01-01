"""Check the two proof matrices and all regenerated channels with rational arithmetic."""
import csv
import hashlib
from fractions import Fraction as F
from math import comb, factorial
from pathlib import Path

CHANNEL_SHA256 = "4b25bc072aaab5e81b1e0da469bb7b733f08fbff9c2fec280c2eedb0a19e6b04"
DEN = 10 ** 9
STATES = [(a, b) for b in range(4) for a in range(4 - b)]
MULTIPLICITY = [comb(3, a + b) * comb(a + b, a) * 2 ** a for a, b in STATES]
EDGES = [(i, j) for i, (a, b) in enumerate(STATES) for j, (c, d) in enumerate(STATES)
         if (c - a, d - b) in {(1, 0), (-1, 0), (1, -1), (-1, 1)}]
GROUPS, CALLS = 8, 6
PRECISION = 10 ** 22

# The rational matrices in the proof. Rows follow STATES, columns are the
# four report bins <=0, 1, 2, >=3, after subtracting the public offset.
J_MATRIX = [
    [1597, 1482, 545, 376],
    [969, 1520, 892, 619],
    [588, 923, 1469, 1020],
    [357, 560, 1402, 1681],
    [588, 923, 1469, 1020],
    [357, 560, 1402, 1681],
    [217, 340, 880, 2563],
    [217, 340, 1014, 2429],
    [146, 250, 680, 2924],
    [146, 250, 680, 2924],
]
U_MATRIX = [
    [750, 180, 108, 162],
    [492, 295, 169, 244],
    [337, 186, 277, 400],
    [244, 131, 169, 656],
    [366, 310, 202, 322],
    [232, 190, 331, 447],
    [150, 116, 202, 732],
    [154, 116, 268, 662],
    [94, 72, 164, 870],
    [58, 44, 100, 998],
]


def exp_lower(x):
    assert 0 <= x <= 1
    return sum(x ** j / factorial(j) for j in range(25))


E_LO = exp_lower(F(1))
E_HI = E_LO + F(2, factorial(25))  # Remainder bounded by a geometric series.


def bin_bounds(u, y):
    low, high = 1 / E_HI, 1 / E_LO
    k = abs(y - u)
    interior = y in (1, 2)
    return (low ** k / (1 + high) * (1 - high if interior else 1),
            high ** k / (1 + low) * (1 - low if interior else 1))


def log_unit(x):
    """Enclose log(x) for 1 <= x <= 2 by the positive atanh series."""
    t = (x - 1) / (x + 1)
    assert 0 <= t <= F(1, 3)
    lo = 2 * sum(t ** j / j for j in range(1, 27, 2))
    return lo, lo + 2 * t ** 27 / (27 * (1 - t * t))


LOG2_LO, LOG2_HI = log_unit(F(2))


def log_bounds(x):
    assert isinstance(x, F) and x > 0
    exponent = 0
    while x < 1:
        x *= 2
        exponent -= 1
    while x >= 2:
        x /= 2
        exponent += 1
    lo, hi = log_unit(x)
    shifts = (exponent * LOG2_LO, exponent * LOG2_HI)
    return lo + min(shifts), hi + max(shifts)


def check_channel(q, denominator, eta):
    assert len(q) == len(STATES)
    assert all(len(row) == 4 and sum(row) == denominator and min(row) > 0 for row in q)
    ratio = exp_lower(eta)
    assert all(q[i][y] < ratio * q[j][y] for i, j in EDGES for y in range(4))


def check_buyers():
    """At exp(theta)=5/3, the alternative and null have identical (U,Y) laws."""
    check_channel(U_MATRIX, 1200, F(1, 2))
    assert E_HI < F(25, 9)  # exp(1/2) < 5/3
    for u in range(4):
        mask = [i for i, (a, b) in enumerate(STATES) if a + b == u]
        total = comb(3, u) * 3 ** u
        assert sum(MULTIPLICITY[i] for i in mask) == total
        for y in range(4):
            mass = sum(MULTIPLICITY[i] * U_MATRIX[i][y] for i in mask)
            target = F(3, 5) ** abs(y - u) * F(5 if y in (0, 3) else 2, 8)
            assert F(mass, 1200 * total) == target


def round_down(x):
    return F((x * PRECISION) // 1, PRECISION)


def round_up(x):
    return -round_down(-x)


def pooled_kl(q, denominator, eta):
    """An upper bound on the divergence between the two laws of (J,Y)."""
    check_channel(q, denominator, eta)
    result = F(0)
    for j in range(7):
        mask = [i for i, (a, b) in enumerate(STATES) if a + 2 * b == j]
        for y in range(4):
            lo, hi = [sum(MULTIPLICITY[i] * bin_bounds(sum(STATES[i]), y)[k]
                          for i in mask) / 64 for k in (0, 1)]
            lo, hi = round_down(lo), round_up(hi)
            null = F(sum(MULTIPLICITY[i] * q[i][y] for i in mask), 64 * denominator)
            log_hi = log_bounds(hi / null)[1]
            result += round_up(max(lo * log_hi, hi * log_hi))
    return result


def binary_lower(x):
    """Lower enclosure of kl(x || 0.05)."""
    return x * log_bounds(20 * x)[0] + (1 - x) * log_bounds(20 * (1 - x) / 19)[0]


def power_cap(divergence):
    """Return a safe power ceiling in units of 1/10000."""
    left, right = 500, 10000
    while right - left > 1:
        mid = (left + right) // 2
        if GROUPS * CALLS * divergence < binary_lower(F(mid, 10000)):
            right = mid
        else:
            left = mid
    # If the bound is 1, the claim is tautological. Otherwise this single
    # rational inequality suffices regardless of how the candidate was found.
    assert 500 < right <= 10000
    if right < 10000:
        assert binary_lower(F(right, 10000)) > GROUPS * CALLS * divergence
    return right


def verify(path, *, check_bytes=False):
    if not __debug__:
        raise RuntimeError("Verification requires Python assertions. Remove -O.")
    assert sum(MULTIPLICITY) == 64 and len(STATES) == 10 and len(EDGES) == 24
    assert set(EDGES) == {(j, i) for i, j in EDGES}
    for matrix, max_ratio in [(J_MATRIX, F(923, 560)), (U_MATRIX, F(41, 25))]:
        assert max(F(matrix[i][y], matrix[j][y]) for i, j in EDGES
                   for y in range(4)) == max_ratio
    check_buyers()
    print("U: verified exact conditional laws and the null privacy constraints.")
    kl = pooled_kl(J_MATRIX, 4000, F(1, 2))
    ratio = binary_lower(F(4, 5)) / (GROUPS * kl)
    assert 0 < kl < F(80653, 10**7)
    assert power_cap(kl) < 3300
    assert binary_lower(F(4, 5)) > 29 * GROUPS * kl
    print("J: fixed comparison channel, KL upper bound", kl)
    print("J: power upper bound", F(power_cap(kl), 10000))
    print("J: necessary calls at 80 percent power", -((-ratio) // 1))

    fingerprint = hashlib.sha256(path.read_bytes()).hexdigest()
    if check_bytes and fingerprint != CHANNEL_SHA256:
        raise ValueError(f"Unexpected comparison matrix digest {fingerprint}")
    print("J: SHA256 of comparison matrices", fingerprint)
    with path.open(newline="", encoding="ascii") as stream:
        channels = list(csv.reader(stream))
    assert len(channels) == 50
    caps = []
    for index, row in enumerate(channels, 1):
        h, *entries = map(int, row)
        assert h == 2 * index and len(entries) == 40
        q = [entries[pos:pos + 4] for pos in range(0, 40, 4)]
        d = pooled_kl(q, DEN, F(h, 100))
        assert d >= 0
        caps.append(power_cap(d))
        print("J:", h, "/ 100", "KL upper bound", d, "power cap", F(caps[-1], 10000))

    # A grid endpoint reaches j*h only after rejection at j*h. For an
    # arbitrary endpoint use monotonicity within each integration interval.
    grid = F(sum(caps), 500000)
    continuous = F(sum(caps[:-1]) + 10000, 500000)
    assert grid <= F(449332, 10**6)
    assert continuous <= F(46833, 10**5)
    print("J: all 50 levels checked, 4,800 directed privacy inequalities.")
    for name, bound in [("grid", grid), ("continuous", continuous)]:
        print("J:", name, "capped mean upper bound", bound,
              "positive shortfall lower bound", 1 - bound)


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("channels", type=Path)
    parser.add_argument("--check-bytes", action="store_true",
                        help="also require the canonical deterministic construction")
    args = parser.parse_args()
    verify(args.channels, check_bytes=args.check_bytes)
