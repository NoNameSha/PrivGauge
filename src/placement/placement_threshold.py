"""Check the 33-of-96 square-count rule with integer arithmetic.

The bound applies to this fixed threshold. Other level-0.05 tests can differ.
"""

from fractions import Fraction as R
from math import comb, factorial, ceil

K, M, G, B, T, S = 256, 8192, 4, 24, 33, 16384
assert S == 2 * M


def exp_bounds(x):
    # x in [0,1]. Odd/even alternating Taylor partial sums bound exp(-x).
    assert 0 <= x <= 1
    lo = sum((-x) ** i / factorial(i) for i in range(24))
    return lo, lo + x**24 / factorial(24)


def tail(p):
    return sum(comb(B * G, j) * p**j * (1 - p) ** (B * G - j) for j in range(T, B * G + 1))


def p_bounds(f):
    """Evaluate the endpoint-corrected formula for p(F) by interval bounds.

    A nearest-count guess misses on the left for noise <= -h if j>0
    and on the right for noise >= h+1 if j<k, where h=F+j.
    The exact cell probability is
      1 - exp(-F/s)*((1+a)/2)^K
        + (exp(-F/s)+exp(-(F+K+1)/s))/(2^K*(1+a)).
    """
    lo, hi = exp_bounds(R(1, S))
    l0, h0 = exp_bounds(R(f, S))
    l1, h1 = exp_bounds(R(f + K + 1, S))
    l = 1 - h0 * ((1 + hi) / 2) ** K + (l0 + l1) / ((1 << K) * (1 + hi))
    h = 1 - l0 * ((1 + lo) / 2) ** K + (h0 + h1) / ((1 << K) * (1 + lo))
    # Round outward to reduce the exact arithmetic in the binomial tail.
    scale = 10**25
    assert 0 < l < h < 1
    return R((scale * l) // 1, scale), R(ceil(scale * h), scale)


def main():
    # Prove the first theoretical crossing directly. Since p(0)<1, writing
    # p(F)=1-C*exp(-F/s) gives C>0 and monotone p. Binomial survival
    # probabilities at a fixed positive cutoff are increasing in p.
    p_bounds(0)
    assert 7714 <= M - K
    for f in (7713, 7714):
        lo, hi = map(tail, p_bounds(f))
        assert hi < R(4, 5) if f == 7713 else lo > R(4, 5)
        assert hi - lo < R(1, 10**20)
        print("F=%d exact-model power %.12f (rounded)" % (f, float(lo)))

    # Maximize the general conditional cap over every possible predicted
    # count. No assumption about which count maximizes the ratio is needed.
    m = [comb(K, j) for j in range(K + 1)]

    def cap(a):
        left, right = m.copy(), m.copy()
        for j in range(1, K + 1):
            left[j] += a * left[j - 1]
            right[K - j] += a * right[K - j + 1]
        return max(m[j] / (left[j] + right[j] - m[j]) for j in range(K + 1))

    low, high = exp_bounds(R(1, 2))
    qmin, qmax = cap(high), cap(low)
    assert p_bounds(4769)[1] < qmin <= qmax < p_bounds(4770)[0]
    assert qmax < R(259, 1000) and tail(R(259, 1000)) < R(1, 20)
    print("DP hit cap %.12f (rounded), first p(F)>cap at F=4770" % float(qmin))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use ordinary Python without -O to enable checks.")
    main()
