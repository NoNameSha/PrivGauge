"""Simulate the square-count placement experiment at a fixed threshold.

The placement stage writes placement_check.csv beside this script.
The --check option compares the deterministic blocks with that file.
The reference environment used Python 3.12, NumPy 2.3.5 and SciPy 1.17.0.
"""

import argparse
import csv
from decimal import Decimal as D, localcontext
from fractions import Fraction as Q
from math import ceil, comb, expm1, isclose
from pathlib import Path
import numpy as np
from scipy.special import betaincinv

M, K, G, B, CUTOFF = 8192, 256, 4, 24, 33
N, CHUNK, SEED = 50000, 500, 20261216
BACKGROUNDS = (3968, 4992, 6016, 7040, 7936)
ARMS = (("fault", 2 * M), ("corrected", 2 * (2 * M - 1)))
CSV = Path(__file__).with_suffix(".csv")


def tail(n, k, p):
    return sum(D(comb(n, i)) * p**i * (1 - p) ** (n - i) for i in range(k, n + 1))


def predict(f, s, precision):
    """For an interior j the nearest center wins iff 1-h <= noise <= h."""
    with localcontext() as ctx:
        ctx.prec = precision
        a = (-D(1) / s).exp()
        p = D(0)
        for j in range(K + 1):
            h = f + j
            # Either endpoint has just one neighbor. Centers across an edge
            # differ by an odd integer, so no tie is possible.
            hit = 1 - ((a**h if j > 0 else 0) + (a ** (h + 1) if j < K else 0)) / (1 + a)
            p += D(comb(K, j)) * hit / (1 << K)
        # Independent check by evaluating the binomial generating function.
        compact = 1 - a**f * ((1 + a) / 2) ** K + (a**f + a ** (f + K + 1)) / ((1 << K) * (1 + a))
        assert abs(p - compact) < D(10) ** (5 - precision)
        return p, tail(B * G, CUTOFF, p)


def kl_lower():
    """Lower bound for binary kl(.8 || .05), by exact rational arithmetic."""

    def ln_lo(x):
        z = (x - 1) / (x + 1)
        n = 96
        value = 2 * sum(z ** (2 * i + 1) / (2 * i + 1) for i in range(n))
        return value - 2 * abs(z) ** (2 * n + 1) / ((2 * n + 1) * (1 - z * z))

    return Q(4, 5) * ln_lo(Q(16)) + Q(1, 5) * ln_lo(Q(4, 19))


def cost_floor(f, recenter=False):
    """Cost floor against a particular compliant channel, for the fault arm.

    Base comparison center = h^2 - max(h-M/2,0)^2. An optional constant,
    rounded to nearest integer, leaves every increment unchanged.
    For a nonnegative absolute center shift n and t=n/s:
    D = t - (1-exp(-t))/(s*sinh(1/s)).
    The denominator reciprocal is >= 1-1/(6s^2), by termwise comparison
    of sinh(x)/x with 1/(1-x^2/6), x=1/s. Use the quartic upper bound
    for exp(-t) and 1-exp(-t)<=t. Also use D<=min(t, t^2/2).
    All calculations including the ceiling use rational bounds.
    """
    weights = [Q(comb(K, j), 1 << K) for j in range(K + 1)]
    shifts = [max(f + j - M // 2, 0) ** 2 for j in range(K + 1)]
    c = round(sum(p * d for p, d in zip(weights, shifts))) if recenter else 0
    s = 2 * M

    def upper(n):
        t = Q(n, s)
        return min(t, t * t / 2, t * t / 2 - t**3 / 6 + t**4 / 24 + t / (6 * s * s))

    cost = G * sum(p * upper(abs(d - c)) for p, d in zip(weights, shifts))
    return ceil(kl_lower() / cost)


def sample(f, s, arm):
    """Original generative model, sampled independently of the tail formula."""
    rng = np.random.Generator(np.random.PCG64(np.random.SeedSequence([SEED, f, arm])))
    centers = (f + np.arange(K + 1, dtype=np.int64)) ** 2
    thresholds = (centers[:-1] + centers[1:]) // 2
    assert np.all(np.diff(centers) % 2 == 1)
    assert np.array_equal(np.searchsorted(thresholds, thresholds), np.arange(K))
    assert np.array_equal(np.searchsorted(thresholds, thresholds + 1), 1 + np.arange(K))
    g = -expm1(-1 / s)
    rejects = hits = 0
    for start in range(0, N, CHUNK):
        shape = (min(CHUNK, N - start), B, G)
        j = rng.binomial(K, 0.5, shape)
        noise = rng.geometric(g, shape) - rng.geometric(g, shape)
        report = centers[j] + noise
        correct = np.searchsorted(thresholds, report) == j
        hits += int(correct.sum())
        rejects += int(np.count_nonzero(correct.sum(axis=(1, 2)) >= CUTOFF))
    return rejects, hits


def bounds(r):
    # Familywise 95% two-sided exact binomial intervals over all 10 cells.
    u = 0.05 / (2 * len(BACKGROUNDS) * len(ARMS))
    lo = 0.0 if r == 0 else betaincinv(r, N - r + 1, u)
    hi = 1.0 if r == N else betaincinv(r + 1, N - r, 1 - u)
    return float(lo), float(hi)


def run():
    assert M % 2 == K % 2 == 0 and BACKGROUNDS[0] + K // 2 == M // 2
    assert BACKGROUNDS[-1] + K == M and B * G == 96 and CUTOFF == 33
    for f in BACKGROUNDS:
        floor = cost_floor(f)
        shifted = cost_floor(f, True)
        for a, (arm, s) in enumerate(ARMS):
            p, rate = predict(f, s, 68)
            p2, rate2 = predict(f, s, 110)
            assert abs(p - p2) < D("1e-55") and abs(rate - rate2) < D("1e-55")
            rejects, hits = sample(f, s, a)
            lo, hi = bounds(rejects)
            yield dict(
                F=f,
                M=M,
                k=K,
                G=G,
                B=B,
                cutoff=CUTOFF,
                arm=arm,
                scale=s,
                blocks=N,
                expected_hit=float(p),
                expected_rejection=float(rate),
                hits=hits,
                rejections=rejects,
                observed_rejection=rejects / N,
                simultaneous95_lower=lo,
                simultaneous95_upper=hi,
                fault_cost_floor=floor if a == 0 else "",
                fault_cost_floor_recentered=shifted if a == 0 else "",
            )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    results = list(run())
    if args.check:
        with CSV.open(newline="") as fh:
            archived = list(csv.DictReader(fh))
        assert len(results) == len(archived)
        for new, old in zip(results, archived):
            assert set(new) == set(old)
            for k, x in new.items():
                if isinstance(x, float):
                    assert isclose(x, float(old[k]), rel_tol=1e-11, abs_tol=1e-14), (k, x, old[k])
                else:
                    assert str(x) == old[k], (k, x, old[k])
        print("All placement cells verified.")
    else:
        with CSV.open("w", newline="") as fh:
            out = csv.DictWriter(fh, fieldnames=list(results[0]), lineterminator="\n")
            out.writeheader()
            out.writerows(results)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use ordinary Python without -O to enable checks.")
    main()
