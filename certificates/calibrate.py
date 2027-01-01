"""Sensitivity of midpoint comparisons to a finite-sample size adjustment."""
import csv
import sys
from fractions import Fraction as F
from functools import lru_cache
from math import comb, factorial
from pathlib import Path

import numpy as np
from scipy.special import expit
from scipy.stats import binom

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "nonjoin-endpoints"))
from paircalc import jc

ALPHA = F(1, 20)
TAIL = 0.025
DEN = 10 ** 20
STEPS = tuple(range(2, 111, 2))
DISTANCES = (1, 1000, 165)


def error(eta, d):
    """Midpoint error for integer Laplace noise at scale d/eta, fair ties."""
    return 0.5 * np.exp(-eta / 2) / (np.cosh(eta / (2 * d)) if d % 2 else 1)


def exp_upper(x):
    assert 0 <= x <= F(11, 10)
    # Successive terms after order 24 have ratio at most 1.1/26.
    return sum(x ** j / factorial(j) for j in range(25)) + 2 * x ** 25 / factorial(25)


def error_lower(h, d):
    """Round the smallest null error rate down, enlarging its feasible interval."""
    t = F(h, 200)
    delta = t / d if d % 2 else F(0)
    bound = 1 / (exp_upper(t - delta) + exp_upper(t + delta))
    return F((bound * DEN) // 1, DEN)


@lru_cache(None)
def decision(n, h):
    # Recompute the posterior probability at a second quadrature order.
    mask = jc(n, h / 100) < TAIL
    assert np.array_equal(mask, jc(n, h / 100, 128) < TAIL)
    assert np.array_equal(mask, mask.T) and np.array_equal(mask, mask[::-1, ::-1])
    return mask


def ceil_ratio(a, b):
    return -((-a) // b)


@lru_cache(None)
def coefficients(n, h):
    """Conditional rejection given the total error count among the 2n calls."""
    x = [comb(n, i) for i in range(n + 1)]
    y = [0] * (2 * n + 1)
    for i, j in zip(*np.nonzero(decision(n, h))):
        y[i + j] += x[i] * x[j]
    coeffs = [ceil_ratio(v * DEN, comb(2 * n, s)) for s, v in enumerate(y)]
    assert coeffs == coeffs[::-1] and all(0 <= x <= DEN for x in coeffs)
    return coeffs


def split(coeffs, t, right):
    """Subdivide a Bernstein polynomial at t, rounding each coefficient up."""
    a, b = t.numerator, t.denominator
    assert 0 <= a <= b
    row = coeffs
    edge = []
    while row:
        edge.append(row[-1] if right else row[0])
        row = [ceil_ratio((b - a) * x + a * y, b) for x, y in zip(row, row[1:])]
    return edge[::-1] if right else edge


@lru_cache(None)
def adjust(n, h, d):
    # Restrict the polynomial first to [p_min,1], then to [p_min,1/2].
    # A Bernstein polynomial cannot exceed its largest coefficient.
    p = error_lower(h, d)
    restricted = split(coefficients(n, h), p, True)
    interval = split(restricted, (F(1, 2) - p) / (1 - p), False)
    upper = F(max(interval), DEN)
    factor = min(F(1), ALPHA / (upper + F(1, 10 ** 12)))
    assert factor * upper <= ALPHA
    return upper, factor


def bay(n, h, d):
    """Unadjusted and adjusted power for a single fixed threshold."""
    table = decision(n, h)
    upper, factor = adjust(n, h, d)

    def reject(eta):
        w = binom.pmf(np.arange(n + 1), n, error(eta, d))
        return w @ (table @ w)

    power, control = reject(1), reject(h / 100)
    assert control <= float(upper) + 1e-12
    return power, control, float(factor) * power, float(factor) * control


def threshold(b, h, d, universal):
    """Probability of rejection conditional on the number of correct guesses."""
    p = expit(h / 100) if universal else 1 - error(h / 100, d)
    j = np.arange(b + 1)
    probabilities = binom.pmf(j, b, p)
    tail = binom.sf(j, b, p)
    critical = int(np.argmax(tail <= float(ALPHA)))
    rule = (j > critical).astype(float)
    gamma = (float(ALPHA) - tail[critical]) / probabilities[critical]
    assert -1e-12 <= gamma <= 1 + 1e-12
    rule[critical] = np.clip(gamma, 0, 1)
    assert abs(rule @ probabilities - float(ALPHA)) < 1e-12
    return rule


def endpoints(d, name):
    """Integrate one common uniform cutoff using prefix minima at all levels."""
    if name.startswith("BayE"):
        w = binom.pmf(np.arange(4), 3, error(1, d))
        weights = np.outer(w, w).ravel()
        rules = [decision(3, h).ravel() *
                 (float(adjust(3, h, d)[1]) if name == "BayE-adjusted" else 1)
                 for h in STEPS]
    else:
        weights = binom.pmf(np.arange(7), 6, 1 - error(1, d))
        rules = [threshold(6, h, d, name == "Hidden-pair") for h in STEPS]
    survival = np.minimum.accumulate(rules, axis=0) @ weights
    return (survival.sum() / 50, 1 - survival[:50].sum() / 50, 1 - survival[50])


def scan(d, writer):
    """BayE requires even allocations. The two count-based controls allow odd totals."""
    rows = {}
    raw = []
    adjusted = []
    for b in range(2, 311, 2):
        power, control, calibrated, calibrated_control = bay(b // 2, 50, d)
        raw.append((b, power, control))
        adjusted.append((b, calibrated, calibrated_control))
        if b >= 6 and calibrated >= 0.80:
            break
    rows["BayE"] = raw
    rows["BayE-adjusted"] = adjusted

    for name in ("Hidden-pair", "Pair"):
        seq = []
        for b in range(1, 545):
            cutoff = threshold(b, 50, d, name == "Hidden-pair")
            p, q = [cutoff @ binom.pmf(np.arange(b + 1), b, 1 - error(t, d))
                    for t in (1, 0.5)]
            seq.append((b, p, q))
            if b >= 6 and p >= 0.80:
                break
        rows[name] = seq

    for name, seq in rows.items():
        for b, power, control in seq:
            writer.writerow([d, name, b, power, control])
        crossing = next(b for b, p, _ in seq if p >= 0.8)
        power, control = next((p, q) for b, p, q in seq if b == 6)
        yield [d, name, power, control, crossing, *endpoints(d, name)]


def run():
    if not __debug__:
        raise RuntimeError("Remove -O to enable numerical checks.")
    coefficients_seen = {d: {(3, h) for h in STEPS} for d in DISTANCES}
    with open("power.csv", "x", newline="") as pf, open("sensitivity.csv", "x", newline="") as sf:
        power, summary = csv.writer(pf), csv.writer(sf)
        power.writerow(["d", "method", "calls", "power", "control"])
        summary.writerow(["d", "method", "power6", "control6", "B80", "mean6",
                          "positive_shortfall6", "coverage6"])
        for d in DISTANCES:
            for row in scan(d, power):
                summary.writerow(row)
                print(*row)
                if row[1] == "BayE-adjusted":
                    coefficients_seen[d].update((n, 50) for n in range(1, row[4] // 2 + 1))
    with open("calibration.csv", "x", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["d", "calls", "eta_hundredths", "size_upper", "retention_factor"])
        for d in DISTANCES:
            for n, h in sorted(coefficients_seen[d]):
                upper, factor = adjust(n, h, d)
                writer.writerow([d, 2 * n, h, str(upper), str(factor)])


if __name__ == "__main__":
    run()
