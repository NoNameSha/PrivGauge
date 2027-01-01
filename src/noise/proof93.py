"""Check pair decomposition, private likelihood bound and exact discrete tails independently."""

import numpy as np, scipy.optimize as so
from scipy.stats import binom
from scipy.special import expit, rel_entr
from math import floor, sqrt, exp, tanh, cosh, log
from settings93 import base, keys

for n in keys:
    m = base(n)
    print(
        n,
        "tall groups",
        int((m - 128 >= 0.75 * m[0]).sum()),
        "eligible",
        len(m),
        "local privacy",
        max((2 * m - 1) / (2 * m)),
    )
    for a in (0.75, 0.875, 1.0, 1.125, 1.25, 1.375, 1.50, 1.75):
        print(a, int((2 * m - 1 > m[0] * a).sum()), round((2 * m[0] - 1) / (2 * m[0] * a), 6))
total = 0
for k in [*range(1, 161), 192, 256, 1024, 2048]:
    pi = binom.pmf(np.arange(k + 1), k, 0.5)
    assert pi.max() <= min(0.5, 1 / sqrt(k)) + 1e-14
    for e in [1 / 1024, 0.01, 0.04, 0.0625, 0.125, 0.215, 0.25, 0.4, 0.5, 0.63, 0.75, 0.87, 1.0]:
        t = max(1, floor(min(sqrt(k) / 2, 1 / e)))
        x = t * e
        assert 0 < x <= 1 and t >= min(sqrt(k), 1 / e) / 4
        w = np.minimum(pi[:-t], pi[t:])
        idle = pi.copy()
        idle[:-t] -= w / 2
        idle[t:] -= w / 2
        assert (
            w.sum() >= 0.5 - 1e-12 and min(idle) > -1e-12 and abs(w.sum() + idle.sum() - 1) < 2e-12
        )
        assert abs(w.sum() - 1 + np.max(np.convolve(pi, np.ones(t), mode="valid"))) < 2e-12
        q = expit(x)
        adv = 1 - 0.5 * exp(-0.75 * x) - q
        assert adv >= exp(-0.75) * x / 16
        # Enumerate a small range of group sizes, including the tight boundary F=3M/4.
        for M in [4 * k, 4 * k + 1, 8192, 35064]:
            for cap in {M, k + (3 * M + 3) // 4}:
                j = np.arange(k + 1)
                v = (cap - k + j) ** 2 - M * j
                A = round(float(v @ pi))
                assert np.all(np.abs(np.diff(v)) <= M - 1)
                assert ((v - A) ** 2 @ pi) <= M * M * k / 4 + 1e-7
                d = (cap - k + j[t:]) ** 2 - (cap - k + j[:-t]) ** 2
                assert min(d) >= 1.5 * M * t
                s = M / e
                tails = np.exp(-np.ceil(d / 2) / s) / (1 + exp(-1 / s))
                tails += np.where(d % 2 == 0, 0.5 * tanh(0.5 / s) * np.exp(-(d // 2) / s), 0.0)
                assert (tails <= 0.5 * exp(-0.75 * x) + 5e-14).all()
                assert (1 - tails - q) @ w >= adv / 2 - 1e-12
        # Direct LP over private posteriors for small k. Test includes tied reports and alternating winners.
        if k <= 8 and e in [0.125, 0.5, 1.0]:
            A = []
            for i in range(k):
                v = np.eye(k + 1)[i]
                u = np.eye(k + 1)[i + 1]
                A.extend((v - exp(e) * u, u - exp(e) * v))
            for choice in (
                np.arange(len(w)) % 2,
                np.ones_like(w),
                np.zeros_like(w),
                np.ones_like(w) / 2,
            ):
                f = idle * q
                f[:-t] += w * (1 - choice) / 2
                f[t:] += w * choice / 2
                r = so.linprog(-f, A_ub=A, b_ub=np.zeros(len(A)), A_eq=pi[None, :], b_eq=[1.0])
                assert r.success and -r.fun <= q + 1e-9
        total += 1
print(total, "pairing, rounding and finite privacy checks passed")
