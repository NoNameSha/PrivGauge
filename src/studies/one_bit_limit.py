"""Bound single-row power by Monte Carlo for a fixed Retail catalogue.

The candidate in each group stays fixed across calls.
"""

import json, math
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import expit

rng = np.random.default_rng(850231193)
n = 262144
bs = np.array([6, 30, 36, 38, 39, 40, 41, 42, 43, 44, 45, 46])
tgrid = np.arange(-25, 46, dtype=np.int64) / 20.0
r = np.zeros((len(bs), n))
label = "Retail_product"
meta = json.loads((Path("public") / (label + "-0.json")).read_text())
s = meta["scale"]
q = expit(0.5)
for g, m in enumerate(meta["capacities"]):
    d = 2 * m - 1
    z = np.arange(d + 1)
    p = expit((2 * z - d) / s)
    u = np.clip(p, 1 - q, q)
    alpha = np.exp(-1 / s)
    probs = -np.expm1(-1 / s) / (1 + alpha) * np.exp(-(d - z) / s)
    probs[0] = np.exp(-d / s) / (1 + alpha)
    probs[d] = 1 / (1 + alpha)
    assert abs(probs.sum() - 1.0) < 1e-12
    other = probs[::-1]
    assert np.max(np.abs(p - probs / (probs + other))) < 1e-12
    Q = probs * u / p
    assert abs(Q.sum() - 1.0) < 1e-12 and np.max(Q / Q[::-1]) <= np.exp(0.5) + 1e-12
    llr = np.log(p / u)
    assert np.max(np.abs(llr - np.log(probs / Q))) < 1e-12
    # Conditional on the fair truth being one. Symmetry gives exactly the same LLR law for zero.
    # Collapse outcomes with identical ratios to speed up inverse-CDF sampling.
    support, where = np.unique(llr, return_inverse=True)
    weights = np.bincount(where, weights=probs)
    cdf = np.cumsum(weights)
    cdf[-1] = 1.0
    for i in range(0, n, 4096):
        v = rng.random((4096, int(max(bs))))
        ll = support[np.searchsorted(cdf, v)]
        r[:, i : i + 4096] += np.cumsum(ll, axis=1)[:, bs - 1].T
    print(g, round(float(r[-1].mean()), 5), flush=True)
diameter = math.sqrt(math.log(len(bs) * len(tgrid) / 0.05) / (2 * n))
out = []
for b, logs in zip(bs, r):
    vals = np.asarray(
        [0.05 * math.exp(t) + np.mean(-np.expm1(np.minimum(0.0, t - logs))) for t in tgrid]
    )
    j = int(np.argmin(vals))
    out.append(
        dict(
            B=b,
            N=n,
            threshold=tgrid[j],
            upper_est_pct=100 * vals[j],
            radius=100 * diameter,
            simultaneous_upper_pct=min(100, 100 * (vals[j] + diameter)),
            comparisons=len(bs) * len(tgrid),
        )
    )
pd.DataFrame(out).to_csv("one_bit_limit.csv", index=False)
print(pd.DataFrame(out).round(4).to_string(index=False))
