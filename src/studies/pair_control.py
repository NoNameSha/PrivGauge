"""Independent, prespecified check of the largest-budget Endpoint control on the active coordinate only."""

from pathlib import Path
import time
from scipy.stats import binom, beta
from scipy.special import expit
import numpy as np, sys
import opendp.prelude as dp

dp.enable_features("contrib")
import os, json

B = 64000
m = max(
    json.loads((Path(os.environ["OUT"]) / "input/catalog.json").read_text())["Retail_product"][
        "capacities"
    ]
)
D = 2 * m - 1
S = 2 * D


# All other coordinates have identical distributions and do not enter the statistic.
def theory():
    h = (1 + np.exp(-D / S)) / (1 + np.exp(-1.0 / S))
    p = expit(0.5)
    ns = np.arange(B + 1)
    thresholds = binom.isf(0.05, ns, p).astype(int)
    raw = binom.sf(thresholds, ns, p)
    assert raw.max() <= 0.05 + 1e-11
    assert binom.sf(thresholds - 1, ns, p).min() >= 0.05 - 1e-11
    print("prob_of_keep", h, "binom_mixture", binom.pmf(ns, B, h) @ raw)


if sys.argv[1] == "final":
    theory()
    a = np.vstack([np.loadtxt(f"cp{j}.csv", delimiter=",", ndmin=2) for j in range(8)])
    assert a.shape == (4096, 4) and set(a[:, 0]) == set(range(4096))
    hits, keep = a[:, 1:3].T
    z = binom.sf(hits - 1, keep, expit(0.5)) <= 0.05
    assert np.array_equal(z, a[:, 3])
    u = z.sum()
    n = len(z)
    print(u, n, u / n, beta.ppf(0.025, u, n - u + 1), beta.isf(0.025, u + 1, n - u))
    sys.exit()
w = int(sys.argv[1])
meas = dp.m.make_laplace(
    dp.vector_domain(dp.atom_domain(T="i64")), dp.l1_distance(T="i64"), scale=float(S)
)
start = time.time()
with open("cp%d.csv" % w, "x") as f:
    for i in range(w, 4096, 8):
        bits = np.random.default_rng(8989300 + i).integers(0, 2, B, dtype=np.int64)
        ans = np.array(meas((bits * D).tolist()))
        retained = (ans <= 0) | (ans >= D)
        correct = retained & ((ans > D / 2) == bits)
        k, n = int(correct.sum()), int(retained.sum())
        reject = binom.sf(k - 1, n, expit(0.5)) <= 0.05
        print(i, k, n, int(reject), sep=",", file=f)
        if (i - w) % 512 == 0:
            f.flush()
            print(i, time.time() - start, flush=True)
