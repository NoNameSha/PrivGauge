"""Fresh compliant releases for the six predeclared control arms."""
import math
import sys

import numpy as np
from scipy.optimize import brentq
from scipy.special import rel_entr

from multi import score
from native_service import Design, G, seed, writecsv
from supply import Supply


def ci(p, n):
    radius = math.log(12 / .05) / n

    def f(q):
        return rel_entr(p, q) + rel_entr(1 - p, 1 - q) - radius

    if p <= 0:
        return 0., -math.expm1(-radius)
    if p >= 1:
        return math.exp(-radius), 1.
    low = brentq(f, 1e-12, p) if p > 1e-12 and f(1e-12) > 0 else 0.
    high = brentq(f, p, 1 - 1e-12) if p < 1 - 1e-12 and f(1 - 1e-12) > 0 else 1.
    return low, high


def check(key, n=65536):
    ds, size = key.split("-")
    k = int(size)
    assert ds in ("retail", "click") and k in (2, 3, 6)
    q = Supply(ds, k) if k == 2 else Design(ds + "_distinct")
    tag = "FPRcontrol-" + key
    rng = np.random.default_rng(seed(tag))
    z = []
    for i in range(0, n, 4096):
        x = rng.integers(0, 2, (min(4096, n - i), 6, G, k), dtype=np.uint8)
        masks = x @ (1 << (np.arange(k) * (2 if k == 3 else 1)))
        y = q.release(masks, 2)
        v = score(q, x, y, 50, tag + str(i), k == 6)
        z.append(v[:, 5, 0])
    q.db.close()
    rate = np.concatenate(z).mean()
    lo, hi = ci(rate, n)
    assert 0 <= lo <= rate <= hi <= 1
    return dict(dataset=ds, k=k, method="WN" if k == 6 else "Nested",
                n=n, fp6=rate, lower=lo, upper=hi)


if __name__ == "__main__":
    key = sys.argv[1]
    writecsv("control-" + key, [check(key)])
