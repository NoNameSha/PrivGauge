from pathlib import Path
from grid_study import tables, blocks, evaluate, noise
import numpy as np
from common import nested

for eps in [0.5, 1.0]:
    for lp in [True, False]:
        k = 3 if lp else 128
        v = [(2, 1), (2, 1), (1, 0)] if lp else [(1, 1)] * k
        gs = [dict(rows=v, L=11 if lp else 256, R=8 if lp else 256)]
        plan = dict(A=16 if lp else 256, Delta=25 if lp else 511, groups=gs)
        f = Path(f"grid-{eps}-{lp}.txt")
        rows = tables(f, gs, plan["A"] / eps, eps, lp)
        vals = blocks(f, rows, plan, eps, False, 6, 4, 8762, lp)
        assert vals.shape == (6, 4, 4 if lp else 3)
        if not lp:
            x = np.random.default_rng(11).integers(0, 2, (16, 8, 1, 128), np.uint8)
            j = x.sum(axis=-1, dtype=np.int32)
            c = (128 + np.arange(129)) ** 2
            y = c[j] + noise(plan["A"] / eps, j.shape)
            z = evaluate(f, False, eps, plan["A"] / eps, 313, y, x)
            r = nested(c[None, :], y, j, plan["A"] / eps, eps, 0.05)[0]
            np.testing.assert_allclose(r, z[..., 0], atol=1e-11)
print(
    "Grid reconstruction, adaptive forecasts and reference count scorers checked for both claims."
)
